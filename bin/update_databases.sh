#!/usr/bin/env bash
set -Eeuo pipefail

# =============================================================================
# HarmonizeAMR database updater
# =============================================================================
# This wrapper prepares the runtime configuration used by Snakemake and updates
# all databases required by HarmonizeAMR.
#
# By default, databases are stored alongside the project resources at:
#   <bin>/../resources/databases
#
# The database directory can still be overridden with --database-dir or with a
# single positional DATABASE_DIR argument for backward compatibility.
# =============================================================================

# -----------------------------------------------------------------------------
# Installation paths
# -----------------------------------------------------------------------------

# Snakemake stores its native .snakemake directory relative to the caller's
# working directory, so fail early if that directory is no longer accessible.
if ! pwd >/dev/null 2>&1; then
    printf '\nERROR: the current directory is not accessible. Change to a known directory.\n\n' >&2
    exit 1
fi

RUN_WORKDIR=$(pwd -P)

# Resolve the real directory containing this script, including symlink chains.
SOURCE=${BASH_SOURCE[0]}
while [[ -h $SOURCE ]]; do
    SOURCE_DIR=$(cd -P -- "$(dirname -- "$SOURCE")" >/dev/null 2>&1 && pwd)
    SOURCE=$(readlink -- "$SOURCE")
    [[ $SOURCE == /* ]] || SOURCE="$SOURCE_DIR/$SOURCE"
done

BIN_DIR=$(cd -P -- "$(dirname -- "$SOURCE")" >/dev/null 2>&1 && pwd)
ROOT_DIR="$BIN_DIR/.."
DEFAULT_DATABASE_DIR="$BIN_DIR/../resources/databases"
SCRIPT_NAME=${0##*/}

# -----------------------------------------------------------------------------
# Command-line interface
# -----------------------------------------------------------------------------

usage() {
    cat <<USAGE
HarmonizeAMR database updater

Usage: $SCRIPT_NAME [OPTIONS] [DATABASE_DIR]

Options:
  --database-dir DIR   Database directory [default: $DEFAULT_DATABASE_DIR]
  --conda-prefix DIR   Snakemake Conda prefix [default: ~/.harmonize-amr/conda]
  --force              Update an existing database directory
  -h, --help           Show this help and exit

Environment:
  HARMONIZE_AMR_CONDA_PREFIX
      Conda env directory if --conda-prefix is omitted.
      Example: HARMONIZE_AMR_CONDA_PREFIX=/path/to/conda ./update_databases.sh
USAGE
}

error() {
    printf 'ERROR: %s\n' "$*" >&2
}

set_database_dir_arg() {
    local value=$1

    [[ -n $value ]] || {
        error "database directory must not be empty."
        exit 2
    }

    [[ -z $DATABASE_DIR_ARG ]] || {
        error "database directory was supplied more than once."
        exit 2
    }

    DATABASE_DIR_ARG=$value
}

CONDA_PREFIX_ARG=""
DATABASE_DIR_ARG=""
FORCE=0
UPDATE_COMPLETED=0

while (( $# )); do
    case $1 in
        --database-dir)
            (( $# >= 2 )) && [[ $2 != -* ]] || {
                error "--database-dir requires a directory."
                exit 2
            }
            set_database_dir_arg "$2"
            shift 2
            ;;
        --database-dir=*)
            set_database_dir_arg "${1#*=}"
            shift
            ;;
        --conda-prefix)
            (( $# >= 2 )) && [[ $2 != -* ]] || {
                error "--conda-prefix requires a directory."
                exit 2
            }
            CONDA_PREFIX_ARG=$2
            shift 2
            ;;
        --conda-prefix=*)
            CONDA_PREFIX_ARG=${1#*=}
            [[ -n $CONDA_PREFIX_ARG ]] || {
                error "--conda-prefix requires a directory."
                exit 2
            }
            shift
            ;;
        --force)
            FORCE=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            (( $# <= 1 )) || {
                error "only one DATABASE_DIR may be supplied."
                usage >&2
                exit 2
            }
            if (( $# == 1 )); then
                set_database_dir_arg "$1"
                shift
            fi
            ;;
        -*)
            error "unknown option: $1"
            usage >&2
            exit 2
            ;;
        *)
            set_database_dir_arg "$1"
            shift
            ;;
    esac
done

# -----------------------------------------------------------------------------
# Dependencies and resolved paths
# -----------------------------------------------------------------------------

for command_name in python3 snakemake; do
    command -v "$command_name" >/dev/null 2>&1 || {
        error "$command_name is not available in PATH."
        exit 127
    }
done

resolve_path() {
    python3 - "$1" <<'PY'
from pathlib import Path
import sys

print(Path(sys.argv[1]).expanduser().resolve())
PY
}

ROOT_DIR=$(resolve_path "$ROOT_DIR")
DB_INPUT=${DATABASE_DIR_ARG:-$DEFAULT_DATABASE_DIR}
DB_DIR=$(resolve_path "$DB_INPUT")

# Do not escape the tilde here: pathlib.Path.expanduser() expands it for us.
DEFAULT_CONDA_PREFIX=$(resolve_path "~/.harmonize-amr/conda")
CONDA_INPUT=${CONDA_PREFIX_ARG:-${HARMONIZE_AMR_CONDA_PREFIX:-$DEFAULT_CONDA_PREFIX}}
CONDA_DIR=$(resolve_path "$CONDA_INPUT")

if [[ -e $DB_DIR && $FORCE -ne 1 ]]; then
    printf '\nERROR: database directory already exists:\n  %s\n\n' "$DB_DIR" >&2
    printf 'Use --force to update an existing directory.\n\n' >&2
    exit 2
fi

[[ $DB_DIR != / ]] || {
    error "refusing to use / as the database directory."
    exit 2
}

[[ ! -e $CONDA_DIR || -d $CONDA_DIR ]] || {
    error "Conda prefix is not a directory: $CONDA_DIR"
    exit 2
}

# -----------------------------------------------------------------------------
# Update configuration
# -----------------------------------------------------------------------------

CORES=${DATABASE_UPDATE_CORES:-4}
RESFINDER_REVISION=${RESFINDER_REVISION:-2.6.0}
ABRICATE_DATABASES=${ABRICATE_DATABASES:-ncbi,card,resfinder,argannot,megares}
RESFINDER_DB_URL=${RESFINDER_DB_URL:-https://bitbucket.org/genomicepidemiology/resfinder_db.git}

[[ $CORES =~ ^[1-9][0-9]*$ ]] || {
    error "DATABASE_UPDATE_CORES must be a positive integer."
    exit 2
}

STATE_DIR="$DB_DIR/.update_state"
CONFIG_FILE="$STATE_DIR/config.json"
FAILED_MARKER="$DB_DIR/.update_failed"

mkdir -p -- "$STATE_DIR" "$CONDA_DIR"

# Only one process may modify a database directory at a time.
# Analysis workflows are unaffected because they only read this directory.
exec {DB_LOCK_FD}<"$DB_DIR"

if ! flock -n "$DB_LOCK_FD"; then
    printf '\nERROR: another database update is already running for:\n  %s\n\n' \
        "$DB_DIR" >&2
    exit 75
fi

# Database updates are an explicit maintenance operation. No database-wide
# advisory lock is acquired. Analyses may therefore share the database tree,
# but simultaneous update processes should not modify the same tree.

# -----------------------------------------------------------------------------
# Persistent logs
# -----------------------------------------------------------------------------

# Do not pipe Snakemake through tee. Keeping it attached directly to the
# terminal preserves Snakemake's native colored output.
LOG_DIR=${DATABASE_UPDATE_LOG_DIR:-$DB_DIR/logs/database-update}
mkdir -p -- "$LOG_DIR"

RUN_ID="$(date -u +'%Y%m%dT%H%M%SZ')-$$"
WRAPPER_LOG="$LOG_DIR/update-$RUN_ID.log"
SAVED_SNAKEMAKE_LOG="$LOG_DIR/snakemake-$RUN_ID.log"
FAILED_RUN_DIR="$LOG_DIR/failed-$RUN_ID"
START_EPOCH=$(date +%s)

# Verify the wrapper log is writable before installing error traps.
: > "$WRAPPER_LOG"

# Snakemake creates its native run log below .snakemake/log in its working
# directory. A marker file lets us identify the log created by this invocation.
SNAKEMAKE_NATIVE_LOG_DIR="$RUN_WORKDIR/.snakemake/log"
SNAKEMAKE_LOG_MARKER="$STATE_DIR/.snakemake-log-start"
SNAKEMAKE_LOG_SAVED=0

log() {
    local message
    printf -v message '[%s] %s' "$(date -u +'%Y-%m-%dT%H:%M:%SZ')" "$*"
    printf '%s\n' "$message"

    # Logging is best-effort after startup so a logging failure does not
    # recursively trigger the ERR trap.
    if ! printf '%s\n' "$message" >> "$WRAPPER_LOG"; then
        printf 'WARNING: could not append to wrapper log: %s\n' "$WRAPPER_LOG" >&2
    fi
}

# Optional Bash tracing. Disabled by default because xtrace can expose command
# arguments and environment-derived values.
if [[ ${DATABASE_UPDATE_DEBUG:-0} == 1 ]]; then
    export PS4='+ ${BASH_SOURCE}:${LINENO}:${FUNCNAME[0]:-main}: '
    set -x
fi

# -----------------------------------------------------------------------------
# Cleanup and diagnostics
# -----------------------------------------------------------------------------

cleanup() {
    python3 - "$STATE_DIR" "$DB_DIR" <<'PY'
from pathlib import Path
import shutil
import sys

state, root = (Path(value).resolve() for value in sys.argv[1:])
expected = root / '.update_state'

if state != expected:
    raise SystemExit(f'Refusing to remove unexpected directory: {state}')

if state.exists():
    shutil.rmtree(state)
PY
}

save_snakemake_log() {
    local candidate=""
    local file
    local count=0

    [[ -d $SNAKEMAKE_NATIVE_LOG_DIR ]] || {
        log "WARNING: Snakemake log directory not found: $SNAKEMAKE_NATIVE_LOG_DIR"
        return 0
    }

    # Select the newest Snakemake log created after our marker. Normally there
    # is exactly one. Multiple candidates can occur when another Snakemake run
    # starts concurrently from the same working directory.
    while IFS= read -r -d '' file; do
        (( count += 1 ))
        if [[ -z $candidate || $file -nt $candidate ]]; then
            candidate=$file
        fi
    done < <(
        find "$SNAKEMAKE_NATIVE_LOG_DIR" \
            -maxdepth 1 \
            -type f \
            -name '*.snakemake.log' \
            -newer "$SNAKEMAKE_LOG_MARKER" \
            -print0 2>/dev/null
    )

    if [[ -z $candidate ]]; then
        log "WARNING: could not identify the Snakemake log for this run."
        return 0
    fi

    if (( count > 1 )); then
        log "WARNING: found $count new Snakemake logs; saving the newest one."
    fi

    if cp -- "$candidate" "$SAVED_SNAKEMAKE_LOG"; then
        SNAKEMAKE_LOG_SAVED=1
        log "Snakemake log: $SAVED_SNAKEMAKE_LOG"
    else
        log "WARNING: could not copy Snakemake log: $candidate"
    fi
}

preserve_failure_diagnostics() {
    mkdir -p -- "$FAILED_RUN_DIR"

    # Preserve detailed rule/database-tool logs.
    if [[ -d $STATE_DIR/logs ]]; then
        cp -a -- "$STATE_DIR/logs" "$FAILED_RUN_DIR/" ||
            log "WARNING: could not copy $STATE_DIR/logs to $FAILED_RUN_DIR"
    fi

    # Preserve generated input/configuration used by this update.
    local file
    for file in "$CONFIG_FILE" "$STATE_DIR/dummy.fasta" "$STATE_DIR/samples.tsv"; do
        if [[ -f $file ]]; then
            cp -a -- "$file" "$FAILED_RUN_DIR/" ||
                log "WARNING: could not copy $file to $FAILED_RUN_DIR"
        fi
    done

    # Preserve ABRicate status files if present.
    if [[ -d $DB_DIR/.abricate_status ]]; then
        cp -a -- "$DB_DIR/.abricate_status" "$FAILED_RUN_DIR/" ||
            log "WARNING: could not copy ABRicate status files"
    fi
}

on_error() {
    local status=$?
    local source=${BASH_SOURCE[1]:-${BASH_SOURCE[0]}}
    local line=${BASH_LINENO[0]:-unknown}

    log "ERROR: Bash command failed with exit code $status at $source:$line"

    # BASH_COMMAND can contain sensitive arguments, so record it only when
    # explicit debug logging is enabled.
    if [[ ${DATABASE_UPDATE_DEBUG:-0} == 1 ]]; then
        log "Failed command: ${BASH_COMMAND:-unknown}"
    fi
}

on_exit() {
    local status=$?
    local end_epoch
    local elapsed

    # Prevent recursive traps during shutdown handling.
    trap - EXIT ERR

    end_epoch=$(date +%s)
    elapsed=$(( end_epoch - START_EPOCH ))

    if (( status == 0 && UPDATE_COMPLETED == 1 )); then
        log "Database update completed successfully."
        log "Elapsed time: ${elapsed}s"
        log "Wrapper log: $WRAPPER_LOG"
        (( SNAKEMAKE_LOG_SAVED == 1 )) && log "Snakemake log: $SAVED_SNAKEMAKE_LOG"

        if cleanup; then
            rm -f -- "$FAILED_MARKER"
            log "Temporary update state removed: $STATE_DIR"
        else
            status=$?
            log "ERROR: update succeeded, but cleanup failed with status $status"
            log "Temporary state retained: $STATE_DIR"
            printf 'run_id=%s\nwrapper_log=%s\nexit_code=%s\n' \
                "$RUN_ID" "$WRAPPER_LOG" "$status" > "$FAILED_MARKER"
        fi
    else
        printf 'run_id=%s\nwrapper_log=%s\nexit_code=%s\n' \
            "$RUN_ID" "$WRAPPER_LOG" "$status" > "$FAILED_MARKER"

        log "DATABASE UPDATE FAILED"
        log "Exit code:          $status"
        log "Elapsed time:       ${elapsed}s"
        log "Wrapper log:        $WRAPPER_LOG"
        (( SNAKEMAKE_LOG_SAVED == 1 )) && log "Snakemake log:      $SAVED_SNAKEMAKE_LOG"
        log "Diagnostics:        $STATE_DIR"
        log "Database logs:      $STATE_DIR/logs/database"

        preserve_failure_diagnostics ||
            log "WARNING: one or more failure diagnostics could not be preserved"

        if [[ -d $FAILED_RUN_DIR ]]; then
            log "Saved failure data: $FAILED_RUN_DIR"
        fi
    fi

    exit "$status"
}

on_interrupt() {
    trap - INT TERM
    printf '\nERROR: database update interrupted.\n' >&2
    exit 130
}

on_terminate() {
    trap - INT TERM
    printf '\nERROR: database update terminated.\n' >&2
    exit 143
}

trap on_interrupt INT
trap on_terminate TERM
trap on_error ERR
trap on_exit EXIT

# -----------------------------------------------------------------------------
# Runtime configuration
# -----------------------------------------------------------------------------

log "HarmonizeAMR database update"
log "Run ID:        $RUN_ID"
log "Working dir:   $RUN_WORKDIR"
log "Project root:  $ROOT_DIR"
log "Databases:     $DB_DIR"
log "Conda envs:    $CONDA_DIR"
log "Cores:         $CORES"
log "Wrapper log:   $WRAPPER_LOG"

printf '>dummy\nA\n' > "$STATE_DIR/dummy.fasta"
printf 'sample\tassembly\nDB_UPDATE\t%s\n' "$STATE_DIR/dummy.fasta" > "$STATE_DIR/samples.tsv"

export DB_DIR STATE_DIR RESFINDER_REVISION ABRICATE_DATABASES RESFINDER_DB_URL
python3 - "$CONFIG_FILE" <<'PY'
import json
import os
import sys
from pathlib import Path

state = Path(os.environ['STATE_DIR'])
databases = [
    item.strip()
    for item in os.environ['ABRICATE_DATABASES'].split(',')
    if item.strip()
]

if not databases:
    raise SystemExit('ABRICATE_DATABASES is empty')

config = {
    'samples': str(state / 'samples.tsv'),
    'results_dir': str(state),
    'database_dir': os.environ['DB_DIR'],
    'tools': {
        'amrfinderplus': {'enabled': True, 'threads': 1},
        'card_rgi': {'enabled': True, 'threads': 1},
        'resfinder': {'enabled': True, 'threads': 1, 'species': 'Other'},
        'abricate': {
            'enabled': True,
            'threads': 1,
            'databases': databases,
        },
        'custom_blast': {
            'enabled': False,
            'threads': 1,
            'fasta': '',
        },
    },
    'databases': {
        'amrfinderplus': {'update': True},
        'resfinder': {
            'url': os.environ['RESFINDER_DB_URL'],
            'revision': os.environ['RESFINDER_REVISION'],
            'pointfinder_url': 'https://bitbucket.org/genomicepidemiology/pointfinder_db.git',
            'pointfinder_revision': 'master',
            'disinfinder_url': 'https://bitbucket.org/genomicepidemiology/disinfinder_db.git',
            'disinfinder_revision': 'master',
        },
    },
    'harmonize': {
        'excel': False,
        'figures': False,
        'fix_card_contig_suffix': False,
    },
}

Path(sys.argv[1]).write_text(json.dumps(config, indent=2) + '\n')
PY

log "Configuration written: $CONFIG_FILE"

# -----------------------------------------------------------------------------
# Run database update workflow
# -----------------------------------------------------------------------------

SNAKEMAKE_TARGETS=(
    setup_amrfinderplus_db
    init_card_rgi
    setup_resfinder_db
    abricate_manifest
)

log "Starting Snakemake database update"
log "Targets: ${SNAKEMAKE_TARGETS[*]}"

# Mark the start immediately before Snakemake. Its native logfile is created
# after this point in $RUN_WORKDIR/.snakemake/log.
touch -- "$SNAKEMAKE_LOG_MARKER"

# Snakemake is intentionally executed as the condition of an if statement.
# This lets us capture its status, preserve diagnostics, and still return the
# original Snakemake exit code while keeping terminal colors intact.
if HARMONIZE_AMR_ROOT="$ROOT_DIR" \
   HARMONIZE_AMR_CONFIG="$CONFIG_FILE" \
   snakemake \
       --snakefile "$ROOT_DIR/workflow/Snakefile" \
       --cores "$CORES" \
       --sdm conda \
       --conda-prefix "$CONDA_DIR" \
       --keep-going \
       --rerun-incomplete \
       --printshellcmds \
       --show-failed-logs \
       --forceall \
       "${SNAKEMAKE_TARGETS[@]}"; then
    RUN_STATUS=0
else
    RUN_STATUS=$?
fi

save_snakemake_log

if (( RUN_STATUS == 0 )); then
    log "Snakemake completed successfully."
else
    log "ERROR: Snakemake failed with exit code $RUN_STATUS"
fi

# -----------------------------------------------------------------------------
# ABRicate update summary
# -----------------------------------------------------------------------------

STATUS_DIR="$DB_DIR/.abricate_status"
STATUS_FILES=()
IFS=',' read -ra REQUESTED_ABRICATE <<< "$ABRICATE_DATABASES"

for db in "${REQUESTED_ABRICATE[@]}"; do
    db=${db//[[:space:]]/}
    [[ -s $STATUS_DIR/$db.tsv ]] && STATUS_FILES+=("$STATUS_DIR/$db.tsv")
done

if (( ${#STATUS_FILES[@]} )); then
    printf '\nABRicate database status\n'
    awk -F '\t' '
        $2 == "updated"  { ok[++n] = $1 }
        $2 == "fallback" { fb[++m] = $1 }
        $2 == "failed"   { bad[++k] = $1 }
        END {
            printf "  Successfully updated: "
            for (i = 1; i <= n; i++) printf "%s%s", (i > 1 ? ", " : ""), ok[i]
            if (!n) printf "none"
            print ""

            printf "  Bundled fallback:     "
            for (i = 1; i <= m; i++) printf "%s%s", (i > 1 ? ", " : ""), fb[i]
            if (!m) printf "none"
            print ""

            printf "  Failed:               "
            for (i = 1; i <= k; i++) printf "%s%s", (i > 1 ? ", " : ""), bad[i]
            if (!k) printf "none"
            print ""
        }
    ' "${STATUS_FILES[@]}"
fi

# -----------------------------------------------------------------------------
# Update manifest
# -----------------------------------------------------------------------------

MANIFEST="$DB_DIR/database_update_manifest.txt"
{
    printf 'updated_utc=%s\n' "$(date -u +'%Y-%m-%dT%H:%M:%SZ')"
    printf 'run_id=%s\n' "$RUN_ID"
    printf 'wrapper_log=%s\n' "$WRAPPER_LOG"

    if (( SNAKEMAKE_LOG_SAVED == 1 )); then
        printf 'snakemake_log=%s\n' "$SAVED_SNAKEMAKE_LOG"
    fi

    printf 'snakemake_exit_code=%s\n' "$RUN_STATUS"

    for file in \
        "$DB_DIR/amrfinderplus/version.txt" \
        "$DB_DIR/card_rgi/version.txt" \
        "$DB_DIR/resfinder_db/version.txt" \
        "$DB_DIR/abricate_version.txt" \
        "$DB_DIR/abricate_manifest.tsv" \
        "$DB_DIR/abricate_update_status.tsv"; do
        if [[ -s $file ]]; then
            printf '\n===== %s =====\n' "${file#$DB_DIR/}"
            cat -- "$file"
        fi
    done
} > "$MANIFEST"

log "Manifest written: $MANIFEST"

if (( RUN_STATUS != 0 )); then
    exit "$RUN_STATUS"
fi

UPDATE_COMPLETED=1
log "Database directory updated: $DB_DIR"
