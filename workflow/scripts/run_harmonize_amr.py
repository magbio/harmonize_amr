#!/usr/bin/env python3
"""Launch the assembly-based HarmonizeAMR Snakemake workflow.

===============================================================================
OVERALL PURPOSE
===============================================================================

This script is the user-facing launcher for HarmonizeAMR-wf. It converts a
compact command line into the sample sheet and YAML configuration consumed by
the bundled Snakemake workflow, then starts Snakemake.

Accepted input styles:
    - FASTA files
    - FASTA globs
    - SAMPLE=FASTA assignments
    - one TSV/CSV sample table

The launcher is responsible for:
    - validating command-line options and input assemblies,
    - normalizing tool names and ABRicate database selections,
    - writing samples.tsv and config.yaml,
    - reporting the current database-tree status,
    - constructing the exact Snakemake command,
    - starting the workflow.

Database status is informative, not blocking. A previous .update_failed marker
is shown as a warning, but the selected database tree is still used. The
launcher does not take a shared/exclusive database lock during analysis.

This launcher does NOT itself:
    - detect AMR genes,
    - normalize native caller output,
    - calculate reciprocal overlap,
    - perform complete-linkage clustering,
    - evaluate determinant/family/class concordance,
    - collapse predictions into integrated loci.

Those operations are performed by Snakemake rules and the HarmonizeAMR Python
scripts called by the workflow.

In short:

    user command line
           |
           v
    validate inputs/options
           |
           v
    generate samples.tsv + config.yaml
           |
           v
    report database status
           |
           v
    construct Snakemake command
           |
           v
    start HarmonizeAMR-wf
===============================================================================
"""

from __future__ import annotations

# =============================================================================
# IMPORT MODULES USED BY THE LAUNCHER
# =============================================================================
# argparse   -> command-line options
# csv        -> sample-table reading/writing
# glob       -> expansion of input patterns such as assemblies/*.fasta
# io         -> build samples.tsv in memory before writing
# os         -> environment variables and atomic file replacement
# re         -> validation of sample/database names
# shlex      -> safe shell-style quoting and argument parsing
# shutil     -> locate the Snakemake executable
# subprocess -> start Snakemake
# sys        -> stderr and exit handling
# tempfile   -> safe temporary-file writes
# pathlib    -> filesystem paths
# typing     -> type annotations
# yaml       -> write the generated Snakemake config.yaml
# =============================================================================

import argparse
import csv
import glob
import io
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Mapping, Sequence, Tuple

import yaml  # type: ignore
from workflow_runtime import atomic_text, run_lock, write_metadata


# =============================================================================
# READ THE WORKFLOW WRAPPER VERSION
# =============================================================================
# The workflow version is stored in the project-root VERSION file.
# =============================================================================
PROJECT_ROOT = Path(__file__).resolve().parents[2]
WORKFLOW_DIR = PROJECT_ROOT / "workflow"
# Keep the default database tree with the installation rather than with an
# individual result directory.  This is the Python equivalent of
# ``$BIN_DIR/../resources/databases`` used by the database updater.
DEFAULT_DATABASE_DIR = PROJECT_ROOT / "resources" / "databases"

WRAPPER_VERSION = (
    (PROJECT_ROOT / "VERSION").read_text(encoding="utf-8").strip()
)

# =============================================================================
# DEFINE SUPPORTED AND DEFAULT AMR CALLERS
# =============================================================================
# VALID_TOOLS contains every caller understood by this launcher.
#
# DEFAULT_TOOLS contains the callers enabled when the user does not explicitly
# provide --tools.
#
# custom_blast is supported but is not enabled by default. It is automatically
# added later when --custom-db is supplied.
# =============================================================================

VALID_TOOLS = (
    "amrfinderplus",
    "card_rgi",
    "resfinder",
    "abricate",
    "custom_blast",
)
DEFAULT_TOOLS = (
    "amrfinderplus",
    "card_rgi",
    "resfinder",
    "abricate",
)


# =============================================================================
# DEFINE THE CANONICAL REPRESENTATIVE-SOURCE PRIORITY
# =============================================================================
# Downstream HarmonizeAMR may have several caller predictions associated with a
# reconciled locus. This list defines the default source order for choosing a
# representative annotation.
#
# Example:
#
#     AMRFinderPlus > CARD-RGI > ResFinder
#
# means that, when source priority is the deciding criterion, AMRFinderPlus is
# preferred before CARD-RGI, and CARD-RGI before ResFinder.
#
# The launcher does NOT blindly pass all entries. default_source_priority()
# later filters this list to the sources actually enabled in the current run.
#
# A user-supplied --source-priority overrides this default.
# =============================================================================

DEFAULT_SOURCE_PRIORITY = (
    "AMRFinderPlus",
    "CARD-RGI",
    "ResFinder",
    "ABRicate-NCBI",
    "ABRicate-CARD",
    "ABRicate-RESFINDER",
    "ABRicate-ARGANNOT",
    "ABRicate-MEGARES",
)


# =============================================================================
# NORMALIZE ALTERNATIVE USER NAMES FOR THE SAME TOOL
# =============================================================================
# Users may type different intuitive names for the same caller.
#
# Examples:
#
#     amrfinder      -> amrfinderplus
#     rgi            -> card_rgi
#     card           -> card_rgi
#     card-rgi       -> card_rgi
#     custom-blast   -> custom_blast
#
# Normalizing aliases here means the rest of the launcher needs to handle only
# one internal name for each caller.
# =============================================================================

TOOL_ALIASES = {
    "amrfinder": "amrfinderplus",
    "amrfinderplus": "amrfinderplus",
    "rgi": "card_rgi",
    "card": "card_rgi",
    "card_rgi": "card_rgi",
    "card-rgi": "card_rgi",
    "resfinder": "resfinder",
    "abricate": "abricate",
    "custom_blast": "custom_blast",
    "custom-blast": "custom_blast",
}


# =============================================================================
# DEFINE VALID SAMPLE IDENTIFIERS
# =============================================================================
# Allowed characters are:
#
#     letters, numbers, '.', '_' and '-'
#
# Valid examples:
#
#     P1
#     sample_01
#     Cdiff-001
#     isolate.A
#
# Restricting sample IDs avoids ambiguous filenames and shell-sensitive names
# later in the workflow.
# =============================================================================

SAMPLE_RE = re.compile(r"(?!\.{1,2}$)[A-Za-z0-9_.-]+")


# =============================================================================
# DEFINE SUPPORTED FASTA EXTENSIONS AND GLOB CHARACTERS
# =============================================================================
# Both plain and gzip-compressed FASTA naming conventions are recognized.
# =============================================================================

FASTA_EXTENSIONS = (
    ".fa",
    ".fasta",
    ".fna",
    ".fas",
    ".fa.gz",
    ".fasta.gz",
    ".fna.gz",
    ".fas.gz",
)
GLOB_CHARS = set("*?[")


# =============================================================================
# DEFINE DATABASE STATUS MARKERS
# =============================================================================
# The workflow setup rules create .ready markers when a database area has been
# initialized successfully. The launcher uses these markers only for reporting.
# Missing markers do not block execution because Snakemake may initialize the
# required database during the run.
# =============================================================================

DATABASE_STATUS = {
    "amrfinderplus": ("AMRFinderPlus", "amrfinderplus"),
    "card_rgi": ("CARD-RGI", "card_rgi"),
    "resfinder": ("ResFinder", "resfinder_db"),
    "abricate": ("ABRicate", "abricate"),
    "custom_blast": ("Custom BLAST", "custom_blast"),
}


# =============================================================================
# DEFINE A CLEAN ERROR TYPE FOR EXPECTED LAUNCHER PROBLEMS
# =============================================================================
# LauncherError is used for invalid user input or launcher-level execution
# problems. main() catches these exceptions and prints a concise message instead
# of a Python traceback.
# =============================================================================

class LauncherError(RuntimeError):
    """Raised for invalid launcher arguments or expected execution failures."""


# =============================================================================
# FORMAT COMMAND-LINE HELP COMPACTLY
# =============================================================================
# The normal help is intentionally wide enough to avoid unnecessary wrapping.
# The full help keeps default-value annotations but uses the same terminal width.
# =============================================================================

class CompactHelpFormatter(argparse.HelpFormatter):
    """Format the normal launcher help as a short terminal reference."""

    def __init__(self, prog: str) -> None:
        super().__init__(prog, max_help_position=34, width=112)

    def add_argument(self, action: argparse.Action) -> None:
        help_text = action.help

        # Some Python argparse versions can expand SUPPRESS for
        # BooleanOptionalAction into text such as:
        #   "==SUPPRESS== (default: False)"
        if (
            help_text is argparse.SUPPRESS
            or (
                isinstance(help_text, str)
                and help_text.startswith(argparse.SUPPRESS)
            )
        ):
            return

        super().add_argument(action)

class FullHelpFormatter(argparse.ArgumentDefaultsHelpFormatter):
    """Format --help-all with defaults while limiting unnecessary wrapping."""

    def __init__(self, prog: str) -> None:
        super().__init__(prog, max_help_position=34, width=112)


# =============================================================================
# CONVERT A PATH TO AN ABSOLUTE, EXPANDED PATH
# =============================================================================
# Absolute paths are written to generated configuration files so workflow jobs
# remain independent of the directory from which Snakemake executes.
# =============================================================================

def path_abs(value: str | os.PathLike[str]) -> Path:
    """Expand ``~`` and return an absolute resolved filesystem path."""

    return Path(value).expanduser().resolve()


# =============================================================================
# RESOLVE THE REUSABLE SNAKEMAKE CONDA ENVIRONMENT DIRECTORY
# =============================================================================
# Resolution order:
#
#     1. explicit --conda-prefix argument
#     2. HARMONIZE_AMR_CONDA_PREFIX environment variable
#     3. ~/.harmonize-amr/conda
# =============================================================================

def resolve_conda_prefix(cli_value: str) -> Path:
    """Resolve the reusable Snakemake Conda environment directory."""

    value = cli_value.strip() or os.environ.get(
        "HARMONIZE_AMR_CONDA_PREFIX", ""
    ).strip()
    if value:
        return path_abs(value)
    return (Path.home() / ".harmonize-amr" / "conda").resolve()


# =============================================================================
# CHECK WHETHER A FILENAME LOOKS LIKE A SUPPORTED FASTA FILE
# =============================================================================
# Only the filename extension is evaluated here.
# =============================================================================

def is_fasta_name(value: str | os.PathLike[str]) -> bool:
    """Return True when a path uses a supported FASTA filename extension."""

    name = str(value).lower()
    return any(name.endswith(ext) for ext in FASTA_EXTENSIONS)


# =============================================================================
# INFER A SAMPLE ID FROM A FASTA FILENAME
# =============================================================================
# Known FASTA suffixes are removed. If no known suffix matches, Path.stem is
# used as a fallback.
# =============================================================================

def fasta_sample_name(path: Path) -> str:
    """Infer a sample identifier by removing a recognized FASTA extension."""

    name = path.name
    lowered = name.lower()
    for suffix in FASTA_EXTENSIONS:
        if lowered.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


# =============================================================================
# PARSE AN EXPLICIT SAMPLE=FASTA ASSIGNMENT
# =============================================================================
# This input form lets the user give the biological sample an ID independent of
# the FASTA filename.
# =============================================================================

def parse_sample_assignment(value: str) -> Tuple[str, str]:
    """Validate and split one ``SAMPLE=FASTA`` input token."""

    if "=" not in value:
        raise LauncherError(f"Expected SAMPLE=FASTA, received: {value!r}")

    sample, raw_path = value.split("=", 1)
    sample = sample.strip()
    raw_path = raw_path.strip()

    if not sample or not raw_path:
        raise LauncherError("SAMPLE=FASTA requires both a sample ID and FASTA path")
    if not SAMPLE_RE.fullmatch(sample):
        raise LauncherError(
            f"Invalid sample identifier {sample!r}; use letters, numbers, '.', '_' or '-'"
        )

    return sample, raw_path


# =============================================================================
# PARSE AND NORMALIZE THE --tools LIST
# =============================================================================
# Aliases are normalized, duplicates are removed while preserving order, and
# the special value "all" expands to the default caller set.
# =============================================================================

def parse_tool_list(text: str) -> List[str]:
    """Return a validated, deduplicated list of canonical caller names."""

    raw = [item.strip() for item in text.split(",") if item.strip()]
    if not raw:
        raise LauncherError("--tools must contain at least one tool")

    normalized: List[str] = []
    for item in raw:
        key = item.lower()

        if key == "all":
            for tool in DEFAULT_TOOLS:
                if tool not in normalized:
                    normalized.append(tool)
            continue

        tool = TOOL_ALIASES.get(key)
        if tool is None:
            raise LauncherError(
                f"Unknown tool {item!r}; choose from: {', '.join(VALID_TOOLS)}"
            )
        if tool not in normalized:
            normalized.append(tool)

    return normalized


# =============================================================================
# PARSE A GENERIC COMMA-SEPARATED LIST
# =============================================================================
# Empty entries and surrounding whitespace are ignored.
# =============================================================================

def parse_csv_list(text: str) -> List[str]:
    """Split a comma-separated argument into nonempty stripped values."""

    return [item.strip() for item in text.split(",") if item.strip()]


# =============================================================================
# EXPAND SHELL-STYLE FASTA GLOBS
# =============================================================================
# SAMPLE=FASTA assignments are preserved. A wildcard matching no files is an
# explicit launcher error rather than an empty analysis.
# =============================================================================

def expand_fasta_inputs(tokens: Sequence[str]) -> List[str]:
    """Expand literal shell globs while preserving ``SAMPLE=FASTA`` tokens."""

    expanded: List[str] = []

    for token in tokens:
        if "=" in token:
            expanded.append(token)
            continue

        candidate = os.path.expanduser(token)
        if any(char in candidate for char in GLOB_CHARS):
            matches = sorted(glob.glob(candidate))
            if not matches:
                raise LauncherError(f"Input pattern matched no files: {token}")
            expanded.extend(matches)
        else:
            expanded.append(candidate)

    return expanded


# =============================================================================
# INFER WHETHER A SAMPLE TABLE IS CSV OR TSV
# =============================================================================
# Files ending in .csv are comma-separated. All other table filenames are
# treated as tab-separated.
# =============================================================================

def infer_table_delimiter(path: Path) -> str:
    """Return the delimiter expected for a sample metadata table."""

    return "," if path.suffix.lower() == ".csv" else "\t"


# =============================================================================
# READ AND VALIDATE A SAMPLE TABLE
# =============================================================================
# Required columns:
#
#     sample
#     assembly
#
# Optional columns:
#
#     amrfinder_organism
#     resfinder_species
#
# Relative assembly paths are resolved relative to the table itself. Per-sample
# organism/species values override the command-line defaults when supplied.
# =============================================================================

def read_sample_table(
    table: Path,
    amrfinder_default: str,
    resfinder_default: str,
) -> Dict[str, Dict[str, str]]:
    """Read one CSV/TSV sample table and return normalized sample metadata."""

    if not table.is_file():
        raise LauncherError(f"Input table does not exist: {table}")

    rows: Dict[str, Dict[str, str]] = {}

    with table.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=infer_table_delimiter(table))

        if not reader.fieldnames or not {"sample", "assembly"} <= set(reader.fieldnames):
            raise LauncherError(
                "Input table must contain at least the columns 'sample' and 'assembly'"
            )

        for line_no, row in enumerate(reader, start=2):
            sample = (row.get("sample") or "").strip()
            assembly = (row.get("assembly") or "").strip()

            # Ignore completely blank lines.
            if not sample and not assembly:
                continue

            if not sample or not assembly:
                raise LauncherError(
                    f"{table}:{line_no}: both sample and assembly are required"
                )
            if not SAMPLE_RE.fullmatch(sample):
                raise LauncherError(
                    f"{table}:{line_no}: invalid sample identifier {sample!r}"
                )
            if sample in rows:
                raise LauncherError(
                    f"{table}:{line_no}: duplicate sample identifier {sample!r}"
                )

            raw_assembly = Path(assembly).expanduser()
            assembly_path = (
                raw_assembly.resolve()
                if raw_assembly.is_absolute()
                else (table.parent / raw_assembly).resolve()
            )

            rows[sample] = {
                "sample": sample,
                "assembly": str(assembly_path),
                "amrfinder_organism": (
                    (row.get("amrfinder_organism") or "").strip()
                    or amrfinder_default
                ),
                "resfinder_species": (
                    (row.get("resfinder_species") or "").strip()
                    or resfinder_default
                ),
            }

    if not rows:
        raise LauncherError(f"No samples were found in input table: {table}")

    return rows


# =============================================================================
# COLLECT SAMPLE METADATA FROM ALL SUPPORTED INPUT STYLES
# =============================================================================
# Accepted forms:
#
#     --input samples.tsv
#     --input sample1.fa sample2.fa
#     --input assemblies/*.fa
#     --input S1=/path/sample1.fa
#
# One non-FASTA token is interpreted as the sample table. Otherwise the input is
# interpreted as FASTA files or explicit SAMPLE=FASTA assignments.
# =============================================================================

def collect_samples(args: argparse.Namespace) -> Dict[str, Dict[str, str]]:
    """Normalize all supported launcher input styles into sample metadata rows."""

    tokens = expand_fasta_inputs(args.input)
    if not tokens:
        raise LauncherError(
            "--input requires at least one FASTA file or one sample table"
        )

    if len(tokens) == 1 and "=" not in tokens[0] and not is_fasta_name(tokens[0]):
        table = path_abs(tokens[0])
        if table.is_dir():
            raise LauncherError(
                "Directory input is not supported. Use a FASTA glob, e.g. "
                "--input assemblies/*.fasta"
            )

        rows = read_sample_table(
            table,
            args.amrfinder_organism,
            args.resfinder_species,
        )
    else:
        rows: Dict[str, Dict[str, str]] = {}

        for token in tokens:
            if "=" in token:
                sample, raw_path = parse_sample_assignment(token)
                path = path_abs(raw_path)
            else:
                path = path_abs(token)

                if path.is_dir():
                    raise LauncherError(
                        "Directory input is not supported. Use a FASTA glob, e.g. "
                        "--input assemblies/*.fasta"
                    )
                if not is_fasta_name(path):
                    raise LauncherError(
                        "Do not mix a sample table with FASTA inputs. Use either "
                        "FASTA files/globs or one table containing sample and assembly columns."
                    )

                sample = fasta_sample_name(path)

            if not SAMPLE_RE.fullmatch(sample):
                raise LauncherError(
                    f"Cannot use inferred sample ID {sample!r}; "
                    "use SAMPLE=FASTA to set it explicitly"
                )
            if sample in rows:
                raise LauncherError(f"Duplicate sample identifier: {sample}")

            rows[sample] = {
                "sample": sample,
                "assembly": str(path),
                "amrfinder_organism": args.amrfinder_organism,
                "resfinder_species": args.resfinder_species,
            }

    # Apply the same final filesystem checks to sample-table and direct-FASTA
    # inputs so neither route can bypass assembly validation.
    for sample, row in rows.items():
        assembly = Path(row["assembly"])
        if not assembly.is_file():
            raise LauncherError(
                f"Assembly for sample {sample!r} does not exist: {assembly}"
            )
        if not is_fasta_name(assembly):
            raise LauncherError(
                f"Assembly for sample {sample!r} does not have a supported FASTA "
                f"extension: {assembly}"
            )

    return rows


# =============================================================================
# BUILD THE DEFAULT SOURCE PRIORITY FOR ONLY THE ENABLED SOURCES
# =============================================================================
# Known sources keep DEFAULT_SOURCE_PRIORITY order. Additional/custom ABRicate
# databases and custom BLAST labels are appended afterwards.
# =============================================================================

def default_source_priority(
    tools: Sequence[str],
    abricate_databases: Sequence[str],
    custom_label: str,
) -> List[str]:
    """Return canonical source priority restricted to sources enabled this run."""

    enabled_sources: List[str] = []

    if "amrfinderplus" in tools:
        enabled_sources.append("AMRFinderPlus")
    if "card_rgi" in tools:
        enabled_sources.append("CARD-RGI")
    if "resfinder" in tools:
        enabled_sources.append("ResFinder")
    if "abricate" in tools:
        enabled_sources.extend(
            f"ABRicate-{database.upper()}" for database in abricate_databases
        )
    if "custom_blast" in tools:
        enabled_sources.append(f"CustomBLAST-{custom_label}")

    enabled_set = set(enabled_sources)

    priority = [
        source for source in DEFAULT_SOURCE_PRIORITY if source in enabled_set
    ]
    priority.extend(
        source for source in enabled_sources if source not in DEFAULT_SOURCE_PRIORITY
    )

    return priority


def default_variant_source_priority(tools: Sequence[str]) -> List[str]:
    """Return representative priority for variant-capable built-in routes."""

    enabled = set(tools)
    priority: List[str] = []
    if "amrfinderplus" in enabled:
        priority.append("AMRFinderPlus")
    if "resfinder" in enabled:
        priority.append("PointFinder")
    if "card_rgi" in enabled:
        priority.append("CARD-RGI")
    return priority


# =============================================================================
# DERIVE PER-CALLER THREAD REQUESTS
# =============================================================================
# One global --threads value defines the Snakemake core budget. Caller-level
# requests are capped at practical values so one job does not claim the whole
# budget unnecessarily.
# =============================================================================

def caller_thread_defaults(total_threads: int) -> Dict[str, int]:
    """Derive sensible per-job thread requests from one workflow thread value."""

    return {
        "amrfinderplus": min(total_threads, 8),
        "card_rgi": min(total_threads, 8),
        "resfinder": 1,
        "abricate": min(total_threads, 4),
        "custom_blast": min(total_threads, 4),
    }


# =============================================================================
# WRITE TEXT ATOMICALLY
# =============================================================================
# A temporary file is written in the destination directory and replaced only
# after the complete content has been written successfully.
# =============================================================================

def atomic_write_text(path: Path, text: str) -> None:
    """Write a text file atomically within its destination filesystem."""
    atomic_text(path, text)


# =============================================================================
# PROTECT GENERATED RUN METADATA FROM ACCIDENTAL CHANGES
# =============================================================================
# Identical metadata must retain its modification time on resume. Different
# analysis settings require an explicit opt-in or a new output directory.
# =============================================================================

def write_guarded(path: Path, text: str, allow_change: bool) -> None:
    """Write generated metadata while guarding incompatible output-dir reuse."""

    if path.is_file():
        existing = path.read_text(encoding="utf-8")

        if existing == text:
            return
        if not allow_change:
            raise LauncherError(
                f"Generated run configuration would change existing file {path}. "
                "Use a new output directory or pass --allow-config-change deliberately."
            )

    atomic_write_text(path, text)


# =============================================================================
# CREATE OR REUSE A RUN OUTPUT DIRECTORY
# =============================================================================
# A recognizable existing run is reusable. The per-run lock protects metadata
# and execution, while each run keeps its own Snakemake state.
# =============================================================================

def create_output_directory(output_dir: Path) -> None:
    """Create a new run or accept a recognizable, existing run directory."""

    try:
        output_dir.mkdir(parents=True, exist_ok=False)
    except FileExistsError as exc:
        if not output_dir.is_dir():
            raise LauncherError(f"Output path is not a directory: {output_dir}") from exc
        if any(output_dir.iterdir()) and not (
            (output_dir / "workflow_config/config.yaml").is_file()
            and (output_dir / "workflow_config/samples.tsv").is_file()
        ):
            raise LauncherError(
                f"Existing directory is not a configured HarmonizeAMR run: {output_dir}. "
                "Choose a new output directory; existing files were not removed."
            ) from exc
    except OSError as exc:
        raise LauncherError(
            f"Could not create output directory {output_dir}: {exc}"
        ) from exc


# =============================================================================
# READ A PREVIOUS DATABASE-UPDATE FAILURE MARKER
# =============================================================================
# update_databases.sh may leave DATABASE_DIR/.update_failed with short key=value
# details such as run_id, wrapper_log and exit_code. The marker is advisory here.
# It is never converted into a fatal launcher error.
# =============================================================================

def read_database_update_failure(database_dir: Path) -> Dict[str, str]:
    """Read a tree-level ``.update_failed`` marker into a small key/value map."""

    marker = database_dir / ".update_failed"
    if not marker.is_file():
        return {}

    details: Dict[str, str] = {}

    try:
        text = marker.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        return {"marker_error": str(exc)}

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if "=" in line:
            key, value = line.split("=", 1)
            details[key.strip()] = value.strip()
        else:
            details.setdefault("message", line)

    return details


# =============================================================================
# REPORT DATABASE READINESS AND PREVIOUS UPDATE STATUS
# =============================================================================
# This function replaces the previous shared/exclusive database locking logic.
#
# For each enabled caller it reports whether the corresponding .ready marker is
# present. Missing markers are warnings only. Snakemake remains free to create
# or repair the database during execution.
#
# If a tree-level .update_failed marker is present, the launcher prints its
# concise details and continues. Because the existing marker does not reliably
# record which individual database failed, this function does not invent that
# attribution. A database without its .ready marker is clearly marked WARNING.
# =============================================================================

def report_database_status(database_dir: Path, tools: Sequence[str]) -> None:
    """Print non-blocking readiness and previous-update status for enabled DBs."""

    print("Database status:")

    # Read the tree-level failure marker once. The current updater records the
    # failed run, but not a guaranteed per-database failure field. Therefore the
    # launcher marks concrete database directories without .ready as warnings
    # rather than guessing which database caused the tree-level marker.
    failure = read_database_update_failure(database_dir)
    not_ready: List[str] = []

    for tool in tools:
        if tool not in DATABASE_STATUS:
            continue

        label, directory_name = DATABASE_STATUS[tool]
        database_path = database_dir / directory_name
        ready_marker = database_path / ".ready"

        if ready_marker.is_file():
            status = "ready"
        elif database_path.exists():
            status = "WARNING: not ready / incomplete"
            not_ready.append(label)
        else:
            status = "not initialized"

        print(f"  {label:<16} {status}")

    if failure:
        print(
            "  WARNING: previous database update did not complete cleanly; "
            "continuing with the files currently present."
        )

        # Keep terminal output concise. The marker may contain more information,
        # but these fields are the most useful for tracing the previous update.
        for key in ("run_id", "exit_code", "wrapper_log", "message", "marker_error"):
            value = failure.get(key)
            if value:
                print(f"           {key}={value}")

        if not_ready:
            print("           warning databases: " + ", ".join(not_ready))


# =============================================================================
# WRITE THE GENERATED SNAKEMAKE CONFIGURATION AS YAML
# =============================================================================

def write_yaml(path: Path, value: dict, allow_change: bool = False) -> None:
    """Serialize the generated Snakemake configuration as guarded YAML."""

    write_guarded(path, yaml.safe_dump(value, sort_keys=False), allow_change)


# =============================================================================
# WRITE THE STANDARDIZED samples.tsv FOR SNAKEMAKE
# =============================================================================
# Every input route becomes the same four-column sample table so downstream
# workflow rules do not need to understand the original command-line style.
# =============================================================================

def write_sample_sheet(
    path: Path,
    rows: Mapping[str, Mapping[str, str]],
    allow_change: bool = False,
) -> None:
    """Write normalized sample metadata required by the Snakemake workflow."""

    handle = io.StringIO(newline="")

    writer = csv.DictWriter(
        handle,
        fieldnames=(
            "sample",
            "assembly",
            "amrfinder_organism",
            "resfinder_species",
        ),
        delimiter="\t",
        lineterminator="\n",
    )

    writer.writeheader()
    for sample in rows:
        writer.writerow(rows[sample])

    write_guarded(path, handle.getvalue(), allow_change)


# =============================================================================
# BUILD THE COMPLETE SNAKEMAKE CONFIGURATION DICTIONARY
# =============================================================================
# This is the central translation step between user CLI options and config.yaml.
# It does not run any caller. It only records paths, caller settings, database
# setup parameters, and downstream HarmonizeAMR reporting/integration options.
# =============================================================================

def build_config(
    args: argparse.Namespace,
    samples_file: Path,
    tools: Sequence[str],
    abricate_databases: Sequence[str],
    output_dir: Path,
) -> Dict[str, object]:
    """Build the complete generated Snakemake configuration from CLI options."""

    custom_label = args.custom_db_label.strip() or "CustomAMR"
    source_priority = getattr(args, "source_priority", None)
    variant_source_priority = getattr(args, "variant_source_priority", None)

    priority = (
        parse_csv_list(source_priority)
        if source_priority
        else default_source_priority(tools, abricate_databases, custom_label)
    )

    if not priority:
        raise LauncherError("--source-priority cannot be empty")

    variant_priority = (
        parse_csv_list(variant_source_priority)
        if variant_source_priority
        else default_variant_source_priority(tools)
    )
    # A run without any variant-capable built-in source is valid; the variant
    # table will simply remain empty unless an external normalized callset
    # contributes mutation-like rows. In that case the core places unlisted
    # sources after the configured list deterministically.

    thread_map = caller_thread_defaults(args.threads)

    # argparse supplies the installation-wide default when --database-dir is
    # omitted.  Resolve explicit relative paths against the caller's working
    # directory in the same way as the other path-valued command-line options.
    database_dir = path_abs(args.database_dir)

    return {
        "samples": str(samples_file),
        "results_dir": str(output_dir),
        "database_dir": str(database_dir),
        "extra_normalized_callsets": [
            str(path_abs(value)) for value in args.extra_callset
        ],
        "extra_provenance_files": [
            str(path_abs(value)) for value in args.extra_provenance
        ],
        "tools": {
            "amrfinderplus": {
                "enabled": "amrfinderplus" in tools,
                "threads": thread_map["amrfinderplus"],
                "organism_default": args.amrfinder_organism,
                "ident_min": args.amrfinder_ident_min,
                "coverage_min": args.amrfinder_coverage_min,
                "plus": args.amrfinder_plus,
                "enable_protein_search": args.amrfinder_protein_search,
                "extra": "",
            },
            "card_rgi": {
                "enabled": "card_rgi" in tools,
                "threads": thread_map["card_rgi"],
                "data_type": args.rgi_data_type,
                "include_loose": args.rgi_include_loose,
                "include_nudge": args.rgi_include_nudge,
                "low_quality": args.rgi_low_quality,
                "aligner": args.rgi_aligner,
                "extra": "",
            },
            "resfinder": {
                "enabled": "resfinder" in tools,
                "threads": thread_map["resfinder"],
                "species": args.resfinder_species,
                "min_identity": args.resfinder_min_identity,
                "min_coverage": args.resfinder_min_coverage,
                "extra": "",
            },
            "abricate": {
                "enabled": "abricate" in tools,
                "threads": thread_map["abricate"],
                "databases": list(abricate_databases),
                "min_identity": args.abricate_min_identity,
                "min_coverage": args.abricate_min_coverage,
                "extra": "",
            },
            "custom_blast": {
                "enabled": "custom_blast" in tools,
                "threads": thread_map["custom_blast"],
                "fasta": str(path_abs(args.custom_db)) if args.custom_db else "",
                # Unlike the downloaded caller databases, this index is built
                # from run-specific user input and must not be shared between
                # otherwise independent launches.
                "database_dir": str(output_dir / "databases" / "custom_blast"),
                "label": custom_label,
                "database_version": args.custom_db_version,
                "min_identity": args.custom_db_min_identity,
                "min_coverage": args.custom_db_min_coverage,
                "evalue": args.custom_db_evalue,
                "extra": "",
            },
        },
        "databases": {
            "amrfinderplus": {
                "update": args.amrfinder_db_update,
            },
            "resfinder": {
                "url": args.resfinder_db_url,
                "revision": args.resfinder_db_revision,
                "pointfinder_url": (
                    "https://bitbucket.org/genomicepidemiology/pointfinder_db.git"
                ),
                "pointfinder_revision": "master",
                "disinfinder_url": (
                    "https://bitbucket.org/genomicepidemiology/disinfinder_db.git"
                ),
                "disinfinder_revision": "master",
            },
        },
        "harmonize": {
            "overlap_cutoff": args.overlap_cutoff,
            "ignore_strand": args.ignore_strand,
            # RGI normalization already uses the assembly Contig column rather
            # than ORF_ID, so suffix stripping stays disabled here.
            "fix_card_contig_suffix": False,
            "source_priority": priority,
            "variant_source_priority": variant_priority,
            "excel": args.excel,
            "excel_name": "harmonize_amr_results.xlsx",
            "figures": args.figures,
            "figure_format": args.figure_format,
            "show_classes_in_overview": args.show_classes_in_overview,
        },
        "report": {
            "title": args.report_title,
        },
    }


# =============================================================================
# VALIDATE COMMAND-LINE VALUES BEFORE WRITING THE RUN CONFIGURATION
# =============================================================================
# Important scale differences are enforced here:
#
#     overlap cutoff                  0-1
#     AMRFinderPlus / ResFinder       0-1
#     ABRicate / custom BLAST         0-100
# =============================================================================

def validate_args(
    args: argparse.Namespace,
    tools: Sequence[str],
    abricate_dbs: Sequence[str],
) -> None:
    """Validate launcher values before writing configuration or starting jobs."""

    if args.threads < 1:
        raise LauncherError("--threads must be at least 1")
    if not 0 < args.overlap_cutoff <= 1:
        raise LauncherError("--overlap-cutoff must be > 0 and <= 1")

    if not (args.amrfinder_ident_min == -1 or 0 <= args.amrfinder_ident_min <= 1):
        raise LauncherError(
            "--amrfinder-ident-min must be -1 or a value between 0 and 1"
        )
    if not (0 <= args.amrfinder_coverage_min <= 1):
        raise LauncherError(
            "--amrfinder-coverage-min must be between 0 and 1"
        )
    if not (0 <= args.resfinder_min_identity <= 1):
        raise LauncherError(
            "--resfinder-min-identity must be between 0 and 1"
        )
    if not (0 <= args.resfinder_min_coverage <= 1):
        raise LauncherError(
            "--resfinder-min-coverage must be between 0 and 1"
        )
    if not args.resfinder_species.strip():
        raise LauncherError("--resfinder-species cannot be empty")

    for name, value in (
        ("--abricate-min-identity", args.abricate_min_identity),
        ("--abricate-min-coverage", args.abricate_min_coverage),
        ("--custom-db-min-identity", args.custom_db_min_identity),
        ("--custom-db-min-coverage", args.custom_db_min_coverage),
    ):
        if not (0 <= value <= 100):
            raise LauncherError(f"{name} must be between 0 and 100")

    try:
        if float(args.custom_db_evalue) <= 0:
            raise ValueError
    except ValueError as exc:
        raise LauncherError("--custom-db-evalue must be a positive number") from exc

    if "abricate" in tools and not abricate_dbs:
        raise LauncherError(
            "ABRicate is enabled but --abricate-databases is empty"
        )

    for database in abricate_dbs:
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", database):
            raise LauncherError(
                f"Invalid ABRicate database name: {database!r}"
            )

    if "custom_blast" in tools:
        if not args.custom_db:
            raise LauncherError(
                "custom_blast is enabled but --custom-db was not supplied"
            )
        if not path_abs(args.custom_db).is_file():
            raise LauncherError(
                f"Custom database FASTA does not exist: {path_abs(args.custom_db)}"
            )

    for path in args.extra_callset:
        if not path_abs(path).is_file():
            raise LauncherError(
                f"External normalized callset does not exist: {path_abs(path)}"
            )

    for path in args.extra_provenance:
        if not path_abs(path).is_file():
            raise LauncherError(
                f"External provenance file does not exist: {path_abs(path)}"
            )


# =============================================================================
# DEFINE HELP VISIBILITY
# =============================================================================
# The normal --help output is intentionally compact enough for a terminal page.
# Common options remain visible. Less frequently changed thresholds, database
# revisions and runtime controls are still accepted but hidden from normal help.
#
# --help-all prints every available option without changing the actual command
# interface.
# =============================================================================

def option_help(show_all: bool, text: str, *, common: bool = False) -> str:
    """Return help text for common options or hide advanced options by default."""

    return text if (show_all or common) else argparse.SUPPRESS


# =============================================================================
# DEFINE THE USER-FACING COMMAND-LINE INTERFACE
# =============================================================================
# make_parser(show_all=False) builds the compact default help.
# make_parser(show_all=True) exposes the full advanced reference.
#
# This changes only help presentation. Hidden arguments remain fully supported.
# =============================================================================

def make_parser(show_all: bool = False) -> argparse.ArgumentParser:
    """Build the launcher CLI, optionally exposing all advanced help entries."""

    parser = argparse.ArgumentParser(
        prog="run_harmonize_amr.py",
        usage=(
            None
            if show_all
            else "%(prog)s (-i INPUT... | --resume) -o DIR [-t N] [options]"
        ),
        description=(
            "Run HarmonizeAMR-wf from assemblies and generate harmonized AMR results."
        ),
        epilog=(
            "Use --help-all for caller thresholds, database revisions and advanced "
            "Snakemake options."
            if not show_all
            else None
        ),
        formatter_class=(FullHelpFormatter if show_all else CompactHelpFormatter),
    )

    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {WRAPPER_VERSION}",
    )
    parser.add_argument(
        "--help-all",
        action="store_true",
        help=(
            "Show all caller, database and runtime options and exit"
            if not show_all
            else "Show this complete help and exit"
        ),
    )

    # -------------------------------------------------------------------------
    # Main workflow options
    # -------------------------------------------------------------------------
    main = parser.add_argument_group("Main")
    main.add_argument(
        "-i",
        "--input",
        nargs="+",
        required=False,
        metavar="INPUT",
        help=(
            "FASTA files/globs, SAMPLE=FASTA entries, or one sample TSV/CSV"
        ),
    )
    main.add_argument(
        "-o",
        "--output",
        "--output-dir",
        required=True,
        metavar="DIR",
        help="Output directory",
    )
    main.add_argument(
        "-t",
        "--threads",
        type=int,
        default=int(os.environ.get("CORES", "8")),
        help="Total Snakemake core budget",
    )
    main.add_argument(
        "--tools",
        default=",".join(DEFAULT_TOOLS),
        metavar="LIST",
        help="Callers: amrfinderplus,card_rgi,resfinder,abricate",
    )
    main.add_argument(
        "--database-dir",
        "--db",
        default=str(DEFAULT_DATABASE_DIR),
        required=False,
        metavar="DIR",
        help=(
            f"Shared caller database tree; default is {DEFAULT_DATABASE_DIR}. "
            "Custom BLAST indexes stay in each results directory"
        ),
    )

    # -------------------------------------------------------------------------
    # AMRFinderPlus options
    # -------------------------------------------------------------------------
    caller = parser.add_argument_group("Caller options") if not show_all else None
    amr = parser.add_argument_group("AMRFinderPlus") if show_all else caller
    amr.add_argument(
        "--amrfinder-organism",
        default="",
        metavar="ORGANISM",
        help="Organism passed to AMRFinderPlus",
    )
    amr.add_argument(
        "--amrfinder-ident-min",
        type=float,
        default=-1,
        metavar="FLOAT",
        help=option_help(
            show_all,
            "AMRFinderPlus --ident_min; -1 uses method-specific defaults",
        ),
    )
    amr.add_argument(
        "--amrfinder-coverage-min",
        type=float,
        default=0.50,
        metavar="FLOAT",
        help=option_help(show_all, "AMRFinderPlus minimum coverage on the 0-1 scale"),
    )
    amr.add_argument(
        "--amrfinder-plus",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Enable AMRFinderPlus --plus"),
    )
    amr.add_argument(
        "--amrfinder-protein-search",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=option_help(show_all, "Enable AMRFinderPlus protein/HMM searching"),
    )
    amr.add_argument(
        "--amrfinder-db-update",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Request AMRFinderPlus database update in setup rule"),
    )

    # -------------------------------------------------------------------------
    # CARD/RGI options
    # -------------------------------------------------------------------------
    rgi = parser.add_argument_group("CARD / RGI")
    rgi.add_argument(
        "--rgi-data-type",
        default="wgs",
        metavar="TYPE",
        help=option_help(show_all, "RGI contig-mode data type"),
    )
    rgi.add_argument(
        "--rgi-aligner",
        choices=("BLAST", "DIAMOND"),
        default="BLAST",
        help=option_help(show_all, "RGI alignment backend"),
    )
    rgi.add_argument(
        "--rgi-include-loose",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Include CARD Loose hits"),
    )
    rgi.add_argument(
        "--rgi-include-nudge",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Enable RGI nudge behavior"),
    )
    rgi.add_argument(
        "--rgi-low-quality",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Allow RGI low-quality contig handling"),
    )

    # -------------------------------------------------------------------------
    # ResFinder options
    # -------------------------------------------------------------------------
    res = parser.add_argument_group("ResFinder") if show_all else caller
    res.add_argument(
        "--resfinder-species",
        default="Other",
        metavar="SPECIES",
        help="Species passed to ResFinder/PointFinder",
    )
    res.add_argument(
        "--resfinder-min-identity",
        type=float,
        default=0.90,
        metavar="FLOAT",
        help=option_help(show_all, "Minimum ResFinder identity on the 0-1 scale"),
    )
    res.add_argument(
        "--resfinder-min-coverage",
        type=float,
        default=0.60,
        metavar="FLOAT",
        help=option_help(show_all, "Minimum ResFinder coverage on the 0-1 scale"),
    )
    res.add_argument(
        "--resfinder-db-url",
        default="https://bitbucket.org/genomicepidemiology/resfinder_db.git",
        metavar="URL",
        help=option_help(show_all, "ResFinder database Git repository"),
    )
    res.add_argument(
        "--resfinder-db-revision",
        default="2.6.0",
        metavar="REVISION",
        help=option_help(show_all, "ResFinder database tag, branch or commit"),
    )

    # -------------------------------------------------------------------------
    # ABRicate options
    # -------------------------------------------------------------------------
    abr = parser.add_argument_group("ABRicate") if show_all else caller
    abr.add_argument(
        "--abricate-databases",
        default="ncbi,card,resfinder,argannot,megares",
        metavar="LIST",
        help="ABRicate databases",
    )
    abr.add_argument(
        "--abricate-min-identity",
        type=float,
        default=90,
        metavar="PERCENT",
        help=option_help(show_all, "ABRicate minimum percent identity"),
    )
    abr.add_argument(
        "--abricate-min-coverage",
        type=float,
        default=60,
        metavar="PERCENT",
        help=option_help(show_all, "ABRicate minimum percent coverage"),
    )

    # -------------------------------------------------------------------------
    # Optional custom BLAST database settings
    # -------------------------------------------------------------------------
    custom = parser.add_argument_group("Custom BLAST")
    custom.add_argument(
        "--custom-db",
        "--custom-blast-fasta",
        default="",
        metavar="FASTA",
        help=option_help(show_all, "Custom AMR reference FASTA; enables custom_blast"),
    )
    custom.add_argument(
        "--custom-db-label",
        "--custom-blast-label",
        default="CustomAMR",
        metavar="LABEL",
        help=option_help(show_all, "Source label for the custom BLAST database"),
    )
    custom.add_argument(
        "--custom-db-version",
        default="custom",
        metavar="VERSION",
        help=option_help(show_all, "Version label for the custom BLAST database"),
    )
    custom.add_argument(
        "--custom-db-min-identity",
        type=float,
        default=90,
        metavar="PERCENT",
        help=option_help(show_all, "Custom BLAST minimum percent identity"),
    )
    custom.add_argument(
        "--custom-db-min-coverage",
        type=float,
        default=60,
        metavar="PERCENT",
        help=option_help(show_all, "Custom BLAST minimum percent coverage"),
    )
    custom.add_argument(
        "--custom-db-evalue",
        default="1e-20",
        metavar="FLOAT",
        help=option_help(show_all, "Custom BLAST maximum E-value"),
    )

    # -------------------------------------------------------------------------
    # External normalized callsets/provenance
    # -------------------------------------------------------------------------
    external = parser.add_argument_group("External normalized inputs")
    external.add_argument(
        "--extra-callset",
        "--extra-normalized-callset",
        action="append",
        default=[],
        metavar="TSV",
        help=option_help(show_all, "Additional normalized callset; repeat as needed"),
    )
    external.add_argument(
        "--extra-provenance",
        "--extra-provenance-file",
        action="append",
        default=[],
        metavar="FILE",
        help=option_help(show_all, "Provenance/version file; repeat as needed"),
    )

    # -------------------------------------------------------------------------
    # Harmonization and reporting options
    # -------------------------------------------------------------------------
    harm = parser.add_argument_group("Harmonization")
    harm.add_argument(
        "--overlap-cutoff",
        type=float,
        default=0.70,
        help="Minimum reciprocal overlap for interval reconciliation",
    )
    harm.add_argument(
        "--ignore-strand",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=option_help(show_all, "Ignore strand during interval reconciliation"),
    )
    harm.add_argument(
        "--source-priority",
        default=argparse.SUPPRESS,
        metavar="LIST",
        help=option_help(
            show_all,
            "Representative-source priority; disabled sources are omitted automatically",
        ),
    )
    harm.add_argument(
        "--variant-source-priority",
        default=argparse.SUPPRESS,
        metavar="LIST",
        help=option_help(
            show_all,
            "Representative-source priority for integrated variants",
        ),
    )
    harm.add_argument(
        "--excel",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=option_help(show_all, "Create the styled Excel workbook"),
    )
    harm.add_argument(
        "--figures",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=option_help(show_all, "Create HarmonizeAMR figure files"),
    )
    harm.add_argument(
        "--figure-format",
        choices=("pdf", "webp-pdf", "webp-pdf-png"),
        default="webp-pdf",
        help=option_help(show_all, "Figure output format"),
    )
    harm.add_argument(
        "--show-classes-in-overview",
        action="store_true",
        help=option_help(
            show_all,
            "Show antibiotic-class heading rows in amr_profile_overview",
            common=True,
        ),
    )
    harm.add_argument(
        "--report-title",
        default="HarmonizeAMR resistance report",
        help=option_help(show_all, "Title used in the HTML report"),
    )

    # -------------------------------------------------------------------------
    # Advanced runtime/Snakemake options
    # -------------------------------------------------------------------------
    advanced = parser.add_argument_group("Runtime")
    advanced.add_argument(
        "--resume", action="store_true",
        help="Resume -o DIR using its saved configuration; no -i is needed",
    )
    advanced.add_argument(
        "--retries", type=int, default=0,
        help=option_help(show_all, "Retry a failed job this many times (default: 0)"),
    )
    advanced.add_argument(
        "--latency-wait", type=int, default=60,
        help=option_help(show_all, "Seconds to wait for filesystem output visibility"),
    )
    advanced.add_argument(
        "--unlock", action="store_true",
        help=option_help(show_all, "Release stale Snakemake locks; ensure all jobs stopped first"),
    )
    advanced.add_argument(
    "--dry-run",
        action="store_true",
        help=option_help(show_all, "Pass --dry-run to Snakemake", common=True),
    )
    advanced.add_argument(
        "--nolock",
        action="store_true",
        help=option_help(show_all, "Pass --nolock to Snakemake"),
    )
    advanced.add_argument(
        "--config-only",
        action="store_true",
        help=option_help(show_all, "Write run metadata without starting Snakemake"),
    )
    advanced.add_argument(
        "--keep-going",
        action="store_true",
        help=option_help(show_all, "Pass --keep-going to Snakemake"),
    )
    advanced.add_argument(
        "--allow-config-change",
        action="store_true",
        help=option_help(show_all, "Allow generated metadata to change in existing output"),
    )
    advanced.add_argument(
        "--conda-prefix",
        default=str(resolve_conda_prefix("")),
        metavar="DIR",
        help=option_help(show_all, "Reusable Snakemake Conda environment directory"),
    )
    advanced.add_argument(
        "--snakemake-extra",
        default="",
        metavar="'ARGS'",
        help=option_help(show_all, "Additional raw Snakemake arguments"),
    )

    return parser


# =============================================================================
# CONSTRUCT THE EXACT SNAKEMAKE COMMAND
# =============================================================================
# The command is built as a list rather than a shell string. This preserves
# argument boundaries when subprocess.run() executes Snakemake.
# =============================================================================

def build_snakemake_command(
    args: argparse.Namespace,
    workflow_root: Path,
    conda_prefix: Path,
) -> List[str]:
    """Construct the exact Snakemake argv list for the configured workflow run."""

    snakemake_exe = shutil.which("snakemake") or "snakemake"

    command = [
        snakemake_exe,
        "--snakefile",
        str(workflow_root   / "Snakefile"),
        "--directory",
        str(path_abs(args.output)),
        "--cores",
        str(args.threads),
        "--sdm",
        "conda",
        "--latency-wait",
        str(args.latency_wait),
        "--retries",
        str(args.retries),
        "--rerun-incomplete",
        "--printshellcmds",
        "--conda-prefix",
        str(conda_prefix),
    ]

    if args.keep_going:
        command.append("--keep-going")
    if args.dry_run:
        command.append("--dry-run")
    if args.nolock:
        command.append("--nolock")
    if args.unlock:
        command.append("--unlock")
    if args.snakemake_extra.strip():
        command.extend(shlex.split(args.snakemake_extra))

    return command


# =============================================================================
# MAIN LAUNCHER CONTROL FLOW
# =============================================================================
# Simplified execution order:
#
#     parse command line
#            |
#            v
#     normalize tools/databases
#            |
#            v
#     validate + collect samples
#            |
#            v
#     create or reuse the output directory and acquire its run lock
#            |
#            v
#     write samples.tsv + config.yaml
#            |
#            v
#     report database status/warnings
#            |
#            v
#     construct and record Snakemake command
#            |
#            v
#     start Snakemake
#
# Database state is never used here as a fatal launcher gate.
# =============================================================================

def main() -> int:
    """Validate one run, write its metadata, report DB status and start Snakemake."""

    # --help-all is handled before ordinary parsing because --input is required.
    # This allows the full reference to be printed without requiring run inputs.
    if "--help-all" in sys.argv[1:]:
        make_parser(show_all=True).print_help()
        return 0

    parser = make_parser(show_all=False)
    args = parser.parse_args()

    try:
        if args.threads < 1 or args.retries < 0 or args.latency_wait < 0:
            raise LauncherError("Threads must be positive; retries and latency-wait must be nonnegative")
        if args.resume:
            allowed = {
                "resume", "output", "threads", "retries", "latency_wait", "dry_run",
                "nolock", "unlock", "config_only", "keep_going", "conda_prefix",
                "snakemake_extra",
            }
            supplied = {token.split("=", 1)[0] for token in sys.argv[1:]}
            for action in parser._actions:
                if action.dest not in allowed and supplied.intersection(action.option_strings):
                    raise LauncherError(
                        f"{action.option_strings[-1]} cannot be combined with --resume. "
                        "Resume uses saved analysis settings. To change them, repeat the "
                        "full original command with --allow-config-change."
                    )
            return resume_saved_run(args)
        if not args.input:
            raise LauncherError("-i/--input is required for a new run; use --resume -o DIR for an existing run")
        tools = parse_tool_list(args.tools)

        # Supplying a custom FASTA automatically enables the custom BLAST branch
        # even if it was not explicitly named in --tools.
        if args.custom_db and "custom_blast" not in tools:
            tools.append("custom_blast")

        abricate_dbs = [
            database.lower()
            for database in parse_csv_list(args.abricate_databases)
        ]

        validate_args(args, tools, abricate_dbs)
        samples = collect_samples(args)

        output_dir = path_abs(args.output)

        create_output_directory(output_dir)

        with run_lock(output_dir):
            return run_configured(args, samples, tools, abricate_dbs, output_dir)

    except (LauncherError, ValueError, OSError, yaml.YAMLError) as exc:
        print(f"HarmonizeAMR launcher error: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("HarmonizeAMR launcher interrupted by user; rerun with --resume -o DIR", file=sys.stderr)
        return 130


def resume_saved_run(args):
    output_dir = path_abs(args.output)
    config_path = output_dir / "workflow_config/config.yaml"
    samples_path = output_dir / "workflow_config/samples.tsv"
    if not config_path.is_file() or not samples_path.is_file():
        raise LauncherError(f"No saved run configuration found under {output_dir}")
    with run_lock(output_dir):
        config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
        if not isinstance(config, dict) or path_abs(config.get("results_dir", "")) != output_dir:
            raise LauncherError("Saved results_dir does not match -o. Relocated runs need explicit path correction.")
        if path_abs(config.get("samples", "")) != samples_path:
            raise LauncherError("Saved sample-sheet path does not match this run directory")
        supplied = {token.split("=", 1)[0] for token in sys.argv[1:]}
        if "--conda-prefix" not in supplied:
            recorded_command = output_dir / "workflow_config/snakemake_command.txt"
            if recorded_command.is_file():
                previous = shlex.split(recorded_command.read_text(encoding="utf-8"))
                if "--conda-prefix" in previous:
                    index = previous.index("--conda-prefix")
                    if index + 1 < len(previous):
                        args.conda_prefix = previous[index + 1]
        # Re-check original input availability without copying any FASTA.
        samples = read_sample_table(samples_path, "", "Other")
        for sample, row in samples.items():
            if not Path(row["assembly"]).is_file():
                raise LauncherError(f"Original assembly missing for {sample}: {row['assembly']}")
        tools = [name for name, cfg in config.get("tools", {}).items() if cfg.get("enabled", False)]
        return run_configured(args, samples, tools,
                              config.get("tools", {}).get("abricate", {}).get("databases", []),
                              output_dir, saved_config=config)


def run_configured(args, samples, tools, abricate_dbs, output_dir, saved_config=None):
    """Write stable metadata and execute while the caller holds the run lock."""

    conda_prefix = resolve_conda_prefix(args.conda_prefix)
    if conda_prefix.exists() and not conda_prefix.is_dir():
        raise LauncherError(
            f"Conda prefix exists but is not a directory: {conda_prefix}"
        )

    run_config_dir = output_dir / "workflow_config"
    samples_path = run_config_dir / "samples.tsv"
    config_path = run_config_dir / "config.yaml"
    command_path = run_config_dir / "snakemake_command.txt"

    config = saved_config if saved_config is not None else build_config(
        args,
        samples_path,
        tools,
        abricate_dbs,
        output_dir,
    )

    if saved_config is None:
        # Serialize first, then check all existing files before changing any.
        handle = io.StringIO(newline="")
        writer = csv.DictWriter(handle, fieldnames=("sample", "assembly", "amrfinder_organism", "resfinder_species"),
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(samples.values())
        write_metadata({samples_path: handle.getvalue(),
                        config_path: yaml.safe_dump(config, sort_keys=False)},
                       args.allow_config_change)

    command = build_snakemake_command(
        args,
        WORKFLOW_DIR,
        conda_prefix,
    )

    bare_command_text = " ".join(shlex.quote(part) for part in command)

    command_text = (
    f"HARMONIZE_AMR_ROOT={shlex.quote(str(PROJECT_ROOT))} "
    f"HARMONIZE_AMR_CONFIG={shlex.quote(str(config_path))} "
    f"{bare_command_text}"
    )
    
    atomic_write_text(command_path, command_text + "\n")

    database_dir = Path(str(config["database_dir"]))

    # Print a concise run summary. Database readiness is reported next and
    # never blocks execution, regardless of how database_dir was selected.
    print(f"HarmonizeAMR workflow launcher v{WRAPPER_VERSION}")
    print(f"Samples:    {len(samples)}")
    print(f"Tools:      {', '.join(tools)}")
    if "abricate" in tools:
        print(f"ABRicate:   {', '.join(abricate_dbs)}")
    print(f"Output:     {output_dir}")
    print(f"Threads:    {args.threads}")
    print(f"Databases:  {database_dir}")
    print(f"Conda envs: {conda_prefix}")
    print(f"Config:     {config_path}")

    report_database_status(database_dir, tools)

    print("Snakemake:")
    print(f"  {command_text}")

    if args.config_only:
        print(
            "Configuration written; Snakemake was not started (--config-only)."
        )
        return 0

    if shutil.which("snakemake") is None:
        raise LauncherError(
            "snakemake was not found in PATH. Create/activate the workflow "
            "environment first: conda env create -f environment.yaml && "
            "conda activate harmonize-amr-workflow"
        )

    try:
        conda_prefix.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise LauncherError(
            f"Could not create Conda environment directory {conda_prefix}: {exc}"
        ) from exc

    env = os.environ.copy()
    env["HARMONIZE_AMR_ROOT"] = str(PROJECT_ROOT)
    env["HARMONIZE_AMR_CONFIG"] = str(config_path)

    completed = subprocess.run(
        command, cwd=output_dir, env=env, check=False,
    )
    return completed.returncode


# =============================================================================
# START THE LAUNCHER ONLY WHEN THIS FILE IS EXECUTED DIRECTLY
# =============================================================================
# Importing this module does not start a workflow. Direct execution passes the
# exit status returned by main() back to the shell.
# =============================================================================

if __name__ == "__main__":
    raise SystemExit(main())
