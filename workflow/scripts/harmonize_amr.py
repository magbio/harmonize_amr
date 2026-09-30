#!/usr/bin/env python3
"""HarmonizeAMR main orchestration layer.

Architecture
============

``harmonize_amr.py`` coordinates the workflow but does not contain the
scientific locus, variant or figure-data algorithms.

    normalize_hits.py --------------------> harmonize_loci.py
                                              | integrated loci
                                              | locus evidence
                                              | duplicate evidence
                                              v
                                        harmonize_amr.py
                                              ^
                                              | integrated variants
                                              | variant evidence
    normalize_variants.py ----------------> harmonize_variants.py

When figures are enabled, the main script explicitly calls
``harmonize_amr_figure_data.py``. That module derives display-only antibiotic
class groupings and AMR profile matrices from the already completed integration
results/evidence. It cannot rewrite the TSV/Excel annotations. The returned
figure data are then passed to ``harmonize_amr_figures.py`` for rendering.

Core table rule
---------------
Source classes in integrated/evidence tables remain exactly as supplied by the
normalization layer. Display grouping such as Streptomycin -> Aminoglycoside or
cephalosporin -> Beta-lactam exists only in ``harmonize_amr_figure_data.py``.
"""

import argparse
import csv
import json
import logging
import os
import sys
import tempfile
import textwrap
import traceback
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

# Snakemake's script: mechanism may execute a cached copy of this file. Insert
# the original script directory before importing sibling HarmonizeAMR modules.
_smk = globals().get("snakemake")
_smk_scriptdir = getattr(_smk, "scriptdir", None) if _smk is not None else None
if _smk_scriptdir:
    _scriptdir_text = str(Path(str(_smk_scriptdir)).expanduser())
    if _scriptdir_text not in sys.path:
        sys.path.insert(0, _scriptdir_text)
else:
    _here = str(Path(__file__).resolve().parent)
    if _here not in sys.path:
        sys.path.insert(0, _here)

from harmonize_amr_common import (
    DEFAULT_SOURCE_PRIORITY,
    DEFAULT_VARIANT_SOURCE_PRIORITY,
    IntegrationError,
    clean_text,
    normalize_label,
    normalize_strand,
    ordered_unique,
    parse_percentage,
    source_rank,
)

# =============================================================================
# PUBLIC NORMALIZED-CALLSET COMPATIBILITY API
# =============================================================================
# The scientific locus implementation lives in harmonize_loci.py, but workflow
# validators may still import the normalized callset from harmonize_amr.py. 
# Re-export those symbols here without duplicating their implementation. 
# =============================================================================
from harmonize_loci import (
    NORMALIZED_FIELDS,
    Hit,
    InputReport,
    parse_input_spec,
    read_normalized_hits,
)

TOOL_NAME = "harmonize_amr.py"
TOOL_DISPLAY_NAME = "HarmonizeAMR"
VERSION = "1.14.1"
LOGGER = logging.getLogger("harmonize_amr")


@dataclass(frozen=True)
class IntegrationConfig:
    """All settings required by the main orchestration layer."""

    input_specs: Tuple[str, ...]
    output_dir: Path
    variant_table: Optional[Path] = None
    variant_rule_table: Optional[Path] = None
    expected_samples: Tuple[str, ...] = ()
    overlap_cutoff: float = 0.70
    ignore_strand: bool = False
    source_priority: Tuple[str, ...] = DEFAULT_SOURCE_PRIORITY
    variant_source_priority: Tuple[str, ...] = DEFAULT_VARIANT_SOURCE_PRIORITY
    figures: bool = True
    figure_format: str = "webp-pdf"
    show_classes_in_overview: bool = False
    excel: bool = True
    excel_name: str = "harmonize_amr_results.xlsx"
    force: bool = False
    verbose: bool = False
    log_file: Optional[Path] = None
    module_dir: Optional[Path] = None


@dataclass(frozen=True)
class IntegrationResult:
    """Small programmatic result returned after a completed integration."""

    output_dir: Path
    log_file: Path
    integrated_loci: int
    integrated_variants: int
    original_calls: int
    samples: int
    sources: int
    output_files: Tuple[Path, ...]


# =============================================================================
# PRINT A CONCISE FATAL ERROR WITHOUT A TRACEBACK FOR EXPECTED FAILURES
# =============================================================================
# Purpose:
#     Print a concise fatal error without a traceback for expected failures.
#
#     Used for expected user/configuration failures so command-line output stays
#     concise. Unexpected programming errors are handled separately and may
#     retain a traceback in the log.
#
# Inputs:
#     message (object): input used by this operation.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def print_terminal_error(message: object) -> None:
    """Print a concise fatal error without a traceback for expected failures."""
    text = str(message).strip()
    border = "=" * 78
    print("", file=sys.stderr)
    print(border, file=sys.stderr)
    print("HarmonizeAMR stopped", file=sys.stderr)
    print("-" * 78, file=sys.stderr)
    for paragraph in text.splitlines():
        paragraph = paragraph.strip()
        if not paragraph:
            print("", file=sys.stderr)
            continue
        print(
            textwrap.fill(
                paragraph,
                width=74,
                initial_indent="  ",
                subsequent_indent="  ",
            ),
            file=sys.stderr,
        )
    print(border, file=sys.stderr)
    print("", file=sys.stderr, flush=True)


# =============================================================================
# RETURN WHETHER SNAKEMAKE INJECTED ITS RUNTIME OBJECT
# =============================================================================
# Purpose:
#     Return whether Snakemake injected its runtime object.
#
#     Keeps standalone and Snakemake execution on one code path by detecting
#     whether Snakemake injected its runtime object into the script namespace.
#
# Returns:
#     bool.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def running_in_snakemake() -> bool:
    """Return whether Snakemake injected its runtime object."""
    return "snakemake" in globals() and globals().get("snakemake") is not None


# =============================================================================
# READ A NAMED VALUE FROM ATTRIBUTE- OR MAPPING-STYLE OBJECTS
# =============================================================================
# Purpose:
#     Read a named value from attribute- or mapping-style objects.
#
#     Provides one compatibility accessor for Snakemake named lists, mappings
#     and ordinary Python objects without forcing callers to know which
#     container type they received.
#
# Inputs:
#     obj (Any): input used by this operation.
#     name (str): input used by this operation.
#     default (Any): input used by this operation.
#
# Returns:
#     Any.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def get_named_value(obj: Any, name: str, default: Any = None) -> Any:
    """Read a named value from attribute- or mapping-style objects."""
    if obj is None:
        return default
    try:
        return getattr(obj, name)
    except (AttributeError, KeyError):
        pass
    try:
        return obj[name]
    except (AttributeError, TypeError, KeyError, IndexError):
        return default


# =============================================================================
# CONVERT COMMON CONFIGURATION BOOLEAN SPELLINGS EXPLICITLY
# =============================================================================
# Purpose:
#     Convert common configuration boolean spellings explicitly.
#
#     Rejects ambiguous configuration values instead of relying on Python
#     truthiness, where strings such as "false" would otherwise evaluate as
#     true.
#
# Inputs:
#     value (Any): input value to validate, normalize or serialize.
#     default (bool): input used by this operation.
#
# Returns:
#     bool.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def coerce_bool(value: Any, default: bool = False) -> bool:
    """Convert common configuration boolean spellings explicitly."""
    if value is None:
        return default
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in {"1", "true", "yes", "y", "on"}:
        return True
    if text in {"0", "false", "no", "n", "off"}:
        return False
    raise IntegrationError(f"Cannot interpret boolean value: {value!r}")


# =============================================================================
# FLATTEN STRINGS, PATHS, LISTS AND SNAKEMAKE NAMED LISTS
# =============================================================================
# Purpose:
#     Flatten strings, paths, lists and Snakemake named lists.
#
#     Normalizes nested Snakemake input/output/log collections into a simple
#     list of path strings used by configuration and output validation.
#
# Inputs:
#     value (Any): input value to validate, normalize or serialize.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def flatten_path_values(value: Any) -> List[str]:
    """Flatten strings, paths, lists and Snakemake named lists."""
    if value is None:
        return []
    if isinstance(value, (str, os.PathLike)):
        return [str(value)]
    if isinstance(value, Mapping):
        values: Iterable[Any] = value.values()
    else:
        try:
            values = iter(value)
        except TypeError:
            return [str(value)]
    flattened: List[str] = []
    for item in values:
        flattened.extend(flatten_path_values(item))
    return flattened


# =============================================================================
# RETURN LOG.INTEGRATION OR THE FIRST DECLARED SNAKEMAKE LOG
# =============================================================================
# Purpose:
#     Return log.integration or the first declared Snakemake log.
#
#     Prefers the named integration log when present and otherwise falls back to
#     the first declared log path.
#
# Inputs:
#     smk (Any): Snakemake runtime object injected into the script.
#
# Returns:
#     Optional[Path].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def get_snakemake_log_file(smk: Any) -> Optional[Path]:
    """Return log.integration or the first declared Snakemake log."""
    log_values = getattr(smk, "log", None)
    value = get_named_value(log_values, "integration", None)
    if value is None:
        flattened = flatten_path_values(log_values)
        value = flattened[0] if flattened else None
    return Path(str(value)).expanduser().resolve() if value else None


# =============================================================================
# LOG VALUE
# =============================================================================
# Purpose:
#     Converts structured values to compact deterministic text before they are
#     appended to key=value log events.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def _log_value(value: object) -> str:
    """Serialize one logging field into a compact deterministic representation. Paths,
    booleans, numeric values and collections receive stable formatting before structured
    key=value log events are emitted.
    """
    if isinstance(value, Path):
        value = str(value)
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return str(value)
    if isinstance(value, (list, tuple, set)):
        return json.dumps([str(item) for item in value], ensure_ascii=False)
    return json.dumps(str(value), ensure_ascii=False)


# =============================================================================
# LOG EVENT
# =============================================================================
# Purpose:
#     Centralizes structured logging so all orchestration stages use the same
#     STAGE event key=value format.
#
# Inputs:
#     stage (str): input used by this operation.
#     event (str): input used by this operation.
#     level (int): input used by this operation.
#     fields (object): input used by this operation.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def log_event(stage: str, event: str, level: int = logging.INFO, **fields: object) -> None:
    """Emit one structured HarmonizeAMR log event. The stage and event name are followed by
    serialized key=value fields so file and console logs remain machine-readable and
    human-auditable.
    """
    parts = [stage]
    if event:
        parts.append(event)
    parts.extend(
        f"{key}={_log_value(value)}"
        for key, value in fields.items()
        if value is not None
    )
    LOGGER.log(level, " ".join(parts))


# =============================================================================
# CREATE A DEDICATED HARMONIZEAMR LOG
# =============================================================================
# Purpose:
#     Create a dedicated HarmonizeAMR log.
#
#     Creates a full debug file log and, unless silenced, a console handler
#     whose verbosity follows the user configuration.
#
# Inputs:
#     log_file (Path): input used by this operation.
#     verbose (bool): input used by this operation.
#     silence_console (bool): input used by this operation.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def setup_logging(log_file: Path, verbose: bool, silence_console: bool = False) -> None:
    """Create a dedicated HarmonizeAMR log."""
    log_file.parent.mkdir(parents=True, exist_ok=True)
    formatter = logging.Formatter(
        "%(asctime)s %(levelname)-5s %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    handlers: List[logging.Handler] = [file_handler]
    if not silence_console:
        console_handler = logging.StreamHandler(sys.stderr)
        console_handler.setLevel(logging.DEBUG if verbose else logging.INFO)
        console_handler.setFormatter(formatter)
        handlers.append(console_handler)
    LOGGER.handlers.clear()
    LOGGER.setLevel(logging.DEBUG)
    LOGGER.propagate = False
    for handler in handlers:
        LOGGER.addHandler(handler)


# =============================================================================
# ENSURE ALL SIBLING HARMONIZEAMR MODULES ARE IMPORTABLE
# =============================================================================
# Purpose:
#     Ensure all sibling HarmonizeAMR modules are importable.
#
#     Important for Snakemake script execution because Snakemake may run a
#     cached temporary copy of the main script while sibling modules remain in
#     the original workflow script directory.
#
# Inputs:
#     config (IntegrationConfig): validated HarmonizeAMR integration
#         configuration.
#
# Returns:
#     Path.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def ensure_module_path(config: IntegrationConfig) -> Path:
    """Ensure all sibling HarmonizeAMR modules are importable."""
    module_dir = (
        config.module_dir.expanduser().resolve()
        if config.module_dir is not None
        else Path(__file__).resolve().parent
    )
    module_text = str(module_dir)
    if module_text not in sys.path:
        sys.path.insert(0, module_text)
    return module_dir


# =============================================================================
# FORMAT VALUES COMPACTLY FOR TSV OUTPUT
# =============================================================================
# Purpose:
#     Format values compactly for TSV output.
#
#     Keeps TSV formatting stable and compact while leaving strings and integers
#     unchanged.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     object.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def format_value(value: object) -> object:
    """Format values compactly for TSV output."""
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.6g}"
    return value


# =============================================================================
# WRITE A TSV THROUGH A TEMPORARY FILE AND ATOMICALLY PUBLISH IT
# =============================================================================
# Purpose:
#     Write a TSV through a temporary file and atomically publish it.
#
#     Prevents partially written result tables from being published if the
#     process fails during serialization.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     fieldnames (Sequence[str]): ordered output columns.
#     rows (Iterable[Mapping[str, object]]): records consumed or transformed
#         by the function.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def atomic_write_tsv(
    path: Path,
    fieldnames: Sequence[str],
    rows: Iterable[Mapping[str, object]],
    force: bool,
) -> None:
    """Write a TSV through a temporary file and atomically publish it."""
    if path.exists() and not force:
        raise IntegrationError(f"Output already exists: {path}; use --force to replace it")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", newline="", dir=path.parent, delete=False
    ) as handle:
        temp_path = Path(handle.name)
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {name: format_value(row.get(name, "")) for name in fieldnames}
            )
    os.replace(temp_path, path)


# =============================================================================
# WRITE UTF-8 TEXT ATOMICALLY
# =============================================================================
# Purpose:
#     Write UTF-8 text atomically.
#
#     Provides the same temporary-file then rename safety guarantee for plain-
#     text artifacts.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     text (str): input used by this operation.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def atomic_write_text(path: Path, text: str, force: bool) -> None:
    """Write UTF-8 text atomically."""
    if path.exists() and not force:
        raise IntegrationError(f"Output already exists: {path}; use --force to replace it")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=path.parent, delete=False
    ) as handle:
        temp_path = Path(handle.name)
        handle.write(text)
    os.replace(temp_path, path)


# =============================================================================
# COUNT OBSERVED EVIDENCE-SOURCE COMBINATIONS ACROSS ALL DETERMINANTS
# =============================================================================
# Purpose:
#     Count observed evidence-source combinations across all determinants.
#
#     This is a reporting summary, not an integration decision: it counts which
#     combinations of evidence sources support each already integrated
#     determinant.
#
# Inputs:
#     determinants (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     source_order (Sequence[str]): preferred ordering of source names for
#         deterministic output.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def database_support_patterns(
    determinants: Sequence[Mapping[str, object]],
    source_order: Sequence[str] = (),
) -> List[Dict[str, object]]:
    """Count observed evidence-source combinations across all determinants."""
    rank = {source: index for index, source in enumerate(source_order)}
    patterns: List[str] = []
    for record in determinants:
        members = {
            source.strip()
            for source in str(record.get("support_pattern", "")).split("|")
            if source.strip()
        }
        if not members:
            continue
        ordered = sorted(
            members,
            key=lambda source: (rank.get(source, len(rank)), source.casefold()),
        )
        patterns.append(" | ".join(ordered))
    counts = Counter(patterns)
    total = len(determinants)
    rows: List[Dict[str, object]] = []
    for index, (pattern, count) in enumerate(
        sorted(counts.items(), key=lambda item: (-item[1], item[0])), start=1
    ):
        sources = [source.strip() for source in pattern.split("|") if source.strip()]
        rows.append(
            {
                "pattern_id": f"P{index:03d}",
                "supporting_sources": " | ".join(sources),
                "source_count": len(sources),
                "integrated_determinant_count": count,
                "percent_of_integrated_determinants": count / total if total else 0.0,
            }
        )
    return rows


# =============================================================================
# CALCULATE PAIRWISE SOURCE OVERLAP FOR ONE DETERMINANT TYPE
# =============================================================================
# Purpose:
#     Calculate pairwise source overlap for one determinant type.
#
#     Computes source-level overlap after integration using determinant IDs,
#     allowing users to compare database/caller agreement without changing the
#     integrated calls.
#
# Inputs:
#     determinants (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     sources (Sequence[str]): source/database names included in the
#         calculation.
#     id_field (str): input used by this operation.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def database_pairwise_rows(
    determinants: Sequence[Mapping[str, object]],
    sources: Sequence[str],
    id_field: str,
) -> List[Dict[str, object]]:
    """Calculate pairwise source overlap for one determinant type."""
    source_records: Dict[str, set] = {source: set() for source in sources}
    for record in determinants:
        record_id = str(record.get(id_field, "")).strip()
        if not record_id:
            continue
        supported = {
            source.strip()
            for source in str(record.get("support_pattern", "")).split("|")
            if source.strip()
        }
        for source in supported:
            source_records.setdefault(source, set()).add(record_id)
    rows: List[Dict[str, object]] = []
    ordered_sources = list(sources)
    for first_index, first in enumerate(ordered_sources):
        for second in ordered_sources[first_index:]:
            shared = source_records.get(first, set()) & source_records.get(second, set())
            union = source_records.get(first, set()) | source_records.get(second, set())
            rows.append(
                {
                    "source_a": first,
                    "source_b": second,
                    "determinants_source_a": len(source_records.get(first, set())),
                    "determinants_source_b": len(source_records.get(second, set())),
                    "shared_determinants": len(shared),
                    "union_determinants": len(union),
                    "jaccard_similarity": len(shared) / len(union) if union else 0.0,
                }
            )
    return rows


# =============================================================================
# COMBINE SOURCE-PATTERN AND PAIRWISE SUPPORT SUMMARIES
# =============================================================================
# Purpose:
#     Combine source-pattern and pairwise support summaries.
#
#     Transforms the source-pattern and pairwise summaries into one rectangular
#     schema suitable for TSV and Excel export.
#
# Inputs:
#     pattern_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     locus_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     variant_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def combined_database_support_rows(
    pattern_rows: Sequence[Mapping[str, object]],
    locus_pairwise_rows: Sequence[Mapping[str, object]],
    variant_pairwise_rows: Sequence[Mapping[str, object]],
) -> List[Dict[str, object]]:
    """Combine source-pattern and pairwise support summaries."""
    rows: List[Dict[str, object]] = []
    for row in pattern_rows:
        rows.append(
            {
                "summary_type": "source_pattern",
                "record_id": row["pattern_id"],
                "determinant_type": "all",
                "supporting_sources": row["supporting_sources"],
                "source_count": row["source_count"],
                "integrated_determinant_count": row["integrated_determinant_count"],
                "percent_of_integrated_determinants": row["percent_of_integrated_determinants"],
                "source_a": "",
                "source_b": "",
                "determinants_source_a": "",
                "determinants_source_b": "",
                "shared_determinants": "",
                "union_determinants": "",
                "jaccard_similarity": "",
            }
        )
    for prefix, determinant_type, pairwise_rows in (
        ("L", "locus", locus_pairwise_rows),
        ("V", "variant", variant_pairwise_rows),
    ):
        for index, row in enumerate(pairwise_rows, start=1):
            rows.append(
                {
                    "summary_type": f"pairwise_{determinant_type}_overlap",
                    "record_id": f"{prefix}{index:03d}",
                    "determinant_type": determinant_type,
                    "supporting_sources": "",
                    "source_count": "",
                    "integrated_determinant_count": "",
                    "percent_of_integrated_determinants": "",
                    "source_a": row["source_a"],
                    "source_b": row["source_b"],
                    "determinants_source_a": row["determinants_source_a"],
                    "determinants_source_b": row["determinants_source_b"],
                    "shared_determinants": row["shared_determinants"],
                    "union_determinants": row["union_determinants"],
                    "jaccard_similarity": row["jaccard_similarity"],
                }
            )
    return rows


# =============================================================================
# RETURN ONE EXAMPLE USING THE EXACT NORMALIZED INTERVAL SCHEMA
# =============================================================================
# Purpose:
#     Return one example using the exact normalized interval schema.
#
#     Documents the exact normalized interval boundary by emitting a valid one-
#     row example using NORMALIZED_FIELDS.
#
# Returns:
#     str.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def template_text() -> str:
    """Return one example using the exact normalized interval schema."""
    from harmonize_loci import NORMALIZED_FIELDS

    header = "\t".join(NORMALIZED_FIELDS)
    row = {field: "" for field in NORMALIZED_FIELDS}
    row.update(
        {
            "sample": "P1",
            "contig": "contig00001",
            "reported_contig": "contig00001",
            "start": "100",
            "end": "900",
            "strand": "+",
            "feature_type": "acquired_gene",
            "source": "AMRFinderPlus",
            "determinant": "erm(B)",
            "resistance_class": "macrolide",
            "coverage_metric": "reference_coverage_percent",
        }
    )
    return header + "\n" + "\t".join(row[field] for field in NORMALIZED_FIELDS) + "\n"


# =============================================================================
# BUILD PARSER
# =============================================================================
# Purpose:
#     Defines the standalone command-line interface only. It does not execute
#     integration or interpret biological data.
#
# Returns:
#     argparse.ArgumentParser.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def build_parser() -> argparse.ArgumentParser:
    """Construct the concise standalone HarmonizeAMR command-line interface."""

    class CompactHelpFormatter(argparse.HelpFormatter):
        def __init__(self, prog: str) -> None:
            super().__init__(prog, max_help_position=30, width=100)

    parser = argparse.ArgumentParser(
        prog=TOOL_NAME,
        usage="%(prog)s -i [SOURCE=]PATH ... -o DIR [options]",
        description=(
            "Integrate normalized AMR locus calls and optional sequence variants "
            "while retaining source-specific evidence."
        ),
        formatter_class=CompactHelpFormatter,
        epilog=(
            "Main outputs: integrated_loci.tsv, integrated_variants.tsv, evidence/, "
            "and optional Excel/figures.\n"
            "Example: harmonize_amr.py -i normalized/*.tsv --variants variants.tsv -o results/"
        ),
    )

    inputs = parser.add_argument_group("Inputs")
    inputs.add_argument(
        "-i", "--input", nargs="+", metavar="[SOURCE=]PATH",
        help="Normalized interval callset(s); use PATH or SOURCE=PATH",
    )
    inputs.add_argument(
        "--variants", type=Path, metavar="PATH",
        help="Normalized sequence-variant table",
    )
    inputs.add_argument(
        "--variant-rules", type=Path, metavar="PATH",
        help="Normalized variant phenotype/rule table",
    )
    inputs.add_argument(
        "--expected-sample", action="append", default=[], metavar="SAMPLE",
        help="Expected sample ID; repeat for multiple samples",
    )

    integration = parser.add_argument_group("Integration")
    integration.add_argument(
        "-o", "--output-dir", type=Path, metavar="DIR",
        help="Output directory",
    )
    integration.add_argument(
        "--overlap-cutoff", type=float, default=0.70, metavar="FLOAT",
        help="Minimum reciprocal overlap for locus clustering (default: 0.70)",
    )
    integration.add_argument(
        "--ignore-strand", action="store_true",
        help="Ignore strand when reconciling interval loci",
    )
    integration.add_argument(
        "--source-priority",
        default=",".join(DEFAULT_SOURCE_PRIORITY),
        metavar="LIST",
        help="Representative-source priority for loci",
    )
    integration.add_argument(
        "--variant-source-priority",
        default=",".join(DEFAULT_VARIANT_SOURCE_PRIORITY),
        metavar="LIST",
        help="Representative-source priority for variants",
    )

    outputs = parser.add_argument_group("Output options")
    outputs.add_argument(
        "--figure-format",
        choices=("pdf", "webp-pdf", "webp-pdf-png"),
        default="webp-pdf",
        help="Figure formats (default: webp-pdf)",
    )
    outputs.add_argument(
        "--show-classes-in-overview",
        action="store_true",
        help="Show antibiotic-class heading rows in amr_profile_overview",
    )
    outputs.add_argument(
        "--no-figures", dest="figures", action="store_const",
        const="no", default="yes",
        help="Do not create figure files",
    )
    outputs.add_argument(
        "--no-excel", dest="excel", action="store_const",
        const="no", default="yes",
        help="Do not create the Excel workbook",
    )
    outputs.add_argument(
        "--excel-name", default="harmonize_amr_results.xlsx", metavar="NAME",
        help="Excel workbook filename (default: harmonize_amr_results.xlsx)",
    )
    outputs.add_argument(
        "--force", action="store_true",
        help="Replace existing HarmonizeAMR outputs",
    )

    utilities = parser.add_argument_group("Utilities")
    utilities.add_argument(
        "--write-template", type=Path, metavar="PATH",
        help="Write a normalized interval-input template and exit",
    )
    utilities.add_argument(
        "-v", "--verbose", action="store_true",
        help="Show verbose progress messages",
    )
    utilities.add_argument(
        "--log", type=Path, metavar="PATH",
        help="Write the integration log to PATH",
    )
    utilities.add_argument(
        "--version", action="version", version=f"%(prog)s {VERSION}",
        help="Show version and exit",
    )
    return parser


# =============================================================================
# CONFIG FROM CLI
# =============================================================================
# Purpose:
#     Converts parsed CLI values into the immutable IntegrationConfig used by
#     the shared execution path.
#
# Inputs:
#     args (argparse.Namespace): input used by this operation.
#     parser (argparse.ArgumentParser): input used by this operation.
#
# Returns:
#     IntegrationConfig.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def config_from_cli(
    args: argparse.Namespace,
    parser: argparse.ArgumentParser,
) -> IntegrationConfig:
    """Translate parsed standalone CLI arguments into an immutable IntegrationConfig.
    Source-priority lists and feature switches are normalized here so the main execution
    path receives one consistent configuration object.
    """
    if not args.output_dir:
        parser.error("--output-dir is required")
    if not args.input:
        parser.error("--input is required")
    priority_names = tuple(
        name.strip() for name in args.source_priority.split(",") if name.strip()
    )
    variant_priority_names = tuple(
        name.strip()
        for name in args.variant_source_priority.split(",")
        if name.strip()
    )
    return IntegrationConfig(
        input_specs=tuple(args.input or ()),
        output_dir=args.output_dir,
        variant_table=args.variants,
        variant_rule_table=args.variant_rules,
        expected_samples=tuple(args.expected_sample),
        overlap_cutoff=args.overlap_cutoff,
        ignore_strand=args.ignore_strand,
        source_priority=priority_names or DEFAULT_SOURCE_PRIORITY,
        variant_source_priority=(
            variant_priority_names or DEFAULT_VARIANT_SOURCE_PRIORITY
        ),
        figures=args.figures == "yes",
        figure_format=args.figure_format,
        show_classes_in_overview=args.show_classes_in_overview,
        excel=args.excel == "yes",
        excel_name=args.excel_name,
        force=args.force,
        verbose=args.verbose,
        log_file=args.log,
    )


# =============================================================================
# CONFIG FROM SNAKEMAKE
# =============================================================================
# Purpose:
#     Adapts Snakemake input/params/output/log objects into the same
#     IntegrationConfig used by standalone execution, avoiding a second
#     scientific implementation.
#
# Inputs:
#     smk (Any): Snakemake runtime object injected into the script.
#
# Returns:
#     IntegrationConfig.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def config_from_snakemake(smk: Any) -> IntegrationConfig:
    """Translate Snakemake inputs, parameters, outputs and log declarations into the same
    IntegrationConfig used by standalone execution. This keeps the scientific
    integration path identical in both execution modes.
    """
    inputs = getattr(smk, "input", None)
    tables_value = get_named_value(inputs, "tables", None)
    if tables_value is None:
        raise IntegrationError(
            "Snakemake must provide normalized interval callsets as input.tables"
        )
    tables = tuple(flatten_path_values(tables_value))
    if not tables:
        raise IntegrationError("Snakemake input.tables is empty")

    variant_paths = flatten_path_values(get_named_value(inputs, "variants", None))
    rule_paths = flatten_path_values(get_named_value(inputs, "variant_rules", None))
    variant_table = Path(variant_paths[0]).expanduser().resolve() if variant_paths else None
    variant_rule_table = Path(rule_paths[0]).expanduser().resolve() if rule_paths else None

    params = getattr(smk, "params", None)
    output = getattr(smk, "output", None)
    output_dir_value = get_named_value(params, "output_dir", None)
    if not output_dir_value:
        candidates = flatten_path_values(output)
        if candidates:
            output_dir_value = str(Path(candidates[0]).parent)
    if not output_dir_value:
        raise IntegrationError("Snakemake requires params.output_dir or an output path")

    priority_value = get_named_value(params, "source_priority", DEFAULT_SOURCE_PRIORITY)
    if isinstance(priority_value, str):
        source_priority = tuple(
            part.strip() for part in priority_value.split(",") if part.strip()
        )
    else:
        source_priority = tuple(
            str(part).strip() for part in priority_value if str(part).strip()
        )

    variant_priority_value = get_named_value(
        params, "variant_source_priority", DEFAULT_VARIANT_SOURCE_PRIORITY
    )
    if isinstance(variant_priority_value, str):
        variant_source_priority = tuple(
            part.strip() for part in variant_priority_value.split(",") if part.strip()
        )
    else:
        variant_source_priority = tuple(
            str(part).strip()
            for part in variant_priority_value
            if str(part).strip()
        )

    expected_value = get_named_value(params, "expected_samples", ())
    if isinstance(expected_value, str):
        expected_samples = tuple(
            part.strip() for part in expected_value.split(",") if part.strip()
        )
    else:
        expected_samples = tuple(
            str(sample).strip() for sample in expected_value if str(sample).strip()
        )

    figure_format = str(get_named_value(params, "figure_format", "webp-pdf"))
    if figure_format == "all":
        figure_format = "webp-pdf-png"

    # The workflow launcher stores presentation settings under config["harmonize"].
    # Prefer an explicit Snakemake param when present, but fall back to that
    # generated config so older rules do not need to be changed just to expose
    # this figure-only switch.
    smk_config = getattr(smk, "config", {}) or {}
    harmonize_config = (
        smk_config.get("harmonize", {})
        if isinstance(smk_config, Mapping)
        else {}
    )
    show_classes_in_overview = coerce_bool(
        get_named_value(
            params,
            "show_classes_in_overview",
            get_named_value(harmonize_config, "show_classes_in_overview", False),
        ),
        default=False,
    )

    return IntegrationConfig(
        input_specs=tables,
        output_dir=Path(str(output_dir_value)),
        variant_table=variant_table,
        variant_rule_table=variant_rule_table,
        expected_samples=expected_samples,
        overlap_cutoff=float(get_named_value(params, "overlap_cutoff", 0.70)),
        ignore_strand=coerce_bool(get_named_value(params, "ignore_strand", False)),
        source_priority=source_priority or DEFAULT_SOURCE_PRIORITY,
        variant_source_priority=(
            variant_source_priority or DEFAULT_VARIANT_SOURCE_PRIORITY
        ),
        figures=coerce_bool(get_named_value(params, "figures", True), default=True),
        figure_format=figure_format,
        show_classes_in_overview=show_classes_in_overview,
        excel=coerce_bool(get_named_value(params, "excel", True), default=True),
        excel_name=str(
            get_named_value(params, "excel_name", "harmonize_amr_results.xlsx")
        ),
        force=coerce_bool(get_named_value(params, "force", True), default=True),
        verbose=coerce_bool(get_named_value(params, "verbose", False)),
        log_file=get_snakemake_log_file(smk),
        module_dir=(
            Path(str(get_named_value(smk, "scriptdir"))).expanduser()
            if get_named_value(smk, "scriptdir", None)
            else Path(__file__).resolve().parent
        ),
    )


# =============================================================================
# REMOVE DUPLICATE PHYSICAL INTERVAL-INPUT PATHS
# =============================================================================
# Purpose:
#     Remove duplicate physical interval-input paths.
#
#     Deduplicates repeated physical interval callset paths while preserving an
#     optional forced SOURCE= prefix.
#
# Inputs:
#     config (IntegrationConfig): validated HarmonizeAMR integration
#         configuration.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def _validated_input_specs(config: IntegrationConfig) -> List[str]:
    """Remove duplicate physical interval-input paths."""
    from harmonize_loci import parse_input_spec

    if not config.input_specs:
        raise IntegrationError("No normalized AMR input tables were supplied")
    unique_specs: List[str] = []
    seen: set[str] = set()
    for spec in config.input_specs:
        forced_source, input_path = parse_input_spec(spec)
        resolved = str(input_path.expanduser().resolve())
        if resolved in seen:
            log_event(
                "INPUT",
                "duplicate_path_ignored",
                level=logging.WARNING,
                path=input_path,
            )
            continue
        seen.add(resolved)
        unique_specs.append(
            f"{forced_source}={input_path}" if forced_source else str(input_path)
        )
    return unique_specs


# =============================================================================
# VALIDATE CONFIG
# =============================================================================
# Purpose:
#     Checks cross-cutting configuration constraints before any scientific
#     branch is run or output is written.
#
# Inputs:
#     config (IntegrationConfig): validated HarmonizeAMR integration
#         configuration.
#
# Returns:
#     IntegrationConfig.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def _validate_config(config: IntegrationConfig) -> IntegrationConfig:
    """Validate cross-cutting configuration constraints before inputs are integrated or
    outputs are written. Invalid overlap cutoffs, sample lists, figure formats and Excel
    names are rejected early with explicit errors.
    """
    if not 0 < config.overlap_cutoff <= 1:
        raise IntegrationError("overlap_cutoff must be greater than 0 and at most 1")
    if len(set(config.expected_samples)) != len(config.expected_samples):
        raise IntegrationError("expected_samples contains duplicate sample identifiers")
    if any(not sample.strip() for sample in config.expected_samples):
        raise IntegrationError("expected_samples contains an empty sample identifier")
    if config.figure_format not in {"pdf", "webp-pdf", "webp-pdf-png"}:
        raise IntegrationError(
            "figure_format must be 'pdf', 'webp-pdf' or 'webp-pdf-png'"
        )
    if config.excel and (
        Path(config.excel_name).name != config.excel_name
        or not config.excel_name.lower().endswith(".xlsx")
    ):
        raise IntegrationError(
            "excel_name must be a filename ending in .xlsx without directory components"
        )
    return config


# =============================================================================
# RUN THE LOCUS AND VARIANT BRANCHES, THEN REPORTING AND OPTIONAL FIGURES
# =============================================================================
# Purpose:
#     Run the locus and variant branches, then reporting and optional figures.
#
#     This is the orchestration hub. It delegates locus biology to
#     harmonize_loci.py, variant biology to harmonize_variants.py, figure-data
#     preparation to harmonize_amr_figure_data.py, rendering to
#     harmonize_amr_figures.py and workbook construction to
#     harmonize_amr_excel.py.
#
# Inputs:
#     config (IntegrationConfig): validated HarmonizeAMR integration
#         configuration.
#     execution_mode (str): input used by this operation.
#
# Returns:
#     IntegrationResult.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def run_integration(
    config: IntegrationConfig,
    execution_mode: str = "standalone",
) -> IntegrationResult:
    """Run the locus and variant branches, then reporting and optional figures."""
    config = _validate_config(config)
    output_dir = config.output_dir.expanduser().resolve()
    evidence_dir = output_dir / "evidence"
    figure_dir = output_dir / "figures"
    output_dir.mkdir(parents=True, exist_ok=True)
    evidence_dir.mkdir(parents=True, exist_ok=True)
    if config.figures:
        figure_dir.mkdir(parents=True, exist_ok=True)

    log_path = (
        config.log_file.expanduser().resolve()
        if config.log_file is not None
        else output_dir / "harmonize_amr.log"
    )
    setup_logging(
        log_path,
        config.verbose,
        silence_console=execution_mode == "snakemake",
    )
    module_dir = ensure_module_path(config)

    from harmonize_loci import harmonize_loci
    from harmonize_variants import harmonize_variants

    log_event(
        "RUN",
        "start",
        version=VERSION,
        execution_mode=execution_mode,
        output_dir=output_dir,
        log_file=log_path,
    )
    log_event(
        "CFG",
        "settings",
        overlap_cutoff=config.overlap_cutoff,
        ignore_strand=config.ignore_strand,
        figures=config.figures,
        figure_format=config.figure_format,
        excel=config.excel,
        excel_name=config.excel_name,
        force=config.force,
        expected_samples=len(config.expected_samples),
        module_dir=module_dir,
    )

    input_specs = _validated_input_specs(config)
    locus_priority = {
        name: index for index, name in enumerate(config.source_priority)
    }
    variant_priority = {
        name: index for index, name in enumerate(config.variant_source_priority)
    }

    log_event("INTEGRATION", "locus_branch_start", files=len(input_specs))
    locus_result = harmonize_loci(
        input_specs,
        allow_empty=bool(config.expected_samples),
        overlap_cutoff=config.overlap_cutoff,
        ignore_strand=config.ignore_strand,
        priority=locus_priority,
    )
    log_event(
        "INTEGRATION",
        "locus_branch_complete",
        normalized_rows=len(locus_result.raw_hits),
        unique_interval_calls=len(locus_result.hits),
        duplicates=len(locus_result.duplicate_pairs),
        loci=len(locus_result.loci),
    )
    for report in locus_result.input_reports:
        log_event(
            "INPUT",
            "table",
            file=Path(report.path).name,
            fmt=report.detected_format,
            rows=report.data_rows,
        )

    log_event("INTEGRATION", "variant_branch_start")
    variant_result = harmonize_variants(
        config.variant_table,
        config.variant_rule_table,
        priority=variant_priority,
    )
    log_event(
        "INTEGRATION",
        "variant_branch_complete",
        evidence=len(variant_result.evidence),
        rules=len(variant_result.rules),
        variants=len(variant_result.variants),
    )

    observed_samples = {
        hit.sample for hit in locus_result.raw_hits
    } | {
        hit.sample for hit in variant_result.evidence
    }
    if config.expected_samples:
        unexpected = sorted(observed_samples - set(config.expected_samples))
        if unexpected:
            raise IntegrationError(
                "Callsets/variants contain sample identifiers absent from expected_samples: "
                + ", ".join(unexpected)
            )

    loci = list(locus_result.loci)
    variants = list(variant_result.variants)
    locus_evidence_rows = list(locus_result.evidence_rows)
    variant_evidence_rows = list(variant_result.evidence_rows)
    duplicate_rows = list(locus_result.duplicate_rows)
    locus_sources = list(locus_result.sources)
    variant_sources = list(variant_result.sources)

    combined_priority_names = ordered_unique(
        [*config.source_priority, *config.variant_source_priority]
    )
    combined_priority = {
        name: index for index, name in enumerate(combined_priority_names)
    }
    all_sources = sorted(
        set(locus_sources) | set(variant_sources),
        key=lambda source: (
            source_rank(source, combined_priority),
            source.casefold(),
        ),
    )

    integrated_determinants: List[Mapping[str, object]] = [*loci, *variants]
    pattern_rows = database_support_patterns(integrated_determinants, all_sources)
    locus_pairwise_rows = database_pairwise_rows(loci, locus_sources, "locus_id")
    variant_pairwise_rows = database_pairwise_rows(
        variants, variant_sources, "variant_id"
    )
    database_rows = combined_database_support_rows(
        pattern_rows,
        locus_pairwise_rows,
        variant_pairwise_rows,
    )

    sample_names = sorted(
        set(config.expected_samples)
        | {str(record["sample"]) for record in loci}
        | {str(record["sample"]) for record in variants}
    )

    locus_fields = [
        "sample", "locus_id", "contig", "start", "end", "strand",
        "feature_type", "representative_source", "representative_determinant",
        "representative_class", "annotation_status",
        "reported_determinants",
        "reported_classes", "supporting_source_count", "supporting_sources",
        "minimum_pairwise_reciprocal_overlap", "best_identity_percent",
        "best_coverage_percent",
    ]
    variant_fields = [
        "sample", "variant_id", "contig", "genomic_start", "genomic_end",
        "gene", "canonical_variant", "variant_type", "variant_region",
        "representative_source", "resistance_class", "resistance_phenotype",
        "combination_context", "combination_status", "annotation_status",
        "all_reported_variants", "all_reported_classes", "source_count",
        "supporting_sources", "reference_accessions", "best_identity_percent",
        "best_coverage_percent",
    ]
    locus_evidence_fields = [
        "locus_id", "locus_annotation_status", "locus_representative_determinant",
        "clustering_assessment", "overlap_to_locus_anchor", "sample", "contig",
        "start", "end", "strand", "feature_type", "source", "determinant",
        "determinant_family", "resistance_class", "resistance_mechanism",
        "normalized_determinant_key", "normalized_class_key", "identity_percent",
        "coverage_percent", "database_version", "native_method", "accession",
        "description", "input_file", "input_line",
    ]
    variant_evidence_fields = [
        "variant_id", "sample", "canonical_variant", "annotation_status", "source",
        "reference_region", "variant_type", "variant_region", "resistance_class",
        "native_method", "pointfinder_reported_phenotype",
        "pointfinder_reported_mechanism", "pointfinder_combination_context",
        "pointfinder_combination_status", "pointfinder_notes", "card_parent_model_id",
        "card_parent_model_label", "card_parent_variant_set",
        "card_parent_variant_set_semantics", "occurrence_assignment", "contig",
        "genomic_start", "genomic_end", "strand", "identity_percent",
        "coverage_percent", "reported_variant", "reference_accession",
        "database_species", "database_version", "description", "input_file",
        "input_line", "gene", "reported_phenotype", "mechanism", "notes",
    ]
    duplicate_fields = [
        "duplicate_of_row_id", "row_id", "sample", "contig", "reported_contig",
        "start", "end", "strand", "feature_type", "source", "determinant",
        "input_file", "input_line",
    ]
    database_fields = [
        "summary_type", "record_id", "determinant_type", "supporting_sources",
        "source_count", "integrated_determinant_count",
        "percent_of_integrated_determinants", "source_a", "source_b",
        "determinants_source_a", "determinants_source_b", "shared_determinants",
        "union_determinants", "jaccard_similarity",
    ]

    locus_status_counts = Counter(
        str(record["annotation_status"]) for record in loci
    )
    variant_status_counts = Counter(
        str(record["annotation_status"]) for record in variants
    )
    summary = {
        "script_version": VERSION,
        "inputs": [
            {
                "path": report.path,
                "detected_format": report.detected_format,
                "data_rows": report.data_rows,
            }
            for report in locus_result.input_reports
        ],
        "sources": all_sources,
        "settings": {
            "execution_mode": execution_mode,
            "reciprocal_overlap_cutoff": config.overlap_cutoff,
            "ignore_strand": config.ignore_strand,
            "source_priority": list(config.source_priority),
            "variant_source_priority": list(config.variant_source_priority),
            "figures": config.figures,
            "figure_format": config.figure_format,
            "show_classes_in_overview": config.show_classes_in_overview,
            "excel": config.excel,
            "excel_name": config.excel_name,
        },
        "counts": {
            "normalized_input_rows": len(locus_result.raw_hits),
            "unique_interval_calls": len(locus_result.hits),
            "variant_evidence_calls": len(variant_result.evidence),
            "exact_interval_duplicates_removed": len(locus_result.duplicate_pairs),
            "integrated_loci": len(loci),
            "integrated_variants": len(variants),
            "samples": len(sample_names),
            "evidence_sources": len(all_sources),
            "locus_annotation_status": dict(sorted(locus_status_counts.items())),
            "variant_annotation_status": dict(sorted(variant_status_counts.items())),
        },
    }

    tsv_paths = [
        output_dir / "integrated_loci.tsv",
        output_dir / "integrated_variants.tsv",
        evidence_dir / "variant_evidence.tsv",
        evidence_dir / "locus_evidence.tsv",
        evidence_dir / "duplicated_hits.tsv",
        evidence_dir / "database_support.tsv",
    ]

    # AMR profiles are derived exclusively from figure-data preparation. Keep
    # this path separate from the six core TSVs so profile generation cannot
    # affect locus/variant integration or evidence tables.
    profile_path = output_dir / "amr_profiles.tsv"
    profile_fields = [
        "profile_id",
        "sample_count",
        "samples",
        "determinant_count",
        "determinants",
    ]
    log_event("OUTPUT", "tsv_write_start", tables=len(tsv_paths))
    atomic_write_tsv(tsv_paths[0], locus_fields, loci, config.force)
    atomic_write_tsv(tsv_paths[1], variant_fields, variants, config.force)
    atomic_write_tsv(
        tsv_paths[2], variant_evidence_fields, variant_evidence_rows, config.force
    )
    atomic_write_tsv(
        tsv_paths[3], locus_evidence_fields, locus_evidence_rows, config.force
    )
    atomic_write_tsv(tsv_paths[4], duplicate_fields, duplicate_rows, config.force)
    atomic_write_tsv(tsv_paths[5], database_fields, database_rows, config.force)
    log_event(
        "OUTPUT",
        "tsv_write_complete",
        files=[path.name for path in tsv_paths],
    )

    # Profile preparation uses only the standard library and must run even
    # when plotting is disabled. It never modifies integrated evidence.
    figure_files: List[str] = []
    from harmonize_amr_figure_data import prepare_figure_data
    figure_data = prepare_figure_data(
        loci=loci, variants=variants,
        locus_evidence_rows=locus_evidence_rows,
        variant_evidence_rows=variant_evidence_rows,
        sample_names=sample_names, priority=combined_priority,
    )
    atomic_write_tsv(profile_path, profile_fields, figure_data.profile_rows, config.force)
    log_event("OUTPUT", "profile_write_complete", file=profile_path.name,
              profiles=len(figure_data.profile_rows))

    if config.figures:
        from harmonize_amr_figures import create_combined_figures
        figure_files = create_combined_figures(
            config.figure_format,
            pattern_rows,
            all_sources,
            figure_data.row_entries,
            figure_data.profiles,
            sample_names,
            figure_dir,
            config.force,
            show_classes_in_overview=config.show_classes_in_overview,
        )
        log_event("FIGURE", "creation_complete", files=figure_files)
    else:
        log_event("FIGURE", "skipped", enabled=False)

    workbook_path: Optional[Path] = None
    if config.excel:
        workbook_path = output_dir / config.excel_name
        log_event("OUTPUT", "excel_write_start", file=workbook_path.name)
        try:
            from harmonize_amr_excel import write_integration_workbook

            write_integration_workbook(
                workbook_path,
                loci,
                locus_fields,
                variants,
                variant_fields,
                locus_evidence_rows,
                locus_evidence_fields,
                variant_evidence_rows,
                variant_evidence_fields,
                duplicate_rows,
                duplicate_fields,
                pattern_rows,
                locus_pairwise_rows,
                variant_pairwise_rows,
                locus_sources,
                variant_sources,
                summary,
                figure_data.row_entries,
                figure_data.profiles,
                all_sources,
                config.force,
            )
        except Exception as exc:
            raise IntegrationError(f"Optional Excel export failed: {exc}") from exc
        log_event("OUTPUT", "excel_write_complete", file=workbook_path.name)
    else:
        log_event("OUTPUT", "excel_skipped", enabled=False)

    output_file_list: List[Path] = [*tsv_paths, profile_path]
    if workbook_path is not None:
        output_file_list.append(workbook_path)
    output_file_list.extend(figure_dir / name for name in figure_files)
    output_files = tuple(output_file_list)

    for path in output_files:
        log_event(
            "OUTPUT",
            "file_ready",
            file=path.name,
            size_bytes=path.stat().st_size if path.is_file() else 0,
        )
    log_event(
        "RUN",
        "complete",
        original_calls=len(locus_result.hits),
        loci=len(loci),
        variants=len(variants),
        samples=len(sample_names),
        sources=len(all_sources),
        output_files=len(output_files),
        log_file=log_path,
    )
    return IntegrationResult(
        output_dir=output_dir,
        log_file=log_path,
        integrated_loci=len(loci),
        integrated_variants=len(variants),
        original_calls=len(locus_result.hits),
        samples=len(sample_names),
        sources=len(all_sources),
        output_files=output_files,
    )


# =============================================================================
# RETURN EVERY OUTPUT PATH DECLARED BY THE ACTIVE SNAKEMAKE RULE
# =============================================================================
# Purpose:
#     Return every output path declared by the active Snakemake rule.
#
#     Used only at the workflow boundary to enumerate every file Snakemake
#     expects from the rule.
#
# Inputs:
#     smk (Any): Snakemake runtime object injected into the script.
#
# Returns:
#     List[Path].
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def declared_snakemake_outputs(smk: Any) -> List[Path]:
    """Return every output path declared by the active Snakemake rule."""
    return [Path(value) for value in flatten_path_values(getattr(smk, "output", None))]


# =============================================================================
# ENSURE EVERY DECLARED WORKFLOW OUTPUT EXISTS AND IS NONEMPTY
# =============================================================================
# Purpose:
#     Ensure every declared workflow output exists and is nonempty.
#
#     Fails explicitly when a declared Snakemake artifact is missing or empty,
#     catching mismatches between the rule and the script output contract.
#
# Inputs:
#     smk (Any): Snakemake runtime object injected into the script.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def validate_snakemake_outputs(smk: Any) -> None:
    """Ensure every declared workflow output exists and is nonempty."""
    missing: List[str] = []
    empty: List[str] = []
    for path in declared_snakemake_outputs(smk):
        if not path.exists():
            missing.append(str(path))
        elif path.is_file() and path.stat().st_size == 0:
            empty.append(str(path))
    if missing or empty:
        parts = []
        if missing:
            parts.append("missing: " + ", ".join(missing))
        if empty:
            parts.append("empty: " + ", ".join(empty))
        raise IntegrationError("Declared Snakemake outputs are incomplete (" + "; ".join(parts) + ")")


# =============================================================================
# RUN HARMONIZEAMR FROM SNAKEMAKE USING THE SAME MAIN INTEGRATION PATH
# =============================================================================
# Purpose:
#     Run HarmonizeAMR from Snakemake using the same main integration path.
#
#     Thin adapter that builds configuration from Snakemake and then invokes
#     run_integration().
#
# Inputs:
#     smk (Any): Snakemake runtime object injected into the script.
#
# Returns:
#     IntegrationResult.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def run_from_snakemake(smk: Any) -> IntegrationResult:
    """Run HarmonizeAMR from Snakemake using the same main integration path."""
    config = config_from_snakemake(smk)
    result = run_integration(config, execution_mode="snakemake")
    validate_snakemake_outputs(smk)
    return result


# =============================================================================
# DISPATCH TO SNAKEMAKE OR STANDALONE CLI EXECUTION
# =============================================================================
# Purpose:
#     Dispatch to Snakemake or standalone CLI execution.
#
#     Single process entrypoint that selects Snakemake or CLI mode and keeps
#     error handling consistent across both.
#
# Returns:
#     None.
#
# Module boundary:
#     Main orchestration/reporting layer; scientific locus and variant
#     algorithms are delegated to their dedicated modules.
# =============================================================================
def entrypoint() -> None:
    """Dispatch to Snakemake or standalone CLI execution."""
    try:
        if running_in_snakemake():
            run_from_snakemake(globals()["snakemake"])
            return

        parser = build_parser()
        args = parser.parse_args()
        if args.write_template:
            atomic_write_text(args.write_template, template_text(), args.force)
            return
        config = config_from_cli(args, parser)
        run_integration(config, execution_mode="standalone")
    except IntegrationError as exc:
        print_terminal_error(exc)
        raise SystemExit(2)
    except KeyboardInterrupt:
        print_terminal_error("Interrupted by user")
        raise SystemExit(130)
    except Exception as exc:
        # Unexpected failures retain a traceback in verbose/debug situations.
        try:
            LOGGER.exception("Unexpected failure")
        except Exception:
            traceback.print_exc()
        print_terminal_error(f"Unexpected error: {exc}")
        raise SystemExit(1)


if __name__ == "__main__":
    entrypoint()
