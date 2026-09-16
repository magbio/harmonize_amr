#!/usr/bin/env python3
"""Validate normalized callsets against original or explicitly supplied prepared assemblies.

===============================================================================
OVERALL PURPOSE
===============================================================================

This standalone script audits normalized callsets produced by
``normalize_hits.py``. It is not a prerequisite of the main workflow. The
combined ``validate_workflow.py`` command runs it on existing results.

The normalization/integration boundary in HarmonizeAMR 1.11.0 is intentionally
strict:

    normalize_hits.py
        owns caller-specific parsing, field interpretation, contig cleanup,
        coverage semantics, mutation parsing, and output of the fixed normalized
        schema.

    harmonize_amr.py
        accepts only that fixed normalized schema and performs defensive input
        validation before locus integration.

This validation script therefore does NOT reinterpret native AMR caller output.
It imports the supplied HarmonizeAMR integration script and uses its
``read_normalized_hits()`` boundary reader. This guarantees that validation is
performed against the same normalized-input contract used by the subsequent
integration step.

The script checks:

1. the sample sheet contains valid ``sample`` and ``assembly`` columns;
2. optional prepared mappings contain exactly the same sample identifiers;
3. original FASTA is valid; explicit prepared files preserve its contigs/lengths;
4. normalized callsets satisfy the current HarmonizeAMR normalized schema;
5. every normalized call belongs to a known sample;
6. every normalized contig exists in that sample's assembly;
7. every normalized interval lies within the corresponding contig length;
8. a compact TSV validation report is written for workflow provenance.

Caller-specific transformations such as CARD/RGI ORF-suffix cleanup belong in
``normalize_hits.py`` and are deliberately absent here.
===============================================================================
"""

from __future__ import annotations

# =============================================================================
# IMPORT MODULES USED BY THE VALIDATOR
# =============================================================================
# argparse       -> command-line interface
# csv            -> sample-sheet and validation-report handling
# gzip           -> transparent reading of compressed FASTA files
# hashlib        -> SHA-256 provenance hashes
# importlib.util -> load the exact HarmonizeAMR script used by the workflow
# os             -> atomic replacement of the completed report
# sys            -> module registration and process exit handling
# tempfile       -> atomic report writing
# pathlib        -> filesystem paths
# typing         -> explicit function annotations
# =============================================================================

import argparse
import csv
import gzip
import hashlib
import importlib.util
import os
import sys
import tempfile
from pathlib import Path
from types import ModuleType
from typing import Dict, Iterable, List, Mapping, Sequence, TextIO


# =============================================================================
# DEFINE THE VALIDATION REPORT SCHEMA
# =============================================================================
# Each row records one checked item. The final ``overall`` row summarizes the
# complete validation result.
# =============================================================================

REPORT_FIELDS = (
    "check_type",
    "item",
    "sample",
    "status",
    "records",
    "sha256",
    "details",
)


# =============================================================================
# CALCULATE A FILE SHA-256 CHECKSUM
# =============================================================================
# The checksum records exactly which assembly/callset file was validated.
# Files are read in blocks so large assemblies do not need to be loaded into
# memory.
# =============================================================================

def sha256_file(path: Path) -> str:
    """Return the SHA-256 checksum of one file."""

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


# =============================================================================
# OPEN PLAIN OR GZIP-COMPRESSED TEXT
# =============================================================================
# Prepared/input assemblies may use ordinary FASTA or gzip-compressed FASTA.
# Strict UTF-8 decoding is retained so malformed text does not pass silently.
# =============================================================================

def open_text(path: Path) -> TextIO:
    """Open a plain or gzip-compressed text file for strict UTF-8 reading."""

    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="strict")
    return path.open("r", encoding="utf-8", errors="strict")


# =============================================================================
# READ FASTA IDENTIFIERS AND SEQUENCE LENGTHS
# =============================================================================
# HarmonizeAMR coordinates are validated against the first whitespace-delimited
# FASTA identifier token. This matches the normalized contig representation
# produced upstream by normalize_hits.py.
#
# Example:
#
#     >contig_1 length=125000
#
# is represented as:
#
#     contig_1
#
# Duplicate or empty identifiers are rejected because coordinate validation
# would otherwise be ambiguous.
# =============================================================================

def fasta_lengths(path: Path) -> Dict[str, int]:
    """Return ``{FASTA identifier: sequence length}`` for one assembly."""

    from prepare_assembly import fasta_records
    try:
        lengths = {seqid: len(sequence) for seqid, _, sequence in fasta_records(path)}
    except SystemExit as exc:
        raise ValueError(str(exc)) from exc

    if not lengths:
        raise ValueError(f"{path}: no FASTA records")

    return lengths


# =============================================================================
# READ THE GENERATED SAMPLE SHEET
# =============================================================================
# The workflow sample sheet must contain at least:
#
#     sample
#     assembly
#
# The assembly paths in this sheet describe the original user-provided input
# assemblies. Prepared workflow copies are supplied separately through
# ``--assembly SAMPLE=FASTA`` and compared against the same sample identifiers.
# =============================================================================

def read_samples(path: Path) -> Dict[str, Path]:
    """Read the workflow sample sheet and return original assembly paths."""

    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if not reader.fieldnames or not {"sample", "assembly"} <= set(reader.fieldnames):
            raise ValueError(
                "sample sheet must contain sample and assembly columns"
            )

        result: Dict[str, Path] = {}

        for line_number, row in enumerate(reader, start=2):
            sample = (row.get("sample") or "").strip()
            assembly = (row.get("assembly") or "").strip()

            if not sample and not assembly:
                continue
            if not sample or not assembly:
                raise ValueError(
                    f"{path}:{line_number}: sample and assembly are required"
                )
            if sample in result:
                raise ValueError(
                    f"{path}:{line_number}: duplicate sample {sample!r}"
                )

            assembly_path = Path(assembly).expanduser()
            result[sample] = (assembly_path if assembly_path.is_absolute()
                              else path.parent / assembly_path).resolve()

    if not result:
        raise ValueError(f"{path}: no samples")

    return result


# =============================================================================
# PARSE PREPARED-ASSEMBLY ASSIGNMENTS
# =============================================================================
# Snakemake supplies the prepared assemblies as one or more values of the form:
#
#     SAMPLE=/absolute/path/to/prepared.fasta
#
# The validator requires exactly one prepared assembly per sample.
# =============================================================================

def parse_assemblies(values: Iterable[str]) -> Dict[str, Path]:
    """Parse ``SAMPLE=FASTA`` values into prepared assembly paths."""

    result: Dict[str, Path] = {}

    for value in values:
        if "=" not in value:
            raise ValueError(f"expected SAMPLE=FASTA, found {value!r}")

        sample, raw_path = value.split("=", 1)
        sample = sample.strip()
        raw_path = raw_path.strip()

        if not sample or not raw_path:
            raise ValueError(f"expected SAMPLE=FASTA, found {value!r}")
        if sample in result:
            raise ValueError(
                f"duplicate prepared assembly for sample {sample!r}"
            )

        result[sample] = Path(raw_path).expanduser().resolve()

    return result


# =============================================================================
# LOAD THE EXACT HARMONIZEAMR INTEGRATION MODULE
# =============================================================================
# Validation deliberately imports the workflow's supplied harmonize_amr.py
# instead of duplicating its normalized-row parser. This keeps validation and
# integration on one exact input contract.
#
# In HarmonizeAMR 1.11.0, read_normalized_hits() accepts:
#
#     read_normalized_hits(input_specs, allow_empty=False)
#
# Caller-specific options such as ``fix_card_contig_suffix`` no longer belong
# here. They are handled upstream by normalize_hits.py.
# =============================================================================

def load_harmonizer(path: Path) -> ModuleType:
    """Load the HarmonizeAMR integration script used by the workflow."""

    if not path.is_file():
        raise RuntimeError(f"HarmonizeAMR script does not exist: {path}")

    spec = importlib.util.spec_from_file_location(
        "harmonize_amr_validation_core",
        path,
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not import HarmonizeAMR core: {path}")

    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


# =============================================================================
# VERIFY THE NORMALIZATION/INTEGRATION BOUNDARY API
# =============================================================================
# normalize_hits.py::FIELDS and harmonize_amr.py::NORMALIZED_FIELDS define the
# same fixed schema in the 1.9 architecture. This validator consumes the latter
# because it is the exact schema that the downstream integration script will
# enforce.
#
# The check below fails clearly if an older harmonizer is accidentally mixed
# with the newer workflow.
# =============================================================================

def validate_harmonizer_api(harmonizer: ModuleType) -> Sequence[str]:
    """Return the normalized field contract after checking the 1.9 API."""

    reader = getattr(harmonizer, "read_normalized_hits", None)
    if not callable(reader):
        raise RuntimeError(
            "supplied HarmonizeAMR script has no callable read_normalized_hits()"
        )

    fields = getattr(harmonizer, "NORMALIZED_FIELDS", None)
    if not isinstance(fields, (list, tuple)) or not fields:
        raise RuntimeError(
            "supplied HarmonizeAMR script does not expose NORMALIZED_FIELDS; "
            "the workflow and harmonizer may be from incompatible versions"
        )

    required_boundary_fields = {
        "sample",
        "contig",
        "start",
        "end",
        "feature_type",
        "source",
        "determinant",
    }
    missing = sorted(required_boundary_fields - set(fields))
    if missing:
        raise RuntimeError(
            "supplied HarmonizeAMR normalized schema is incompatible; missing "
            + ", ".join(missing)
        )

    return tuple(str(field) for field in fields)


# =============================================================================
# VALIDATE NORMALIZED HIT COORDINATES AGAINST PREPARED ASSEMBLIES
# =============================================================================
# read_normalized_hits() already validates the exact normalized schema and the
# internal normalized value rules. This function adds the workflow-specific
# checks that require access to the prepared assemblies.
#
# Important distinction:
#     - normalization validity is checked by harmonize_amr.py's boundary reader;
#     - assembly-coordinate validity is checked here.
# =============================================================================

def validate_hit_coordinates(
    hits: Iterable[object],
    samples: Mapping[str, Path],
    contigs_by_sample: Mapping[str, Mapping[str, int]],
) -> List[str]:
    """Return coordinate/sample problems found in normalized Hit objects."""

    problems: List[str] = []

    for hit in hits:
        sample = str(hit.sample)
        contig = str(hit.contig)
        start = int(hit.start)
        end = int(hit.end)
        context = f"{hit.input_file}:{hit.input_line}"

        if sample not in samples:
            problems.append(f"{context}: unknown sample {sample!r}")
            continue

        lengths = contigs_by_sample[sample]
        if contig not in lengths:
            problems.append(
                f"{context}: contig {contig!r} is absent from the prepared "
                f"assembly for sample {sample!r}"
            )
            continue

        contig_length = lengths[contig]

        # The harmonizer already requires positive normalized coordinates and
        # constructs point mutations as valid single-position intervals. These
        # checks remain explicit here because this validator is the final guard
        # against coordinates outside the exact prepared assembly.
        if start < 1 or end < 1:
            problems.append(
                f"{context}: interval {start}-{end} contains a coordinate < 1"
            )
            continue

        if start > end:
            problems.append(
                f"{context}: interval {start}-{end} is not in ascending order"
            )
            continue

        if end > contig_length:
            problems.append(
                f"{context}: interval {start}-{end} exceeds contig {contig!r} "
                f"length {contig_length}"
            )

    return problems


# =============================================================================
# WRITE THE VALIDATION REPORT ATOMICALLY
# =============================================================================
# The report is first written to a temporary file in the destination directory
# and then moved into place. An interrupted validator therefore does not leave a
# partially written final TSV.
# =============================================================================

def atomic_write_report(
    path: Path,
    rows: Iterable[Mapping[str, object]],
) -> None:
    """Write the validation report atomically as a tab-separated table."""

    path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        newline="",
        dir=path.parent,
        delete=False,
    ) as handle:
        temporary = Path(handle.name)
        writer = csv.DictWriter(
            handle,
            fieldnames=REPORT_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    os.replace(temporary, path)


# =============================================================================
# BUILD THE COMMAND-LINE INTERFACE
# =============================================================================
# The interface is intentionally kept compatible with workflow/rules/
# validation.smk. No rule change is required for the HarmonizeAMR 1.9 update.
# =============================================================================

def build_parser() -> argparse.ArgumentParser:
    """Construct the workflow-facing command-line parser."""

    parser = argparse.ArgumentParser(
        description=__doc__.split("\n", 1)[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--samples",
        required=True,
        metavar="TSV",
        help="Workflow sample sheet containing sample and assembly columns",
    )
    parser.add_argument(
        "--assembly",
        nargs="+",
        default=[],
        metavar="SAMPLE=FASTA",
        help="Optional prepared assembly mappings; otherwise check original FASTA directly",
    )
    parser.add_argument(
        "--callset",
        nargs="+",
        required=True,
        metavar="TSV",
        help="HarmonizeAMR-normalized callset(s) produced by normalize_hits.py",
    )
    parser.add_argument(
        "--harmonize-script",
        required=True,
        metavar="PY",
        help="harmonize_amr.py used by the workflow",
    )
    parser.add_argument(
        "--output",
        required=True,
        metavar="TSV",
        help="Validation report output",
    )
    return parser


# =============================================================================
# MAIN VALIDATION CONTROL FLOW
# =============================================================================
# Execution order:
#
#     read sample sheet
#         -> parse prepared assemblies
#         -> require identical sample sets
#         -> validate/read assemblies
#         -> import current harmonize_amr.py
#         -> verify the normalized boundary API
#         -> read exact-schema normalized callsets
#         -> check sample/contig/coordinate consistency
#         -> write validation report
#
# Any problem is recorded in the final ``overall`` report row and causes a
# non-zero exit status so Snakemake stops before integration.
# =============================================================================

def main() -> int:
    """Run normalized-callset and prepared-assembly validation."""

    parser = build_parser()
    args = parser.parse_args()

    report_rows: List[Mapping[str, object]] = []
    problems: List[str] = []

    try:
        # ---------------------------------------------------------------------
        # Read the original sample definitions and prepared workflow assemblies.
        # ---------------------------------------------------------------------
        samples = read_samples(Path(args.samples).resolve())
        prepared = parse_assemblies(args.assembly) if args.assembly else samples

        if set(samples) != set(prepared):
            missing = sorted(set(samples) - set(prepared))
            extra = sorted(set(prepared) - set(samples))
            raise ValueError(
                "prepared assembly/sample mismatch; "
                f"missing={missing or 'none'}, extra={extra or 'none'}"
            )

        # ---------------------------------------------------------------------
        # Read FASTA structure and retain prepared contig lengths for coordinate
        # validation. The original assembly is also checked and hashed for
        # provenance, but coordinates are checked against the prepared copy that
        # downstream caller rules actually used.
        # ---------------------------------------------------------------------
        contigs_by_sample: Dict[str, Dict[str, int]] = {}

        for sample in sorted(samples):
            original_path = samples[sample]
            prepared_path = prepared[sample]

            assembly_checks = (
                ("input_assembly", original_path),
                ("prepared_assembly", prepared_path),
            ) if args.assembly else (("input_assembly", original_path),)
            original_lengths = None
            for check_type, path in assembly_checks:
                if not path.is_file():
                    raise ValueError(
                        f"{check_type} does not exist for {sample}: {path}"
                    )

                lengths = fasta_lengths(path)

                if check_type == "input_assembly":
                    original_lengths = lengths
                elif lengths != original_lengths:
                    raise ValueError(f"Prepared contigs/lengths differ from original for {sample}")
                contigs_by_sample[sample] = lengths

                report_rows.append(
                    {
                        "check_type": check_type,
                        "item": str(path),
                        "sample": sample,
                        "status": "passed",
                        "records": len(lengths),
                        "sha256": sha256_file(path),
                        "details": f"bases={sum(lengths.values())}",
                    }
                )

        # ---------------------------------------------------------------------
        # Load the exact harmonizer that will run next. In version 1.9 the
        # harmonizer accepts only normalize_hits.py's exact normalized schema.
        # ---------------------------------------------------------------------
        harmonizer_path = Path(args.harmonize_script).resolve()
        harmonizer = load_harmonizer(harmonizer_path)
        normalized_fields = validate_harmonizer_api(harmonizer)

        # ---------------------------------------------------------------------
        # IMPORTANT 1.9 API CHANGE:
        #
        # Old validator call:
        #     read_normalized_hits(..., fix_card_contig_suffix=False,
        #                          allow_empty=True)
        #
        # New validator call:
        #     read_normalized_hits(..., allow_empty=True)
        #
        # CARD/RGI contig cleanup now belongs exclusively to normalize_hits.py.
        # ---------------------------------------------------------------------
        hits, input_reports = harmonizer.read_normalized_hits(
            args.callset,
            allow_empty=True,
        )

        problems.extend(
            validate_hit_coordinates(
                hits,
                samples,
                contigs_by_sample,
            )
        )

        # ---------------------------------------------------------------------
        # Record each accepted normalized callset. ``detected_format`` should be
        # ``normalized`` in the 1.9 integration boundary; it is retained from
        # HarmonizeAMR's InputReport for traceability.
        # ---------------------------------------------------------------------
        for input_report in input_reports:
            path = Path(input_report.path)
            report_rows.append(
                {
                    "check_type": "callset",
                    "item": str(path),
                    "sample": "",
                    "status": "passed",
                    "records": input_report.data_rows,
                    "sha256": sha256_file(path),
                    "details": (
                        f"format={input_report.detected_format}; "
                        f"schema_fields={len(normalized_fields)}"
                    ),
                }
            )

    except Exception as exc:
        # Convert expected validation/import/schema errors into one concise
        # workflow failure. The report is still written below.
        problems.append(str(exc))

    # -------------------------------------------------------------------------
    # Always write one overall row. This makes failed workflow runs auditable
    # even when validation stops before all callsets can be inspected.
    # -------------------------------------------------------------------------
    report_rows.append(
        {
            "check_type": "overall",
            "item": "callset_coordinate_validation",
            "sample": "",
            "status": "failed" if problems else "passed",
            "records": "",
            "sha256": "",
            "details": (
                " | ".join(problems[:25])
                if problems
                else "all normalized-schema and coordinate checks passed"
            ),
        }
    )

    atomic_write_report(
        Path(args.output).resolve(),
        report_rows,
    )

    if problems:
        raise SystemExit(
            "Callset validation failed:\n- " + "\n- ".join(problems[:25])
        )

    return 0


# =============================================================================
# START VALIDATION ONLY WHEN EXECUTED DIRECTLY
# =============================================================================

if __name__ == "__main__":
    raise SystemExit(main())
