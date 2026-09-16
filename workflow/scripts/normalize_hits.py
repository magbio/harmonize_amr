#!/usr/bin/env python3
"""Normalize assembly-based AMR caller outputs for HarmonizeAMR.

===============================================================================
OVERALL PURPOSE
===============================================================================

``normalize_hits.py`` is the caller-adaptation layer of HarmonizeAMR. It reads
supported native AMR result tables and converts them to one stable, documented
hit schema. The output preserves genomic coordinates, caller terminology,
quantitative evidence, database provenance, and native annotations while
removing superficial format differences between tools.

Supported inputs:
    - AMRFinderPlus
    - CARD/RGI
    - ResFinder
    - ABRicate
    - custom tabular BLAST output
    - generic or hAMRonization-style tabular input

The normalized hit table contains interval-level evidence used by downstream
HarmonizeAMR integration. It is responsible for:
    - sample and contig normalization;
    - coordinate and strand normalization;
    - caller-specific feature classification;
    - determinant, family, class, identity, and coverage normalization;
    - preservation of resistance-mechanism annotations when callers provide
      them;
    - preservation of native methods, accessions, descriptions, and database
      versions;
    - preservation and classification of mutation-oriented caller records for
      downstream variant normalization; and
    - strict schema validation and safe output writing.

===============================================================================
VARIANT BOUNDARY
===============================================================================

Mutation interpretation is intentionally separated from caller adaptation.
AMRFinderPlus POINT records and CARD mutation-oriented models are identified in
this script, but mutation notation is not decomposed here. In particular, this
script does not infer mutation genes, positions, reference states, alternative
states, or canonical variant names for native AMRFinderPlus or CARD records.
Those operations are performed by ``normalize_variants.py``.

For CARD/RGI:
    - ordinary presence/homolog models are emitted as ``acquired_gene``;
    - protein/rRNA variant models are emitted as ``mutation_set``;
    - protein overexpression models are also routed to ``mutation_set`` so
      regulatory mutation evidence is handled by the variant layer; and
    - ``SNPs_in_Best_Hit_ARO`` is preserved as native evidence when present.

Mutation-oriented records retain the native determinant label and caller
provenance needed by ``normalize_variants.py``. Structured variant identity is
not part of the normalized hit schema.

===============================================================================
NON-RESPONSIBILITIES
===============================================================================

This script does not run AMR callers and does not perform HarmonizeAMR's
cross-source integration steps, including reciprocal-overlap comparison,
complete-linkage clustering, representative selection, source prioritization,
concordance assessment, or biological variant harmonization.
"""

from __future__ import annotations

# =============================================================================
# IMPORT REQUIRED PYTHON MODULES
# =============================================================================
# argparse: Defines and parses command-line options.
# csv: Reads and writes tab-separated files.
# os: Provides atomic file replacement when finished outputs are written.
# re: Performs regular-expression parsing of headers, coordinates and identifiers.
# sys: Provides access to stderr and the program exit status.
# tempfile: Allows output files to be written safely to temporary files first.
# pathlib.Path: Provides convenient path and file handling.
# typing: Adds type annotations that make the expected data structures clearer.
# =============================================================================

import argparse
import csv
import json
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Dict, Iterable, Iterator, Mapping, Sequence, Tuple


# =============================================================================
# NORMALIZER VERSION
# =============================================================================

NORMALIZER_VERSION = "1.6.1"


# =============================================================================
# DEFINE THE COMMON HARMONIZEAMR OUTPUT SCHEMA
# =============================================================================
# Every supported AMR caller is converted to exactly these columns.
#
# This common schema is the interface between the caller-specific normalization
# step and downstream HarmonizeAMR integration.
#
# Important groups of information include:
#
# Genomic location:
#     sample, contig, reported_contig, start, end, strand
#
# Biological interpretation:
#     feature_type, determinant, determinant_family, resistance_class,
#     resistance_mechanism
#
# Quantitative evidence:
#     identity, coverage, reported_coverage, coverage_metric
#
# Variant interpretation:
#     Mutation-oriented records are classified here, but structured variant
#     identity is produced by normalize_variants.py rather than stored in the
#     interval-level hit schema.
#
# Provenance:
#     source, database_version, native_method, accession, description
#
# "reported_contig" and "reported_coverage" preserve native values even when a
# standardized representation is stored separately.
# =============================================================================

FIELDS = [
    "sample", "contig", "reported_contig", "start", "end", "strand",
    "feature_type", "source", "determinant", "determinant_family",
    "resistance_class", "resistance_mechanism",
    "identity", "coverage", "reported_coverage", "coverage_metric",
    "database_version", "native_method", "accession", "description",
]


# =============================================================================
# EXTERNAL NORMALIZED-INPUT COLUMN ALIASES
# =============================================================================
# Native AMR callers are NOT interpreted through this alias dictionary. They
# remain handled by their dedicated normalize_amrfinder(), normalize_rgi(),
# normalize_resfinder(), normalize_abricate() and normalize_blast() functions.
#
# These aliases are only for external tables supplied with ``--format
# normalized``. They allow common alternative column names to be translated to
# the fixed HarmonizeAMR schema BEFORE the table reaches harmonize_amr.py.
#
# The aliases are split into two groups so their origin remains clear:
#
#   GENERIC_NORMALIZED_COLUMN_ALIASES
#       Common synonyms used by user-generated or third-party tabular data.
#
#       Examples:
#           sample_id        -> sample
#           sequence_id      -> contig
#           gene_name        -> determinant
#           percent_identity -> identity
#
#   HAMRONIZATION_COLUMN_ALIASES
#       PHA4GE/hAMRonization-style field names.
#
#       Examples:
#           input_sequence_id      -> contig
#           input_gene_start       -> start
#           analysis_software_name -> source
#
# EXTERNAL_COLUMN_ALIASES combines the two maps only for lookup convenience.
# Splitting them here avoids obscuring which mappings are generic and which are
# tied to a documented external schema.
# =============================================================================

GENERIC_NORMALIZED_COLUMN_ALIASES = {
    "sample_id": "sample", "sample_name": "sample", "isolate": "sample", "isolate_id": "sample",
    "sequence": "contig", "sequence_id": "contig", "seqid": "contig", "contig_id": "contig",
    "begin": "start", "stop": "end",
    "method": "source", "tool": "source", "evidence_source": "source",
    "reported_determinant": "determinant", "gene": "determinant",
    "gene_name": "determinant", "gene_symbol": "determinant",
    "family": "determinant_family", "drug_class": "resistance_class", "class": "resistance_class",
    "mechanism": "resistance_mechanism", "resistance_mechanism": "resistance_mechanism",
    "percent_identity": "identity", "pct_identity": "identity", "identity_percent": "identity",
    "percent_coverage": "coverage", "pct_coverage": "coverage", "coverage_percent": "coverage",
    "db_version": "database_version", "database_date": "database_version",
}

HAMRONIZATION_COLUMN_ALIASES = {
    "input_file_name": "sample", "input_sequence_id": "contig",
    "input_gene_start": "start", "input_gene_stop": "end", "strand_orientation": "strand",
    "analysis_software_name": "source", "sequence_identity": "identity",
    "coverage_percentage": "coverage", "reference_database_version": "database_version",
    "reference_accession": "accession", "genetic_variation_type": "feature_type",
}

EXTERNAL_COLUMN_ALIASES = {
    **GENERIC_NORMALIZED_COLUMN_ALIASES,
    **HAMRONIZATION_COLUMN_ALIASES,
}


# =============================================================================
# STANDARDIZE COLUMN/HEADER NAMES
# =============================================================================
# Different programs and different versions of the same program can use
# slightly different column formatting.
#
# For example:
#
#     "% Identity to reference"
#
# becomes:
#
#     "percent_identity_to_reference"
#
# The transformation:
#     1. removes surrounding whitespace,
#     2. removes leading "#",
#     3. converts "%" into the word "percent",
#     4. converts the header to lowercase,
#     5. replaces non-alphanumeric runs with underscores.
#
# This gives the rest of the script predictable keys to work with.
# =============================================================================

def simple_header(value: str) -> str:
    """Normalize a raw column name to a predictable lowercase underscore form."""
    value = value.strip().lstrip("#").replace("%", " percent ")
    return re.sub(r"[^a-z0-9]+", "_", value.lower()).strip("_")


# =============================================================================
# MAP AN EXTERNAL HEADER TO THE FIXED HARMONIZEAMR SCHEMA
# =============================================================================
# This helper is used only for generic/external normalized tables.
#
# Processing occurs in two steps:
#
#     1. simple_header() removes harmless formatting differences.
#     2. EXTERNAL_COLUMN_ALIASES maps a recognized synonym to its canonical
#        HarmonizeAMR field.
#
# Example:
#
#     "Analysis Software Name"
#          -> simple_header() -> "analysis_software_name"
#          -> alias lookup    -> "source"
#
# Unknown headers are returned in their simplified form. They are not silently
# converted into biological fields unless an explicit alias exists.
# =============================================================================

def canonical_header(value: str) -> str:
    """Map an external header spelling to a fixed HarmonizeAMR field name."""
    key = simple_header(value)
    return EXTERNAL_COLUMN_ALIASES.get(key, key)


# =============================================================================
# STANDARDIZE MISSING VALUES
# =============================================================================
# Native AMR outputs may represent missing data using ".", "NA", "N/A",
# "none", "null", empty text, and similar forms.
#
# HarmonizeAMR represents all of those consistently as an empty string.
# =============================================================================

def clean(value: object) -> str:
    """Normalize common textual missing-value representations to an empty string."""
    text = "" if value is None else str(value).strip()
    return "" if text.lower() in {"", ".", "na", "n/a", "none", "null"} else text


# =============================================================================
# NORMALIZE AN ASSEMBLY CONTIG IDENTIFIER
# =============================================================================
# Some tools preserve the complete FASTA definition line while others report
# only the first FASTA identifier token.
#
# Example:
#
#     "contig00011 len=110237 cov=49.7"
#
# becomes:
#
#     "contig00011"
#
# HarmonizeAMR uses this first token as the coordinate-matching contig. The
# original caller value is preserved separately in ``reported_contig`` by the
# caller/external normalizer, so this cleanup does not remove provenance.
# =============================================================================

# Contig cleanup is performed before integration so every downstream caller is
# compared on the same assembly identifier. This avoids having the harmonizer
# reinterpret FASTA deflines differently for different sources.
#
# Example:
#     contig12 length=42000 cov=30 -> contig12
#
# The unmodified text is retained separately as ``reported_contig``.

def normalize_assembly_contig(value: str) -> str:
    """Return the first FASTA identifier token used for cross-tool matching."""
    text = clean(value)
    return text.split(None, 1)[0] if text else ""


# =============================================================================
# NORMALIZE A CARD/RGI CONTIG IDENTIFIER
# =============================================================================
# CARD/RGI can append a terminal ORF number to the assembly contig identifier.
# For example:
#
#     contig00004_42
#
# may represent ORF 42 on assembly contig ``contig00004``. When suffix fixing
# is enabled, only that terminal ``_<number>`` component is removed:
#
#     contig00004_42 -> contig00004
#
# The option exists because some assemblies genuinely contain terminal numeric
# suffixes. ``--no-fix-card-contig-suffix`` therefore preserves the original
# token when stripping would be inappropriate.
#
# This caller-specific cleanup now lives here in normalize_hits.py so
# harmonize_amr.py never has to reinterpret CARD identifiers.
# =============================================================================

# CARD/RGI-specific contig interpretation is intentionally owned here rather
# than by harmonize_amr.py. Removing an ORF suffix is a caller-adaptation
# decision, not a locus-clustering decision.
#
# Example with suffix fixing enabled:
#     contig12_37 -> contig12
#
# ``--no-fix-card-contig-suffix`` preserves the token when ``_37`` is truly
# part of the assembly contig name.

def normalize_card_rgi_contig(value: str, fix_suffix: bool = True) -> str:
    """Optionally strip CARD/RGI's terminal ``_<ORF number>`` suffix."""
    token = normalize_assembly_contig(value)
    return re.sub(r"_\d+$", "", token) if fix_suffix else token


# =============================================================================
# NORMALIZE EXTERNAL FEATURE-TYPE TERMINOLOGY
# =============================================================================
# External schemas may describe the same biological feature with different
# labels. This function converts those labels to the small set understood by
# HarmonizeAMR.
#
# Examples:
#
#     gene / resistance_gene / gene_presence -> acquired_gene
#     mutation / SNP / protein_variant       -> variant
#     domain                                 -> protein_domain
#
#
# This normalization happens upstream so the integration script receives an
# already-defined feature type and does not need schema-specific terminology.
# =============================================================================

# External schemas use several names for the same feature concept. They are
# resolved here so harmonize_amr.py receives one stable vocabulary.
#
# Examples:
#     gene_presence      -> acquired_gene
#     SNP                -> variant
#     protein_variant    -> variant
#


def normalize_feature_type(value: str) -> str:
    """Normalize feature categories; all variant-related labels become 'variant'."""
    key = simple_header(value or "acquired_gene")

    mapping = {
        "gene": "acquired_gene",
        "acquired": "acquired_gene",
        "acquired_gene": "acquired_gene",
        "resistance_gene": "acquired_gene",
        "gene_presence": "acquired_gene",
        "gene_presence_detected": "acquired_gene",
        "gene_presence_absence": "acquired_gene",

        "mutation": "variant",
        "mutations": "variant",
        "snp": "variant",
        "snps": "variant",
        "point_mutation": "variant",
        "protein_mutation": "variant",
        "nucleotide_mutation": "variant",
        "nucleotide_variant": "variant",
        "protein_variant": "variant",
        "mutation_variation_detected": "variant",
        "mutation_set": "variant",
        "variant": "variant",
        "variants": "variant",

        "domain": "protein_domain",
        "protein_domain": "protein_domain",
    }

    return mapping.get(key, key)
# =============================================================================
# NORMALIZE EXTERNAL STRAND SPELLINGS
# =============================================================================
# External tables may encode orientation in several equivalent ways.
#
#     + / plus / forward / 1   -> "+"
#     - / minus / reverse / -1 -> "-"
#     missing/unrecognized      -> "."
#
# A dot means that strand information is unavailable rather than that the call
# is biologically unstranded. HarmonizeAMR later treats an unknown strand as
# non-conflicting with an explicitly reported orientation.
# =============================================================================

# External strand spellings are normalized here before the fixed schema is
# written. The harmonizer may validate the result again, but it no longer has
# to understand caller-specific orientation terminology.
#
# Examples:
#     forward / plus / 1  -> +
#     reverse / minus / -1 -> -
#     unavailable          -> .

def normalize_strand(value: str) -> str:
    """Normalize common strand spellings to ``+``, ``-`` or ``.``."""
    text = str(value or "").strip().lower()
    if text in {"+", "plus", "forward", "1"}: return "+"
    if text in {"-", "minus", "reverse", "-1"}: return "-"
    return "."


# =============================================================================
# INFER THE DELIMITER OF AN EXTERNAL TABLE
# =============================================================================
# Native caller adapters continue to use their documented native layouts. This
# helper exists for ``--format normalized`` because external data may arrive as
# either CSV or TSV.
#
# Resolution order:
#
#     .csv                -> comma
#     .tsv/.txt/.tab      -> tab
#     other extension     -> csv.Sniffer on the first 8192 bytes
#     sniffing failure    -> tab
#
# The filename rule is preferred because it is deterministic; sniffing is only
# a fallback for less conventional filenames.
# =============================================================================

# Generic external tables may be TSV or CSV. Delimiter detection belongs in
# normalization because the output written for HarmonizeAMR is always the same
# canonical TSV schema regardless of the external source format.
#
# Extension is preferred when informative; otherwise csv.Sniffer inspects the
# sample text and falls back to tab separation.

def infer_delimiter(path: Path, sample: str) -> str:
    """Infer comma or tab delimiters for generic external normalized input."""
    if path.suffix.lower() == ".csv": return ","
    if path.suffix.lower() in {".tsv", ".txt", ".tab"}: return "\t"
    try: return csv.Sniffer().sniff(sample, delimiters=",\t").delimiter
    except csv.Error: return "\t"


# =============================================================================
# READ AND CANONICALIZE A GENERIC EXTERNAL TABLE
# =============================================================================
# This reader is the entry point for user-generated normalized tables and
# hAMRonization/PHA4GE-style tables.
#
# For each file it:
#
#     1. determines comma/tab separation,
#     2. maps every header through canonical_header(),
#     3. rejects ambiguous schemas where two source columns map to the same
#        HarmonizeAMR field,
#     4. cleans ordinary missing values while preserving a literal strand "-",
#     5. skips completely empty rows,
#     6. records the original input line number for validation messages.
#
# Example ambiguity that is rejected:
#
#     gene_name    determinant
#
# Both would map to ``determinant``. Silently choosing one could change the
# biological interpretation, so the normalizer stops instead.
#
# This function performs only column-level adaptation. Biological validation
# and final FIELDS construction occur in normalize_external().
# =============================================================================

# Read a generic/hAMRonization-style table and translate its headers into the
# canonical normalized field names. This function does NOT integrate loci; it
# only prepares rows for ``normalize_external()``.
#
# Important safeguards:
#   - blank rows are ignored;
#   - two original headers mapping to the same canonical field are rejected;
#   - source values and coordinates remain row-level evidence for later checks.

def read_external_table(path: Path) -> Iterator[Dict[str, str]]:
    """Read generic/hAMRonization input and map aliases to canonical fields."""
    if not path.exists() or path.stat().st_size == 0: return
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        sample = handle.read(8192); handle.seek(0)
        reader = csv.DictReader(handle, delimiter=infer_delimiter(path, sample))
        if not reader.fieldnames: return
        names = [canonical_header(name) for name in reader.fieldnames if name]
        if len(set(names)) != len(names):
            raise SystemExit(f"{path}: two or more external headers map to the same normalized field")
        for line_number, raw in enumerate(reader, start=2):
            if not raw or not any(clean(v) for v in raw.values()): continue
            row = {}
            for name, value in raw.items():
                if name is None: continue
                key = canonical_header(name)
                row[key] = str(value or "").strip() if key == "strand" else clean(value)
            row["__input_line__"] = str(line_number)
            yield row


# =============================================================================
# CLEAN ONE COMPLETE INPUT ROW
# =============================================================================
# Convert a raw csv.DictReader row into a cleaned dictionary:
#
#     native column name -> standardized column name
#     native value       -> cleaned value
# =============================================================================

def rowdict(row: Mapping[str, object]) -> Dict[str, str]:
    """Convert one DictReader row to simplified headers and cleaned string values."""
    return {simple_header(k): clean(v) for k, v in row.items() if k is not None}


# =============================================================================
# FIND THE FIRST AVAILABLE ALTERNATIVE FIELD
# =============================================================================
# Different tool releases may describe the same information with different
# column names.
#
# Example:
#
#     first(row, "Stop", "End")
#
# means:
#     use "Stop" if it contains a value;
#     otherwise try "End".
#
# This gives the normalizer some controlled compatibility across native
# output formats without duplicating parsing logic.
# =============================================================================

def first(row: Mapping[str, str], *names: str) -> str:
    """Return the first non-empty value among alternative native column names."""
    for name in names:
        value = row.get(simple_header(name), "")
        if value:
            return value
    return ""


# =============================================================================
# READ A TAB-SEPARATED NATIVE AMR RESULT
# =============================================================================
# The file is read one row at a time.
#
# Behavior:
#     - A missing/empty result contains no records and yields nothing here.
#     - A file without usable field names also yields nothing here.
#     - Completely empty rows are ignored.
#     - Each usable row is cleaned with rowdict().
#     - The original line number is attached internally as "__input_line__".
#
# The line number is not part of the final normalized schema. It exists only so
# later validation errors can identify exactly where a problematic record came
# from.
# =============================================================================

def read_tsv(path: Path) -> Iterator[Dict[str, str]]:
    """Yield cleaned non-empty records from a tab-separated native caller result."""
    if not path.exists() or path.stat().st_size == 0:
        return
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            return
        for line_number, raw in enumerate(reader, start=2):
            if raw and any(clean(v) for v in raw.values()):
                row = rowdict(raw)
                row["__input_line__"] = str(line_number)
                yield row


# =============================================================================
# NORMALIZE VALUES THAT REPRESENT PERCENTAGES
# =============================================================================
# Tools may represent percentage-like values differently.
#
# Depending on the caller/field, a value such as:
#
#     0.98
#
# may mean:
#
#     98%
#
# When fraction_ok=True, values between 0 and 1 are therefore converted to
# percentages.
#
# The function also:
#     - removes a trailing percent sign,
#     - checks that the value is numeric,
#     - checks that the final value lies between 0 and 100,
#     - returns a compact numeric string.
#
# Invalid values cause an explicit error rather than silently entering an
# incorrect normalized result.
# =============================================================================

def percent(
    value: str,
    fraction_ok: bool = True,
    *,
    field: str = "percentage",
    context: str = "",
) -> str:
    """Normalize a percentage-like value and validate that it lies on a 0-100 scale."""
    text = clean(value).rstrip("%")
    if not text:
        return ""
    try:
        number = float(text)
    except ValueError as exc:
        raise SystemExit(f"{context}: {field} must be numeric, found {value!r}") from exc
    if fraction_ok and 0 <= number <= 1:
        number *= 100.0
    if not 0 <= number <= 100:
        raise SystemExit(f"{context}: {field} must be between 0 and 100, found {number}")
    return f"{number:.6g}"


# =============================================================================
# REPORT THE EXACT INPUT LOCATION OF A ROW
# =============================================================================
# Construct a context label such as:
#
#     sample.rgi.tsv:42
#
# This is used in validation/error messages so the problematic native input
# record can be located easily.
# =============================================================================

def row_context(args: argparse.Namespace, raw: Mapping[str, str]) -> str:
    """Return a file-and-line label for validation and error reporting."""
    return f"{args.input}:{raw.get('__input_line__', '?')}"


# =============================================================================
# VALIDATE REQUIRED FIELDS AFTER NORMALIZATION
# =============================================================================
# Once a caller-specific record has been converted, some fields are considered
# essential for downstream HarmonizeAMR processing.
#
# This helper checks the requested fields and terminates with a clear error if
# any of them are missing.
#
# This prevents incomplete records from propagating silently into later
# integration and clustering steps.
# =============================================================================

def require_fields(
    row: Mapping[str, str],
    fields: Sequence[str],
    context: str,
) -> None:
    """Require selected normalized fields to be non-empty for one output record."""
    missing = [field for field in fields if not clean(row.get(field, ""))]
    if missing:
        raise SystemExit(f"{context}: normalized row is missing: {', '.join(missing)}")


# =============================================================================
# STANDARDIZE A GENOMIC INTERVAL AND INFER ORIENTATION
# =============================================================================
# Different tools may report reverse-strand coordinates in descending order.
#
# Example:
#
#     100 -> 900    means forward orientation
#     900 -> 100    means reverse orientation
#
# HarmonizeAMR stores genomic intervals consistently as:
#
#     start = smaller coordinate
#     end   = larger coordinate
#
# The original ordering is used to infer "+" or "-" strand.
#
# If the coordinates cannot be converted to numbers, empty coordinates and an
# unknown strand "." are returned.
# =============================================================================

def interval(start: str, end: str) -> Tuple[str, str, str]:
    """Normalize two genomic coordinates to ascending order and infer orientation."""
    try:
        a, b = int(float(clean(start))), int(float(clean(end)))
    except ValueError:
        return "", "", "."
    strand = "+" if a <= b else "-"
    return str(min(a, b)), str(max(a, b)), strand


# =============================================================================
# EXTRACT COORDINATES FROM A RANGE WRITTEN AS TEXT
# =============================================================================
# Some native outputs store a genomic location in a single field, for example:
#
#     125..987
#     125-987
#
# This helper extracts both numbers and then passes them through interval() so
# start, end and inferred strand are standardized consistently.
# =============================================================================

def parse_range(value: str) -> Tuple[str, str, str]:
    """Parse a textual genomic range and return normalized coordinates and strand."""
    text = clean(value).replace(",", "")
    match = re.search(r"[<>]?(\d+)\s*(?:\.\.|-)\s*[<>]?(\d+)", text)
    if not match:
        return "", "", "."
    return interval(match.group(1), match.group(2))


# =============================================================================
# VARIANT INTERPRETATION BOUNDARY
# =============================================================================
# Mutation-symbol parsing, CARD mutation-target resolution and mutation-set
# expansion intentionally live in normalize_variants.py. This file may read
# card.json for descriptive ARO annotation, but it does not use CARD model
# metadata to construct biological variants.
# =============================================================================

# =============================================================================
# DEFINE MINIMUM EXPECTED HEADERS FOR EACH NATIVE CALLER FORMAT
# =============================================================================
# Before reading individual records, the script checks whether the input file
# has the basic columns expected from the selected AMR caller.
#
# Each tuple inside a caller definition represents a group of acceptable
# alternative column names.
#
# For example:
#
#     ("stop", "end")
#
# means that either "stop" OR "end" satisfies that requirement.
#
# This helps support modest differences between tool versions while still
# protecting against accidentally passing an unrelated TSV file to the wrong
# normalizer.
# =============================================================================

HEADER_REQUIREMENTS = {
    "amrfinder": (
        ("contig_id", "contig"), ("start",), ("stop", "end"),
        ("element_symbol", "gene_symbol"), ("method",),
    ),
    "rgi": (
        ("contig",), ("start",), ("stop", "end"),
        ("best_hit_aro", "best_hit_aro"), ("model_type",),
    ),
    "resfinder": (
        ("contig", "contig_or_depth"), ("resistance_gene", "gene"),
        ("position_in_contig", "contig_position", "start"),
    ),
    "abricate": (
        ("sequence",), ("start",), ("end",), ("gene",),
    ),
}


# =============================================================================
# VALIDATE THE SELECTED INPUT SCHEMA BEFORE NORMALIZATION
# =============================================================================
# This function performs an early structural check before individual rows are
# normalized. The check depends on the selected --format.
#
# Native caller formats
# ---------------------
# AMRFinderPlus, CARD/RGI, ResFinder and ABRicate are checked against the
# caller-specific HEADER_REQUIREMENTS above. Each requirement may contain
# alternative native column spellings, so modest version differences remain
# supported without accepting an unrelated table accidentally.
#
# Example:
#
#     ("stop", "end")
#
# means that either native column is sufficient for that requirement.
#
# External/normalized format
# --------------------------
# ``--format normalized`` first maps headers through canonical_header(). It then
# checks the minimum information needed to construct a normalized feature:
#
#     contig
#     determinant
#     start
#     end
#
# Sample and source may be provided by their columns or by --sample/--source at
# row-normalization time.
#
# If two external headers map to the same canonical field, the file is rejected
# rather than silently choosing one value.
#
# BLAST is excluded from named-header validation because its custom tabular
# format is positional rather than DictReader/header based.
#
# A valid zero-hit file with a compatible header is allowed. This distinguishes
# "no AMR calls" from "wrong file format".
# =============================================================================

# Header validation now has two responsibilities within ONE normalization
# layer: native callers are checked against caller-specific requirements, while
# ``--format normalized`` is checked as an external table that can be mapped to
# the fixed schema. No native-format detection is left for harmonize_amr.py.
#
# A valid zero-hit file with the expected header remains acceptable.

def validate_input_header(path: Path, input_format: str) -> None:
    """Fail early when the selected input schema is structurally incompatible."""

    if input_format == "blast":
        return
    if not path.is_file():
        raise SystemExit(f"Input does not exist: {path}")

    if input_format == "normalized":
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            sample = handle.read(8192)
            handle.seek(0)
            reader = csv.DictReader(handle, delimiter=infer_delimiter(path, sample))
            if not reader.fieldnames:
                raise SystemExit(f"{path}: input has no header")
            headers = [canonical_header(name) for name in reader.fieldnames if name]
        if len(set(headers)) != len(headers):
            raise SystemExit(f"{path}: two or more external headers map to the same normalized field")
        header_set = set(headers)
        missing = []
        if "contig" not in header_set: missing.append("contig")
        if "determinant" not in header_set: missing.append("determinant")
        if "start" not in header_set: missing.append("start")
        if "end" not in header_set: missing.append("end")
        if missing:
            raise SystemExit(
                f"{path}: normalized/external header is missing required field group(s): "
                + ", ".join(missing)
            )
        return

    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="	")
        if not reader.fieldnames:
            raise SystemExit(f"{path}: input has no header")
        headers = {simple_header(name) for name in reader.fieldnames if name}

    # For each required field group, confirm that at least one acceptable
    # alternative header is present.
    missing_groups = [
        "/".join(group)
        for group in HEADER_REQUIREMENTS[input_format]
        if not any(name in headers for name in group)
    ]

    # Report all missing requirements together to make debugging easier.
    if missing_groups:
        raise SystemExit(
            f"{path}: {input_format} header is missing required field group(s): "
            + ", ".join(missing_groups)
        )


# =============================================================================
# DETERMINE AND RECORD THE DATABASE VERSION
# =============================================================================
# Reproducible AMR analysis requires recording which reference database was
# used to generate a prediction.
#
# This helper supports several ways of supplying database version information:
#
# 1. --database-version
#        Use an explicit version string supplied by the workflow/user.
#
# 2. --database-version-manifest + --database-version-key
#        Read a tabular manifest, such as the output from `abricate --list`,
#        and select the requested database.
#
# 3. --database-version-file
#        Read database-version information from a text file.
#
# If none of those sources provides information, an empty string is returned.
# =============================================================================

def db_version(args: argparse.Namespace) -> str:

    # Highest priority: an explicit version supplied directly on the command
    # line.
    """Resolve database-version provenance from explicit, manifest, or file inputs."""
    if args.database_version:
        return args.database_version

    # Second option: search a database manifest for the requested database key.
    if args.database_version_manifest:
        path = Path(args.database_version_manifest)
        key = clean(args.database_version_key).casefold()

        if path.is_file() and key:
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")

                for raw in reader:
                    row = rowdict(raw)

                    # Match the requested database name case-insensitively.
                    database = first(row, "DATABASE", "database", "name").casefold()
                    if database != key:
                        continue

                    # Preserve useful version-related fields when available.
                    date = first(row, "DATE", "date", "version")
                    sequences = first(row, "SEQUENCES", "sequences")

                    parts = [f"ABRicate {key} DB"]
                    if date:
                        parts.append(date)
                    if sequences:
                        parts.append(f"{sequences} sequences")

                    return "; ".join(parts)

    # Third option: load version text from a dedicated file. Embedded newlines
    # are converted to semicolon-separated text so the TSV cell stays on one
    # physical row.
    if args.database_version_file:
        path = Path(args.database_version_file)
        if path.is_file():
            return path.read_text(
                encoding="utf-8",
                errors="replace"
            ).strip().replace("\n", "; ")

    # No database version information was available.
    return ""


# =============================================================================
# LOAD CARD ANNOTATION METADATA
# =============================================================================
# CARD/RGI reports the ARO accession and resistance mechanism directly, but the
# curated ARO description is stored in ``card.json``.  The hit normalizer uses
# that database file only for descriptive annotation enrichment.  Mutation
# target resolution and atomic variant construction remain exclusively in
# ``normalize_variants.py``.
# =============================================================================

def _card_annotation_name_key(value: object) -> str:
    """Return a conservative comparison key for CARD model/ARO names."""

    return re.sub(r"[^a-z0-9]+", "", clean(value).casefold())


def load_card_annotation_lookup(card_json: str) -> Dict[str, Dict[str, str]]:
    """Return CARD descriptive metadata indexed by ARO, model ID and exact name.

    RGI normally supplies the ARO accession, but retaining additional exact
    indexes makes description enrichment robust to version-specific RGI output
    where the model identifier or CARD name is the more reliable join field.
    """

    if not card_json:
        return {}

    path = Path(card_json).expanduser()
    if not path.is_file():
        raise SystemExit(f"CARD card.json does not exist: {path}")

    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"Could not read CARD card.json {path}: {exc}") from exc

    lookup: Dict[str, Dict[str, str]] = {}
    for top_key, model in data.items():
        if not isinstance(model, Mapping):
            continue
        aro = clean(model.get("ARO_accession", "")).removeprefix("ARO:")
        model_id = clean(model.get("model_id", ""))
        if not model_id and str(top_key).isdigit():
            model_id = str(top_key)
        info = {
            "aro_name": clean(model.get("ARO_name", "")),
            "model_name": clean(model.get("model_name", "")),
            "description": clean(model.get("ARO_description", "")),
        }
        if aro:
            lookup[f"aro:{aro}"] = info
        if model_id:
            lookup[f"model:{model_id}"] = info
        for name in (info["aro_name"], info["model_name"]):
            key = _card_annotation_name_key(name)
            if key:
                lookup.setdefault(f"name:{key}", info)
    return lookup


# =============================================================================
# READ RESFINDER DATABASE VERSION FROM THE RUN JSON
# =============================================================================
# ResFinder's standardized JSON output records metadata for every database used
# in the run.  Acquired-gene rows in the locus callset should report only the
# ResFinder database metadata, not the PointFinder or DisinFinder databases that
# may have been used in parallel for other result types.
# =============================================================================

def resfinder_database_version(json_path: str) -> str:
    """Return the ResFinder database version recorded in a ResFinder run JSON."""

    if not json_path:
        return ""
    path = Path(json_path).expanduser()
    if not path.is_file():
        raise SystemExit(f"ResFinder JSON does not exist: {path}")

    try:
        with path.open("r", encoding="utf-8") as handle:
            data = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"Could not read ResFinder JSON {path}: {exc}") from exc

    databases = data.get("databases", {})
    if not isinstance(databases, Mapping):
        return ""

    selected_name = ""
    selected: object = None
    for name, metadata in databases.items():
        if str(name).casefold().startswith("resfinder"):
            selected_name = str(name)
            selected = metadata
            break
    if selected is None:
        return ""

    if isinstance(selected, Mapping):
        for field in (
            "database_version", "version", "db_version", "release", "tag",
        ):
            value = clean(selected.get(field, ""))
            if value:
                return value if value.casefold().startswith("resfinder") else f"ResFinder {value}"

        # Some CGE result schemas encode the database release in a key/name
        # rather than in a dedicated ``version`` field.
        for field in ("key", "name", "database_name"):
            value = clean(selected.get(field, ""))
            if value and value.casefold() != "resfinder":
                return value if value.casefold().startswith("resfinder") else f"ResFinder {value}"

    elif isinstance(selected, str):
        value = clean(selected)
        if value:
            return value if value.casefold().startswith("resfinder") else f"ResFinder {value}"

    # A database key such as ``ResFinder-2.6.0`` is itself sufficient version
    # provenance when no richer metadata field is available.
    if selected_name.casefold() != "resfinder":
        return selected_name
    return ""


# =============================================================================
# PARSE MEGARES PRODUCT HIERARCHY
# =============================================================================
# ABRicate exposes MEGARes hierarchy information through PRODUCT.  MEGARes
# entries commonly follow the colon-separated structure:
#
#     type : class : mechanism : group : note
#
# Fewer trailing fields are valid.  The class and mechanism components are
# promoted to structured normalized fields for concordance and evidence output,
# while the original PRODUCT string remains available as the description.
# =============================================================================

def parse_megares_product(value: str) -> Dict[str, str]:
    """Parse MEGARes PRODUCT hierarchy into class and mechanism annotations."""

    raw = clean(value)
    if not raw:
        return {"type": "", "class": "", "mechanism": "", "group": "", "note": ""}

    parts = [part.strip().replace("_", " ") for part in raw.split(":")]
    parts.extend([""] * max(0, 5 - len(parts)))
    class_value = parts[1]
    if class_value.casefold() == "mls":
        class_value = "Macrolide; Lincosamide; Streptogramin"
    return {
        "type": parts[0],
        "class": class_value,
        "mechanism": parts[2],
        "group": parts[3],
        "note": ": ".join(part for part in parts[4:] if part),
    }


# =============================================================================
# CREATE A BLANK NORMALIZED RECORD
# =============================================================================
# Every caller-specific parser starts from the same complete output structure.
#
# All fields are initialized to empty strings, then a few general defaults are
# assigned:
#
#     sample       -> current sample identifier
#     strand       -> "." meaning unknown
#     feature_type -> "acquired_gene"
#
# The caller-specific normalizer overwrites whichever fields it can populate.
#
# This approach guarantees that every emitted row has the exact same schema.
# =============================================================================

def blank_row(sample: str) -> Dict[str, str]:
    """Create a complete empty HarmonizeAMR hit record with standard defaults."""
    row = {field: "" for field in FIELDS}
    row.update({"sample": sample, "strand": ".", "feature_type": "acquired_gene"})
    return row


# =============================================================================
# NORMALIZE GENERIC / hAMRonization-STYLE TABULAR INPUT
# =============================================================================
# Convert one already tabular external AMR callset into the exact same FIELDS
# schema produced by the native caller adapters.
#
# This is deliberately an ADAPTER, not a second harmonization engine. It does
# not perform reciprocal-overlap clustering, concordance assessment or source
# prioritization.
#
# For each external row the function:
#
#     1. obtains canonical fields from read_external_table(),
#     2. lets explicit CLI --sample/--source values override table values,
#     3. normalizes feature-type terminology,
#     4. normalizes the assembly contig and applies CARD/RGI suffix handling
#        only when the source is CARD-RGI,
#     5. standardizes start/end ordering and infers strand when possible,
#     6. validates identity/coverage as already-percent values on the 0-100
#        scale,
#     7. preserves reported coverage, database version and provenance fields,
#     8. requires the minimum fields needed by downstream integration.
#
# Example external row:
#
#     sample_id=P1, sequence_id=contig1, gene_name=erm(B), tool=ExternalAMR
#
# is emitted using canonical fields such as:
#
#     sample=P1, contig=contig1, determinant=erm(B), source=ExternalAMR
#
# The result is therefore indistinguishable at the schema boundary from a row
# produced by normalize_amrfinder(), normalize_rgi(), normalize_resfinder(),
# normalize_abricate() or normalize_blast().
# =============================================================================

# Convert generic normalized or hAMRonization/PHA4GE-style rows into the exact
# 23-column HarmonizeAMR schema. This is the replacement for the alias/adaptation
# logic that previously lived inside harmonize_amr.py.
#
# The function:
#   1. resolves header aliases;
#   2. applies an optional sample/source override;
#   3. normalizes contig, strand and feature type;
#   4. validates identity/coverage as 0-100 percentages;
#   5. preserves provenance fields;
#   6. emits only the fixed schema.
#
# It does not perform reciprocal overlap, clustering or concordance.

def normalize_external(args: argparse.Namespace) -> Iterator[Dict[str, str]]:
    """Adapt a generic or hAMRonization-style table to the fixed hit schema."""
    version = db_version(args)
    for raw in read_external_table(Path(args.input)):
        context = row_context(args, raw)
        sample = clean(args.sample) or raw.get("sample", "")
        source = clean(args.source) or raw.get("source", "")
        determinant = raw.get("determinant", "")
        feature_type = normalize_feature_type(raw.get("feature_type", "acquired_gene"))

        reported_contig = raw.get("reported_contig", "") or raw.get("contig", "")
        contig_input = raw.get("contig", "") or reported_contig
        if source.upper() == "CARD-RGI":
            contig = normalize_card_rgi_contig(contig_input, args.fix_card_contig_suffix)
        else:
            contig = normalize_assembly_contig(contig_input)

        start = end = ""
        inferred_strand = "."
        if raw.get("start", "") and raw.get("end", ""):
            start, end, inferred_strand = interval(raw["start"], raw["end"])

        strand = normalize_strand(raw.get("strand", ""))
        if strand == ".": strand = inferred_strand

        row = blank_row(sample)
        row.update({
            "contig": contig,
            "reported_contig": reported_contig,
            "start": start,
            "end": end,
            "strand": strand,
            "feature_type": feature_type,
            "source": source,
            "determinant": determinant,
            "determinant_family": raw.get("determinant_family", ""),
            "resistance_class": raw.get("resistance_class", ""),
            "resistance_mechanism": raw.get("resistance_mechanism", ""),
            "identity": percent(raw.get("identity", ""), fraction_ok=False, field="identity", context=context),
            "coverage": percent(raw.get("coverage", ""), fraction_ok=False, field="coverage", context=context),
            "reported_coverage": raw.get("reported_coverage", "") or raw.get("coverage", ""),
            "coverage_metric": raw.get("coverage_metric", "") or "reference_coverage_percent",
            "database_version": raw.get("database_version", "") or version,
            "native_method": raw.get("native_method", ""),
            "accession": raw.get("accession", ""),
            "description": raw.get("description", ""),
        })
        require_fields(row, ("sample", "contig", "start", "end", "source", "determinant"), context)
        yield row


# =============================================================================
# NORMALIZE AMRFINDERPLUS OUTPUT
# =============================================================================
# Convert AMRFinderPlus records to the common HarmonizeAMR hit schema.
#
# The adapter performs caller-level interpretation only:
#     - retain AMR and POINT records;
#     - normalize contig, interval and strand;
#     - classify POINT records as ``point_mutation``;
#     - preserve the native determinant label unchanged;
#     - retain hierarchy/class, identity, reference coverage, method,
#       accession and descriptive provenance.
#
# Mutation labels such as ``gyrA_S83F`` are deliberately not decomposed here.
# ``normalize_variants.py`` is the authoritative layer for parsing mutation
# notation and producing the structured biological variant representation.
# =============================================================================

def normalize_amrfinder(args: argparse.Namespace) -> Iterator[Dict[str, str]]:
    """Normalize AMRFinderPlus records without interpreting mutation notation."""

    # Resolve database version once for the whole input rather than recalculating
    # it for every AMRFinderPlus hit.
    version = db_version(args)

    # Process each non-empty native AMRFinderPlus result.
    for raw in read_tsv(Path(args.input)):
        context = row_context(args, raw)

        # Some AMRFinderPlus outputs can contain non-AMR element types.
        # Retain AMR and POINT records only when Type information exists.
        type_value = first(raw, "Type", "Element type")
        if type_value and type_value.upper() not in {"AMR", "POINT"}:
            continue

        subtype = first(raw, "Subtype", "Element subtype")
        method = first(raw, "Method")
        determinant = first(raw, "Element symbol", "Gene symbol")
        reported_contig = first(raw, "Contig id", "Contig")
        contig = normalize_assembly_contig(reported_contig)
        start, end, inferred_strand = interval(
            first(raw, "Start"),
            first(raw, "Stop", "End"),
        )
        strand = first(raw, "Strand") or inferred_strand

        # Caller classification belongs here; parsing gyrA_S83F into biological
        # variant fields belongs in normalize_variants.py.
        is_point = (
            subtype.upper().startswith("POINT")
            or method.upper().startswith("POINT")
            or type_value.upper() == "POINT"
        )

        row = blank_row(args.sample)

        # Populate all information that AMRFinderPlus can provide.
        row.update({
            "contig": contig,
            "reported_contig": reported_contig,
            "start": start,
            "end": end,
            "strand": strand if strand in {"+", "-"} else ".",
            "feature_type": "variant" if is_point else "acquired_gene",
            "source": args.source or "AMRFinderPlus",
            "determinant": determinant,
            "determinant_family": first(raw, "Hierarchy node"),
            "resistance_class": first(raw, "Class") or first(raw, "Subclass"),
            "resistance_mechanism": "",

            # AMRFinderPlus reports these values directly as percentages, so
            # fraction_ok=False prevents a native value such as 1 from being
            # interpreted as 100%.
            "identity": percent(
                first(raw, "% Identity to reference", "% Identity to reference sequence"),
                fraction_ok=False,
                field="identity",
                context=context,
            ),
            "coverage": percent(
                first(raw, "% Coverage of reference", "% Coverage of reference sequence"),
                fraction_ok=False,
                field="coverage",
                context=context,
            ),

            # Preserve the caller's original coverage representation separately
            # from the standardized numeric coverage field.
            "reported_coverage": first(
                raw, "% Coverage of reference", "% Coverage of reference sequence"
            ),
            "coverage_metric": "reference_coverage_percent",

            # Reproducibility/provenance fields.
            "database_version": version,
            "native_method": method,
            "accession": first(
                raw, "Accession of closest sequence", "Closest reference accession"
            ),
            "description": first(
                raw,
                "Sequence name",
                "Name of closest sequence",
                "Element name",
                "Closest reference name",
            ),
        })

        # These fields are essential for downstream locus-level processing.
        require_fields(
            row,
            ("sample", "contig", "start", "end", "source", "determinant"),
            context,
        )
        yield row


# =============================================================================
# NORMALIZE CARD/RGI OUTPUT
# =============================================================================
# Convert CARD/RGI records to the common HarmonizeAMR hit schema while
# preserving native CARD evidence for later variant interpretation.
#
# CARD model routing:
#     protein homolog/presence models   -> acquired_gene
#     protein variant models            -> mutation_set
#     rRNA variant models               -> mutation_set
#     protein overexpression models     -> mutation_set
#
# The mutation-oriented categories are intentionally not expanded in this
# script. Their target gene and observed mutation notation are resolved by
# ``normalize_variants.py`` using CARD ``card.json`` metadata together with the
# native RGI evidence retained here.
#
# ``SNPs_in_Best_Hit_ARO`` is appended to the determinant label when present so
# the variant layer can recover the observed sample mutation. The Description
# field is instead populated from CARD's curated ARO description, while the
# native resistance mechanism is stored separately. A mutation-oriented model
# with no observed SNP remains identifiable as such, but the variant layer will
# not manufacture an atomic mutation from the CARD model definition.
#
# CARD/RGI's ``Percentage Length of Reference Sequence`` is preserved as a
# caller-specific reported metric because it may exceed 100 and is therefore
# not treated as conventional reference-alignment coverage.
# =============================================================================

def normalize_rgi(args: argparse.Namespace) -> Iterator[Dict[str, str]]:
    """Normalize CARD/RGI records while deferring mutation interpretation."""

    version = db_version(args)
    card_annotations = load_card_annotation_lookup(args.card_json)

    for raw in read_tsv(Path(args.input)):
        context = row_context(args, raw)
        reported_contig = first(raw, "Contig")
        contig = normalize_card_rgi_contig(
            reported_contig, args.fix_card_contig_suffix
        )
        start, end, inferred_strand = interval(
            first(raw, "Start"),
            first(raw, "Stop", "End"),
        )
        strand = first(raw, "Orientation", "Strand") or inferred_strand

        # Retain native CARD-specific evidence.
        reported_cov = first(
            raw,
            "Percentage Length of Reference Sequence",
            "Percentage Length of Reference Sequence (%)",
        )
        model_type = first(raw, "Model Type", "Model_type")
        model_type_key = model_type.casefold()
        snps = first(raw, "SNPs_in_Best_Hit_ARO", "SNPs in Best Hit ARO")
        best_hit = first(raw, "Best_Hit_ARO", "Best Hit ARO")
        family = first(raw, "AMR Gene Family")
        aro = first(raw, "ARO").removeprefix("ARO:")
        model_id = first(raw, "Model_ID", "Model ID", "Model_id")
        card_info = (
            card_annotations.get(f"aro:{aro}", {})
            or card_annotations.get(f"model:{model_id}", {})
            or card_annotations.get(
                f"name:{_card_annotation_name_key(best_hit)}", {}
            )
        )
        aro_description = clean(card_info.get("description", ""))
        resistance_mechanism = first(raw, "Resistance Mechanism")

        # Variant and regulatory-overexpression models belong to the variant
        # branch. Their biological target and mutation notation are resolved
        # later by normalize_variants.py.
        mutation_oriented = (
            "variant" in model_type_key
            or "overexpression" in model_type_key
        )
        feature_type = "variant" if mutation_oriented else "acquired_gene"

        determinant = best_hit
        if mutation_oriented and snps:
            determinant = f"{best_hit} [{snps}]"

        method = "; ".join(
            value
            for value in [first(raw, "Cut_Off", "Cut Off"), model_type]
            if value
        )

        row = blank_row(args.sample)
        row.update({
            "contig": contig,
            "reported_contig": reported_contig,
            "start": start,
            "end": end,
            "strand": strand if strand in {"+", "-"} else ".",
            "feature_type": feature_type,
            "source": args.source or "CARD-RGI",
            "determinant": determinant,
            "determinant_family": family,
            "resistance_class": first(raw, "Drug Class"),
            "resistance_mechanism": resistance_mechanism,
            "identity": percent(
                first(raw, "Best_Identities", "Best Identities"),
                fraction_ok=False,
                field="identity",
                context=context,
            ),
            # CARD's Percentage Length of Reference Sequence may exceed 100 and
            # is therefore preserved rather than relabelled as standard coverage.
            "coverage": "",
            "reported_coverage": reported_cov,
            "coverage_metric": "percentage_length_of_reference_sequence",
            "database_version": version,
            "native_method": method,
            # Prefix the accession explicitly so the identifier namespace is
            # clear in evidence tables and downstream exports.
            "accession": f"ARO:{aro}" if aro else "",
            # CARD's curated ARO description is descriptive annotation. The
            # resistance mechanism is kept in its own structured field above.
            "description": aro_description or first(raw, "Note"),
        })

        require_fields(
            row,
            ("sample", "contig", "start", "end", "source", "determinant"),
            context,
        )
        yield row


# =============================================================================
# NORMALIZE RESFINDER OUTPUT
# =============================================================================
# Convert ResFinder gene predictions into the common HarmonizeAMR schema.
#
# Main tasks:
#
#     - identify the reported contig,
#     - parse genomic coordinates from combined range fields when available,
#     - fall back to separate Start/End fields when necessary,
#     - preserve the native contig string separately from the normalized contig,
#     - normalize identity and coverage,
#     - retain resistance phenotype and accession information.
#
# IMPORTANT FAMILY DECISION:
#
# The native ResFinder interval table does not provide a dedicated standardized
# AMR gene-family annotation. Therefore:
#
#     determinant_family = ""
#
# The determinant itself is NOT copied into the family field, because that
# would incorrectly convert a gene-level observation into family-level
# evidence.
# =============================================================================

def normalize_resfinder(args: argparse.Namespace) -> Iterator[Dict[str, str]]:

    # Prefer the database metadata recorded by this exact ResFinder run. The
    # older combined version file remains a fallback for standalone use.
    """Normalize ResFinder acquired-gene predictions to the fixed hit schema."""
    version = resfinder_database_version(args.resfinder_json) or db_version(args)

    # Normalize each non-empty ResFinder result.
    for raw in read_tsv(Path(args.input)):
        context = row_context(args, raw)

        # ResFinder versions may use either "Contig" or "Contig or Depth".
        contig = first(raw, "Contig", "Contig or Depth")

        # Prefer a combined native coordinate field such as "125..987".
        start, end, _ = parse_range(
            first(raw, "Position in contig", "Contig position")
        )

        # If no parseable combined range was available, fall back to separate
        # Start and End/Stop columns.
        if not start:
            start, end, _ = interval(
                first(raw, "Start"),
                first(raw, "End", "Stop")
            )

        # ResFinder strand information is used only when explicitly reported as
        # "+" or "-". Otherwise strand remains unknown.
        reported_strand = first(raw, "Strand", "Orientation")
        strand = reported_strand if reported_strand in {"+", "-"} else "."

        # Retrieve the reported resistance determinant.
        determinant = first(raw, "Resistance gene", "Gene")

        # Start with the common HarmonizeAMR record structure.
        row = blank_row(args.sample)

        row.update({
            # "Contig or Depth" can potentially contain extra text after the
            # first whitespace. The normalized contig uses the first token,
            # while reported_contig preserves the complete native value.
            "contig": normalize_assembly_contig(contig),
            "reported_contig": contig,

            "start": start,
            "end": end,
            "strand": strand,
            "source": args.source or "ResFinder",
            "determinant": determinant,

            # The native ResFinder interval table does not provide a gene-family
            # field. Do not relabel the determinant as family evidence.
            "determinant_family": "",

            # Preserve phenotype/resistance description as resistance class-like
            # information because that is what the native table provides.
            "resistance_class": first(raw, "Phenotype", "Resistance"),
            "resistance_mechanism": "",

            # ResFinder values may be represented as fractions or percentages,
            # therefore fraction_ok uses its default True.
            "identity": percent(
                first(raw, "Identity", "%Identity"),
                field="identity",
                context=context,
            ),
            "coverage": percent(
                first(raw, "Coverage", "%Coverage"),
                field="coverage",
                context=context,
            ),

            # Preserve the native coverage value in addition to standardized
            # coverage.
            "reported_coverage": first(raw, "Coverage", "%Coverage"),
            "coverage_metric": "reference_coverage_percent",

            # Provenance fields.
            "database_version": version,
            "native_method": "ResFinder",
            "accession": first(
                raw,
                "Accession no.",
                "Accession no",
                "Accession"
            ),
            "description": first(raw, "Phenotype", "Resistance"),
        })

        # Verify the minimum fields required downstream.
        require_fields(
            row,
            ("sample", "contig", "start", "end", "source", "determinant"),
            context
        )

        yield row


# =============================================================================
# NORMALIZE ABRICATE OUTPUT
# =============================================================================
# Convert ABRicate hits into the common HarmonizeAMR schema.
#
# ABRicate can query several databases, so the database name is retained in the
# source label. For example:
#
#     ABRicate-CARD
#     ABRicate-RESFINDER
#
# The normalizer retains:
#
#     - genomic coordinates and strand
#     - determinant/gene
#     - resistance annotation
#     - percent identity
#     - percent coverage
#     - accession
#     - product description
#     - database provenance
#
# ABRicate does not supply a standardized gene-family annotation, so the
# determinant is NOT automatically reused as determinant_family.
# =============================================================================

def normalize_abricate(args: argparse.Namespace) -> Iterator[Dict[str, str]]:

    # Resolve database provenance once.
    """Normalize ABRicate database hits to the fixed HarmonizeAMR hit schema."""
    version = db_version(args)

    # Normalize each ABRicate hit.
    for raw in read_tsv(Path(args.input)):
        context = row_context(args, raw)

        # Prefer the database name reported inside the ABRicate table. A
        # workflow-supplied label is used only when the native table lacks it.
        database = first(raw, "DATABASE") or args.database_label or "unknown"

        # ABRicate uses SEQUENCE for the queried contig.
        contig = first(raw, "SEQUENCE")

        # Standardize coordinates and infer strand from coordinate order.
        start, end, inferred_strand = interval(
            first(raw, "START"),
            first(raw, "END")
        )

        # Prefer an explicitly reported strand when available.
        strand = first(raw, "STRAND") or inferred_strand

        # ABRicate reports the AMR determinant in GENE.
        determinant = first(raw, "GENE")
        product = first(raw, "PRODUCT")
        megares = parse_megares_product(product) if database.casefold() == "megares" else {}
        native_resistance = first(raw, "RESISTANCE")
        resistance_class = (
            clean(megares.get("class", "")) or native_resistance
            if database.casefold() == "megares"
            else native_resistance
        )
        resistance_mechanism = clean(megares.get("mechanism", ""))

        # Populate the common HarmonizeAMR record.
        row = blank_row(args.sample)
        row.update({
            "contig": normalize_assembly_contig(contig),
            "reported_contig": contig,
            "start": start,
            "end": end,
            "strand": strand if strand in {"+", "-"} else ".",

            # Include the queried ABRicate database in the source name unless
            # the workflow explicitly overrides the source.
            "source": args.source or f"ABRicate-{database.upper()}",

            "determinant": determinant,

            # ABRicate does not provide a standardized AMR-family field.
            "determinant_family": "",

            "resistance_class": resistance_class,
            "resistance_mechanism": resistance_mechanism,

            # ABRicate %IDENTITY and %COVERAGE are already percentages.
            "identity": percent(
                first(raw, "%IDENTITY", "percent_identity"),
                fraction_ok=False,
                field="identity",
                context=context,
            ),
            "coverage": percent(
                first(raw, "%COVERAGE", "percent_coverage"),
                fraction_ok=False,
                field="coverage",
                context=context,
            ),

            "reported_coverage": first(
                raw,
                "%COVERAGE",
                "percent_coverage"
            ),
            "coverage_metric": "reference_coverage_percent",

            # Provenance fields.
            "database_version": version,
            "native_method": database,
            "accession": first(raw, "ACCESSION"),
            "description": product,
        })

        # Confirm that the core genomic AMR record is complete.
        require_fields(
            row,
            ("sample", "contig", "start", "end", "source", "determinant"),
            context
        )

        yield row


# =============================================================================
# NORMALIZE CUSTOM TABULAR BLAST OUTPUT
# =============================================================================
# Convert a predefined custom BLAST table into the common HarmonizeAMR schema.
#
# Unlike the other supported inputs, this custom BLAST format is positional and
# is expected to contain at least 12 tab-separated columns:
#
#     qseqid
#     sseqid
#     qstart
#     qend
#     sstart
#     send
#     pident
#     length
#     slen
#     evalue
#     bitscore
#     stitle
#
# Reference coverage is calculated as:
#
#              aligned length
#     ------------------------------- x 100
#          reference sequence length
#
# The BLAST subject identifier is retained as determinant/accession.
#
# A BLAST sequence identifier is NOT automatically interpreted as a curated AMR
# gene family, so determinant_family remains empty.
# =============================================================================

def normalize_blast(args: argparse.Namespace) -> Iterator[Dict[str, str]]:

    # Resolve database version/provenance if supplied.
    """Normalize the supported positional BLAST table and calculate reference coverage."""
    version = db_version(args)

    # BLAST output may legitimately be empty if no hits were found.
    path = Path(args.input)
    if not path.exists() or path.stat().st_size == 0:
        return

    # Read raw tab-separated rows without a header.
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")

        for line_number, cols in enumerate(reader, start=1):

            # The custom format requires at least the 12 fields described above.
            if len(cols) < 12:
                raise SystemExit(
                    f"{path}:{line_number}: custom BLAST row has "
                    f"{len(cols)} columns; expected at least 12"
                )

            # Unpack the first 12 columns in their defined order.
            (
                qseqid,
                sseqid,
                qstart,
                qend,
                sstart,
                send,
                pident,
                length,
                slen,
                evalue,
                bitscore,
                stitle
            ) = cols[:12]

            # BLAST query coordinates define where the reference matched the
            # assembly/contig.
            start, end, strand = interval(qstart, qend)
            # The reference can align to either strand of the assembly even
            # when BLAST reports ascending query coordinates. Use the relative
            # query/subject directions, not the query direction alone.
            try:
                q_direction = int(qend) - int(qstart)
                s_direction = int(send) - int(sstart)
            except ValueError as exc:
                raise SystemExit(f"{path}:{line_number}: invalid BLAST subject/query coordinates") from exc
            strand = "+" if q_direction * s_direction >= 0 else "-"

            # Calculate percent reference coverage from alignment length and
            # subject/reference length.
            try:
                cov = 100.0 * float(length) / float(slen)
            except (ValueError, ZeroDivisionError):
                cov = None

            # Populate the common HarmonizeAMR schema.
            row = blank_row(args.sample)
            row.update({
                "contig": normalize_assembly_contig(qseqid),
                "reported_contig": qseqid,
                "start": start,
                "end": end,
                "strand": strand,
                "source": args.source or "CustomBLAST",
                "determinant": sseqid,

                # A sequence identifier is not automatically a curated family
                # assignment.
                "determinant_family": "",
                "resistance_mechanism": "",

                "identity": percent(
                    pident,
                    fraction_ok=False,
                    field="identity",
                    context=f"{path}:{line_number}",
                ),

                # Standardized coverage is retained only when it is a valid
                # percentage between 0 and 100.
                "coverage": (
                    f"{cov:.6g}"
                    if cov is not None and 0 <= cov <= 100
                    else ""
                ),

                # Keep the calculated value even when it lies outside the
                # standard percentage range so the native/calculated evidence
                # is not silently discarded.
                "reported_coverage": (
                    f"{cov:.6g}"
                    if cov is not None
                    else ""
                ),

                "coverage_metric": "reference_coverage_percent",
                "database_version": version,

                # Preserve important BLAST evidence/provenance.
                "native_method": (
                    f"blastn evalue={evalue} bitscore={bitscore}"
                ),
                "accession": sseqid,
                "description": stitle,
            })

            # Confirm the basic genomic AMR feature is usable downstream.
            require_fields(
                row,
                ("sample", "contig", "start", "end", "source", "determinant"),
                f"{path}:{line_number}",
            )

            yield row


# =============================================================================
# WRITE ONE NORMALIZED TSV SAFELY
# =============================================================================
# All normalized rows are written using exactly the shared FIELDS schema.
#
# Important design choices:
#
# 1. The header is ALWAYS written, even when zero AMR hits are present.
#    Therefore a valid zero-hit result remains a structurally valid normalized
#    table.
#
# 2. The output is first written to a temporary file in the destination
#    directory.
#
# 3. Only after writing succeeds is the temporary file atomically replaced into
#    the final output path using os.replace().
#
# This minimizes the risk that a failed process leaves behind a partially
# written file that a workflow could mistake for a valid result.
#
# The function returns the number of normalized data rows written.
# =============================================================================

def write_rows(path: Path, rows: Iterable[Mapping[str, str]]) -> int:
    """Write one normalized TSV and always retain the schema header."""

    # Ensure the destination directory exists.
    path.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    temporary: Path | None = None

    try:
        # Create a temporary file in the same directory as the final output.
        with tempfile.NamedTemporaryFile(
            "w",
            encoding="utf-8",
            newline="",
            dir=path.parent,
            delete=False
        ) as handle:
            temporary = Path(handle.name)

            # Ignore unexpected internal keys such as "__input_line__" and write
            # only the defined HarmonizeAMR schema.
            writer = csv.DictWriter(
                handle,
                fieldnames=FIELDS,
                delimiter="\t",
                extrasaction="ignore"
            )

            # Always write the schema header.
            writer.writeheader()

            # Write each normalized row in the exact defined field order.
            for row in rows:
                writer.writerow({
                    field: row.get(field, "")
                    for field in FIELDS
                })
                count += 1

        # Atomically move the completed temporary file into the requested final
        # output path.
        os.replace(temporary, path)

    except BaseException:
        # If anything fails before replacement, remove the unfinished temporary
        # file and re-raise the original error.
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        raise

    return count


# =============================================================================
# MERGE ALREADY-NORMALIZED TSV FILES
# =============================================================================
# This function concatenates several per-sample/per-source normalized tables
# into one larger callset.
#
# Before merging, every input table must have EXACTLY the expected FIELDS
# header in the expected order.
#
# This strict validation prevents incompatible or older normalized schemas from
# being silently combined.
#
# Like write_rows(), merging uses a temporary file followed by atomic
# replacement to reduce the chance of leaving a partial final output.
# =============================================================================

def merge_normalized(output: Path, inputs: Sequence[str]) -> int:
    """Concatenate normalized per-sample tables with strict header validation."""

    # Ensure the destination directory exists.
    output.parent.mkdir(parents=True, exist_ok=True)

    count = 0
    temporary: Path | None = None

    try:
        # Create the merged table in a temporary file first.
        with tempfile.NamedTemporaryFile(
            "w",
            encoding="utf-8",
            newline="",
            dir=output.parent,
            delete=False
        ) as handle:
            temporary = Path(handle.name)

            # The merged output uses exactly the same normalized schema.
            writer = csv.DictWriter(
                handle,
                fieldnames=FIELDS,
                delimiter="\t"
            )
            writer.writeheader()

            # Process each already-normalized input.
            for name in inputs:
                path = Path(name)

                # A requested merge input must exist.
                if not path.is_file():
                    raise SystemExit(
                        f"Normalized input does not exist: {path}"
                    )

                # Read the normalized table and verify its schema.
                with path.open(
                    "r",
                    encoding="utf-8-sig",
                    newline=""
                ) as source:
                    reader = csv.DictReader(source, delimiter="\t")

                    # Require an exact schema match, including field order.
                    if reader.fieldnames != FIELDS:
                        raise SystemExit(
                            f"Unexpected normalized header in {path}: "
                            f"{reader.fieldnames}"
                        )

                    # Append all normalized records to the merged table.
                    for row in reader:
                        writer.writerow({
                            field: row.get(field, "")
                            for field in FIELDS
                        })
                        count += 1

        # Publish the completed file atomically.
        os.replace(temporary, output)

    except BaseException:
        # Remove an unfinished temporary file if the merge fails.
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        raise

    return count


# =============================================================================
# DEFINE THE COMMAND-LINE INTERFACE
# =============================================================================
# The command line supports two operations.
#
# 1. Normalization
# ----------------
# Native caller results or generic external tables are adapted to the fixed
# HarmonizeAMR hit schema. Native caller formats require ``--sample``; external
# normalized tables may supply sample/source columns directly and can be
# overridden with ``--sample`` or ``--source``.
#
# 2. Merge
# --------
# ``--merge`` concatenates already-normalized tables after requiring an exact
# schema match. Merge mode does not reinterpret any biological fields.
#
# ``--card-json`` is used here only to enrich CARD locus annotations with the
# curated ARO description. Mutation-target resolution remains in
# ``normalize_variants.py``. ``--resfinder-json`` allows acquired-gene rows to
# carry the ResFinder database version recorded by the run itself.
# =============================================================================

def build_parser() -> argparse.ArgumentParser:

    # Use the module docstring as the CLI description.
    """Construct the command-line interface for normalization and merge operations."""
    parser = argparse.ArgumentParser(description=__doc__)

    # Report the normalizer version and exit.
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {NORMALIZER_VERSION}"
    )

    # Select either one native caller adapter or the generic external-table
    # adapter. "normalized" here means "normalize an external table into the
    # exact HarmonizeAMR schema"; it is not the downstream integration step.
    parser.add_argument(
        "--format",
        choices=["amrfinder", "rgi", "resfinder", "abricate", "blast", "normalized"]
    )

    # Basic normalization inputs.
    parser.add_argument(
        "--sample",
        help="Sample ID for native caller input; optional override for --format normalized",
    )
    parser.add_argument("--input")

    # Merge mode accepts one or more already-normalized TSVs.
    parser.add_argument(
        "--merge",
        nargs="+",
        metavar="TSV",
        help=(
            "Merge already-normalized per-sample TSVs into one cohort callset"
        ),
    )

    # Output is required in both normalization mode and merge mode.
    parser.add_argument("--output", required=True)

    # Optional source and database metadata.
    parser.add_argument(
        "--source",
        help="Override normalized source label"
    )
    parser.add_argument(
        "--database-label",
        help="Database label when absent from the raw table"
    )
    parser.add_argument(
        "--card-json",
        default="",
        help="CARD card.json used only for curated ARO descriptions in RGI hit normalization",
    )
    parser.add_argument(
        "--resfinder-json",
        default="",
        help="Per-sample ResFinder JSON used to record the acquired ResFinder database version",
    )
    parser.add_argument(
        "--fix-card-contig-suffix",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Strip terminal _<number> from CARD-RGI contig IDs during normalization",
    )
    parser.add_argument(
        "--database-version",
        default=""
    )
    parser.add_argument(
        "--database-version-file"
    )
    parser.add_argument(
        "--database-version-manifest",
        help=(
            "TSV database manifest, e.g. output of abricate --list"
        )
    )
    parser.add_argument(
        "--database-version-key",
        default="",
        help="Database key to select from --database-version-manifest"
    )

    return parser


# =============================================================================
# MAIN PROGRAM CONTROL FLOW
# =============================================================================
# The dispatcher enforces one contract: every normalization path writes the
# exact ``FIELDS`` schema, while merge mode accepts only that same schema.
#
# Normalization mode:
#     1. validate required command-line arguments;
#     2. validate the selected input structure;
#     3. dispatch to the matching caller/external adapter;
#     4. stream normalized records through the atomic writer; and
#     5. report a compact row-count summary to stderr.
#
# Merge mode:
#     1. reject native-format arguments;
#     2. validate every input header exactly;
#     3. concatenate normalized rows atomically; and
#     4. report the number of merged rows.
# =============================================================================

def main() -> int:

    # Build the CLI definition and parse the user's command-line arguments.
    """Validate arguments, dispatch normalization or merge mode, and write final output."""
    parser = build_parser()
    args = parser.parse_args()

    # -------------------------------------------------------------------------
    # MERGE MODE
    # -------------------------------------------------------------------------
    if args.merge:

        # Merge mode operates only on already-normalized files, so native-format
        # normalization arguments are not meaningful here.
        if args.format or args.sample or args.input:
            parser.error(
                "--merge cannot be combined with --format, --sample or --input"
            )

        # Perform the strict-schema merge.
        count = merge_normalized(
            Path(args.output),
            args.merge
        )

        # Write a compact workflow-friendly summary to stderr.
        print(
            (
                f"merged_rows={count}\t"
                f"inputs={len(args.merge)}\t"
                f"output={args.output}"
            ),
            file=sys.stderr,
        )

        # Zero indicates successful program completion.
        return 0

    # -------------------------------------------------------------------------
    # NORMALIZATION MODE
    # -------------------------------------------------------------------------

    # All modes require --format and --input. Native caller formats additionally
    # require --sample; generic normalized input can carry its own sample field.
    missing = [name for name in ("format", "input") if not getattr(args, name)]
    if args.format != "normalized" and not args.sample:
        missing.append("sample")
    if missing:
        parser.error("normalization requires " + ", ".join(f"--{name}" for name in missing))

    # Verify that the supplied file structurally resembles the selected caller
    # format before trying to interpret its records.
    validate_input_header(
        Path(args.input),
        args.format
    )

    # Map each input-format name directly to its corresponding normalization
    # generator.
    functions = {
        "amrfinder": normalize_amrfinder,
        "rgi": normalize_rgi,
        "resfinder": normalize_resfinder,
        "abricate": normalize_abricate,
        "blast": normalize_blast,
        "normalized": normalize_external,
    }

    # Run the selected normalizer and stream its standardized rows into the
    # output writer.
    count = write_rows(
        Path(args.output),
        functions[args.format](args)
    )

    # Emit a compact summary that can also be captured by a workflow log.
    print(
        (
            f"normalized_rows={count}\t"
            f"format={args.format}\t"
            f"sample={args.sample}"
        ),
        file=sys.stderr
    )

    # Successful completion.
    return 0


# =============================================================================
# START THE PROGRAM WHEN THIS FILE IS EXECUTED DIRECTLY
# =============================================================================
# Python sets __name__ to "__main__" when this file is run as a script.
#
# Calling main() inside SystemExit:
#
#     - executes the command-line workflow,
#     - passes main()'s return code back to the operating system.
#
# If this file were imported as a Python module instead, this block would not
# execute automatically.
# =============================================================================

if __name__ == "__main__":
    raise SystemExit(main())
