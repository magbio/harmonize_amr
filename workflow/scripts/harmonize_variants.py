#!/usr/bin/env python3
"""Sequence-variant integration branch for HarmonizeAMR.

Responsibilities
----------------
* read caller-independent atomic variant evidence and variant rules;
* harmonize variants by structured biological identity;
* resolve genomic occurrences and multi-copy ambiguity;
* evaluate normalized phenotype/combination rules;
* build integrated-variant and variant-evidence rows.

No figure/display-class transformation is performed here. Source class text
written to integrated/evidence tables is preserved exactly as normalized.
"""

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, MutableMapping, Optional, Sequence, Tuple

from harmonize_amr_common import (
    ANNOTATION_CONSISTENT_CLASS, ANNOTATION_CONSISTENT_VARIANT,
    ANNOTATION_INSUFFICIENT, ANNOTATION_NOT_ASSESSABLE,
    ANNOTATION_VARIABLE, IntegrationError,
    clean_text, normalize_label, normalize_strand, ordered_unique,
    parse_percentage, resistance_class_key, source_rank,
)

VARIANT_FIELDS = [
    "sample", "source", "source_variant_id",
    "contig", "genomic_start", "genomic_end", "strand",
    "gene", "reference_region", "reported_variant", "canonical_variant",
    "variant_type", "variant_region", "coordinate_system",
    "variant_start", "variant_end", "ref", "alt",
    "ref_nt", "alt_nt", "ref_codon", "alt_codon", "codon_change",
    "ref_aa", "alt_aa",
    "resistance_class", "reported_phenotype",
    "identity", "coverage", "reported_coverage", "coverage_metric", "native_method",
    "reference_accession", "database_species", "database_version",
    "mechanism", "notes",
    "parent_model_id", "parent_model_label", "parent_variant_set",
    "parent_variant_set_semantics",
    "source_input_file", "source_input_line", "description",
]

VARIANT_RULE_FIELDS = [
    "rule_id", "rule_source", "sample", "species", "species_db_key",
    "trigger_gene", "trigger_variant_type", "trigger_variant_region",
    "trigger_coordinate_system", "trigger_start", "trigger_end",
    "trigger_ref", "trigger_alt_set_json",
    "phenotype", "resistance_class", "required_mutation_raw",
    "required_groups_json", "condition_status", "mechanism", "notes",
    "min_abundance_percent", "source_file", "source_line",
]

@dataclass(frozen=True)
class VariantEvidence:
    """One caller-specific observation of one atomic biological variant."""

    sample: str
    source: str
    source_variant_id: str
    contig: str
    genomic_start: Optional[int]
    genomic_end: Optional[int]
    strand: str
    gene: str
    reference_region: str
    reported_variant: str
    canonical_variant: str
    variant_type: str
    variant_region: str
    coordinate_system: str
    variant_start: Optional[int]
    variant_end: Optional[int]
    ref: str
    alt: str
    ref_nt: str
    alt_nt: str
    ref_codon: str
    alt_codon: str
    codon_change: str
    ref_aa: str
    alt_aa: str
    resistance_class: str
    reported_phenotype: str
    identity: Optional[float]
    coverage: Optional[float]
    reported_coverage: str
    coverage_metric: str
    native_method: str
    reference_accession: str
    database_species: str
    database_version: str
    mechanism: str
    notes: str
    parent_model_id: str
    parent_model_label: str
    parent_variant_set: str
    parent_variant_set_semantics: str
    source_input_file: str
    source_input_line: str
    description: str

    @property
    def has_resolved_occurrence(self) -> bool:
        """Return whether this observation has a contig and both genomic target coordinates.

        Biological variant identity can be known even when the exact genomic copy
        is unresolved. This property separates those two concepts during multi-copy
        occurrence integration.
        """
        return bool(self.contig and self.genomic_start is not None and self.genomic_end is not None)

@dataclass(frozen=True)
class VariantRule:
    """One per-sample caller-independent genotype-to-phenotype rule."""

    rule_id: str
    rule_source: str
    sample: str
    phenotype: str
    resistance_class: str
    trigger_gene: str
    trigger_variant_type: str
    trigger_variant_region: str
    trigger_coordinate_system: str
    trigger_start: Optional[int]
    trigger_end: Optional[int]
    trigger_ref: str
    trigger_alts: Tuple[str, ...]
    required_groups: Tuple[Tuple[Mapping[str, object], ...], ...]
    required_mutation_raw: str
    condition_status: str
    mechanism: str
    notes: str

# =============================================================================
# PARSE AN OPTIONAL SIGNED INTEGER USED FOR BIOLOGICAL/REFERENCE POSITIONS
# =============================================================================
# Purpose:
#     Parse an optional signed integer used for biological/reference positions.
#
#     Variant biological coordinates may legitimately be negative (for example
#     promoter-relative positions), so this parser accepts signed integers
#     unlike genomic interval coordinate parsing.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     Optional[int].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def parse_optional_int(value: object) -> Optional[int]:
    """Parse an optional signed integer used for biological/reference positions."""

    text = clean_text(value)
    if not text:
        return None
    try:
        return int(text)
    except ValueError as exc:
        raise IntegrationError(f"Variant coordinate must be an integer, found {text!r}") from exc

# =============================================================================
# READ NORMALIZED VARIANTS; IGNORE RETIRED METADATA IN ARCHIVED TABLES
# =============================================================================
# Purpose:
#     Read normalized variants; ignore retired metadata in archived tables.
#
#     Reference identity fields remain required for biological/rule matching.
#     Retired protein-change, frameshift-detail and citation columns are
#     ignored.
#
#     Formal boundary from normalize_variants.py into variant integration. It
#     validates the normalized atomic-variant schema and constructs immutable
#     VariantEvidence objects.
#
# Inputs:
#     path (Optional[Path]): filesystem path operated on by the function.
#
# Returns:
#     List[VariantEvidence].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def read_variant_evidence(path: Optional[Path]) -> List[VariantEvidence]:
    """Read normalized variants; ignore retired metadata in archived tables.

    Reference identity fields remain required for biological/rule matching.
    Retired protein-change, frameshift-detail and citation columns are ignored.
    """

    if path is None:
        return []
    if not path.is_file():
        raise IntegrationError(f"Normalized variant table does not exist: {path}")
    rows: List[VariantEvidence] = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        legacy_metadata = {"protein_change", "frameshift_first_alt", "frameshift_stop_distance", "pmid"}
        if [field for field in fields if field not in legacy_metadata] != VARIANT_FIELDS:
            raise IntegrationError(
                f"{path}: expected exact variant schema from normalize_variants.py; "
                f"found {reader.fieldnames!r}"
            )
        for line_no, row in enumerate(reader, start=2):
            context = f"{path}:{line_no}"
            sample = clean_text(row.get("sample"))
            source = clean_text(row.get("source"))
            canonical = clean_text(row.get("canonical_variant"))
            reported = clean_text(row.get("reported_variant"))
            if not sample or not source or not (canonical or reported):
                raise IntegrationError(
                    f"{context}: variant rows require sample, source and canonical/reported variant"
                )
            rows.append(VariantEvidence(
                sample=sample,
                source=source,
                source_variant_id=clean_text(row.get("source_variant_id")) or f"VRAW-{len(rows)+1:08d}",
                contig=clean_text(row.get("contig")),
                genomic_start=parse_optional_int(row.get("genomic_start")),
                genomic_end=parse_optional_int(row.get("genomic_end")),
                strand=normalize_strand(str(row.get("strand") or "")),
                gene=clean_text(row.get("gene")),
                reference_region=clean_text(row.get("reference_region")),
                reported_variant=reported,
                canonical_variant=canonical or reported,
                variant_type=clean_text(row.get("variant_type")) or "complex_unresolved",
                variant_region=clean_text(row.get("variant_region")),
                coordinate_system=clean_text(row.get("coordinate_system")),
                variant_start=parse_optional_int(row.get("variant_start")),
                variant_end=parse_optional_int(row.get("variant_end")),
                ref=clean_text(row.get("ref")),
                alt=clean_text(row.get("alt")),
                ref_nt=clean_text(row.get("ref_nt")),
                alt_nt=clean_text(row.get("alt_nt")),
                ref_codon=clean_text(row.get("ref_codon")),
                alt_codon=clean_text(row.get("alt_codon")),
                codon_change=clean_text(row.get("codon_change")),
                ref_aa=clean_text(row.get("ref_aa")),
                alt_aa=clean_text(row.get("alt_aa")),
                resistance_class=clean_text(row.get("resistance_class")),
                reported_phenotype=clean_text(row.get("reported_phenotype")),
                identity=parse_percentage(str(row.get("identity") or ""), "identity", context),
                coverage=parse_percentage(str(row.get("coverage") or ""), "coverage", context),
                reported_coverage=clean_text(row.get("reported_coverage")),
                coverage_metric=clean_text(row.get("coverage_metric")),
                native_method=clean_text(row.get("native_method")),
                reference_accession=clean_text(row.get("reference_accession")),
                database_species=clean_text(row.get("database_species")),
                database_version=clean_text(row.get("database_version")),
                mechanism=clean_text(row.get("mechanism")),
                notes=clean_text(row.get("notes")),
                parent_model_id=clean_text(row.get("parent_model_id")),
                parent_model_label=clean_text(row.get("parent_model_label")),
                parent_variant_set=clean_text(row.get("parent_variant_set")),
                parent_variant_set_semantics=clean_text(row.get("parent_variant_set_semantics")),
                source_input_file=clean_text(row.get("source_input_file")),
                source_input_line=clean_text(row.get("source_input_line")),
                description=clean_text(row.get("description")),
            ))
    return rows

# =============================================================================
# READ GENERIC PER-SAMPLE RULES; POINTFINDER SYNTAX IS ALREADY NORMALIZED
# =============================================================================
# Purpose:
#     Read generic per-sample rules; PointFinder syntax is already normalized.
#
#     Loads caller-independent genotype-to-phenotype rules already normalized
#     from PointFinder or other supported rule sources.
#
# Inputs:
#     path (Optional[Path]): filesystem path operated on by the function.
#
# Returns:
#     List[VariantRule].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def read_variant_rules(path: Optional[Path]) -> List[VariantRule]:
    """Read generic per-sample rules; PointFinder syntax is already normalized."""

    if path is None:
        return []
    if not path.is_file():
        raise IntegrationError(f"Normalized variant-rule table does not exist: {path}")
    rules: List[VariantRule] = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if [field for field in fields if field != "pmid"] != VARIANT_RULE_FIELDS:
            raise IntegrationError(
                f"{path}: expected exact variant-rule schema from normalize_variants.py; "
                f"found {reader.fieldnames!r}"
            )
        for line_no, row in enumerate(reader, start=2):
            try:
                trigger_alts = tuple(str(value) for value in json.loads(row.get("trigger_alt_set_json") or "[]"))
                required_raw = json.loads(row.get("required_groups_json") or "[]")
                groups = tuple(tuple(member for member in group) for group in required_raw)
            except (TypeError, ValueError, json.JSONDecodeError) as exc:
                raise IntegrationError(f"{path}:{line_no}: malformed variant rule JSON") from exc
            rules.append(VariantRule(
                rule_id=clean_text(row.get("rule_id")),
                rule_source=clean_text(row.get("rule_source")),
                sample=clean_text(row.get("sample")),
                phenotype=clean_text(row.get("phenotype")),
                resistance_class=clean_text(row.get("resistance_class")),
                trigger_gene=clean_text(row.get("trigger_gene")),
                trigger_variant_type=clean_text(row.get("trigger_variant_type")),
                trigger_variant_region=clean_text(row.get("trigger_variant_region")),
                trigger_coordinate_system=clean_text(row.get("trigger_coordinate_system")),
                trigger_start=parse_optional_int(row.get("trigger_start")),
                trigger_end=parse_optional_int(row.get("trigger_end")),
                trigger_ref=clean_text(row.get("trigger_ref")).upper(),
                trigger_alts=trigger_alts,
                required_groups=groups,
                required_mutation_raw=clean_text(row.get("required_mutation_raw")),
                condition_status=clean_text(row.get("condition_status")) or "explicit_unconditional",
                mechanism=clean_text(row.get("mechanism")),
                notes=clean_text(row.get("notes")),
            ))
    return rules

# =============================================================================
# RETURN BIOLOGICAL IDENTITY INDEPENDENT OF GENOMIC COPY/OCCURRENCE
# =============================================================================
# Purpose:
#     Return biological identity independent of genomic copy/occurrence.
#
#     Separates biological consequence identity from genomic occurrence so the
#     same mutation can be recognized across callers even when a genome contains
#     multiple target copies.
#
# Inputs:
#     hit (VariantEvidence): input used by this operation.
#
# Returns:
#     Tuple[object, ...].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def biological_variant_key(hit: VariantEvidence) -> Tuple[object, ...]:
    """Return biological identity independent of genomic copy/occurrence."""

    gene_key = normalize_label(hit.gene or hit.reference_region)
    if hit.variant_start is None:
        return (
            hit.sample, gene_key, hit.variant_type, hit.variant_region,
            hit.coordinate_system, normalize_label(hit.canonical_variant or hit.reported_variant),
        )
    # For structured insertions/deletions, an empty ref/alt is meaningful and
    # must not force a fallback to the caller label.
    return (
        hit.sample, gene_key, hit.variant_type, hit.variant_region,
        hit.coordinate_system, hit.variant_start, hit.variant_end,
        hit.ref.upper(), hit.alt.upper(),
    )

# =============================================================================
# STABLE VARIANT KEY
# =============================================================================
# Purpose:
#     Provides deterministic content-based ordering and tie-breaking without
#     depending on input row order.
#
# Inputs:
#     hit (VariantEvidence): input used by this operation.
#
# Returns:
#     Tuple[str, ...].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def stable_variant_key(hit: VariantEvidence) -> Tuple[str, ...]:
    """Return a content-derived tuple used for deterministic ordering and tie-breaking of
    variant observations. It deliberately avoids input row position so representative
    selection is reproducible.
    """
    values = (
        hit.sample, hit.source, hit.gene, hit.reference_region,
        hit.canonical_variant, hit.reported_variant, hit.variant_type,
        hit.variant_region, hit.coordinate_system, hit.variant_start,
        hit.variant_end, hit.ref, hit.alt, hit.contig, hit.genomic_start,
        hit.genomic_end, hit.reference_accession, hit.parent_model_id,
        hit.identity, hit.coverage,
    )
    return tuple("" if value is None else str(value) for value in values)

# =============================================================================
# CHOOSE VARIANT REPRESENTATIVE
# =============================================================================
# Purpose:
#     Uses configured variant-source priority followed by coverage, identity and
#     a stable content key to choose the concise representative observation.
#
# Inputs:
#     hits (Sequence[VariantEvidence]): normalized interval or variant
#         observations supplied to the operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     VariantEvidence.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def choose_variant_representative(hits: Sequence[VariantEvidence], priority: Mapping[str, int]) -> VariantEvidence:
    """Choose the concise representative observation for an integrated variant using source
    priority, then coverage, identity and the stable content key. Supporting evidence
    from other sources remains retained.
    """
    return min(
        hits,
        key=lambda hit: (
            source_rank(hit.source, priority),
            -(hit.coverage if hit.coverage is not None else -1),
            -(hit.identity if hit.identity is not None else -1),
            stable_variant_key(hit),
        ),
    )

# =============================================================================
# TARGET INTERVAL OVERLAP
# =============================================================================
# Purpose:
#     Measures reciprocal overlap between resolved genomic target intervals.
#     Unresolved or different-contig observations return zero overlap rather
#     than being forced together.
#
# Inputs:
#     a (VariantEvidence): input used by this operation.
#     b (VariantEvidence): input used by this operation.
#
# Returns:
#     Tuple[float, float].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def target_interval_overlap(a: VariantEvidence, b: VariantEvidence) -> Tuple[float, float]:
    """Calculate reciprocal overlap fractions between the resolved genomic target intervals
    of two variant observations. Unresolved coordinates or different contigs yield zero
    overlap.
    """
    if not (a.has_resolved_occurrence and b.has_resolved_occurrence) or a.contig != b.contig:
        return 0.0, 0.0
    a_start, a_end = sorted((int(a.genomic_start), int(a.genomic_end)))
    b_start, b_end = sorted((int(b.genomic_start), int(b.genomic_end)))
    overlap = max(0, min(a_end, b_end) - max(a_start, b_start) + 1)
    if overlap <= 0:
        return 0.0, 0.0
    return overlap / (a_end - a_start + 1), overlap / (b_end - b_start + 1)

# =============================================================================
# REQUIRE SAME CONTIG AND SUBSTANTIAL RECIPROCAL TARGET-INTERVAL OVERLAP
# =============================================================================
# Purpose:
#     Require same contig and substantial reciprocal target-interval overlap.
#
#     Defines whether two biologically equivalent observations refer to the same
#     resolved genomic copy.
#
# Inputs:
#     a (VariantEvidence): input used by this operation.
#     b (VariantEvidence): input used by this operation.
#     cutoff (float): minimum similarity/overlap threshold required by the
#         operation.
#
# Returns:
#     bool.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def same_variant_occurrence(a: VariantEvidence, b: VariantEvidence, cutoff: float = 0.50) -> bool:
    """Require same contig and substantial reciprocal target-interval overlap."""

    left, right = target_interval_overlap(a, b)
    return left >= cutoff and right >= cutoff

# =============================================================================
# COMPLETE-LINKAGE CLUSTERING OF ALREADY BIOLOGICALLY EQUIVALENT CALLS
# =============================================================================
# Purpose:
#     Complete-linkage clustering of already biologically equivalent calls.
#
#     Partitions resolved observations of one biological variant into complete-
#     linkage occurrence clusters, preventing one bridging call from merging two
#     distinct genomic copies.
#
# Inputs:
#     hits (Sequence[VariantEvidence]): normalized interval or variant
#         observations supplied to the operation.
#
# Returns:
#     List[List[VariantEvidence]].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def cluster_resolved_occurrences(hits: Sequence[VariantEvidence]) -> List[List[VariantEvidence]]:
    """Complete-linkage clustering of already biologically equivalent calls."""

    clusters: List[List[VariantEvidence]] = []
    for hit in sorted(hits, key=stable_variant_key):
        compatible = [
            cluster for cluster in clusters
            if all(same_variant_occurrence(hit, member) for member in cluster)
        ]
        if compatible:
            # A hit should not bridge two distinct complete-linkage clusters.
            best = max(
                compatible,
                key=lambda cluster: sum(min(target_interval_overlap(hit, member)) for member in cluster) / len(cluster),
            )
            best.append(hit)
        else:
            clusters.append([hit])
    return clusters

# =============================================================================
# COMPACT VARIANT DISPLAY
# =============================================================================
# Purpose:
#     Produces a concise human-facing mutation label while canonical_variant
#     remains available for unambiguous biological identity.
#
# Inputs:
#     hit (VariantEvidence): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def compact_variant_display(hit: VariantEvidence) -> str:
    """Create a concise human-facing mutation label from canonical or reported notation.
    The full canonical variant remains available separately for unambiguous identity.
    """
    canonical = hit.canonical_variant
    if ":" in canonical:
        tail = canonical.split(":", 1)[1]
        return re.sub(r"^[prcn]\.", "", tail, flags=re.I)
    reported = hit.reported_variant
    for prefix in (hit.gene + "_", hit.gene + " "):
        if hit.gene and reported.startswith(prefix):
            return re.sub(r"^[prcn]\.", "", reported[len(prefix):], flags=re.I)
    return reported or canonical

# =============================================================================
# AGGREGATED CHANGE
# =============================================================================
# Purpose:
#     Collects one requested structured variant field across source observations
#     while preserving first-seen unique values.
#
# Inputs:
#     members (Sequence[VariantEvidence]): input used by this operation.
#     field (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def aggregated_change(members: Sequence[VariantEvidence], field: str) -> str:
    """Collect one named structured attribute across variant observations, removing
    repeated nonempty values while preserving first-seen order.
    """
    return "; ".join(ordered_unique(str(getattr(member, field) or "") for member in members))

# =============================================================================
# AGGREGATE NUCLEOTIDE CHANGE
# =============================================================================
# Purpose:
#     Builds readable nucleotide-change summaries from structured ref/alt fields
#     without reparsing free-text mutation names.
#
# Inputs:
#     members (Sequence[VariantEvidence]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def aggregate_nucleotide_change(members: Sequence[VariantEvidence]) -> str:
    """Build a readable nucleotide-change summary from structured ref/alt fields across all
    supporting observations, including substitutions, insertions and deletions.
    """
    values: List[str] = []
    for member in members:
        if member.ref_nt or member.alt_nt:
            if member.variant_type == "deletion" and member.ref_nt:
                values.append(f"del{member.ref_nt}")
            elif member.variant_type == "insertion" and member.alt_nt:
                values.append(f"ins{member.alt_nt}")
            elif member.ref_nt and member.alt_nt:
                values.append(f"{member.ref_nt}>{member.alt_nt}")
    return "; ".join(ordered_unique(values))

# =============================================================================
# RETURN SOURCE-REPORTED RESISTANCE CLASSES GROUPED BY REPORTING SOURCE
# =============================================================================
# Purpose:
#     Return source-reported resistance classes grouped by reporting source.
#
#     Values are preserved exactly as supplied by the normalized variant table.
#     Integrated and evidence outputs therefore retain source terminology.
#
#     Groups raw normalized resistance classes by source for provenance; it
#     deliberately performs no figure/display class mapping.
#
# Inputs:
#     members (Sequence[VariantEvidence]): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Dict[str, List[str]].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def variant_reported_class_map(
    members: Sequence[VariantEvidence],
    priority: Mapping[str, int],
) -> Dict[str, List[str]]:
    """Return source-reported resistance classes grouped by reporting source.

    Values are preserved exactly as supplied by the normalized variant table.
    Integrated and evidence outputs therefore retain source terminology.
    """

    grouped: Dict[str, List[str]] = {}
    ordered_members = sorted(
        members,
        key=lambda member: (
            source_rank(member.source, priority),
            member.source.casefold(),
            stable_variant_key(member),
        ),
    )
    for member in ordered_members:
        raw_class = member.resistance_class
        if not raw_class:
            continue
        source_classes = grouped.setdefault(member.source, [])
        if raw_class not in source_classes:
            source_classes.append(raw_class)
    return grouped

# =============================================================================
# ADD SOURCE-REPORTED CLASS VALUES WITHOUT DISPLAY HARMONIZATION
# =============================================================================
# Purpose:
#     Add source-reported class values without display harmonization.
#
#     This helper is used for variant/rule provenance. The original normalized
#     source terminology is retained exactly.
#
#     Adds rule-derived or evidence-derived raw class strings to the appropriate
#     source bucket without broadening or rewriting them.
#
# Inputs:
#     grouped (MutableMapping[str, List[str]]): input used by this
#         operation.
#     source (str): input used by this operation.
#     values (Iterable[object]): collection of input values.
#
# Returns:
#     None.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def add_source_classes(
    grouped: MutableMapping[str, List[str]],
    source: str,
    values: Iterable[object],
) -> None:
    """Add source-reported class values without display harmonization.

    This helper is used for variant/rule provenance. The original normalized
    source terminology is retained exactly.
    """

    source = clean_text(source)
    if not source:
        return
    destination = grouped.setdefault(source, [])
    for value in values:
        raw_class = clean_text(value)
        if raw_class and raw_class not in destination:
            destination.append(raw_class)

# =============================================================================
# FORMAT SOURCE-SPECIFIC CLASS ANNOTATIONS USING ``//`` SEPARATORS
# =============================================================================
# Purpose:
#     Format source-specific class annotations using ``//`` separators.
#
#     Serializes the source-to-class mapping while retaining attribution, for
#     example "PointFinder: ... // CARD-RGI: ...".
#
# Inputs:
#     grouped (Mapping[str, Sequence[str]]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def format_source_class_groups(grouped: Mapping[str, Sequence[str]]) -> str:
    """Format source-specific class annotations using ``//`` separators."""

    groups = []
    for source, classes in grouped.items():
        if classes:
            groups.append(f"{source}: {'; '.join(classes)}")
    return " // ".join(groups)

# =============================================================================
# ASSESS VARIANT ANNOTATION CONSISTENCY ACROSS SOURCES
# =============================================================================
def variant_annotation_summary(
    members: Sequence[VariantEvidence],
    priority: Mapping[str, int],
) -> str:
    """Return one self-contained public annotation status for a variant.

    The logic mirrors locus reporting: compare the normalized variant label
    first and use complete resistance-class annotations as a broader fallback.
    Occurrence resolution remains separate in ``biological_support_status``
    and ``occurrence_resolution``.
    """

    ordered_members = sorted(
        members,
        key=lambda member: (
            source_rank(member.source, priority),
            member.source.casefold(),
            stable_variant_key(member),
        ),
    )
    sources = ordered_unique(member.source for member in ordered_members)

    if len(sources) == 1:
        return ANNOTATION_NOT_ASSESSABLE

    variant_keys = {
        normalize_label(member.canonical_variant or member.reported_variant)
        for member in ordered_members
        if member.canonical_variant or member.reported_variant
    }
    variant_keys.discard("")
    if len(variant_keys) == 1:
        return ANNOTATION_CONSISTENT_VARIANT

    class_pairs = [
        (member, resistance_class_key(member.resistance_class))
        for member in ordered_members
    ]
    informative_pairs = [(member, key) for member, key in class_pairs if key]
    class_complete = bool(class_pairs) and all(key for _, key in class_pairs)
    class_sources = {member.source for member, key in informative_pairs if key}
    class_keys = {key for _, key in informative_pairs}

    if class_complete and len(class_sources) >= 2 and len(class_keys) == 1:
        return ANNOTATION_CONSISTENT_CLASS
    if class_complete and len(class_sources) >= 2:
        return ANNOTATION_VARIABLE

    return ANNOTATION_INSUFFICIENT


# =============================================================================
# MAKE VARIANT RECORD
# =============================================================================
# Purpose:
#     Builds one integrated variant record from exact-occurrence and biological-
#     level evidence, carrying representative fields, source support, ambiguity
#     state and source-attributed class provenance.
#
# Inputs:
#     members (Sequence[VariantEvidence]): input used by this operation.
#     biological_members (Sequence[VariantEvidence]): input used by this
#         operation.
#     ambiguous_members (Sequence[VariantEvidence]): input used by this
#         operation.
#     biological_variant_id (str): input used by this operation.
#     variant_id (str): input used by this operation.
#     occurrence_resolution (str): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Dict[str, object].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def make_variant_record(
    members: Sequence[VariantEvidence],
    biological_members: Sequence[VariantEvidence],
    ambiguous_members: Sequence[VariantEvidence],
    biological_variant_id: str,
    variant_id: str,
    occurrence_resolution: str,
    priority: Mapping[str, int],
) -> Dict[str, object]:
    """Construct one integrated variant record from exact-occurrence evidence, biological-
    level evidence and ambiguous multi-copy support. The representative source supplies
    concise fields while all source provenance remains traceable.
    """
    representative = choose_variant_representative(members, priority)
    sources = ordered_unique(
        member.source for member in sorted(
            members, key=lambda item: (source_rank(item.source, priority), item.source.casefold(), stable_variant_key(item))
        )
    )
    biological_sources = ordered_unique(
        member.source for member in sorted(
            biological_members, key=lambda item: (source_rank(item.source, priority), item.source.casefold(), stable_variant_key(item))
        )
    )
    ambiguous_sources = ordered_unique(member.source for member in ambiguous_members)
    identities = [member.identity for member in members if member.identity is not None]
    coverages = [member.coverage for member in members if member.coverage is not None]
    contigs = ordered_unique(member.contig for member in members)
    starts = [member.genomic_start for member in members if member.genomic_start is not None]
    ends = [member.genomic_end for member in members if member.genomic_end is not None]

    annotation_status = variant_annotation_summary(biological_members, priority)

    # Keep genomic occurrence support separate from annotation consistency.
    if len(sources) == 1:
        biological_status = "Single-source support"
    elif any(not member.has_resolved_occurrence for member in members):
        biological_status = "Consequence-level support"
    else:
        biological_status = "Exact-occurrence support"

    if ambiguous_sources:
        biological_status = "Ambiguous multi-locus support"
    elif len(biological_sources) > len(sources):
        biological_status = "Consequence-level support"

    display_variant = compact_variant_display(representative)
    reported_variants = ordered_unique(member.reported_variant for member in biological_members)
    reported_classes_by_source = variant_reported_class_map(biological_members, priority)

    # The concise integrated Resistance class belongs to the selected
    # representative source only. Keep that source's terminology exactly as
    # supplied by normalization.
    representative_resistance_class = "; ".join(
        reported_classes_by_source.get(representative.source, [])
    )

    reported_phenotypes = ordered_unique(member.reported_phenotype for member in biological_members)
    reference_regions = ordered_unique(member.reference_region for member in biological_members)
    accessions = ordered_unique(member.reference_accession for member in biological_members)
    mechanisms = ordered_unique(member.mechanism for member in biological_members)
    notes = ordered_unique(member.notes for member in biological_members)

    return {
        "sample": representative.sample,
        "biological_variant_id": biological_variant_id,
        "variant_id": variant_id,
        "contig": representative.contig or (contigs[0] if len(contigs) == 1 else ""),
        "genomic_start": representative.genomic_start if representative.genomic_start is not None else (min(starts) if starts else None),
        "genomic_end": representative.genomic_end if representative.genomic_end is not None else (max(ends) if ends else None),
        "strand": representative.strand,
        "occurrence_resolution": occurrence_resolution,
        "gene": representative.gene,
        "reference_region": "; ".join(reference_regions),
        "variant": display_variant,
        "canonical_variant": representative.canonical_variant,
        "variant_type": representative.variant_type,
        "variant_region": representative.variant_region,
        "coordinate_system": representative.coordinate_system,
        "variant_start": representative.variant_start,
        "variant_end": representative.variant_end,
        "ref": representative.ref,
        "alt": representative.alt,
        "nucleotide_change": aggregate_nucleotide_change(biological_members),
        "codon_change": aggregated_change(biological_members, "codon_change"),
        "representative_source": representative.source,
        "resistance_class": representative_resistance_class,
        "direct_phenotype": "",
        "combination_phenotype": "",
        "resistance_phenotype": "; ".join(reported_phenotypes),
        "combination_context": "",
        "combination_status": "",
        "combination_id": "",
        "linked_variant_ids": "",
        "linked_biological_variant_ids": "",
        "phenotype_rule_source": "",
        "annotation_status": annotation_status,
        "biological_support_status": biological_status,
        "all_reported_variants": "; ".join(reported_variants),
        "all_reported_classes": format_source_class_groups(reported_classes_by_source),
        # Keep the structured source grouping internally until phenotype rules
        # have been evaluated; rule-derived classes can then be attributed to
        # their rule source before the public text field is finalized.
        "_reported_classes_by_source": reported_classes_by_source,
        # Final result support is biological-level support. Exact source-to-copy
        # assignment remains in Variant Evidence when a multi-copy target is
        # involved.
        "source_count": len(set(biological_sources)),
        "supporting_sources": "; ".join(biological_sources),
        "biological_source_count": len(set(biological_sources)),
        "biological_supporting_sources": "; ".join(biological_sources),
        "ambiguous_supporting_sources": "; ".join(ambiguous_sources),
        "best_identity_percent": max(identities) if identities else None,
        "best_coverage_percent": max(coverages) if coverages else None,
        "reference_accessions": "; ".join(accessions),
        "mechanisms": "; ".join(mechanisms),
        "notes": "; ".join(notes),
        "feature_type": "variant",
        "representative_determinant": f"{representative.gene} {display_variant}".strip(),
        "representative_family": representative.gene,
        "representative_class": representative_resistance_class,
        "support_pattern": " | ".join(biological_sources),
    }

# =============================================================================
# INTEGRATED VARIANT MATCHES SPEC
# =============================================================================
# Purpose:
#     Matches an already integrated biological variant against one normalized
#     rule requirement using structured gene/coordinate/ref/alt/type fields.
#
# Inputs:
#     record (Mapping[str, object]): input used by this operation.
#     spec (Mapping[str, object]): input used by this operation.
#
# Returns:
#     bool.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def integrated_variant_matches_spec(record: Mapping[str, object], spec: Mapping[str, object]) -> bool:
    """Test whether an integrated variant satisfies one normalized rule requirement using
    structured gene, coordinate, reference, alternative, type and coordinate-system
    fields.
    """
    if normalize_label(str(record.get("gene", ""))) != normalize_label(str(spec.get("gene", ""))):
        return False
    start = spec.get("start")
    if start not in {None, ""} and str(record.get("variant_start", "")) != str(start):
        return False
    ref = str(spec.get("ref") or "").upper()
    if ref and str(record.get("ref", "")).upper() != ref:
        return False
    allowed = [str(value).upper() for value in (spec.get("allowed_alts") or [])]
    if allowed and str(record.get("alt", "")).upper() not in allowed:
        return False
    vtype = str(spec.get("variant_type") or "")
    if vtype and str(record.get("variant_type", "")) != vtype:
        return False
    coord = str(spec.get("coordinate_system") or "")
    if coord and str(record.get("coordinate_system", "")) != coord:
        return False
    return True

# =============================================================================
# RULE TRIGGER SPEC
# =============================================================================
# Purpose:
#     Converts a VariantRule trigger into the same generic requirement structure
#     used by rule matching.
#
# Inputs:
#     rule (VariantRule): input used by this operation.
#
# Returns:
#     Dict[str, object].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def rule_trigger_spec(rule: VariantRule) -> Dict[str, object]:
    """Convert a VariantRule trigger into the generic requirement mapping consumed by
    integrated_variant_matches_spec().
    """
    return {
        "gene": rule.trigger_gene,
        "variant_type": rule.trigger_variant_type,
        "variant_region": rule.trigger_variant_region,
        "coordinate_system": rule.trigger_coordinate_system,
        "start": rule.trigger_start,
        "end": rule.trigger_end,
        "ref": rule.trigger_ref,
        "allowed_alts": list(rule.trigger_alts),
    }

# =============================================================================
# DESCRIBE REQUIREMENT
# =============================================================================
# Purpose:
#     Creates concise audit text for one normalized required mutation without
#     changing the matching semantics.
#
# Inputs:
#     member (Mapping[str, object]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def describe_requirement(member: Mapping[str, object]) -> str:
    """Render one normalized rule requirement as concise audit text for combination/context
    reporting without changing its matching semantics.
    """
    gene = str(member.get("gene") or "")
    ref = str(member.get("ref") or "")
    start = member.get("start")
    alts = [str(value) for value in (member.get("allowed_alts") or [])]
    if gene and start not in {None, ""}:
        if ref and len(alts) == 1:
            return f"{gene} {ref}{start}{alts[0]}"
        if ref and alts:
            return f"{gene} {ref}{start}{{{'|'.join(alts)}}}"
        return f"{gene} {start}"
    return str(member.get("reported") or gene or "unresolved requirement")

# =============================================================================
# EVALUATE POINTFINDER-DERIVED RULES AGAINST BIOLOGICAL VARIANT PRESENCE
# =============================================================================
# Purpose:
#     Evaluate PointFinder-derived rules against biological variant presence.
#
#     Evaluates normalized direct and combination genotype-to-phenotype rules
#     against the integrated biological variant set for each sample, including
#     incomplete and unresolved context reporting.
#
# Inputs:
#     records (List[Dict[str, object]]): input used by this operation.
#     rules (Sequence[VariantRule]): input used by this operation.
#
# Returns:
#     None.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def evaluate_variant_rules(records: List[Dict[str, object]], rules: Sequence[VariantRule]) -> None:
    """Evaluate PointFinder-derived rules against biological variant presence."""

    by_sample: MutableMapping[str, List[Dict[str, object]]] = defaultdict(list)
    for record in records:
        by_sample[str(record["sample"])].append(record)
        record.setdefault("_direct_phenotypes", set())
        record.setdefault("_combination_phenotypes", set())
        record.setdefault("_rule_classes", set())
        record.setdefault("_rule_classes_by_source", {})
        record.setdefault("_rule_sources", set())
        record.setdefault("_combination_events", {})
        record.setdefault("_incomplete_contexts", set())
        record.setdefault("_unresolved_contexts", set())
        record.setdefault("_unresolved_phenotypes", set())

    rules_by_sample: MutableMapping[str, List[VariantRule]] = defaultdict(list)
    for rule in rules:
        rules_by_sample[rule.sample].append(rule)

    for sample, sample_records in by_sample.items():
        sample_rules = rules_by_sample.get(sample, [])
        if not sample_rules:
            continue
        # Rules concern biological presence, not copy count.  Keep one record per
        # biological variant for matching, then propagate annotations to all
        # occurrences carrying the participating biological IDs.
        biological_representatives: Dict[str, Dict[str, object]] = {}
        for record in sample_records:
            biological_representatives.setdefault(str(record["biological_variant_id"]), record)
        biological_records = list(biological_representatives.values())

        for rule in sample_rules:
            trigger_spec = rule_trigger_spec(rule)
            trigger_bios = [r for r in biological_records if integrated_variant_matches_spec(r, trigger_spec)]
            if not trigger_bios:
                continue
            for trigger in trigger_bios:
                trigger_bio_id = str(trigger["biological_variant_id"])
                trigger_occurrences = [r for r in sample_records if str(r["biological_variant_id"]) == trigger_bio_id]
                for occurrence in trigger_occurrences:
                    if rule.resistance_class:
                        occurrence["_rule_classes"].add(rule.resistance_class)
                        add_source_classes(
                            occurrence["_rule_classes_by_source"],
                            rule.rule_source or "Phenotype rule",
                            [rule.resistance_class],
                        )
                    if rule.rule_source:
                        occurrence["_rule_sources"].add(rule.rule_source)

                if not rule.required_groups:
                    if rule.condition_status == "context_noted_unresolved":
                        for occurrence in trigger_occurrences:
                            if rule.phenotype:
                                occurrence["_unresolved_phenotypes"].add(rule.phenotype)
                            occurrence["_unresolved_contexts"].add(
                                rule.notes or "Additional mutation context is noted in the PointFinder database but is not formally encoded."
                            )
                    else:
                        for occurrence in trigger_occurrences:
                            if rule.phenotype:
                                occurrence["_direct_phenotypes"].add(rule.phenotype)
                    continue

                satisfied_bios: Optional[List[Dict[str, object]]] = None
                for group in rule.required_groups:
                    group_matches: List[Dict[str, object]] = []
                    group_ok = True
                    for member in group:
                        matches = [r for r in biological_records if integrated_variant_matches_spec(r, member)]
                        if not matches:
                            group_ok = False
                            break
                        group_matches.append(matches[0])
                    if group_ok:
                        satisfied_bios = group_matches
                        break

                if satisfied_bios is None:
                    groups_text = [" + ".join(describe_requirement(member) for member in group) for group in rule.required_groups]
                    context = f"{trigger.get('canonical_variant')} + (" + " OR ".join(groups_text) + ")"
                    for occurrence in trigger_occurrences:
                        occurrence["_incomplete_contexts"].add(context)
                    continue

                bio_ids = tuple(sorted({trigger_bio_id, *(str(r["biological_variant_id"]) for r in satisfied_bios)}))
                participant_records = [r for r in sample_records if str(r["biological_variant_id"]) in bio_ids]
                context = " + ".join(
                    str(biological_representatives[bio_id].get("canonical_variant") or bio_id)
                    for bio_id in bio_ids
                )
                occurrence_ids = tuple(sorted(str(r["variant_id"]) for r in participant_records))
                event_key = bio_ids
                for participant in participant_records:
                    if rule.phenotype:
                        participant["_combination_phenotypes"].add(rule.phenotype)
                    if rule.resistance_class:
                        participant["_rule_classes"].add(rule.resistance_class)
                        add_source_classes(
                            participant["_rule_classes_by_source"],
                            rule.rule_source or "Phenotype rule",
                            [rule.resistance_class],
                        )
                    if rule.rule_source:
                        participant["_rule_sources"].add(rule.rule_source)
                    participant["_combination_events"][event_key] = {
                        "context": context,
                        "biological_ids": bio_ids,
                        "occurrence_ids": occurrence_ids,
                    }

    unique_events: Dict[Tuple[object, ...], Dict[str, object]] = {}
    for record in records:
        unique_events.update(record.get("_combination_events", {}))
    event_ids = {key: f"COMB-{index:05d}" for index, key in enumerate(sorted(unique_events), start=1)}

    def phenotype_items(values: Iterable[str]) -> List[str]:
        """Split phenotype text into stable case-insensitive unique items.

        Rule evaluation can accumulate phenotypes from direct and combination
        evidence using semicolon or comma separators. This helper normalizes only
        that list representation; it does not reinterpret phenotype meaning or
        resistance class.
        """
        items: List[str] = []
        seen: set[str] = set()
        for value in values:
            for part in re.split(r"\s*[;,]\s*", str(value or "")):
                part = part.strip()
                key = part.casefold()
                if part and key not in seen:
                    seen.add(key)
                    items.append(part)
        return items

    for record in records:
        events = record.pop("_combination_events", {})
        contexts = sorted({event["context"] for event in events.values()})
        linked_occurrence_ids = sorted({
            variant_id for event in events.values() for variant_id in event["occurrence_ids"]
            if variant_id != record["variant_id"]
        })
        linked_bio_ids = sorted({
            bio_id for event in events.values() for bio_id in event["biological_ids"]
            if bio_id != record["biological_variant_id"]
        })
        combo_ids = sorted({event_ids[key] for key in events})
        incomplete = sorted(record.pop("_incomplete_contexts", set()))
        unresolved_contexts = sorted(record.pop("_unresolved_contexts", set()))
        unresolved_phenotypes = sorted(record.pop("_unresolved_phenotypes", set()))
        direct = sorted(record.pop("_direct_phenotypes", set()))
        combined = sorted(record.pop("_combination_phenotypes", set()))
        # Rule classes are retained source-by-source. The overall class union
        # is deliberately not promoted to the concise Resistance class field.
        record.pop("_rule_classes", None)
        rule_classes_by_source = record.pop("_rule_classes_by_source", {})
        rule_sources = sorted(record.pop("_rule_sources", set()))

        existing = phenotype_items([str(record.get("resistance_phenotype", ""))])
        direct_items = phenotype_items(direct)
        combined_items = phenotype_items(combined)
        unresolved_items = phenotype_items(unresolved_phenotypes)
        record["direct_phenotype"] = "; ".join(direct_items)
        record["combination_phenotype"] = "; ".join(phenotype_items([*combined_items, *unresolved_items]))
        record["resistance_phenotype"] = "; ".join(phenotype_items([*existing, *direct_items, *combined_items]))
        record["combination_context"] = "; ".join(contexts or incomplete or unresolved_contexts)
        record["combination_status"] = (
            "Satisfied" if events else "Incomplete" if incomplete else
            "Context unresolved" if unresolved_contexts else ""
        )
        record["combination_id"] = "; ".join(combo_ids)
        record["linked_variant_ids"] = "; ".join(linked_occurrence_ids)
        record["linked_biological_variant_ids"] = "; ".join(linked_bio_ids)
        record["phenotype_rule_source"] = "; ".join(rule_sources)
        reported_classes_by_source = record.pop("_reported_classes_by_source", {})
        for source, classes in rule_classes_by_source.items():
            add_source_classes(reported_classes_by_source, source, classes)
        record["all_reported_classes"] = format_source_class_groups(
            reported_classes_by_source
        )

        # Do not rewrite the representative observation's source-reported class
        # after phenotype-rule evaluation. Rule-derived classes remain traceable
        # in all_reported_classes but do not alter the concise table annotation.
        record["representative_class"] = record.get("resistance_class", "")

# =============================================================================
# ATTACH POINTFINDER METADATA ONLY TO A POINTFINDER EVIDENCE ROW
# =============================================================================
# Purpose:
#     Attach PointFinder metadata only to a PointFinder evidence row.
#
#     Reported phenotype comes from the caller observation. Mechanism and notes
#     may also come from matching PointFinder database rules. Combination
#     context and status are HarmonizeAMR evaluations of PointFinder rules, not
#     native caller assertions. Other evidence sources retain their own metadata
#     in the separate generic fields.
#
#     Keeps PointFinder-specific phenotype/mechanism/context columns confined to
#     PointFinder evidence rows so other source evidence is not mislabeled.
#
# Inputs:
#     hit (VariantEvidence): input used by this operation.
#     related_records (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     pointfinder_records (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     rules (Sequence[VariantRule]): input used by this operation.
#
# Returns:
#     Dict[str, str].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def pointfinder_evidence_metadata(
    hit: VariantEvidence,
    related_records: Sequence[Mapping[str, object]],
    pointfinder_records: Sequence[Mapping[str, object]],
    rules: Sequence[VariantRule],
) -> Dict[str, str]:
    """Attach PointFinder metadata only to a PointFinder evidence row.

    Reported phenotype comes from the caller observation. Mechanism and notes
    may also come from matching PointFinder database rules. Combination context
    and status are HarmonizeAMR evaluations of PointFinder rules, not native
    caller assertions. Other evidence sources retain their own metadata in
    the separate generic fields.
    """
    fields = {
        "pointfinder_reported_phenotype": "",
        "pointfinder_reported_mechanism": "",
        "pointfinder_combination_context": "",
        "pointfinder_combination_status": "",
        "pointfinder_notes": "",
    }
    if hit.source.casefold() != "pointfinder":
        return fields
    matching_rules = [
        rule for rule in rules
        if rule.rule_source.casefold() == "pointfinder" and rule.sample == hit.sample
        and any(integrated_variant_matches_spec(record, rule_trigger_spec(rule))
                for record in related_records)
    ]
    fields.update({
        "pointfinder_reported_phenotype": hit.reported_phenotype,
        "pointfinder_reported_mechanism": "; ".join(ordered_unique(
            [hit.mechanism, *[rule.mechanism for rule in matching_rules]]
        )),
        "pointfinder_notes": "; ".join(ordered_unique(
            [hit.notes, *[rule.notes for rule in matching_rules]]
        )),
        "pointfinder_combination_context": "; ".join(ordered_unique(
            str(record.get("combination_context", "")) for record in pointfinder_records
        )),
        "pointfinder_combination_status": "; ".join(ordered_unique(
            str(record.get("combination_status", "")) for record in pointfinder_records
        )),
    })
    return fields

# =============================================================================
# INTEGRATE VARIANTS IN TWO LEVELS: BIOLOGICAL IDENTITY THEN OCCURRENCE
# =============================================================================
# Purpose:
#     Integrate variants in two levels: biological identity then occurrence.
#
#     Performs two-level harmonization: first by biological variant identity,
#     then by resolved genomic occurrence, while retaining ambiguous multi-copy
#     support at the biological level.
#
# Inputs:
#     evidence (Sequence[VariantEvidence]): input used by this operation.
#     rules (Sequence[VariantRule]): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Tuple[List[Dict[str, object]], List[Dict[str, object]]].
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def integrate_variants(
    evidence: Sequence[VariantEvidence],
    rules: Sequence[VariantRule],
    priority: Mapping[str, int],
) -> Tuple[List[Dict[str, object]], List[Dict[str, object]]]:
    """Integrate variants in two levels: biological identity then occurrence."""

    biological_groups: MutableMapping[Tuple[object, ...], List[VariantEvidence]] = defaultdict(list)
    for hit in evidence:
        biological_groups[biological_variant_key(hit)].append(hit)

    grouped = sorted(
        biological_groups.values(),
        key=lambda members: (
            members[0].sample,
            normalize_label(members[0].gene or members[0].reference_region),
            members[0].variant_start if members[0].variant_start is not None else 10**12,
            normalize_label(members[0].canonical_variant),
        ),
    )

    bio_counters: Counter = Counter()
    occurrence_counters: Counter = Counter()
    records: List[Dict[str, object]] = []
    occurrence_membership: Dict[str, str] = {}
    biological_membership: Dict[str, str] = {}
    assignment_status: Dict[str, str] = {}

    for biological_members in grouped:
        sample = biological_members[0].sample
        safe_sample = re.sub(r"[^A-Za-z0-9_.-]+", "_", sample).strip("_") or "sample"
        bio_counters[sample] += 1
        biological_variant_id = f"BIO-{safe_sample}-{bio_counters[sample]:05d}"
        for member in biological_members:
            biological_membership[member.source_variant_id] = biological_variant_id

        resolved = [member for member in biological_members if member.has_resolved_occurrence]
        unresolved = [member for member in biological_members if not member.has_resolved_occurrence]
        resolved_clusters = cluster_resolved_occurrences(resolved) if resolved else []
        ambiguous_members: List[VariantEvidence] = []

        if not resolved_clusters:
            occurrence_clusters: List[Tuple[List[VariantEvidence], str]] = [(list(unresolved), "unresolved")]
            for member in unresolved:
                assignment_status[member.source_variant_id] = "unresolved_occurrence"
        else:
            occurrence_clusters = [(list(cluster), "resolved") for cluster in resolved_clusters]
            for member in resolved:
                assignment_status[member.source_variant_id] = "exact_occurrence"
            for member in unresolved:
                candidates = list(range(len(resolved_clusters)))
                if member.contig:
                    same_contig = [i for i, cluster in enumerate(resolved_clusters) if any(hit.contig == member.contig for hit in cluster)]
                    if same_contig:
                        candidates = same_contig
                if len(candidates) == 1:
                    occurrence_clusters[candidates[0]][0].append(member)
                    assignment_status[member.source_variant_id] = "consequence_level_single_occurrence"
                else:
                    ambiguous_members.append(member)
                    assignment_status[member.source_variant_id] = "ambiguous_multi_locus"

        for cluster_members, resolution in occurrence_clusters:
            if not cluster_members:
                continue
            occurrence_counters[sample] += 1
            variant_id = f"VAR-{safe_sample}-{occurrence_counters[sample]:05d}"
            for member in cluster_members:
                occurrence_membership[member.source_variant_id] = variant_id
            records.append(make_variant_record(
                cluster_members,
                biological_members,
                ambiguous_members,
                biological_variant_id,
                variant_id,
                resolution,
                priority,
            ))

    evaluate_variant_rules(records, rules)
    for record in records:
        if record.get("resistance_class"):
            record["representative_class"] = record["resistance_class"]

    records_by_biology: MutableMapping[str, List[Dict[str, object]]] = defaultdict(list)
    records_by_occurrence = {str(record["variant_id"]): record for record in records}
    for record in records:
        records_by_biology[str(record["biological_variant_id"])].append(record)

    # Avoid attributing another rule source's conclusions to PointFinder if a
    # caller-independent rule table contains more than one source.
    pf_rules = [rule for rule in rules if rule.rule_source.casefold() == "pointfinder"]
    pf_records = records
    if len(pf_rules) != len(rules):
        pf_records = [dict(record) for record in records]
        evaluate_variant_rules(pf_records, pf_rules)
    pf_records_by_biology: MutableMapping[str, List[Dict[str, object]]] = defaultdict(list)
    for record in pf_records:
        pf_records_by_biology[str(record["biological_variant_id"])].append(record)

    evidence_rows: List[Dict[str, object]] = []
    for hit in sorted(evidence, key=lambda item: (
        biological_membership.get(item.source_variant_id, ""),
        occurrence_membership.get(item.source_variant_id, ""),
        item.source,
        stable_variant_key(item),
    )):
        coverage_value: object = hit.coverage
        if coverage_value is None and clean_text(hit.reported_coverage):
            coverage_value = clean_text(hit.reported_coverage).rstrip("%")

        biological_id = biological_membership.get(hit.source_variant_id, "")
        related_records = records_by_biology.get(biological_id, [])
        assigned_record = records_by_occurrence.get(occurrence_membership.get(hit.source_variant_id, ""))
        agreement_records = [assigned_record] if assigned_record is not None else related_records
        is_pointfinder = hit.source.casefold() == "pointfinder"
        pointfinder_metadata = pointfinder_evidence_metadata(
            hit, related_records, pf_records_by_biology.get(biological_id, []), pf_rules
        )
        evidence_rows.append({
            "annotation_status": "; ".join(ordered_unique(
                str(record.get("annotation_status", "")) for record in agreement_records
            )),
            **pointfinder_metadata,
            "variant_id": occurrence_membership.get(hit.source_variant_id, ""),
            "occurrence_assignment": assignment_status.get(hit.source_variant_id, ""),
            "sample": hit.sample,
            "source": hit.source,
            "gene": hit.gene,
            "reference_region": hit.reference_region,
            "reported_variant": hit.reported_variant,
            "canonical_variant": hit.canonical_variant,
            "variant_type": hit.variant_type,
            "variant_region": hit.variant_region,
            "reported_phenotype": "" if is_pointfinder else hit.reported_phenotype,
            "resistance_class": hit.resistance_class,
            "contig": hit.contig,
            "genomic_start": hit.genomic_start,
            "genomic_end": hit.genomic_end,
            "strand": hit.strand,
            "identity_percent": hit.identity,
            "coverage_percent": coverage_value,
            "native_method": hit.native_method,
            "reference_accession": hit.reference_accession,
            "database_species": hit.database_species,
            "database_version": hit.database_version,
            "mechanism": "" if is_pointfinder else hit.mechanism,
            "notes": "" if is_pointfinder else hit.notes,
            "card_parent_model_id": hit.parent_model_id,
            "card_parent_model_label": hit.parent_model_label,
            "card_parent_variant_set": hit.parent_variant_set,
            "card_parent_variant_set_semantics": hit.parent_variant_set_semantics,
            "input_file": hit.source_input_file,
            "input_line": hit.source_input_line,
            "description": hit.description,
        })
    return records, evidence_rows

@dataclass(frozen=True)
class VariantBranchResult:
    """Complete variant branch result returned to the main orchestrator."""

    evidence: Sequence[VariantEvidence]
    rules: Sequence[VariantRule]
    variants: Sequence[Mapping[str, object]]
    evidence_rows: Sequence[Mapping[str, object]]
    sources: Sequence[str]


# =============================================================================
# HARMONIZE VARIANTS
# =============================================================================
# Purpose:
#     Run the complete sequence-variant branch, including evidence construction.
#
#     Public branch-level API: read normalized variant evidence/rules, integrate
#     occurrences and biology, evaluate phenotype rules and return integrated
#     variants plus evidence.
#
# Inputs:
#     variant_table (Optional[Path]): input used by this operation.
#     variant_rule_table (Optional[Path]): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     VariantBranchResult.
#
# Module boundary:
#     Sequence-variant scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def harmonize_variants(
    variant_table: Optional[Path],
    variant_rule_table: Optional[Path],
    *,
    priority: Mapping[str, int],
) -> VariantBranchResult:
    """Run the complete sequence-variant branch, including evidence construction."""

    evidence = read_variant_evidence(variant_table)
    rules = read_variant_rules(variant_rule_table)
    variants, evidence_rows = integrate_variants(evidence, rules, priority)
    sources = sorted(
        {hit.source for hit in evidence},
        key=lambda source: (source_rank(source, priority), source.casefold()),
    )
    return VariantBranchResult(
        evidence=evidence,
        rules=rules,
        variants=variants,
        evidence_rows=evidence_rows,
        sources=sources,
    )
