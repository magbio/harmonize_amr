#!/usr/bin/env python3
"""Interval-locus integration branch for HarmonizeAMR.

Responsibilities
----------------
* read the exact normalized interval-hit schema;
* remove exact duplicate interval records;
* cluster interval determinants by reciprocal overlap and complete linkage;
* assess annotation concordance and choose the representative call;
* build locus evidence and duplicate-evidence rows.

No figure/display-class transformation is performed here. Source class text
written to integrated/evidence tables is preserved exactly as normalized.
"""

import csv
import re
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Mapping, MutableMapping, Optional, Sequence, Tuple

from harmonize_amr_common import (
    ANNOTATION_CONSISTENT_CLASS, ANNOTATION_CONSISTENT_DETERMINANT,
    ANNOTATION_INSUFFICIENT, ANNOTATION_NOT_ASSESSABLE,
    ANNOTATION_VARIABLE, IntegrationError,
    VARIANT_INPUT_FEATURE_TYPES, clean_text, normalize_label, normalize_strand,
    ordered_unique, parse_percentage, resistance_class_key, source_rank,
)

NORMALIZED_FIELDS = [
    "sample", "contig", "reported_contig", "start", "end", "strand",
    "feature_type", "source", "determinant", "determinant_family",
    "resistance_class", "resistance_mechanism",
    "identity", "coverage", "reported_coverage", "coverage_metric",
    "database_version", "native_method", "accession", "description",
]

@dataclass(frozen=True)
class Hit: 
    """One normalized AMR call from a single caller/database.

    Coordinates are always stored as ascending, 1-based inclusive positions.
    ``input_file`` and ``input_line`` retain provenance back to the exact input
    row. Optional numeric fields use ``None`` rather than invented zeroes.
    
    `frozen=True` prevents a `Hit` from being modified after creation, protecting 
    normalized coordinates and annotations from accidental changes during harmonization.
    """

    row_id: str
    sample: str
    contig: str
    reported_contig: str
    start: int
    end: int
    strand: str
    feature_type: str
    source: str
    determinant: str
    determinant_family: str
    resistance_class: str
    resistance_mechanism: str
    identity: Optional[float]
    coverage: Optional[float]
    reported_coverage: str
    coverage_metric: str
    database_version: str
    native_method: str
    accession: str
    description: str
    input_file: str
    input_line: int

    @property
    def length(self) -> int:
        """Return the inclusive genomic interval length in bases.

        HarmonizeAMR stores interval coordinates as 1-based inclusive start/end
        positions, so the length is ``end - start + 1`` rather than ``end - start``.
        Reciprocal-overlap calculations depend on this convention.
        """

        return self.end - self.start + 1

# =============================================================================
# REPRESENT ONE FINAL INTEGRATED GENOMIC LOCUS
# =============================================================================
# A ``Locus`` groups normalized interval calls that HarmonizeAMR considers to
# describe the same genomic AMR determinant after reciprocal-overlap and
# complete-linkage clustering.
#
# The individual source calls are retained as ``Hit`` objects rather than being
# collapsed immediately. This is important because later steps still need the
# original evidence to determine:
#
#     - which callers/databases support the locus;
#     - the representative determinant and resistance class;
#     - annotation agreement between sources;
#     - best identity and coverage values;
#     - source-specific evidence written to locus_evidence.tsv; and
#     - whether complete linkage prevented transitive clustering.
#
# Fields
# ------
#
# hits:
#     All normalized source calls assigned to this final locus.
#
#     Example:
#
#         AMRFinderPlus      100-900
#         CARD-RGI           105-895
#         ABRicate-NCBI      102-902
#
#     If all three satisfy the complete-linkage overlap criterion, the final
#     Locus contains all three Hit objects.
#
# anchor:
#     One Hit used as the geometric reference for the locus.
#
#     The anchor is chosen according to interval-overlap relationships and is
#     used for measurements such as ``overlap_to_locus_anchor`` in the evidence
#     table.
#
#     IMPORTANT:
#     The anchor is NOT necessarily the representative biological annotation.
#     The representative determinant is selected separately using configured
#     source priority, followed by coverage, identity and deterministic
#     tie-breaking.
#
# component_size:
#     Number of calls in the original threshold-connected overlap component
#     from which this final complete-linkage locus was derived.
#
#     This field records whether complete linkage had to split a larger
#     overlap-connected group.
#
#     For example:
#
#         A overlaps B above the cutoff
#         B overlaps C above the cutoff
#         A does NOT overlap C above the cutoff
#
#     All three calls belong to one connected component:
#
#         A ---- B ---- C
#
#     but complete linkage does not allow A, B and C to form one locus because
#     every pair within a final cluster must satisfy the overlap cutoff.
#
#     The final result might therefore be:
#
#         Locus 1: hits = [A, B], component_size = 3
#         Locus 2: hits = [C],    component_size = 3
#
#     Thus:
#
#         component_size == len(hits)
#
#     means that the connected component remained intact, whereas:
#
#         component_size > len(hits)
#
#     indicates that complete linkage partitioned a larger connected component
#     and thereby prevented transitive chaining.
#
# locus_id:
#     HarmonizeAMR identifier assigned after clustering and deterministic locus
#     ordering. It is initially empty because the final ID is created only
#     after the locus structure is known.
#
# Example final object:
#
#     Locus(
#         hits=[hit1, hit2, hit3],
#         anchor=hit2,
#         component_size=4,
#         locus_id="AMR-P1-00001",
#     )
#
# In this example, three calls belong to the final locus, but they originated
# from a connected component containing four calls. Complete linkage therefore
# separated at least one call from the final cluster.
# =============================================================================

@dataclass
class Locus:
    """Represent one final genomic locus produced by interval clustering.

    A locus retains all supporting normalized ``Hit`` records so that source
    support, annotation agreement, quantitative evidence and provenance can be
    evaluated after clustering.

    ``anchor`` is the geometrically representative interval used for
    overlap-based evidence calculations. It is distinct from the
    source-priority representative hit used for the final biological
    annotation.

    ``component_size`` records the size of the original threshold-connected
    overlap component. If it exceeds ``len(hits)``, complete-linkage clustering
    partitioned that component because not every pair of calls satisfied the
    reciprocal-overlap requirement.

    ``locus_id`` is assigned later, after final loci have been deterministically
    ordered.
    """

    hits: List[Hit]
    anchor: Hit
    component_size: int = 1
    locus_id: str = ""
    

@dataclass(frozen=True)
class InputReport:
    """Describe one parsed input file for logging and reproducibility."""

    path: str
    detected_format: str
    data_rows: int

# =============================================================================
# NORMALIZE HARMLESS FORMATTING DIFFERENCES BEFORE NOMENCLATURE MATCHING
# =============================================================================
# Purpose:
#     Normalize harmless formatting differences before nomenclature matching.
#
#     This comparison-only cleanup does not alter the labels written to output.
#     Underscores are treated as spaces so database spellings such as
#     ``Clostridioides_difficile_nimB`` and ``Clostridioides difficile nimB``
#     can be evaluated by the same biological equivalence rules.
#
#     Comparison-only cleanup: it standardizes spacing and underscores without
#     modifying the source label that will be written to evidence.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================

def comparison_text(value: str) -> str:
    """Normalize harmless formatting differences before nomenclature matching.

    This comparison-only cleanup does not alter the labels written to output.
    Underscores are treated as spaces so database spellings such as
    ``Clostridioides_difficile_nimB`` and ``Clostridioides difficile nimB``
    can be evaluated by the same biological equivalence rules.
    """

    text = clean_text(value)
    text = text.replace("_", " ")
    return re.sub(r"\s+", " ", text).strip()


# ---------------------------------------------------------------------------
# Determinant nomenclature harmonization
# ---------------------------------------------------------------------------
#
# Known naming differences between AMR callers and databases are handled here.
# These rules affect concordance assessment only. Original determinant and
# family labels are retained unchanged in the output.
#
# Add equivalence rules only when the biological relationship is established.
#

# Some databases report beta-lactamase determinants with the conventional
# ``bla`` prefix, whereas others omit it, e.g. blaCDD-1 versus CDD-1.
BETA_LACTAMASE_PREFIX_RE = re.compile( 
    r"^bla(?=[A-Za-z0-9])",
    re.IGNORECASE,
)


# Determinant-level aliases for established equivalent names.
DETERMINANT_EQUIVALENCE_RULES = (
    # CARD/database formatting:
    #   Clostridioides difficile nimB
    #   Clostridioides_difficile_nimB
    #   -> nimB
    (
        re.compile(
            r"^Clostridioides\s+difficile\s+nimB$",
            re.IGNORECASE,
        ),
        "nimB",
    ),

    # CARD/database formatting:
    #   Clostridioides difficile cplR
    #   Clostridioides_difficile_cplR
    #   -> cplR
    (
        re.compile(
            r"^Clostridioides\s+difficile\s+cplR$",
            re.IGNORECASE,
        ),
        "cplR",
    ),

    # Established ANT(6)-Ia / aadE nomenclature.
    # ARG-ANNOT may omit parentheses and report ant6-Ia.
    # https://card.mcmaster.ca/ontology/36364
    (
        re.compile(
            r"^(?:aadE|ant\(6\)-Ia|ant6-Ia)$",
            re.IGNORECASE,
        ),
        "ant(6)-Ia",
    ),
)


# =============================================================================
# REMOVE A LEADING CARD BINOMIAL SPECIES NAME FOR DETERMINANT COMPARISON
# =============================================================================
# Purpose:
#     Remove a leading CARD binomial species name for determinant comparison.
#
#     CARD sometimes embeds the organism name in an otherwise ordinary gene
#     label, for example ``Staphylococcus aureus norA``.  The original label is
#     retained in evidence; only the comparison key drops a clear Latin binomial
#     prefix so it can agree with ``norA`` reported by other sources.
#
#     CARD sometimes prefixes a gene with an organism binomial. Removing that
#     prefix only in the concordance key allows biologically equivalent labels
#     to agree while preserving the original CARD text.
#
# Inputs:
#     label (str): input used by this operation.
#     source (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def strip_card_species_prefix_for_comparison(label: str, source: str) -> str:
    """Remove a leading CARD binomial species name for determinant comparison.

    CARD sometimes embeds the organism name in an otherwise ordinary gene
    label, for example ``Staphylococcus aureus norA``.  The original label is
    retained in evidence; only the comparison key drops a clear Latin binomial
    prefix so it can agree with ``norA`` reported by other sources.
    """

    if source not in {"CARD-RGI", "ABRicate-CARD"}:
        return label
    text = comparison_text(label)
    match = re.match(
        r"^[A-Z][A-Za-z.-]+\s+[a-z][A-Za-z.-]+\s+(.+)$",
        text,
    )
    return match.group(1).strip() if match else text

# =============================================================================
# REMOVE KNOWN SOURCE-SPECIFIC PRESENTATION DECORATIONS
# =============================================================================
# Purpose:
#     Remove known source-specific presentation decorations.
#
#     Removes presentation decorations known to specific ABRicate databases
#     before determinant comparison; output provenance remains unchanged.
#
# Inputs:
#     hit (Hit): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def cleaned_determinant_label(hit: Hit) -> str:
    """Remove known source-specific presentation decorations."""

    label = strip_card_species_prefix_for_comparison(
        hit.determinant.strip(), hit.source
    )

    if hit.source == "ABRicate-ARGANNOT":
        # Examples:
        #   (AGly)ant6-Ia -> ant6-Ia
        #   (Tet)tetO     -> tetO
        #   (Flq)qnrB5   -> qnrB5
        label = re.sub(r"^\([^)]*\)", "", label)

    if hit.source.startswith("ABRicate-"):
        # Remove database record-number suffixes such as:
        #   ant(6)-Ia_1 -> ant(6)-Ia
        #   cfr(C)_2    -> cfr(C)
        #   qnrB19_1    -> qnrB19
        #
        # This affects concordance comparison only; the reported label remains
        # unchanged in evidence/locus_evidence.tsv and integrated-locus provenance.
        label = re.sub(r"_\d+$", "", label)

    return label

# =============================================================================
# APPLY EXPLICITLY DEFINED DETERMINANT-NAME EQUIVALENCES
# =============================================================================
# Purpose:
#     Apply explicitly defined determinant-name equivalences.
#
#     Applies only explicitly curated nomenclature equivalences, avoiding broad
#     heuristic aliasing that could merge distinct determinants.
#
# Inputs:
#     label (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def apply_determinant_equivalence_rules(label: str) -> str:
    """Apply explicitly defined determinant-name equivalences."""

    label = comparison_text(label)

    for pattern, replacement in DETERMINANT_EQUIVALENCE_RULES:
        if pattern.fullmatch(label):
            return replacement

    return label

# =============================================================================
# IGNORE THE OPTIONAL ``BLA`` PREFIX DURING DETERMINANT COMPARISON
# =============================================================================
# Purpose:
#     Ignore the optional ``bla`` prefix during determinant comparison.
#
#     Treats optional beta-lactamase "bla" prefixes as formatting for comparison
#     while leaving allele and family information significant.
#
# Inputs:
#     label (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def remove_bla_prefix_for_comparison(label: str) -> str:
    """Ignore the optional ``bla`` prefix during determinant comparison."""

    return BETA_LACTAMASE_PREFIX_RE.sub("", label.strip())

# =============================================================================
# RETURN THE DETERMINANT-LEVEL CONCORDANCE KEY
# =============================================================================
# Purpose:
#     Return the determinant-level concordance key.
#
#     Original determinant names are never modified. Source-specific formatting,
#     explicitly defined aliases and the optional ``bla`` prefix are ignored
#     only when comparing annotations. Allele numbers remain significant.
#
#     Builds the determinant key used by annotation concordance, not by genomic
#     clustering. Coordinates determine clustering; this key determines whether
#     source labels agree.
#
# Inputs:
#     hit (Hit): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def determinant_key(hit: Hit) -> str:
    """Return the determinant-level concordance key.

    Original determinant names are never modified. Source-specific formatting,
    explicitly defined aliases and the optional ``bla`` prefix are ignored only
    when comparing annotations. Allele numbers remain significant.
    """

    label = cleaned_determinant_label(hit)
    label = apply_determinant_equivalence_rules(label)
    label = remove_bla_prefix_for_comparison(label)

    return normalize_label(label)


MEGARES_NONCOMPARABLE_CLASS_KEYS = {
    "multidrugresistance",
    "drugandbiocideresistance",
    "drugandbiocideandmetalresistance",
    "drugandmetalresistance",
}


def megares_class_is_noncomparable(value: str) -> bool:
    """Return whether a MEGARes hierarchy class is too broad for comparison."""

    return normalize_label(comparison_text(value)) in MEGARES_NONCOMPARABLE_CLASS_KEYS


def concordance_resistance_class_key(hit: Hit) -> Optional[Tuple[str, ...]]:
    """Return a class comparison key, or ``None`` for neutral MEGARes metadata.

    Broad MEGARes hierarchy labels remain visible in evidence but do not count
    as specific antimicrobial-class annotations when consistency is assessed.
    """

    if hit.source == "ABRicate-MEGARES" and megares_class_is_noncomparable(
        hit.resistance_class
    ):
        return None
    return resistance_class_key(hit.resistance_class)


# =============================================================================
# SERIALIZE NONEMPTY COMPARISON KEYS IN STABLE, HUMAN-AUDITABLE FORM
# =============================================================================
# Purpose:
#     Serialize nonempty comparison keys in stable, human-auditable form.
#
#     Produces audit-friendly text from internal comparison keys so users can
#     inspect which normalized values were compared.
#
# Inputs:
#     keys (Iterable[object]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def display_comparison_keys(keys: Iterable[object]) -> str:
    """Serialize nonempty comparison keys in stable, human-auditable form."""

    values = set()
    for key in keys:
        if isinstance(key, tuple):
            value = " + ".join(str(part) for part in key if part)
        else:
            value = str(key or "")
        if value:
            values.add(value)
    return "; ".join(sorted(values))

# =============================================================================
# PARSE A POSITIVE INTEGER AND PRODUCE A CONTEXTUAL VALIDATION ERROR
# =============================================================================
# Purpose:
#     Parse a positive integer and produce a contextual validation error.
#
#     Used for required genomic coordinates and optional positive integer fields
#     at the normalized-input boundary.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#     field (str): input used by this operation.
#     context (str): input used by this operation.
#     required (bool): input used by this operation.
#
# Returns:
#     Optional[int].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def parse_integer(value: str, field: str, context: str, required: bool) -> Optional[int]:
    """Parse a positive integer and produce a contextual validation error."""

    text = clean_text(value)
    if not text:
        if required:
            raise IntegrationError(f"{context}: missing required {field}")
        return None
    try:
        number = int(text)
    except ValueError as exc:
        raise IntegrationError(f"{context}: {field} must be an integer, found {text!r}") from exc
    if number < 1:
        raise IntegrationError(f"{context}: {field} must be >= 1, found {number}")
    return number

# =============================================================================
# INFER COMMA OR TAB DELIMITERS, PREFERRING THE FILENAME EXTENSION
# =============================================================================
# Purpose:
#     Infer comma or tab delimiters, preferring the filename extension.
#
#     Supports exact-schema normalized input stored as TSV or CSV while
#     preferring deterministic filename-based detection.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     sample (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def infer_delimiter(path: Path, sample: str) -> str:
    """Infer comma or tab delimiters, preferring the filename extension."""

    if path.suffix.lower() == ".csv":
        return ","
    if path.suffix.lower() in {".tsv", ".txt", ".tab"}:
        return "\t"
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t").delimiter
    except csv.Error:
        return "\t"

# =============================================================================
# PARSE EITHER ``PATH`` OR ``SOURCE=PATH`` COMMAND-LINE INPUT SYNTAX
# =============================================================================
# Purpose:
#     Parse either ``PATH`` or ``SOURCE=PATH`` command-line input syntax.
#
#     Supports both PATH and SOURCE=PATH syntax. The forced source affects only
#     the source field assigned while reading that file.
#
# Inputs:
#     spec (str): input used by this operation.
#
# Returns:
#     Tuple[Optional[str], Path].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def parse_input_spec(spec: str) -> Tuple[Optional[str], Path]:
    """Parse either ``PATH`` or ``SOURCE=PATH`` command-line input syntax."""

    if "=" in spec:
        source, raw_path = spec.split("=", 1)
        source = source.strip()
        if not source:
            raise IntegrationError(f"Invalid input specification {spec!r}: source before '=' is empty")
        return source, Path(raw_path).expanduser()
    return None, Path(spec).expanduser()

# =============================================================================
# READ EXACT-SCHEMA NORMALIZED TABLES AND CONSTRUCT VALIDATED HIT OBJECTS
# =============================================================================
# Purpose:
#     Read exact-schema normalized tables and construct validated Hit objects.
#
#     Caller-specific interpretation is intentionally absent here. Every input
#     must already use ``NORMALIZED_FIELDS``, normally produced by
#     ``normalize_hits.py``. This function performs only defensive validation at
#     the integration boundary: required fields, coordinates, percentages,
#     strand values and provenance are checked before ``Hit`` construction.
#
#     Formal boundary between normalize_hits.py and locus integration. It
#     validates the exact schema and constructs immutable Hit objects without
#     reinterpreting native caller columns.
#
# Inputs:
#     input_specs (Sequence[str]): input used by this operation.
#     allow_empty (bool): input used by this operation.
#
# Returns:
#     Tuple[List[Hit], List[InputReport]].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def read_normalized_hits(
    input_specs: Sequence[str],
    allow_empty: bool = False,
) -> Tuple[List[Hit], List[InputReport]]:
    """Read exact-schema normalized tables and construct validated Hit objects.

    Caller-specific interpretation is intentionally absent here. Every input
    must already use ``NORMALIZED_FIELDS``, normally produced by
    ``normalize_hits.py``. This function performs only defensive validation at
    the integration boundary: required fields, coordinates, percentages,
    strand values and provenance are checked before ``Hit`` construction.
    """

    raw_hits: List[Hit] = []
    problems: List[str] = []
    input_reports: List[InputReport] = []
    next_row_id = 1

    for spec in input_specs:
        forced_source, path = parse_input_spec(spec)
        if not path.is_file():
            problems.append(f"Input does not exist or is not a file: {path}")
            continue

        try:
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                sample = handle.read(8192)
                handle.seek(0)
                delimiter = infer_delimiter(path, sample)
                reader = csv.DictReader(handle, delimiter=delimiter)
                if not reader.fieldnames:
                    problems.append(f"{path}: input has no header row")
                    continue
                if list(reader.fieldnames) != NORMALIZED_FIELDS:
                    problems.append(
                        f"{path}: expected the exact HarmonizeAMR normalized schema; "
                        f"found header {reader.fieldnames!r}"
                    )
                    continue

                data_rows = 0
                for line_number, original in enumerate(reader, start=2):
                    context = f"{path}:{line_number}"
                    if original is None or not any(clean_text(value) for value in original.values()):
                        continue
                    data_rows += 1
                    try:
                        row = {
                            name: (
                                str(original.get(name, "") or "").strip()
                                if name == "strand"
                                else clean_text(original.get(name, ""))
                            )
                            for name in NORMALIZED_FIELDS
                        }
                        if forced_source:
                            row["source"] = forced_source

                        sample_id = row["sample"]
                        contig = row["contig"]
                        source = row["source"]
                        determinant = row["determinant"]
                        feature_type = row["feature_type"] or "acquired_gene"

                        for field_name, field_value in (
                            ("sample", sample_id),
                            ("contig", contig),
                            ("source", source),
                            ("determinant", determinant),
                        ):
                            if not field_value:
                                raise IntegrationError(f"{context}: missing required {field_name}")

                        # is_mutation = feature_type == "point_mutation"
                        # position = parse_integer(row["position"], "position", context, required=False)
                        # The normalized hit schema always carries caller genomic coordinates.
                        # Biological mutation positions are represented separately in the variant
                        # schema produced by normalize_variants.py.
                        start_pos = parse_integer(
                            row["start"],
                            "start",
                            context,
                            required=True,
                        )
                        end_pos = parse_integer(
                            row["end"],
                            "end",
                            context,
                            required=True,
                        )

                        assert start_pos is not None and end_pos is not None

                        # if is_mutation:
                        #     if (start_pos is None) != (end_pos is None):
                        #         raise IntegrationError(
                        #             f"{context}: point_mutation requires both start and end when either is supplied"
                        #         )
                        #     if start_pos is None and end_pos is None:
                        #         if position is None:
                        #             raise IntegrationError(
                        #                 f"{context}: point_mutation requires position or start/end"
                        #             )
                        #         start_pos = position
                        #         end_pos = position
                        #     if position is None:
                        #         position = start_pos
                        #     if start_pos is None or end_pos is None:
                        #         raise IntegrationError(
                        #             f"{context}: point_mutation requires position or start/end"
                        #         )
                        # else:
                        #     assert start_pos is not None and end_pos is not None

                        strand = normalize_strand(row["strand"])
                        if start_pos > end_pos:
                            start_pos, end_pos = end_pos, start_pos
                            if strand == ".":
                                strand = "-"

                        raw_hits.append(
                            Hit(
                                row_id=f"H{next_row_id:08d}",
                                sample=sample_id,
                                contig=contig,
                                reported_contig=row["reported_contig"] or contig,
                                start=start_pos,
                                end=end_pos,
                                strand=strand,
                                feature_type=feature_type,
                                source=source,
                                determinant=determinant,
                                determinant_family=row["determinant_family"],
                                resistance_class=row["resistance_class"],
                                resistance_mechanism=row["resistance_mechanism"],
                                identity=parse_percentage(row["identity"], "identity", context),
                                coverage=parse_percentage(row["coverage"], "coverage", context),
                                reported_coverage=row["reported_coverage"],
                                coverage_metric=row["coverage_metric"],
                                database_version=row["database_version"],
                                native_method=row["native_method"],
                                accession=row["accession"],
                                description=row["description"],
                                input_file=str(path.resolve()),
                                input_line=line_number,
                            )
                        )
                        next_row_id += 1
                    except IntegrationError as exc:
                        problems.append(str(exc))

                input_reports.append(
                    InputReport(
                        path=str(path.resolve()),
                        detected_format="normalized",
                        data_rows=data_rows,
                    )
                )
        except (OSError, UnicodeError, csv.Error) as exc:
            problems.append(f"Could not read {path}: {exc}")

    if problems:
        shown = problems[:25]
        suffix = (
            f"\n... and {len(problems) - len(shown)} more problem(s)"
            if len(problems) > len(shown)
            else ""
        )
        raise IntegrationError("Input validation failed:\n- " + "\n- ".join(shown) + suffix)
    if not raw_hits and not allow_empty:
        raise IntegrationError("No valid AMR hits were found in the supplied normalized input files")

    return raw_hits, input_reports

# =============================================================================
# RETURN THE STRICT EQUALITY KEY USED ONLY FOR EXACT-ROW DEDUPLICATION
# =============================================================================
# Purpose:
#     Return the strict equality key used only for exact-row deduplication.
#
#     Defines strict duplicate equality across coordinates, annotations,
#     quantitative evidence and provenance-related fields. It is intentionally
#     narrower than biological locus integration.
#
# Inputs:
#     hit (Hit): input used by this operation.
#
# Returns:
#     Tuple[object, ...].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def exact_duplicate_key(hit: Hit) -> Tuple[object, ...]:
    """Return the strict equality key used only for exact-row deduplication."""

    return (
        hit.sample,
        hit.contig,
        hit.reported_contig,
        hit.start,
        hit.end,
        hit.strand,
        hit.feature_type,
        hit.source,
        normalize_label(hit.determinant),
        normalize_label(hit.determinant_family),
        normalize_label(hit.resistance_class),
        normalize_label(hit.resistance_mechanism),
        hit.identity,
        hit.coverage,
        hit.reported_coverage,
        hit.coverage_metric,
        hit.database_version,
        hit.native_method,
        hit.accession,
        hit.description,
    )

# =============================================================================
# SPLIT RETAINED UNIQUE CALLS FROM EXACT DUPLICATE INPUT ROWS
# =============================================================================
# Purpose:
#     Split retained unique calls from exact duplicate input rows.
#
#     Removes exact repeated input records before clustering and records which
#     retained row each removed duplicate corresponds to.
#
# Inputs:
#     raw_hits (Sequence[Hit]): input used by this operation.
#
# Returns:
#     Tuple[List[Hit], List[Tuple[Hit, str]]].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def split_exact_duplicates(raw_hits: Sequence[Hit]) -> Tuple[List[Hit], List[Tuple[Hit, str]]]:
    """Split retained unique calls from exact duplicate input rows."""

    unique_hits: List[Hit] = []
    duplicates: List[Tuple[Hit, str]] = []
    seen: Dict[Tuple[object, ...], Hit] = {}
    for hit in raw_hits:
        key = exact_duplicate_key(hit)
        retained = seen.get(key)
        if retained is not None:
            duplicates.append((hit, retained.row_id))
            continue
        seen[key] = hit
        unique_hits.append(hit)
    return unique_hits, duplicates

# =============================================================================
# RETURN A CONTENT-DERIVED TIE-BREAK KEY INDEPENDENT OF INPUT ROW ORDER
# =============================================================================
# Purpose:
#     Return a content-derived tie-break key independent of input row order.
#
#     Provides deterministic tie-breaking independent of input row order, making
#     clustering and representative decisions reproducible.
#
# Inputs:
#     hit (Hit): input used by this operation.
#
# Returns:
#     Tuple[str, ...].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def stable_hit_key(hit: Hit) -> Tuple[str, ...]:
    """Return a content-derived tie-break key independent of input row order."""

    return tuple(
        "" if value is None else str(value)
        for value in exact_duplicate_key(hit)
    )

# =============================================================================
# CALCULATE THE MINIMUM RECIPROCAL OVERLAP BETWEEN TWO GENOMIC INTERVALS
# =============================================================================
# Purpose:
#     Calculate the minimum reciprocal overlap between two genomic intervals.
#
#     For Hit 1 = 1000–1800 Hit 2 = 1005–1790
#
#     results are overlap = 786
#
#     786 / 801 = 0.981 786 / 786 = 1.000
#
#     reciprocal overlap = 0.981
#
#     Return overlap divided by both hit lengths, using the smaller fraction.
#
#     Requiring the returned value to be at least 0.70 means that at least 70%
#     of *each* hit is shared. This prevents a short domain fully contained in a
#     much larger feature from being merged merely because the short hit is
#     covered.
#
#     The smaller of overlap/length for the two intervals is used so a short
#     contained feature cannot merge with a much longer call solely because the
#     short call is fully covered.
#
# Inputs:
#     first (Hit): input used by this operation.
#     second (Hit): input used by this operation.
#
# Returns:
#     float.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def reciprocal_overlap(first: Hit, second: Hit) -> float:
    """Calculate the minimum reciprocal overlap between two genomic intervals.
    
    For 
    Hit 1 = 1000–1800
    Hit 2 = 1005–1790
    
    results are 
    overlap = 786
    
    786 / 801 = 0.981
    786 / 786 = 1.000
    
    reciprocal overlap = 0.981
   
    Return overlap divided by both hit lengths, using the smaller fraction.

    Requiring the returned value to be at least 0.70 means that at least 70% of
    *each* hit is shared. This prevents a short domain fully contained in a much
    larger feature from being merged merely because the short hit is covered.
    """

    overlap = max(0, min(first.end, second.end) - max(first.start, second.start) + 1)
    if overlap == 0:
        return 0.0
    return min(overlap / first.length, overlap / second.length)

# =============================================================================
# RETURN WHETHER STRAND INFORMATION ALLOWS TWO INTERVAL HITS TO MERGE
# =============================================================================
# Purpose:
#     Return whether strand information allows two interval hits to merge.
#
#     For example: Hit 1: + Hit 2: +
#
#     gives: True
#
#     while: Hit 1: + Hit 2: -
#
#     normally gives: False unless: ignore_strand = true
#
#     Unknown strand is treated as non-conflicting. Explicit opposite strands
#     remain incompatible unless the user selected ignore_strand.
#
# Inputs:
#     first (Hit): input used by this operation.
#     second (Hit): input used by this operation.
#     ignore_strand (bool): whether explicit strand disagreement should be
#         ignored.
#
# Returns:
#     bool.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def strands_compatible(first: Hit, second: Hit, ignore_strand: bool) -> bool:
    """
    Return whether strand information allows two interval hits to merge.

    For example:
    Hit 1: +
    Hit 2: +

    gives: True

    while:
    Hit 1: +
    Hit 2: -

    normally gives: False unless: ignore_strand = true    
    """

    if ignore_strand or "." in {first.strand, second.strand}:
        return True
    return first.strand == second.strand

# =============================================================================
# APPLY FEATURE-TYPE, STRAND AND RECIPROCAL-OVERLAP COMPATIBILITY RULES
# =============================================================================
# Purpose:
#     Apply feature-type, strand and reciprocal-overlap compatibility rules.
#
#     This is to decide whether two hits are allowed to belong together.
#
#     This function says:
#
#     same sample? AND same contig? AND same feature type? AND compatible
#     strand? AND reciprocal overlap >= cutoff?
#
#     Only when all are true can two hits be grouped.
#
#     Defines pairwise eligibility for threshold connectivity: same sample,
#     contig and feature type, strand-compatible, and reciprocal overlap at or
#     above the cutoff.
#
# Inputs:
#     first (Hit): input used by this operation.
#     second (Hit): input used by this operation.
#     cutoff (float): minimum similarity/overlap threshold required by the
#         operation.
#     ignore_strand (bool): whether explicit strand disagreement should be
#         ignored.
#
# Returns:
#     bool.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def interval_hits_compatible(first: Hit, second: Hit, cutoff: float, ignore_strand: bool) -> bool:
    """
    Apply feature-type, strand and reciprocal-overlap compatibility rules.
    
    This is to decide whether two hits are allowed to belong together. 
    
    This function says:

    same sample?
    AND
    same contig?
    AND
    same feature type?
    AND
    compatible strand?
    AND
    reciprocal overlap >= cutoff?

    Only when all are true can two hits be grouped.
    """

    return (
        first.sample == second.sample
        and first.contig == second.contig
        and first.feature_type == second.feature_type
        and strands_compatible(first, second, ignore_strand)
        and reciprocal_overlap(first, second) >= cutoff
    )

# =============================================================================
# CLUSTER INTERVAL HITS
# =============================================================================
# Purpose:
#     Cluster interval features by deterministic agglomerative complete linkage.
#
#     Cluster similarity is the minimum reciprocal overlap across all cross-
#     cluster hit pairs, with strand-incompatible pairs treated as incompatible.
#     The most similar eligible pair is merged until no pair reaches ``cutoff``.
#     This is invariant to input row order and prevents transitive chaining.
#
#     Implements the core interval integration algorithm: threshold-connected
#     components are partitioned by deterministic agglomerative complete linkage
#     so transitive chains cannot force weakly overlapping calls into one locus.
#
# Inputs:
#     hits (Sequence[Hit]): normalized interval or variant observations
#         supplied to the operation.
#     cutoff (float): minimum similarity/overlap threshold required by the
#         operation.
#     ignore_strand (bool): whether explicit strand disagreement should be
#         ignored.
#
# Returns:
#     List[Locus].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def cluster_interval_hits(hits: Sequence[Hit], cutoff: float, ignore_strand: bool) -> List[Locus]:
    """Cluster interval features by deterministic agglomerative complete linkage.

    Cluster similarity is the minimum reciprocal overlap across all cross-cluster
    hit pairs, with strand-incompatible pairs treated as incompatible. The most
    similar eligible pair is merged until no pair reaches ``cutoff``. This is
    invariant to input row order and prevents transitive chaining.
    """

    groups: MutableMapping[Tuple[str, str, str], List[Hit]] = defaultdict(list)
    for hit in hits:
        groups[(hit.sample, hit.contig, hit.feature_type)].append(hit)

    loci: List[Locus] = []
    for group_key in sorted(groups):
        ordered = sorted(
            groups[group_key],
            key=lambda hit: (
                hit.start, hit.end, hit.strand, hit.source, stable_hit_key(hit)
            ),
        )
        pair_similarity: Dict[Tuple[int, int], float] = {}
        adjacency: Dict[int, set] = {index: set() for index in range(len(ordered))}
        for first_index in range(len(ordered)):
            for second_index in range(first_index + 1, len(ordered)):
                first = ordered[first_index]
                second = ordered[second_index]
                similarity = (
                    reciprocal_overlap(first, second)
                    if strands_compatible(first, second, ignore_strand)
                    else -1.0
                )
                pair_similarity[(first_index, second_index)] = similarity
                if similarity >= cutoff:
                    adjacency[first_index].add(second_index)
                    adjacency[second_index].add(first_index)

        # Complete-linkage merges cannot cross a connected component of the
        # thresholded compatibility graph. Splitting first avoids cubic work
        # across the many unrelated loci normally present on one contig.
        components: List[Tuple[int, ...]] = []
        unseen = set(range(len(ordered)))
        while unseen:
            seed = min(unseen)
            stack = [seed]
            unseen.remove(seed)
            component: List[int] = []
            while stack:
                index = stack.pop()
                component.append(index)
                for neighbor in sorted(adjacency[index], reverse=True):
                    if neighbor in unseen:
                        unseen.remove(neighbor)
                        stack.append(neighbor)
            components.append(tuple(sorted(component)))

        final_clusters: List[Tuple[Tuple[int, ...], int]] = []
        for component in components:
            clusters: List[Tuple[int, ...]] = [(index,) for index in component]
            while True:
                candidates: List[
                    Tuple[float, float, Tuple[Tuple[str, ...], ...], int, int]
                ] = []
                for first_cluster_index in range(len(clusters)):
                    for second_cluster_index in range(first_cluster_index + 1, len(clusters)):
                        first_cluster = clusters[first_cluster_index]
                        second_cluster = clusters[second_cluster_index]
                        similarities = [
                            pair_similarity[(min(first, second), max(first, second))]
                            for first in first_cluster
                            for second in second_cluster
                        ]
                        minimum = min(similarities)

                        # COMPLETE-LINKAGE RULE:
                        # if even one cross-cluster pair falls below the cutoff,
                        # these two clusters are not allowed to merge.
                        if minimum < cutoff:
                            continue
                        merged = tuple(sorted((*first_cluster, *second_cluster)))
                        signature = tuple(
                            stable_hit_key(ordered[index]) for index in merged
                        )
                        candidates.append(
                            (-minimum, -statistics.mean(similarities), signature,
                             first_cluster_index, second_cluster_index)
                        )
                if not candidates:
                    break
                _, _, _, first_cluster_index, second_cluster_index = min(candidates)
                merged = tuple(sorted((
                    *clusters[first_cluster_index],
                    *clusters[second_cluster_index],
                )))
                clusters = [
                    cluster
                    for index, cluster in enumerate(clusters)
                    if index not in {first_cluster_index, second_cluster_index}
                ]
                clusters.append(merged)
                clusters.sort(
                    key=lambda cluster: tuple(
                        stable_hit_key(ordered[index]) for index in cluster
                    )
                )
            final_clusters.extend(
                (cluster, len(component)) for cluster in clusters
            )

        for cluster, component_size in final_clusters:
            members = [ordered[index] for index in cluster]
            loci.append(
                Locus(
                    hits=members,
                    anchor=choose_anchor(members),
                    component_size=component_size,
                )
            )

    return loci

# =============================================================================
# CHOOSE THE INTERVAL MEDOID USED TO DESCRIBE CLUSTER MEMBERSHIP
# =============================================================================
# Purpose:
#     Choose the interval medoid used to describe cluster membership.
#
#     The medoid is the hit with the greatest mean reciprocal overlap to all
#     other hits. Ties favor longer intervals and then stable call content. It
#     is used only for overlap-to-anchor reporting; the integrated table uses
#     the coordinates of the configurable representative source call.
#
#     Selects a medoid-like call used only to describe overlap of members to the
#     locus anchor; it is distinct from the source-priority representative
#     annotation.
#
# Inputs:
#     hits (Sequence[Hit]): normalized interval or variant observations
#         supplied to the operation.
#
# Returns:
#     Hit.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def choose_anchor(hits: Sequence[Hit]) -> Hit:
    """Choose the interval medoid used to describe cluster membership.

    The medoid is the hit with the greatest mean reciprocal overlap to all
    other hits. Ties favor longer intervals and then stable call content.
    It is used only for overlap-to-anchor reporting; the integrated table uses
    the coordinates of the configurable representative source call.
    """

    if len(hits) == 1:
        return hits[0]

    def score(candidate: Hit) -> Tuple[float, int, Tuple[str, ...]]:
        """Rank one possible locus anchor by mean reciprocal overlap, interval length, and stable content.

        The score is used only inside ``choose_anchor()``. Higher average overlap
        is preferred, then longer intervals, while ``stable_hit_key`` supplies a
        deterministic final tie-break independent of input row order.
        """
        """Rank an anchor by mean overlap, length and stable call content."""

        overlaps = [reciprocal_overlap(candidate, other) for other in hits if other is not candidate]
        return (statistics.mean(overlaps), candidate.length, stable_hit_key(candidate))

    return max(hits, key=score)

# =============================================================================
# CHOOSE THE SOURCE-PRIORITY CALL THAT REPRESENTS AN INTEGRATED LOCUS
# =============================================================================
# Purpose:
#     Choose the source-priority call that represents an integrated locus.
#
#     Source priority is applied before coverage/identity tie-breakers. Thus an
#     AMRFinderPlus call represents a locus whenever AMRFinderPlus supports that
#     locus under the default priority. Lower-priority calls remain supporting
#     evidence and still contribute to agreement/support statistics.
#
#     Selects the reported call used for concise locus coordinates/annotation
#     using source priority, then coverage, identity and deterministic stable
#     tie-breaking.
#
# Inputs:
#     locus (Locus): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Hit.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def choose_representative_hit(locus: Locus, priority: Mapping[str, int]) -> Hit:
    """Choose the source-priority call that represents an integrated locus.

    Source priority is applied before coverage/identity tie-breakers. Thus an
    AMRFinderPlus call represents a locus whenever AMRFinderPlus supports that
    locus under the default priority. Lower-priority calls remain supporting
    evidence and still contribute to agreement/support statistics.
    """

    # Python compares these tuple fields from left to right.
    #
    # Therefore source rank is decisive first. Coverage is examined only when
    # source ranks tie, and identity only when both source rank and coverage tie.
    return min(
        locus.hits,
        key=lambda hit: (
            source_rank(hit.source, priority),
            -(hit.coverage if hit.coverage is not None else -1),
            -(hit.identity if hit.identity is not None else -1),
            hit.source.lower(),
            stable_hit_key(hit),
        ),
    )

# =============================================================================
# CLASSIFY DETERMINANT/CLASS AGREEMENT AND CHOOSE A REPRESENTATIVE CALL
# =============================================================================
# Purpose:
#     Classify determinant/class agreement and choose a representative call.
#
#     Assesses determinant and resistance-class agreement across all source
#     calls assigned to a locus while keeping representative-source selection
#     separate from concordance status.
#
# Inputs:
#     locus (Locus): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Dict[str, object].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def annotation_summary(locus: Locus, priority: Mapping[str, int]) -> Dict[str, object]:
    """Classify locus annotation consistency and choose a representative call.

    Multi-source loci are first compared at determinant level. When determinant
    labels vary, complete resistance-class annotations provide a second, broader
    comparison level. The public status is self-contained in one field, for
    example ``Consistent determinant annotation``, ``Consistent class
    annotation`` or ``Variable annotation``.
    """

    ordered_hits = sorted(
        locus.hits,
        key=lambda hit: (
            source_rank(hit.source, priority),
            -(hit.coverage if hit.coverage is not None else -1),
            -(hit.identity if hit.identity is not None else -1),
            hit.source.lower(),
            stable_hit_key(hit),
        ),
    )
    sources = ordered_unique(hit.source for hit in ordered_hits)
    labels = ordered_unique(hit.determinant for hit in ordered_hits)

    label_keys = {
        determinant_key(hit)
        for hit in ordered_hits
        if hit.determinant
    }
    comparable_class_pairs = [
        (hit, concordance_resistance_class_key(hit))
        for hit in ordered_hits
    ]
    comparable_class_pairs = [
        (hit, key) for hit, key in comparable_class_pairs if key is not None
    ]
    class_keys = [key for _, key in comparable_class_pairs]
    classes = {key for key in class_keys if key}
    comparable_class_sources = {
        hit.source for hit, key in comparable_class_pairs if key
    }
    class_complete = bool(comparable_class_pairs) and all(
        key for _, key in comparable_class_pairs
    )

    per_source_conflict = False
    for source in sources:
        source_hits = [hit for hit in ordered_hits if hit.source == source]
        determinant_values = {
            determinant_key(hit) for hit in source_hits if determinant_key(hit)
        }
        class_values = {
            key
            for hit in source_hits
            for key in [concordance_resistance_class_key(hit)]
            if key
        }
        if len(determinant_values) > 1 or len(class_values) > 1:
            per_source_conflict = True
            break

    if len(sources) == 1:
        status = ANNOTATION_NOT_ASSESSABLE
    elif len(label_keys) == 1:
        status = ANNOTATION_CONSISTENT_DETERMINANT
    elif (
        class_complete
        and len(comparable_class_sources) >= 2
        and len(classes) == 1
    ):
        status = ANNOTATION_CONSISTENT_CLASS
    elif class_complete and len(comparable_class_sources) >= 2:
        status = ANNOTATION_VARIABLE
    else:
        status = ANNOTATION_INSUFFICIENT

    representative = choose_representative_hit(locus, priority)

    # Keep the representative source annotation exactly as supplied by the
    # normalized source table.
    representative_class = representative.resistance_class
    
    
    reported_class_groups: List[str] = []
    for source in sources:
        source_values = ordered_unique(
            hit.resistance_class
            for hit in ordered_hits
            if hit.source == source and hit.resistance_class
        )
        # Preserve the source-reported class terminology in integrated output.
        # Preserve source-reported terminology exactly in integrated output.
        if source_values:
            reported_class_groups.append(
                f"{source}: {'; '.join(source_values)}"
            )
            
    return {
        "representative_source": representative.source,
        "representative_determinant": representative.determinant,
        "representative_family": representative.determinant_family,
        "representative_class": representative_class,
        
    
        "annotation_status": status,
        "class_metadata_complete": "yes" if class_complete else "no",
        "within_source_annotation_conflict": "yes" if per_source_conflict else "no",
        "determinant_comparison_keys": display_comparison_keys(label_keys),
        "resistance_class_comparison_keys": display_comparison_keys(classes),
        "reported_determinants": "; ".join(labels),
        "reported_classes": " // ".join(reported_class_groups),
        "supporting_sources": "; ".join(sources),
        "support_pattern": " | ".join(
            sorted(
                sources,
                key=lambda source: (source_rank(source, priority), source.lower()),
            )
        ),
    }

# =============================================================================
# RETURN A COMPACT, SELF-CONTAINED DESCRIPTION OF LOCUS CLUSTERING
# =============================================================================
# Purpose:
#     Return a compact, self-contained description of locus clustering.
#
#     Summarizes whether a locus was a single call, a direct multi-source
#     overlap or the result of partitioning a larger threshold-connected
#     component.
#
# Inputs:
#     locus (Locus): input used by this operation.
#     cutoff (float): minimum similarity/overlap threshold required by the
#         operation.
#     minimum_pairwise_overlap (Optional[float]): input used by this
#         operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def clustering_assessment(
    locus: Locus,
    cutoff: float,
    minimum_pairwise_overlap: Optional[float],
) -> str:
    """Return a compact, self-contained description of locus clustering."""

    locus_size = len(locus.hits)
    component_size = max(locus.component_size, locus_size)
    cutoff_text = f"{cutoff:.2f}"
    partitioned = component_size > locus_size

    if partitioned:
        prefix = (
            "Complete-linkage partitioned overlap-connected group "
            f"(component n={component_size}; resulting locus n={locus_size}"
        )
        if locus_size == 1:
            return (
                prefix
                + "; separated because the complete-linkage criterion was not "
                + f"satisfied; cutoff={cutoff_text})"
            )
        if locus_size == 2:
            overlap = minimum_pairwise_overlap
            overlap_text = "NA" if overlap is None else f"{overlap:.2f}"
            return (
                prefix
                + f"; reciprocal overlap={overlap_text}; cutoff={cutoff_text})"
            )
        overlap_text = (
            "NA"
            if minimum_pairwise_overlap is None
            else f"{minimum_pairwise_overlap:.2f}"
        )
        return (
            prefix
            + f"; minimum pairwise overlap={overlap_text}; cutoff={cutoff_text})"
        )

    if locus_size == 1:
        return "Not applicable (single call)"

    if locus_size == 2:
        overlap_text = (
            "NA"
            if minimum_pairwise_overlap is None
            else f"{minimum_pairwise_overlap:.2f}"
        )
        return (
            "Pairwise overlap passed "
            f"(n=2; reciprocal overlap={overlap_text}; cutoff={cutoff_text})"
        )

    overlap_text = (
        "NA"
        if minimum_pairwise_overlap is None
        else f"{minimum_pairwise_overlap:.2f}"
    )
    return (
        "Complete-linkage passed "
        f"(n={locus_size}; minimum pairwise overlap={overlap_text}; "
        f"cutoff={cutoff_text})"
    )

# =============================================================================
# INTEGRATE INTERVAL-BASED DETERMINANTS INTO NONREDUNDANT GENOMIC LOCI
# =============================================================================
# Purpose:
#     Integrate interval-based determinants into nonredundant genomic loci.
#
#     Sequence variants are intentionally excluded from this engine. They are
#     normalized by ``normalize_variants.py`` and reconciled by
#     ``integrate_variants()`` so interval overlap and variant identity never
#     get mixed into one clustering rule.
#
#     Converts clustered Hit objects into integrated-locus records and an
#     evidence-membership map that links each retained source call back to its
#     locus.
#
# Inputs:
#     hits (Sequence[Hit]): normalized interval or variant observations
#         supplied to the operation.
#     cutoff (float): minimum similarity/overlap threshold required by the
#         operation.
#     ignore_strand (bool): whether explicit strand disagreement should be
#         ignored.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     Tuple[List[Dict[str, object]], Dict[str, Dict[str, object]]].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def integrate_hits(
    hits: Sequence[Hit],
    cutoff: float,
    ignore_strand: bool,
    priority: Mapping[str, int],
) -> Tuple[List[Dict[str, object]], Dict[str, Dict[str, object]]]:
    """Integrate interval-based determinants into nonredundant genomic loci.

    Sequence variants are intentionally excluded from this engine. They are
    normalized by ``normalize_variants.py`` and reconciled by
    ``integrate_variants()`` so interval overlap and variant identity never get
    mixed into one clustering rule.
    """

    intervals = [
        hit for hit in hits
        if hit.feature_type not in VARIANT_INPUT_FEATURE_TYPES
    ]
    loci = cluster_interval_hits(intervals, cutoff, ignore_strand)
    loci.sort(key=lambda locus: (
        locus.hits[0].sample,
        locus.hits[0].contig,
        min(hit.start for hit in locus.hits),
        max(hit.end for hit in locus.hits),
        locus.hits[0].feature_type,
    ))

    sample_counters: Counter = Counter()
    records: List[Dict[str, object]] = []
    membership: Dict[str, Dict[str, object]] = {}

    for locus in loci:
        representative = choose_representative_hit(locus, priority)
        sample_counters[representative.sample] += 1
        safe_sample = re.sub(r"[^A-Za-z0-9_.-]+", "_", representative.sample).strip("_") or "sample"
        locus.locus_id = f"AMR-{safe_sample}-{sample_counters[representative.sample]:05d}"
        summary = annotation_summary(locus, priority)
        sources = set(hit.source for hit in locus.hits)
        min_pairwise: Optional[float] = None
        if len(locus.hits) > 1:
            pairwise = [
                reciprocal_overlap(locus.hits[i], locus.hits[j])
                for i in range(len(locus.hits))
                for j in range(i + 1, len(locus.hits))
            ]
            min_pairwise = min(pairwise)

        identities = [hit.identity for hit in locus.hits if hit.identity is not None]
        coverages = [hit.coverage for hit in locus.hits if hit.coverage is not None]
        versions = ordered_unique(hit.database_version for hit in locus.hits)
        strands = {hit.strand for hit in locus.hits if hit.strand != "."}
        integrated_strand = next(iter(strands)) if len(strands) == 1 else "."
        representative_strand = representative.strand if representative.strand != "." else integrated_strand

        record: Dict[str, object] = {
            "locus_id": locus.locus_id,
            "sample": representative.sample,
            "contig": representative.contig,
            "start": representative.start,
            "end": representative.end,
            "strand": representative_strand,
            "feature_type": representative.feature_type,
            **summary,
            "supporting_source_count": len(sources),
            "minimum_pairwise_reciprocal_overlap": min_pairwise,
            "best_identity_percent": max(identities) if identities else None,
            "best_coverage_percent": max(coverages) if coverages else None,
            # Retained internally for provenance summaries, although omitted
            # from the microbiologist-facing integrated_loci.tsv.
            "database_versions": "; ".join(versions),
        }
        records.append(record)

        assessment = clustering_assessment(locus, cutoff, min_pairwise)
        show_anchor_overlap = len(sources) > 1
        for hit in locus.hits:
            membership[hit.row_id] = {
                "locus_id": locus.locus_id,
                "clustering_assessment": assessment,
                "overlap_to_locus_anchor": (
                    reciprocal_overlap(hit, locus.anchor)
                    if show_anchor_overlap
                    else None
                ),
                "locus_annotation_status": summary["annotation_status"],
                "locus_representative_determinant": summary["representative_determinant"],
            }

    return records, membership

# =============================================================================
# YIELD SOURCE EVIDENCE WITH MICROBIOLOGIST-FACING LOCUS CONTEXT
# =============================================================================
# Purpose:
#     Yield source evidence with microbiologist-facing locus context.
#
#     Exports every retained source call with its integrated-locus context.
#     Source determinant/class/mechanism values are preserved rather than
#     display-harmonized.
#
# Inputs:
#     hits (Sequence[Hit]): normalized interval or variant observations
#         supplied to the operation.
#     membership (Mapping[str, Mapping[str, object]]): input used by this
#         operation.
#
# Returns:
#     Iterator[Dict[str, object]].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def supporting_evidence_rows(
    hits: Sequence[Hit],
    membership: Mapping[str, Mapping[str, object]],
) -> Iterator[Dict[str, object]]:
    """Yield source evidence with microbiologist-facing locus context."""

    for hit in sorted(
        hits,
        key=lambda item: (
            membership[item.row_id]["locus_id"],
            item.source,
            item.input_file,
            item.input_line,
        ),
    ):
        assigned = membership[hit.row_id]
        coverage_value: object = hit.coverage
        if coverage_value is None and clean_text(hit.reported_coverage):
            coverage_value = clean_text(hit.reported_coverage).rstrip("%")

        accession = hit.accession
        if hit.source == "CARD-RGI" and accession and not accession.startswith("ARO:"):
            accession = f"ARO:{accession}"

        yield {
            "locus_id": assigned["locus_id"],
            "locus_annotation_status": assigned["locus_annotation_status"],
            "locus_representative_determinant": assigned["locus_representative_determinant"],
            "clustering_assessment": assigned["clustering_assessment"],
            "overlap_to_locus_anchor": assigned["overlap_to_locus_anchor"],
            "sample": hit.sample,
            "contig": hit.contig,
            "start": hit.start,
            "end": hit.end,
            "strand": hit.strand,
            "feature_type": hit.feature_type,
            "source": hit.source,
            "determinant": hit.determinant,
            "determinant_family": hit.determinant_family,
            "resistance_class": hit.resistance_class,
            "resistance_mechanism": hit.resistance_mechanism,
            "normalized_determinant_key": determinant_key(hit),
            "normalized_class_key": " + ".join(
                concordance_resistance_class_key(hit) or ()
            ),
            "identity_percent": hit.identity,
            "coverage_percent": coverage_value,
            "database_version": hit.database_version,
            "native_method": hit.native_method,
            "accession": accession,
            "description": hit.description,
            "input_file": hit.input_file,
            "input_line": hit.input_line,
        }

# =============================================================================
# YIELD ONLY REMOVED EXACT DUPLICATES AND THE RETAINED ROW THEY DUPLICATE
# =============================================================================
# Purpose:
#     Yield only removed exact duplicates and the retained row they duplicate.
#
#     Exports only exact rows removed before clustering, maintaining
#     traceability to the retained source row.
#
# Inputs:
#     duplicates (Sequence[Tuple[Hit, str]]): input used by this operation.
#
# Returns:
#     Iterator[Dict[str, object]].
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def duplicated_hit_rows(duplicates: Sequence[Tuple[Hit, str]]) -> Iterator[Dict[str, object]]:
    """Yield only removed exact duplicates and the retained row they duplicate."""

    for hit, retained_row_id in duplicates:
        yield {
            "duplicate_of_row_id": retained_row_id,
            "row_id": hit.row_id,
            "sample": hit.sample,
            "contig": hit.contig,
            "reported_contig": hit.reported_contig,
            "start": hit.start,
            "end": hit.end,
            "strand": hit.strand,
            "feature_type": hit.feature_type,
            "source": hit.source,
            "determinant": hit.determinant,
            "input_file": hit.input_file,
            "input_line": hit.input_line,
        }

@dataclass(frozen=True)
class LocusBranchResult:
    """Complete interval-locus branch result returned to the main orchestrator."""

    raw_hits: Sequence[Hit]
    input_reports: Sequence[InputReport]
    hits: Sequence[Hit]
    duplicate_pairs: Sequence[Tuple[Hit, str]]
    loci: Sequence[Mapping[str, object]]
    membership: Mapping[str, Mapping[str, object]]
    evidence_rows: Sequence[Mapping[str, object]]
    duplicate_rows: Sequence[Mapping[str, object]]
    sources: Sequence[str]


# =============================================================================
# RUN THE COMPLETE INTERVAL-LOCUS BRANCH, INCLUDING EVIDENCE CONSTRUCTION
# =============================================================================
# Purpose:
#     Run the complete interval-locus branch, including evidence construction.
#
#     Public branch-level API: read normalized interval calls, remove exact
#     duplicates, cluster loci, integrate annotations and return both integrated
#     records and evidence rows.
#
# Inputs:
#     input_specs (Sequence[str]): input used by this operation.
#     allow_empty (bool): input used by this operation.
#     overlap_cutoff (float): input used by this operation.
#     ignore_strand (bool): whether explicit strand disagreement should be
#         ignored.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     LocusBranchResult.
#
# Module boundary:
#     Interval-locus scientific integration layer; figure display
#     transformations are intentionally excluded.
# =============================================================================
def harmonize_loci(
    input_specs: Sequence[str],
    *,
    allow_empty: bool,
    overlap_cutoff: float,
    ignore_strand: bool,
    priority: Mapping[str, int],
) -> LocusBranchResult:
    """Run the complete interval-locus branch, including evidence construction."""

    raw_hits, input_reports = read_normalized_hits(
        input_specs,
        allow_empty=allow_empty,
    )
    interval_raw_hits = [
        hit for hit in raw_hits
        if hit.feature_type not in VARIANT_INPUT_FEATURE_TYPES
    ]
    hits, duplicate_pairs = split_exact_duplicates(interval_raw_hits)
    loci, membership = integrate_hits(
        hits, overlap_cutoff, ignore_strand, priority
    )
    evidence_rows = list(supporting_evidence_rows(hits, membership))
    duplicate_rows = list(duplicated_hit_rows(duplicate_pairs))
    sources = sorted(
        {hit.source for hit in hits},
        key=lambda source: (source_rank(source, priority), source.casefold()),
    )
    return LocusBranchResult(
        raw_hits=raw_hits,
        input_reports=input_reports,
        hits=hits,
        duplicate_pairs=duplicate_pairs,
        loci=loci,
        membership=membership,
        evidence_rows=evidence_rows,
        duplicate_rows=duplicate_rows,
        sources=sources,
    )
