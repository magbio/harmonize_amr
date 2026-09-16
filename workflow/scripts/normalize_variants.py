#!/usr/bin/env python3
"""Normalize mutation evidence from AMR callers into atomic, traceable variants.

===============================================================================
PURPOSE
===============================================================================

``normalize_variants.py`` is the biological-variant normalization layer of
HarmonizeAMR. It operates after ``normalize_hits.py`` and before the core
cross-source harmonizer. The normalized hit schema contains interval-level
caller evidence but no structured gene/position/ref/alt variant fields; this
script derives that biological representation from the preserved caller
mutation notation and metadata. It separates biological variant identity from
its genomic occurrence and preserves sufficient provenance for auditing.

Primary responsibilities:
    1. parse AMRFinderPlus POINT determinants from normalized hit callsets;
    2. interpret CARD/RGI mutation-oriented records using CARD ``card.json``;
    3. expand observed CARD mutation sets into atomic variants while retaining
       their parent-model/set provenance;
    4. read PointFinder/ResFinder structured JSON and preserve reference/query,
       codon, phenotype, mechanism and note metadata; and
    5. normalize PointFinder phenotype databases into explicit genotype-context
       rules that can be evaluated by HarmonizeAMR.

===============================================================================
CARD INTERPRETATION
===============================================================================

CARD ``card.json`` is used as model metadata, not as sample-level observation.
A mutation listed in a CARD model definition is not reported as present unless
RGI reports corresponding observed mutation evidence for the sample.

For CARD mutation-oriented records:
    - protein and rRNA variant models are interpreted here;
    - protein overexpression models are treated as variant evidence only when
      RGI reports an observed mutation;
    - target naming uses compact CARD-specific rules based on AMR Gene Family,
      model/ARO names and CARD Short Name; and
    - arbitrary prose tokens are not promoted to gene names.

The CARD target resolver intentionally gives higher priority to model/family
wording than to ``CARD_short_name`` because individual CARD records may contain
inconsistent short names. Short names therefore act as a controlled fallback.

===============================================================================
VARIANT REPRESENTATION
===============================================================================

The output schema records both:
    - genomic occurrence: contig, genomic_start, genomic_end, strand; and
    - biological identity: gene/reference region, coordinate system, variant
      position, ref/alt states, consequence type and canonical variant name.

Protein, nucleotide, rRNA, promoter-relative, deletion, insertion, nonsense and
frameshift notation are normalized where the caller supplies sufficient
information. Complex notation that cannot be safely decomposed remains
traceable instead of being silently converted to an unsupported interpretation.

This script does not perform reciprocal-overlap clustering, source-priority
selection, locus collapsing, or final cross-source variant harmonization.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

VERSION = "2.3.0"
MISSING = {"", ".", "-", "na", "n/a", "none", "null"}
VARIANT_FEATURE_TYPES = {"point_mutation", "mutation_set", "variant"}

# Reference coordinates and alleles below are machine inputs used for identity
# and combination matching. Final evidence exports omit these duplicate columns.
# Frameshift details are parsed transiently to build canonical_variant, and are
# not carried as additional normalized columns. PMID/protein-change metadata
# are no longer collected.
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

RULE_FIELDS = [
    "rule_id", "rule_source", "sample", "species", "species_db_key",
    "trigger_gene", "trigger_variant_type", "trigger_variant_region",
    "trigger_coordinate_system", "trigger_start", "trigger_end",
    "trigger_ref", "trigger_alt_set_json",
    "phenotype", "resistance_class", "required_mutation_raw",
    "required_groups_json", "condition_status", "mechanism", "notes",
    "min_abundance_percent", "source_file", "source_line",
]

POINTFINDER_SPECIES_ALIASES = {
    "campylobacter": "campylobacter",
    "campylobacter coli": "campylobacter",
    "campylobacter jejuni": "campylobacter",
    "enterococcus faecalis": "enterococcus_faecalis",
    "enterococcus faecium": "enterococcus_faecium",
    "escherichia coli": "escherichia_coli",
    "e coli": "escherichia_coli",
    "ecoli": "escherichia_coli",
    "helicobacter pylori": "helicobacter_pylori",
    "klebsiella": "klebsiella",
    "klebsiella pneumoniae": "klebsiella",
    "mycobacterium tuberculosis": "mycobacterium_tuberculosis",
    "neisseria gonorrhoeae": "neisseria_gonorrhoeae",
    "plasmodium falciparum": "plasmodium_falciparum",
    "salmonella": "salmonella",
    "salmonella enterica": "salmonella",
    "staphylococcus aureus": "staphylococcus_aureus",
}

SOURCE_FILENAMES = {
    "AMRFinderPlus": "amrfinderplus.tsv",
    "CARD-RGI": "card_rgi.tsv",
    "PointFinder": "pointfinder.tsv",
}


# =============================================================================
# GENERAL TEXT AND IDENTIFIER HELPERS
# =============================================================================
# These helpers normalize missing values, comparison keys, numeric text,
# ordered lists, gene/reference identifiers, and PointFinder species/database
# names. They do not assign AMR biology beyond deterministic syntax cleanup.
# =============================================================================

def clean(value: object) -> str:
    """Normalize common missing-value spellings to an empty string."""
    text = "" if value is None else str(value).strip()
    return "" if text.casefold() in MISSING else text


def normalize_gene(value: str) -> str:
    """Create a case-insensitive alphanumeric key for comparing gene names."""
    return re.sub(r"[^a-z0-9]+", "", clean(value).casefold())


def parse_float(value: object) -> str:
    """Normalize numeric text for output while preserving non-numeric source values."""
    text = clean(value).rstrip("%")
    if not text:
        return ""
    try:
        return f"{float(text):.6g}"
    except ValueError:
        return text


def ordered_unique(values: Iterable[str]) -> List[str]:
    """Return non-empty values in first-seen order with case-insensitive deduplication."""
    result: List[str] = []
    seen: set[str] = set()
    for raw in values:
        value = clean(raw)
        key = value.casefold()
        if value and key not in seen:
            seen.add(key)
            result.append(value)
    return result


def split_semicolon_values(value: str) -> List[str]:
    """Split a semicolon/comma-delimited annotation into cleaned non-empty values."""
    return [part.strip() for part in re.split(r"\s*[;,]\s*", clean(value)) if part.strip()]


def canonical_gene_from_accession(value: str) -> str:
    """Derive a stable gene/reference-region label from PointFinder-style identifiers."""
    text = clean(value).lstrip("#").strip()
    base = re.split(r"_\d+_", text, maxsplit=1)[0]
    promoter = re.match(r"^(.+?)-promoter(?:-size-\d+bp)?$", base, re.I)
    if promoter:
        return promoter.group(1)
    return base


def pointfinder_species_key(species: str, db_root: Path) -> str:
    """Resolve a sample species name to one PointFinder database directory key."""
    raw = clean(species)
    if not raw or raw.casefold() == "other":
        return ""
    folded = re.sub(r"[_\-]+", " ", raw.casefold())
    folded = re.sub(r"\s+", " ", folded).strip()
    alias = POINTFINDER_SPECIES_ALIASES.get(folded, "")
    if alias and (db_root / alias).is_dir():
        return alias
    candidate = re.sub(r"[^a-z0-9]+", "_", folded).strip("_")
    if (db_root / candidate).is_dir():
        return candidate
    available = sorted(path.name for path in db_root.iterdir() if path.is_dir()) if db_root.is_dir() else []
    matches = [name for name in available if candidate.startswith(name) or name.startswith(candidate)]
    return matches[0] if len(matches) == 1 else ""


def read_rna_genes(species_dir: Path) -> set[str]:
    """Read PointFinder RNA gene identifiers for region classification."""
    path = species_dir / "RNA_genes.txt"
    if not path.is_file():
        return set()
    genes: set[str] = set()
    for raw in path.read_text(encoding="utf-8-sig").splitlines():
        value = raw.strip()
        if value and not value.startswith("#"):
            genes.add(normalize_gene(value))
    return genes


# =============================================================================
# VARIANT REGION AND CANONICAL-NAME HELPERS
# =============================================================================
# Classification distinguishes promoter-relative, rRNA, nucleotide and
# protein consequences. Canonical naming then renders a consistent biological
# identifier while retaining the original reported notation when a variant
# cannot be fully structured.
# =============================================================================

def classify_region(
    gene: str,
    reference_region: str,
    position: Optional[int],
    coordinate_system: str,
    reported_variant: str,
    native_method: str = "",
    rna_genes: Optional[set[str]] = None,
) -> str:
    """Classify a parsed variant as promoter, rRNA, coding nucleotide, or coding protein."""
    text = f"{gene} {reference_region} {reported_variant}".casefold()
    if position is not None and position < 0:
        return "promoter"
    if "promoter" in text:
        return "promoter"
    gene_key = normalize_gene(gene)
    region_key = normalize_gene(reference_region)
    if rna_genes and (gene_key in rna_genes or region_key in rna_genes):
        return "rRNA"
    if any(key.startswith(("16s", "23s", "rrs", "rrl")) for key in (gene_key, region_key) if key):
        return "rRNA"
    method_upper = clean(native_method).upper()
    if method_upper.startswith("POINTN") or coordinate_system in {"nucleotide", "promoter_relative"}:
        return "coding_nucleotide"
    return "coding_protein"


def coordinate_prefix(coordinate_system: str, region: str) -> str:
    """Return the canonical notation prefix appropriate for a coordinate system/region."""
    if coordinate_system == "protein":
        return "p."
    if region == "rRNA":
        return "r."
    if region == "promoter":
        return "n."
    return "c."


def canonical_variant_name(
    gene: str,
    coordinate_system: str,
    variant_type: str,
    start: Optional[int],
    end: Optional[int],
    ref: str,
    alt: str,
    region: str,
    reported: str,
    frameshift_first_alt: str = "",
    frameshift_stop_distance: str = "",
) -> str:
    """Render a normalized canonical variant name from structured consequence fields."""
    gene = clean(gene)
    ref = clean(ref)
    alt = clean(alt)
    if not gene or start is None:
        return clean(reported)
    prefix = coordinate_prefix(coordinate_system, region)
    if variant_type in {"substitution", "nonsense"} and ref and alt:
        if coordinate_system == "protein":
            return f"{gene}:{prefix}{ref}{start}{alt}"
        if region == "rRNA":
            # Use the familiar reference-position-alternative form used in AMR
            # mutation nomenclature (for example 23S_A2075G), while the
            # structured fields retain the explicit rRNA coordinate system.
            return f"{gene}:{ref}{start}{alt}"
        return f"{gene}:{prefix}{start}{ref}>{alt}"
    if variant_type == "deletion":
        if end is not None and end != start:
            return f"{gene}:{prefix}{start}_{end}del{ref}" if ref else f"{gene}:{prefix}{start}_{end}del"
        if coordinate_system == "protein" and ref:
            return f"{gene}:{prefix}{ref}{start}del"
        return f"{gene}:{prefix}{start}del{ref}" if ref else f"{gene}:{prefix}{start}del"
    if variant_type == "insertion":
        return f"{gene}:{prefix}{start}ins{alt}" if alt else f"{gene}:{prefix}{start}ins"
    if variant_type == "frameshift":
        first_alt = clean(frameshift_first_alt) or clean(alt)
        stop = clean(frameshift_stop_distance)
        suffix = f"{first_alt}fs" if first_alt else "fs"
        if stop:
            suffix += f"Ter{stop}"
        return f"{gene}:{prefix}{ref}{start}{suffix}" if ref else f"{gene}:{prefix}{start}{suffix}"
    return clean(reported) or f"{gene}:{prefix}{start}"


# =============================================================================
# PARSE ATOMIC VARIANT NOTATION
# =============================================================================
# Parse caller notation into a common structural representation. Supported
# forms include substitutions, nonsense changes, deletions, insertions,
# frameshifts and promoter-relative coordinates. Parsing is deliberately
# syntax-driven: unsupported expressions remain ``complex_unresolved`` rather
# than being guessed from free text.
# =============================================================================

def parse_variant_symbol(
    symbol: str,
    gene_hint: str = "",
    method: str = "",
    reference_region: str = "",
    rna_genes: Optional[set[str]] = None,
) -> Dict[str, object]:
    """Parse AMRFinder/PointFinder/CARD-style atomic variant notation."""

    original = clean(symbol)
    gene = clean(gene_hint)
    body = original

    match = re.match(r"^([^\s]+)\s+([prcn]\.?.+)$", original, re.I)
    explicit_prefix = ""
    if match:
        gene = gene or canonical_gene_from_accession(match.group(1))
        body = match.group(2)
        explicit_prefix = body[:2].lower() if len(body) >= 2 and body[1] == "." else ""
    elif gene and original.startswith(gene + "_"):
        body = original[len(gene) + 1 :]
    elif "_" in original:
        possible_gene, possible_body = original.split("_", 1)
        if not gene:
            gene = canonical_gene_from_accession(possible_gene)
        if normalize_gene(possible_gene) == normalize_gene(gene):
            body = possible_body

    if re.match(r"^[prcn]\.", body, re.I):
        explicit_prefix = body[:2].lower()
    body = re.sub(r"^[prcn]\._?", "", body, flags=re.I).replace(" ", "")

    method_upper = clean(method).upper()
    coordinate_system = "protein"
    if explicit_prefix in {"r.", "c.", "n."} or method_upper.startswith("POINTN") or "NUC" in method_upper or "RNA" in method_upper:
        coordinate_system = "nucleotide"

    result: Dict[str, object] = {
        "gene": gene,
        "variant_type": "complex_unresolved",
        "variant_region": "",
        "coordinate_system": coordinate_system,
        "variant_start": None,
        "variant_end": None,
        "ref": "",
        "alt": "",
        "frameshift_first_alt": "",
        "frameshift_stop_distance": "",
    }

    # Frameshift: F180LfsTer3, Y253CfsTer5, Y253fs.
    m = re.fullmatch(r"([A-Za-z*]+)(-?\d+)([A-Za-z*]*)fs(?:Ter(\d+))?", body, re.I)
    if m:
        ref, pos, first_alt, stop_distance = m.groups()
        result.update(
            variant_type="frameshift",
            variant_start=int(pos), variant_end=int(pos),
            ref=ref.upper(), alt=first_alt.upper(),
            frameshift_first_alt=first_alt.upper(),
            frameshift_stop_distance=stop_distance or "",
        )
    else:
        m = re.fullmatch(r"([A-Za-z*]+)(-?\d+)_([A-Za-z*]+)(-?\d+)del", body, re.I)
        if m:
            ref1, start, ref2, end = m.groups()
            result.update(
                variant_type="deletion", variant_start=int(start), variant_end=int(end),
                ref=f"{ref1.upper()}...{ref2.upper()}", alt="",
            )
        else:
            # Nucleotide deletion HGVS-like notation: -57delA / 123delAT.
            m = re.fullmatch(r"(-?\d+)(?:_(-?\d+))?del([A-Za-z]*)", body, re.I)
            if m:
                start, end, ref = m.groups()
                result.update(
                    variant_type="deletion", variant_start=int(start),
                    variant_end=int(end) if end else int(start), ref=ref.upper(), alt="",
                )
            else:
                # Protein sequence deletion: V27del / ALNQLV129del.
                m = re.fullmatch(r"([A-Za-z*]+)(-?\d+)del", body, re.I)
                if m:
                    ref, start_text = m.groups()
                    start_pos = int(start_text)
                    end_pos = start_pos + len(ref) - 1 if coordinate_system == "protein" and len(ref) > 1 else start_pos
                    result.update(
                        variant_type="deletion", variant_start=start_pos, variant_end=end_pos,
                        ref=ref.upper(), alt="",
                    )
                else:
                    # HGVS-like nucleotide insertion: 123insAT.
                    m = re.fullmatch(r"(-?\d+)(?:_(-?\d+))?ins([A-Za-z*]+)", body, re.I)
                    if m:
                        start, end, alt = m.groups()
                        result.update(
                            variant_type="insertion", variant_start=int(start),
                            variant_end=int(end) if end else int(start), ref="", alt=alt.upper(),
                        )
                    else:
                        # NCBI protein insertion shorthand P64PSFLY.
                        m = re.fullmatch(r"([A-Za-z*]+)(-?\d+)([A-Za-z*]+)", body, re.I)
                        if m:
                            ref, pos, alt = m.groups()
                            ref_upper = ref.upper()
                            alt_upper = alt.upper()
                            if alt.casefold() in {"ter", "*"}:
                                result.update(
                                    variant_type="nonsense", variant_start=int(pos), variant_end=int(pos),
                                    ref=ref_upper, alt="Ter",
                                )
                            elif coordinate_system == "protein" and alt_upper.startswith(ref_upper) and len(alt_upper) > len(ref_upper):
                                result.update(
                                    variant_type="insertion", variant_start=int(pos), variant_end=int(pos),
                                    ref="", alt=alt_upper[len(ref_upper):],
                                )
                            else:
                                result.update(
                                    variant_type="substitution", variant_start=int(pos), variant_end=int(pos),
                                    ref=ref_upper, alt=alt_upper,
                                )
                        else:
                            # Nucleotide HGVS-like substitution: -8T>A / 1401A>G.
                            m = re.fullmatch(r"(-?\d+)([A-Za-z]+)>([A-Za-z]+)", body, re.I)
                            if m:
                                pos, ref, alt = m.groups()
                                result.update(
                                    variant_type="substitution", variant_start=int(pos), variant_end=int(pos),
                                    ref=ref.upper(), alt=alt.upper(), coordinate_system="nucleotide",
                                )

    start = result["variant_start"]
    region = classify_region(
        gene,
        reference_region,
        int(start) if isinstance(start, int) else None,
        str(result["coordinate_system"]),
        original,
        method,
        rna_genes,
    )
    result["variant_region"] = region
    if region == "promoter":
        result["coordinate_system"] = "promoter_relative"
    elif region in {"rRNA", "coding_nucleotide"}:
        result["coordinate_system"] = "nucleotide"
    return result


def blank_variant() -> Dict[str, str]:
    """Create an empty record containing every field in the atomic variant schema."""
    return {field: "" for field in VARIANT_FIELDS}


# =============================================================================
# CARD MODEL METADATA AND TARGET RESOLUTION
# =============================================================================
# Load only the CARD metadata needed for mutation normalization and resolve the
# biological sequence carrying an observed RGI mutation. CARD model knowledge
# is kept separate from sample-level observation: ``card.json`` identifies the
# model and target, while observed mutation strings come from RGI evidence.
# =============================================================================

def load_card_lookup(card_json: Optional[Path]) -> Dict[str, Dict[str, str]]:
    """Load the small CARD metadata subset needed for mutation target naming."""

    if card_json is None:
        return {}
    path = card_json.expanduser()
    if not path.is_file():
        raise SystemExit(f"CARD card.json does not exist: {path}")
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SystemExit(f"Could not read CARD card.json {path}: {exc}") from exc

    lookup: Dict[str, Dict[str, str]] = {}
    for model in data.values():
        if not isinstance(model, Mapping):
            continue
        families: List[str] = []
        categories = model.get("ARO_category", {})
        if isinstance(categories, Mapping):
            for category in categories.values():
                if not isinstance(category, Mapping):
                    continue
                if clean(category.get("category_aro_class_name")) == "AMR Gene Family":
                    family = clean(category.get("category_aro_name"))
                    if family:
                        families.append(family)
        info = {
            "model_id": clean(model.get("model_id")),
            "model_type": clean(model.get("model_type")),
            "model_name": clean(model.get("model_name")),
            "aro_name": clean(model.get("ARO_name")),
            "short_name": clean(model.get("CARD_short_name")),
            "family": "; ".join(ordered_unique(families)),
        }
        model_id = info["model_id"]
        aro = clean(model.get("ARO_accession")).removeprefix("ARO:")
        if model_id:
            lookup[f"model:{model_id}"] = info
        if aro:
            lookup[f"aro:{aro}"] = info
    return lookup


def _card_name_contains(name_text: str, candidate: str) -> bool:
    """Return True when a candidate occurs as a complete CARD name token."""

    candidate = clean(candidate)
    if not candidate:
        return False
    return bool(
        re.search(
            rf"(?<![A-Za-z0-9]){re.escape(candidate)}(?![A-Za-z0-9])",
            clean(name_text),
            re.I,
        )
    )


def card_mutation_target(
    row: Mapping[str, str],
    card_lookup: Mapping[str, Mapping[str, str]],
) -> str:
    """Resolve CARD mutation targets with compact, CARD-specific naming rules.

    Family-derived candidates are accepted only when independently supported
    by CARD model/ARO names. This prevents generic family abbreviations or
    enzyme descriptions from replacing the actual mutated sequence.
    ``CARD_short_name`` is deliberately a fallback because short names can be
    composite and may occasionally disagree with the model/ARO description.
    """


    aro = clean(row.get("accession")).removeprefix("ARO:")
    info = card_lookup.get(f"aro:{aro}") or {}

    family = clean(info.get("family")) or clean(row.get("determinant_family"))
    model_name = clean(info.get("model_name"))
    aro_name = clean(info.get("aro_name"))
    short_name = clean(info.get("short_name"))
    reported_name = re.sub(r"\s*\[[^\]]*\]\s*$", "", clean(row.get("determinant")))
    names = " ; ".join(ordered_unique([model_name, aro_name, reported_name]))

    # 1. Explicit rRNA target.
    match = re.search(r"\b(16S|23S)\s+rRNA\b", f"{family} {names}", re.I)
    if match:
        return f"{match.group(1)}_rRNA"

    # 2. Family ending in an explicit parenthesized gene, validated against
    #    model/ARO naming so generic abbreviations such as (Opr) or (SP) do not
    #    become the mutation target.
    match = re.search(r"\(([A-Za-z][A-Za-z0-9_.-]*)\)\s*$", family)
    if match and _card_name_contains(names, match.group(1)):
        return match.group(1)

    # 3. CARD family wording such as ``fluoroquinolone resistant parC``.
    match = re.search(
        r"\b(?:resistant|resistance)\s+([A-Za-z][A-Za-z0-9_.-]*)\s*$",
        family,
        re.I,
    )
    if match and _card_name_contains(names, match.group(1)):
        return match.group(1)

    # 4. CARD model/ARO naming patterns. Optional intervening words cover
    #    ``pbp2 mutants conferring``, ``inhA mutations conferring`` and
    #    ``pilQ gene conferring`` without ever treating those words as genes.
    patterns = (
        r"\b([A-Za-z][A-Za-z0-9_.-]*)\s+with\s+mutations?\b",
        r"\b([A-Za-z][A-Za-z0-9_.-]*)\s+(?:mutants?|mutations?|gene)\s+conferr(?:ing|s?)\b",
        r"\b([A-Za-z][A-Za-z0-9_.-]*)\s+mutations?\s+confer\b",
        r"\bmutant\s+([A-Za-z][A-Za-z0-9_.-]*)\s+conferr(?:ing|s?)\b",
        r"\b([A-Za-z][A-Za-z0-9_.-]*)\s+conferr(?:ing|s?)\s+resistance\b",
    )
    for pattern in patterns:
        match = re.search(pattern, names, re.I)
        if match:
            return match.group(1)

    # 5. Explicit terminal gene in the model/ARO name, e.g. porin PIB (por).
    match = re.search(r"\(([A-Za-z][A-Za-z0-9_.-]*)\)\s*(?:;|$)", names)
    if match:
        return match.group(1)

    # 6. CARD short-name fallback. For composite short names, choose the
    #    rightmost component independently supported by the model/ARO name.
    #    This resolves Ecol_gyrA_FLO -> gyrA and Type_A_NfxB -> NfxB, while
    #    avoiding Mhom_23S_FLO -> 23S when the CARD model itself is parC.
    if short_name:
        if "_" not in short_name:
            return short_name
        for part in reversed([part for part in short_name.split("_") if part]):
            if _card_name_contains(names, part):
                return part

    # Last-resort label: keep a curator-provided CARD identifier rather than
    # manufacturing a target from arbitrary English prose.
    return short_name or model_name or aro_name or reported_name


def infer_card_gene(row: Mapping[str, str]) -> str:
    """Resolve a CARD mutation target when no external CARD lookup is available.

    This convenience helper applies the same conservative name-based rules used
    by :func:`card_mutation_target`. Normal workflow execution supplies
    ``card.json`` metadata through ``card_mutation_target()``; this helper is
    retained for direct callers and regression tests that provide only a
    normalized CARD row.
    """

    return card_mutation_target(row, {})


# =============================================================================
# CARD OBSERVED-MUTATION EXTRACTION
# =============================================================================
# ``normalize_hits.py`` preserves RGI's observed SNP text and CARD model
# provenance without decomposing the biological variant. The functions below
# recover those observed tokens, resolve the CARD target from ``card.json`` and
# normalized CARD annotations, parse each token through the generic variant
# parser, and retain parent CARD model/set provenance.
# =============================================================================

def extract_card_mutation_tokens(row: Mapping[str, str]) -> List[str]:
    """Extract observed CARD mutation strings preserved by normalize_hits.py."""

    determinant = clean(row.get("determinant"))
    match = re.search(r"\[([^\]]+)\]", determinant)
    raw = match.group(1) if match else ""
    if not raw:
        # RGI SNP text is also retained in the normalized description field.
        description = clean(row.get("description"))
        candidates = [part.strip() for part in description.split(";") if part.strip()]
        raw = next((part for part in candidates if re.search(r"\d", part)), "")

    tokens: List[str] = []
    for token in re.split(r"\s*[,;|/]\s*", raw):
        token = clean(token)
        if not token:
            continue
        parsed = parse_variant_symbol(token)
        if clean(parsed.get("variant_type")) != "complex_unresolved":
            tokens.append(token)
    return ordered_unique(tokens)


def build_callset_variant(
    row: Mapping[str, str], path: Path, line_no: int, reported: str,
    gene_hint: str, source_index: int, parent_tokens: Sequence[str] = (),
) -> Dict[str, str]:
    """Convert one caller-derived mutation observation to a complete atomic variant record."""
    source = clean(row.get("source"))
    method = clean(row.get("native_method"))
    parsed = parse_variant_symbol(reported, gene_hint=gene_hint, method=method)

    gene = clean(parsed.get("gene")) or clean(gene_hint)
    start = parsed.get("variant_start")
    end = parsed.get("variant_end")
    ref = clean(parsed.get("ref"))
    alt = clean(parsed.get("alt"))
    region = clean(parsed.get("variant_region"))
    coord = clean(parsed.get("coordinate_system"))
    vtype = clean(parsed.get("variant_type"))
    fs_alt = clean(parsed.get("frameshift_first_alt"))
    fs_stop = clean(parsed.get("frameshift_stop_distance"))

    out = blank_variant()
    out.update({
        "sample": clean(row.get("sample")),
        "source": source,
        "source_variant_id": f"NV-{source_index:08d}",
        "contig": clean(row.get("contig")),
        "genomic_start": clean(row.get("start")),
        "genomic_end": clean(row.get("end")),
        "strand": clean(row.get("strand")),
        "gene": gene,
        "reference_region": gene,
        "reported_variant": reported,
        "variant_type": vtype,
        "variant_region": region,
        "coordinate_system": coord,
        "variant_start": "" if start is None else str(start),
        "variant_end": "" if end is None else str(end),
        "ref": ref,
        "alt": alt,
        "ref_aa": ref if coord == "protein" else "",
        "alt_aa": alt if coord == "protein" else "",
        "ref_nt": ref if coord in {"nucleotide", "promoter_relative"} and len(ref) == 1 else "",
        "alt_nt": alt if coord in {"nucleotide", "promoter_relative"} and len(alt) == 1 else "",
        "resistance_class": clean(row.get("resistance_class")),
        "identity": clean(row.get("identity")),
        "coverage": clean(row.get("coverage")),
        # CARD's Percentage Length of Reference Sequence is not standard
        # reference-alignment coverage and may exceed 100%. Preserve it
        # separately so Variant Evidence can display the native value without
        # allowing it to affect representative selection or best-coverage
        # summaries.
        "reported_coverage": clean(row.get("reported_coverage")),
        "coverage_metric": clean(row.get("coverage_metric")),
        "native_method": method,
        "reference_accession": clean(row.get("accession")),
        "database_version": clean(row.get("database_version")),
        "mechanism": clean(row.get("resistance_mechanism")),
        "parent_model_id": clean(row.get("__card_model_id")) if parent_tokens else "",
        "parent_model_label": (
            clean(row.get("__card_model_label")) or clean(row.get("determinant"))
        ) if parent_tokens else "",
        "parent_variant_set": "; ".join(parent_tokens) if parent_tokens else "",
        "parent_variant_set_semantics": "CARD model set; atomic variants retained for comparison, set logic not inferred" if parent_tokens else "",
        "source_input_file": clean(row.get("input_file")) or str(path.resolve()),
        "source_input_line": clean(row.get("input_line")) or str(line_no),
        "description": clean(row.get("description")),
    })
    out["canonical_variant"] = canonical_variant_name(
        gene, coord, vtype,
        int(start) if isinstance(start, int) else None,
        int(end) if isinstance(end, int) else None,
        ref, alt, region, reported, fs_alt, fs_stop,
    )
    return out


def read_normalized_callset_variants(
    paths: Sequence[Path],
    start_counter: int = 1,
    card_lookup: Optional[Mapping[str, Mapping[str, str]]] = None,
) -> List[Dict[str, str]]:
    """Convert normalized caller mutation records into atomic variant evidence."""

    rows: List[Dict[str, str]] = []
    counter = start_counter
    card_lookup = card_lookup or {}

    for path in paths:
        if not path.is_file():
            raise SystemExit(f"Normalized callset does not exist: {path}")
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for line_no, row in enumerate(reader, start=2):
                feature_type = clean(row.get("feature_type"))
                if feature_type not in VARIANT_FEATURE_TYPES:
                    continue

                source = clean(row.get("source"))
                if source == "PointFinder":
                    continue

                if source == "CARD-RGI":
                    tokens = extract_card_mutation_tokens(row)
                    # Overexpression/variant models without an observed RGI SNP
                    # are intentionally not converted into an atomic variant.
                    if not tokens:
                        continue
                    gene = card_mutation_target(row, card_lookup)
                    aro = clean(row.get("accession")).removeprefix("ARO:")
                    card_info = card_lookup.get(f"aro:{aro}") or {}
                    card_row = dict(row)
                    card_row["__card_model_id"] = clean(card_info.get("model_id"))
                    card_row["__card_model_label"] = (
                        clean(card_info.get("model_name"))
                        or clean(card_info.get("aro_name"))
                    )
                    for token in tokens:
                        reported = f"{gene}_{token}" if gene else token
                        rows.append(
                            build_callset_variant(
                                card_row, path, line_no, reported, gene, counter, tokens
                            )
                        )
                        counter += 1
                    continue

                # AMRFinderPlus POINT records retain their native determinant;
                # decomposition is performed centrally by parse_variant_symbol().
                reported = clean(row.get("determinant"))
                if not reported:
                    continue
                rows.append(
                    build_callset_variant(
                        row,
                        path,
                        line_no,
                        reported,
                        "",
                        counter,
                    )
                )
                counter += 1
    return rows


# =============================================================================
# POINTFINDER JSON VARIANT NORMALIZATION
# =============================================================================
# PointFinder/ResFinder JSON provides structured reference-region, query,
# sequence-variation, phenotype and literature metadata. This section converts
# those records directly to the common variant schema without reconstructing
# information from presentation-oriented text tables.
# =============================================================================

def split_spec(spec: str, label: str) -> Tuple[str, str]:
    """Parse a required KEY=VALUE command-line specification."""
    if "=" not in spec:
        raise SystemExit(f"{label} must use KEY=VALUE syntax: {spec!r}")
    key, value = spec.split("=", 1)
    key, value = key.strip(), value.strip()
    if not key:
        raise SystemExit(f"{label} has an empty key: {spec!r}")
    return key, value


def phenotype_metadata(obj: Mapping[str, object], phenotype_names: Sequence[str]) -> Tuple[str, str]:
    """Collect PointFinder phenotype names and associated AMR classes without duplication."""
    classes: List[str] = []
    names: List[str] = []
    pheno_map = obj.get("phenotypes") if isinstance(obj.get("phenotypes"), Mapping) else {}
    for name in phenotype_names:
        value = clean(name)
        if not value:
            continue
        names.append(value)
        record = pheno_map.get(value, {}) if isinstance(pheno_map, Mapping) else {}
        if isinstance(record, Mapping):
            for amr_class in record.get("amr_classes") or []:
                classes.append(clean(amr_class))
    return "; ".join(ordered_unique(classes)), "; ".join(ordered_unique(names))


def parse_pointfinder_json_variant(
    sample: str,
    key: str,
    raw: Mapping[str, object],
    obj: Mapping[str, object],
    source_index: int,
    path: Path,
) -> Optional[Dict[str, str]]:
    """Convert one PointFinder JSON sequence variation to the atomic variant schema."""
    region_keys = raw.get("seq_regions") or []
    if not region_keys:
        return None
    region_key = str(region_keys[0])
    region_map = obj.get("seq_regions") if isinstance(obj.get("seq_regions"), Mapping) else {}
    region = region_map.get(region_key, {}) if isinstance(region_map, Mapping) else {}
    if not isinstance(region, Mapping):
        region = {}

    reference_region = clean(region.get("name")) or canonical_gene_from_accession(clean(region.get("ref_id")))
    gene = canonical_gene_from_accession(reference_region)
    seq_var = clean(raw.get("seq_var"))
    reported = f"{reference_region} {seq_var}".strip()
    rna_hint = {normalize_gene(reference_region)} if seq_var.lower().startswith("r.") else set()
    parsed = parse_variant_symbol(
        reported,
        gene_hint=gene,
        method="PointFinder",
        reference_region=reference_region,
        rna_genes=rna_hint,
    )

    start = raw.get("ref_start_pos")
    end = raw.get("ref_end_pos")
    try:
        start_i = int(start) if start is not None and str(start) != "" else parsed.get("variant_start")
    except (TypeError, ValueError):
        start_i = parsed.get("variant_start")
    try:
        end_i = int(end) if end is not None and str(end) != "" else start_i
    except (TypeError, ValueError):
        end_i = start_i

    ref_codon = clean(raw.get("ref_codon")).upper()
    alt_codon = clean(raw.get("var_codon")).upper()
    ref_aa = clean(raw.get("ref_aa")).upper()
    alt_aa = clean(raw.get("var_aa")).upper()

    if bool(raw.get("deletion")):
        vtype = "deletion"
    elif bool(raw.get("insertion")):
        vtype = "insertion"
    elif bool(raw.get("substitution")):
        vtype = "nonsense" if alt_aa in {"*", "TER"} else "substitution"
    else:
        vtype = clean(parsed.get("variant_type")) or "complex_unresolved"

    if seq_var.lower().startswith("p."):
        coord = "protein"
        variant_region = "coding_protein"
        ref = ref_aa or clean(parsed.get("ref"))
        alt = ("Ter" if alt_aa in {"*", "TER"} else alt_aa) or clean(parsed.get("alt"))
    elif seq_var.lower().startswith("r."):
        coord = "nucleotide"
        variant_region = "rRNA"
        ref = "" if ref_codon.casefold() in {"del", "ins"} else ref_codon
        alt = alt_codon
    else:
        coord = "promoter_relative" if (isinstance(start_i, int) and start_i < 0) or "promoter" in reference_region.casefold() else "nucleotide"
        variant_region = "promoter" if coord == "promoter_relative" else "coding_nucleotide"
        ref = "" if ref_codon.casefold() in {"del", "ins"} else ref_codon
        alt = alt_codon
        if vtype == "deletion" and ref_codon.casefold() == "del":
            # ResFinder JSON encodes n.-57delA as ref_codon=del,var_codon=A.
            ref, alt = alt_codon, ""
        elif vtype == "insertion" and ref_codon.casefold() == "ins":
            ref, alt = "", alt_codon

    classes, phenotypes = phenotype_metadata(obj, [str(v) for v in raw.get("phenotypes") or []])
    notes = ordered_unique(str(v) for v in raw.get("notes") or [])
    ref_db = clean(raw.get("ref_database"))
    database_version = ref_db
    if not database_version:
        databases = obj.get("databases")
        if isinstance(databases, Mapping):
            pf = [str(name) for name in databases if str(name).casefold().startswith("pointfinder")]
            database_version = "; ".join(pf)

    fs_alt = clean(parsed.get("frameshift_first_alt"))
    fs_stop = clean(parsed.get("frameshift_stop_distance"))
    canonical = canonical_variant_name(
        gene, coord, vtype,
        start_i if isinstance(start_i, int) else None,
        end_i if isinstance(end_i, int) else None,
        ref, alt, variant_region, reported, fs_alt, fs_stop,
    )

    out = blank_variant()
    out.update({
        "sample": sample,
        "source": "PointFinder",
        "source_variant_id": f"NV-{source_index:08d}",
        "contig": clean(region.get("query_id")),
        "genomic_start": clean(region.get("query_start_pos")),
        "genomic_end": clean(region.get("query_end_pos")),
        "strand": clean(region.get("strand")),
        "gene": gene,
        "reference_region": reference_region,
        "reported_variant": reported,
        "canonical_variant": canonical,
        "variant_type": vtype,
        "variant_region": variant_region,
        "coordinate_system": coord,
        "variant_start": "" if start_i is None else str(start_i),
        "variant_end": "" if end_i is None else str(end_i),
        "ref": ref,
        "alt": alt,
        "ref_nt": ref if coord != "protein" and len(ref) == 1 else "",
        "alt_nt": alt if coord != "protein" and len(alt) == 1 else "",
        "ref_codon": ref_codon if coord == "protein" else "",
        "alt_codon": alt_codon if coord == "protein" else "",
        "codon_change": clean(raw.get("codon_change")).upper(),
        "ref_aa": ref_aa,
        "alt_aa": "Ter" if alt_aa in {"*", "TER"} else alt_aa,
        "resistance_class": classes,
        "reported_phenotype": phenotypes,
        "identity": parse_float(region.get("identity")),
        "coverage": parse_float(region.get("coverage")),
        "native_method": "PointFinder JSON",
        "reference_accession": clean(region.get("ref_acc")),
        "database_species": clean(obj.get("provided_species")),
        "database_version": database_version,
        "notes": "; ".join(notes),
        "source_input_file": str(path.resolve()),
        # JSON objects do not have a stable, meaningful source line number.
        # Keep this field blank rather than writing the PointFinder record key
        # into a column labelled as a line number. The record key remains in
        # the description for provenance.
        "source_input_line": "",
        "description": (
            f"PointFinder record={key}; reference={clean(region.get('ref_id'))}; "
            f"query_interval={clean(region.get('query_start_pos'))}-{clean(region.get('query_end_pos'))}"
        ),
    })
    return out


def read_pointfinder_json_variants(specs: Sequence[str], start_counter: int) -> List[Dict[str, str]]:
    """Read all configured PointFinder JSON results and normalize their variations."""
    rows: List[Dict[str, str]] = []
    counter = start_counter
    for spec in specs:
        sample, path_text = split_spec(spec, "PointFinder JSON input")
        path = Path(path_text).expanduser()
        if not path.is_file():
            raise SystemExit(f"PointFinder JSON result does not exist: {path}")
        try:
            obj = json.loads(path.read_text(encoding="utf-8-sig"))
        except json.JSONDecodeError as exc:
            raise SystemExit(f"Malformed PointFinder/ResFinder JSON: {path}: {exc}") from exc
        variations = obj.get("seq_variations") if isinstance(obj, Mapping) else {}
        if not isinstance(variations, Mapping):
            continue
        for key, raw in variations.items():
            if not isinstance(raw, Mapping):
                continue
            ref_db = clean(raw.get("ref_database"))
            if ref_db and not ref_db.casefold().startswith("pointfinder"):
                continue
            converted = parse_pointfinder_json_variant(sample, str(key), raw, obj, counter, path)
            if converted is not None:
                rows.append(converted)
                counter += 1
    return rows


# =============================================================================
# POINTFINDER PHENOTYPE AND COMBINATION RULE NORMALIZATION
# =============================================================================
# PointFinder phenotype databases can encode genotype context in compact native
# syntax. These helpers convert triggers and required-mutation expressions into
# machine-readable rule records while preserving the original requirement,
# notes, phenotype and mechanism fields.
# =============================================================================

def parse_required_token(token: str) -> Dict[str, object]:
    """Parse one PointFinder required-mutation member, including dotted alleles."""

    raw = clean(token)
    # Position-only insertion requirement, e.g. rpoB_1_AP020316.1_ins475.
    ins = re.match(r"^(.+?)_(?:\d+_([^_]+)_)?ins(-?\d+)$", raw, re.I)
    if ins:
        gene_raw, accession, position = ins.groups()
        return {
            "reported": raw,
            "gene": canonical_gene_from_accession(gene_raw),
            "reference_accession": clean(accession),
            "variant_type": "insertion",
            "variant_region": "coding_protein",
            "coordinate_system": "protein",
            "start": int(position),
            "end": int(position),
            "ref": "",
            "allowed_alts": [],
        }
    # accession-aware: gyrA_1_CP073768.1_S83L.W.A.V
    m = re.match(r"^(.+?)_(?:\d+_([^_]+)_)?([A-Za-z*]+)(-?\d+)([A-Za-z*]+(?:\.[A-Za-z*]+)*)$", raw)
    if not m:
        return {"reported": raw, "gene": canonical_gene_from_accession(raw), "allowed_alts": []}
    gene_raw, accession, ref, position, alts = m.groups()
    gene = canonical_gene_from_accession(gene_raw)
    allowed = ["Ter" if value.casefold() in {"ter", "*"} else value.upper() for value in alts.split(".")]
    coordinate_system = "protein"
    region = "coding_protein"
    if int(position) < 0 or "promoter" in gene_raw.casefold():
        coordinate_system = "promoter_relative"
        region = "promoter"
    return {
        "reported": raw,
        "gene": gene,
        "reference_accession": clean(accession),
        "variant_type": "nonsense" if any(value == "Ter" for value in allowed) else "substitution",
        "variant_region": region,
        "coordinate_system": coordinate_system,
        "start": int(position),
        "end": int(position),
        "ref": ref.upper(),
        "allowed_alts": allowed,
    }


def parse_required_groups(value: str) -> List[List[Dict[str, object]]]:
    """PointFinder semantics: semicolon=OR groups, comma=AND, dot=allele OR."""

    raw = clean(value)
    if not raw:
        return []
    groups: List[List[Dict[str, object]]] = []
    for group_raw in raw.split(";"):
        members = [parse_required_token(token) for token in group_raw.split(",") if clean(token)]
        if members:
            groups.append(members)
    return groups


def pointfinder_condition_status(required_raw: str, notes: str) -> str:
    """Classify whether a PointFinder phenotype row is unconditional or context-dependent."""
    if clean(required_raw):
        return "explicit_required_mutations"
    note = clean(notes).casefold()
    # Some PointFinder notes explicitly describe a direct phenotype first and
    # then mention an additional phenotype obtainable in combination.  The row
    # itself remains unconditional in that case (e.g. E. coli gyrA G81D).
    if "mutation confers resistance" in note and (" if " in f" {note}" or "also" in note):
        return "explicit_unconditional"
    context_terms = (
        "must be present simultaneously", "only in association with",
        "phenotype described only", "requires", "required",
        "co-occur", "cooccur", "both mutations", "in combination",
    )
    return "context_noted_unresolved" if any(term in note for term in context_terms) else "explicit_unconditional"


def pointfinder_trigger_from_row(row: Mapping[str, str], rna_genes: set[str]) -> Dict[str, object]:
    """Convert a current PointFinder phenotype row to a normalized trigger definition."""
    reference_id = clean(row.get("#Gene_accession") or row.get("Gene_accession"))
    gene = canonical_gene_from_accession(reference_id)
    type_gene = clean(row.get("TypeGene")).upper()
    try:
        pos = int(clean(row.get("Codon_pos")))
    except ValueError:
        pos = 0
    ref_codon = clean(row.get("Ref_codon"))
    alt_values = [part.strip() for part in clean(row.get("Res_codon")).split(",") if part.strip()]
    if pos < 0:
        region, coord = "promoter", "promoter_relative"
    elif type_gene == "AA":
        region, coord = "coding_protein", "protein"
    elif normalize_gene(gene) in rna_genes:
        region, coord = "rRNA", "nucleotide"
    else:
        region, coord = "coding_nucleotide", "nucleotide"
    vtype = "substitution"
    ref = ref_codon.upper()
    allowed_alts = ["Ter" if value.upper() in {"*", "TER"} else value.upper() for value in alt_values]
    if ref_codon.casefold() == "del":
        vtype = "deletion"
        # PointFinder encodes a deletion as Ref_codon=del, Res_codon=<deleted sequence>.
        ref = allowed_alts[0] if allowed_alts else ""
        allowed_alts = []
    elif ref_codon.casefold() == "ins":
        vtype, ref = "insertion", ""
    elif any(value.upper() in {"*", "TER"} for value in alt_values):
        vtype = "nonsense"
    return {
        "gene": gene, "variant_type": vtype, "variant_region": region,
        "coordinate_system": coord, "start": pos, "end": pos, "ref": ref,
        "allowed_alts": allowed_alts,
    }


def pointfinder_trigger_from_legacy_row(row: Mapping[str, str], rna_genes: set[str]) -> Dict[str, object]:
    """Convert a legacy PointFinder resistance row to a normalized trigger definition."""
    reference_id = clean(row.get("#Gene_ID") or row.get("Gene_ID"))
    gene_name = clean(row.get("Gene_name"))
    gene = canonical_gene_from_accession(gene_name or reference_id)
    try:
        pos = int(clean(row.get("Codon_pos")))
    except ValueError:
        pos = 0
    ref_codon = clean(row.get("Ref_codon"))
    alt_values = [part.strip() for part in clean(row.get("Res_codon")).split(",") if part.strip()]
    if pos < 0:
        region, coord = "promoter", "promoter_relative"
    elif normalize_gene(gene) in rna_genes:
        region, coord = "rRNA", "nucleotide"
    else:
        region, coord = "coding_protein", "protein"
    vtype = "substitution"
    ref = ref_codon.upper()
    allowed_alts = ["Ter" if value.upper() in {"*", "TER"} else value.upper() for value in alt_values]
    if ref_codon.casefold() == "del":
        vtype = "deletion"
        # PointFinder encodes a deletion as Ref_codon=del, Res_codon=<deleted sequence>.
        ref = allowed_alts[0] if allowed_alts else ""
        allowed_alts = []
    elif ref_codon.casefold() == "ins":
        vtype, ref = "insertion", ""
    elif any(value.upper() in {"*", "TER"} for value in alt_values):
        vtype = "nonsense"
    return {
        "gene": gene, "variant_type": vtype, "variant_region": region,
        "coordinate_system": coord, "start": pos, "end": pos, "ref": ref,
        "allowed_alts": allowed_alts,
    }


def load_pointfinder_rules_for_sample(db_root: Path, sample: str, species: str) -> List[Dict[str, str]]:
    """Load and normalize PointFinder phenotype/context rules for one sample/species."""
    species_key = pointfinder_species_key(species, db_root)
    if not species_key:
        return []
    species_dir = db_root / species_key
    phenotype_path = species_dir / "phenotypes.txt"
    legacy_path = species_dir / "resistens-overview.txt"
    rna_genes = read_rna_genes(species_dir)
    if phenotype_path.is_file():
        source_path, legacy = phenotype_path, False
    elif legacy_path.is_file():
        source_path, legacy = legacy_path, True
    else:
        return []

    rules: List[Dict[str, str]] = []
    with source_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for line_no, row in enumerate(reader, start=2):
            if legacy:
                trigger = pointfinder_trigger_from_legacy_row(row, rna_genes)
                required_raw = clean(row.get("Required_mut"))
                phenotype = clean(row.get("Resistance"))
                resistance_class = ""
                mechanism = clean(row.get("Mechanism"))
                min_abundance = ""
            else:
                trigger = pointfinder_trigger_from_row(row, rna_genes)
                required_raw = clean(row.get("Required mutation"))
                phenotype = clean(row.get("Phenotype"))
                resistance_class = clean(row.get("Class"))
                mechanism = clean(row.get("Mechanism of resistance"))
                min_abundance = clean(row.get("% abundance mutation required"))
            required_groups = parse_required_groups(required_raw)
            condition_status = pointfinder_condition_status(required_raw, clean(row.get("Notes")))
            rules.append({
                "rule_id": f"PF-{sample}-{species_key}-{line_no:05d}",
                "rule_source": "PointFinder",
                "sample": sample,
                "species": clean(species),
                "species_db_key": species_key,
                "trigger_gene": clean(trigger.get("gene")),
                "trigger_variant_type": clean(trigger.get("variant_type")),
                "trigger_variant_region": clean(trigger.get("variant_region")),
                "trigger_coordinate_system": clean(trigger.get("coordinate_system")),
                "trigger_start": str(trigger.get("start", "")),
                "trigger_end": str(trigger.get("end", "")),
                "trigger_ref": clean(trigger.get("ref")),
                "trigger_alt_set_json": json.dumps(trigger.get("allowed_alts", []), separators=(",", ":")),
                "phenotype": phenotype,
                "resistance_class": resistance_class,
                "required_mutation_raw": required_raw,
                "required_groups_json": json.dumps(required_groups, separators=(",", ":")),
                "condition_status": condition_status,
                "mechanism": mechanism,
                "notes": clean(row.get("Notes")),
                "min_abundance_percent": min_abundance,
                "source_file": str(source_path.resolve()),
                "source_line": str(line_no),
            })
    return rules


# =============================================================================
# OUTPUT, DEDUPLICATION AND PROVENANCE
# =============================================================================
# Output helpers write stable TSV schemas, remove exact duplicate evidence, and
# assign persistent normalized-callset provenance. Native PointFinder JSON paths
# remain available because they contain richer source evidence than the derived
# per-source tables.
# =============================================================================

def write_tsv(path: Path, fields: Sequence[str], rows: Iterable[Mapping[str, object]]) -> None:
    """Write records atomically to a tab-separated file using an explicit field order."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})
    temp.replace(path)


def deduplicate_variants(rows: Sequence[Mapping[str, str]]) -> List[Dict[str, str]]:
    """Remove exact duplicate variant evidence and reassign stable sequential source IDs."""
    result: List[Dict[str, str]] = []
    seen = set()
    compare_fields = [field for field in VARIANT_FIELDS if field not in {"source_variant_id", "source_input_line"}]
    for row in rows:
        key = tuple(row.get(field, "") for field in compare_fields)
        if key in seen:
            continue
        seen.add(key)
        result.append(dict(row))
    for index, row in enumerate(result, start=1):
        row["source_variant_id"] = f"NV-{index:08d}"
    return result


def source_filename(source: str) -> str:
    """Return the persistent normalized callset filename for one evidence source."""
    if source in SOURCE_FILENAMES:
        return SOURCE_FILENAMES[source]
    slug = re.sub(r"[^a-z0-9]+", "_", source.casefold()).strip("_") or "unknown"
    return slug + ".tsv"


def assign_persistent_callset_provenance(output_dir: Path, rows: Sequence[Dict[str, str]]) -> None:
    """Point normalized caller-derived variants to their persistent source callset.

    AMRFinderPlus and CARD variants are extracted from merged normalized caller
    tables that live under ``tmp`` in the workflow.  Those temporary paths must
    not become long-term provenance.  Once the atomic source callsets are known,
    reference the persistent ``normalized/callsets/variants/<source>.tsv`` row
    instead.  PointFinder keeps its richer native JSON path as provenance.
    """

    source_line = {}
    for row in rows:
        source = clean(row.get("source"))
        if source == "PointFinder":
            continue
        source_line[source] = source_line.get(source, 1) + 1
        row["source_input_file"] = str((output_dir / source_filename(source)).resolve())
        row["source_input_line"] = str(source_line[source])


def write_source_callsets(output_dir: Path, rows: Sequence[Mapping[str, str]], expected_sources: Sequence[str]) -> None:
    """Write one normalized variant callset per source, including requested empty sources."""
    by_source: Dict[str, List[Mapping[str, str]]] = {}
    for row in rows:
        by_source.setdefault(clean(row.get("source")), []).append(row)
    for source in ordered_unique([*expected_sources, *by_source.keys()]):
        write_tsv(output_dir / source_filename(source), VARIANT_FIELDS, by_source.get(source, []))


def write_pointfinder_per_sample(
    output_dir: Path,
    rows: Sequence[Mapping[str, str]],
    expected_samples: Sequence[str],
) -> None:
    """Write persistent per-sample normalized PointFinder variant tables."""

    by_sample: Dict[str, List[Mapping[str, str]]] = {}
    for row in rows:
        if clean(row.get("source")) != "PointFinder":
            continue
        by_sample.setdefault(clean(row.get("sample")), []).append(row)
    for sample in ordered_unique([*expected_samples, *by_sample.keys()]):
        if not sample:
            continue
        write_tsv(output_dir / f"{sample}.tsv", VARIANT_FIELDS, by_sample.get(sample, []))


def apply_amrfinder_database_species(
    rows: Sequence[Dict[str, str]],
    sample_species: Mapping[str, str],
) -> None:
    """Annotate AMRFinderPlus variants with the taxon used for mutation screening."""

    for row in rows:
        if clean(row.get("source")) != "AMRFinderPlus":
            continue
        sample = clean(row.get("sample"))
        species = clean(sample_species.get(sample, "")).replace("_", " ")
        if species and not clean(row.get("database_species")):
            row["database_species"] = species


# =============================================================================
# COMMAND-LINE INTERFACE
# =============================================================================
# The CLI accepts normalized hit callsets, optional CARD ``card.json`` metadata,
# PointFinder JSON results, sample/species mappings and PointFinder database
# roots. It writes atomic variant evidence, per-source/per-sample callsets, and
# normalized PointFinder genotype-context rules.
# =============================================================================

def build_parser() -> argparse.ArgumentParser:
    """Construct the command-line interface for variant and rule normalization."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--callset", nargs="*", default=[], help="Caller-normalized HarmonizeAMR cohort callsets")
    parser.add_argument("--pointfinder-json", nargs="*", default=[], metavar="SAMPLE=PATH", help="Per-sample ResFinder JSON outputs")
    parser.add_argument("--sample-species", nargs="*", default=[], metavar="SAMPLE=SPECIES", help="Per-sample PointFinder database species")
    parser.add_argument(
        "--amrfinder-species",
        nargs="*",
        default=[],
        metavar="SAMPLE=SPECIES",
        help="Per-sample AMRFinderPlus organism/taxon used for point-mutation screening",
    )
    parser.add_argument("--expected-source", nargs="*", default=[], help="Variant-source files to create even when empty")
    parser.add_argument("--expected-sample", nargs="*", default=[], help="Samples for per-sample PointFinder normalized tables")
    parser.add_argument("--pointfinder-db-root", type=Path)
    parser.add_argument("--card-json", type=Path, help="CARD card.json for CARD-RGI mutation target resolution")
    parser.add_argument("--output-source-dir", type=Path, required=True)
    parser.add_argument("--output-pointfinder-dir", type=Path)
    parser.add_argument("--output-variants", type=Path, required=True)
    parser.add_argument("--output-rules", type=Path, required=True)
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    return parser


# =============================================================================
# MAIN PROGRAM CONTROL FLOW
# =============================================================================
# Processing order:
#     1. load optional CARD metadata;
#     2. extract caller-derived variants from normalized hit callsets;
#     3. append structured PointFinder JSON variants;
#     4. deduplicate exact evidence and assign persistent provenance;
#     5. normalize PointFinder phenotype/context rules; and
#     6. write source callsets, integrated normalized variants and rules.
# =============================================================================

def main() -> int:
    """Run CARD, caller and PointFinder variant normalization and write all requested outputs."""
    args = build_parser().parse_args()
    callsets = [Path(path).expanduser() for path in args.callset]
    card_lookup = load_card_lookup(args.card_json)
    rows = read_normalized_callset_variants(callsets, 1, card_lookup)
    rows.extend(read_pointfinder_json_variants(args.pointfinder_json, len(rows) + 1))
    amrfinder_species_map = dict(
        split_spec(spec, "AMRFinderPlus sample species")
        for spec in args.amrfinder_species
    )
    apply_amrfinder_database_species(rows, amrfinder_species_map)
    rows = deduplicate_variants(rows)
    assign_persistent_callset_provenance(args.output_source_dir, rows)

    species_map = dict(split_spec(spec, "Sample species") for spec in args.sample_species)
    rules: List[Dict[str, str]] = []
    if args.pointfinder_db_root:
        db_root = args.pointfinder_db_root.expanduser()
        for sample, species in species_map.items():
            rules.extend(load_pointfinder_rules_for_sample(db_root, sample, species))

    write_source_callsets(args.output_source_dir, rows, args.expected_source)
    if args.output_pointfinder_dir:
        write_pointfinder_per_sample(args.output_pointfinder_dir, rows, args.expected_sample)
    write_tsv(args.output_variants, VARIANT_FIELDS, rows)
    write_tsv(args.output_rules, RULE_FIELDS, rules)

    # A mixed-species run with PointFinder evidence but no rules is suspicious.
    pf_rows = [row for row in rows if row.get("source") == "PointFinder"]
    if pf_rows and args.pointfinder_db_root and not rules:
        print(
            "WARNING: PointFinder variants were detected but zero phenotype rules were normalized. "
            "Check per-sample resfinder_species values and PointFinder database directories.",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
