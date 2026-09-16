#!/usr/bin/env python3
"""Prepare figure-only data for HarmonizeAMR.

This module is the only place where heterogeneous source class terminology is
converted into broad display classes for visualization. It consumes already
integrated loci/variants plus their evidence rows and returns figure rows and
AMR profiles. It never mutates or rewrites integrated/evidence table records.

Important boundary
------------------
* TSV/Excel data keep original normalized source classes.
* This module may map source terminology for figures only, e.g.
  Streptomycin -> Aminoglycoside, cephalosporin -> Beta-lactam, and broad
  MEGARes efflux categories -> Efflux when the mechanism supports it.
"""

import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Dict, List, Mapping, MutableMapping, Sequence, Tuple

from harmonize_amr_common import normalize_label, source_rank

MEGARES_NONCOMPARABLE_CLASS_KEYS = {
    "multidrugresistance",
    "drugandbiocideresistance",
    "drugandbiocideandmetalresistance",
    "drugandmetalresistance",
}


# =============================================================================
# MEGARES CLASS IS BROAD
# =============================================================================
# Purpose:
#     Return whether a MEGARes hierarchy class is too broad for figure classing.
#
#     Figure-only helper that distinguishes broad MEGARes hierarchy categories
#     from specific antimicrobial classes; table values are never rewritten
#     here.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     bool.
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def _megares_class_is_broad(value: object) -> bool:
    """Return whether a MEGARes hierarchy class is too broad for figure classing."""
    key = normalize_label(str(value or "").replace("_", " "))
    return key in MEGARES_NONCOMPARABLE_CLASS_KEYS

# =============================================================================
# RETURN CANONICAL AMR DISPLAY CLASSES SUPPORTED BY ``VALUE``
# =============================================================================
# Purpose:
#     Return canonical AMR display classes supported by ``value``.
#
#     The canonical display vocabulary follows the broad ``Class`` level used by
#     NCBI AMRFinderPlus where practical. Source-specific class, subclass, drug,
#     and phenotype terminology can therefore resolve to the same broad class.
#
#     Examples -------- ``cephalosporins`` -> ``("Beta-lactam",)``
#     ``carbapenem`` -> ``("Beta-lactam",)`` ``betalactams`` -> ``("Beta-
#     lactam",)`` ``fluoroquinolone`` -> ``("Quinolone",)`` ``rifampicin`` ->
#     ``("Rifamycin",)`` ``Beta-lactam; Tetracycline`` -> ``("Beta-lactam",
#     "Tetracycline")``
#
#     ``fallback`` is examined only when ``value`` does not yield a recognized
#     class. This allows phenotype/drug information to provide the broad display
#     class when a caller has no usable explicit class annotation, as can occur
#     for PointFinder records.
#
#     Source-specific strings are not modified here. They remain available in
#     the evidence tables. Metadata/status values such as ``Under development``,
#     ``Unspecified`` and ``Unclassified`` are deliberately not promoted to AMR
#     classes.
#
#     Multiple explicit class memberships are retained. This function returns
#     the individual canonical classes; combined presentation labels such as MLS
#     or PhLOPSA can be derived downstream without replacing the underlying
#     classes.
#
#     This function is presentation/harmonization logic. Source-specific
#     parsing, normalization and notes remain the responsibility of the
#     corresponding normalizer.
#
#     Central figure-only terminology resolver. It maps heterogeneous source
#     class/drug/phenotype terms to broad display classes and never writes those
#     transformed labels back into integrated/evidence records.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#     fallback (object): input used by this operation.
#
# Returns:
#     Tuple[str, ...].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def display_antibiotic_classes(
    value: object,
    fallback: object = None,
) -> Tuple[str, ...]:
    """Return canonical AMR display classes supported by ``value``.

    The canonical display vocabulary follows the broad ``Class`` level used by
    NCBI AMRFinderPlus where practical. Source-specific class, subclass, drug,
    and phenotype terminology can therefore resolve to the same broad class.

    Examples
    --------
    ``cephalosporins`` -> ``("Beta-lactam",)``
    ``carbapenem`` -> ``("Beta-lactam",)``
    ``betalactams`` -> ``("Beta-lactam",)``
    ``fluoroquinolone`` -> ``("Quinolone",)``
    ``rifampicin`` -> ``("Rifamycin",)``
    ``Beta-lactam; Tetracycline`` ->
        ``("Beta-lactam", "Tetracycline")``

    ``fallback`` is examined only when ``value`` does not yield a recognized
    class. This allows phenotype/drug information to provide the broad display
    class when a caller has no usable explicit class annotation, as can occur
    for PointFinder records.

    Source-specific strings are not modified here. They remain available in
    the evidence tables. Metadata/status values such as ``Under development``,
    ``Unspecified`` and ``Unclassified`` are deliberately not promoted to AMR
    classes.

    Multiple explicit class memberships are retained. This function returns
    the individual canonical classes; combined presentation labels such as MLS
    or PhLOPSA can be derived downstream without replacing the underlying
    classes.

    This function is presentation/harmonization logic. Source-specific parsing,
    normalization and notes remain the responsibility of the corresponding
    normalizer.
    """

    def classes_from_value(
        raw_value: object,
        preserve_unmapped: bool = False,
    ) -> Tuple[str, ...]:
        """Resolve one raw class/phenotype string to canonical figure classes.

        Explicit list delimiters are split, known antimicrobial terms are mapped
        to the broad presentation vocabulary, and case-insensitive duplicates are
        suppressed. ``preserve_unmapped`` is used only for explicit source-class
        fields so legitimate source classes are not discarded merely because no
        canonical mapping exists.
        """

        cleaned = re.sub(
            r"\s+",
            " ",
            str(raw_value or "").replace("_", " "),
        ).strip(" ;,/")

        if not cleaned:
            return ()

        # Semicolon, pipe and double slash represent lists/group separators in
        # HarmonizeAMR annotations.
        #
        # A single slash is deliberately NOT treated as a separator because
        # source terminology can use it inside one biological annotation, e.g.
        # ``macrolide/lincosamide`` or ``antiseptic/disinfectant``.
        components = [
            component.strip()
            for component in re.split(r"\s*(?:;|\||//)\s*", cleaned)
            if component.strip()
        ] or [cleaned]

        classes: List[str] = []
        class_keys: set[str] = set()
        component_matches: List[str] = []

        def add(label: str) -> None:
            """Register one canonical class for the current source component.

            A match is recorded even when the same class was already added by an
            earlier component. This distinction prevents a recognized synonym from
            being misclassified later as an unmapped additional class. Membership
            deduplication itself is case-insensitive.
            """

            label = re.sub(
                r"\s+",
                " ",
                str(label or ""),
            ).strip()

            if not label:
                return

            # Record that the CURRENT source component matched a display rule,
            # even when the same canonical class was already added by an
            # earlier component. This prevents a recognized synonym from being
            # incorrectly preserved as an additional unmapped class.
            component_matches.append(label)

            # Figure class membership is case-insensitive. Preserve the first
            # display spelling while preventing capitalization-only duplicates.
            key = label.casefold()
            if key not in class_keys:
                class_keys.add(key)
                classes.append(label)

        # ignored = {
        #     "",
        #     "n/a",
        #     "na",
        #     "none",
        #     "unknown",
        #     "unspecified",
        #     "unclassified",
        #     "under development",
        #     "not specified",
        #     "not available",
        # }

        non_class_values = {
            "",
            "n/a",
            "na",
            "none",
            "unknown",
            "unspecified",
            "unclassified",
            "under development",
            "not specified",
            "not available",
        }

        broad_non_antibiotic_categories = {
            "drug and biocide resistance",
            "drug and biocide and metal resistance",
            "drug and metal resistance",
            "multi-drug resistance",
            "multidrug resistance",
        }

        for component in components:
            component_matches.clear()

            text = component.casefold().replace("β", "beta")
            text = re.sub(r"\s+", " ", text).strip()

            if text in non_class_values:
                continue

            # Source-grouped annotations can look like:
            #
            #     PointFinder: Under development
            #     ABRicate-MEGARES: Bacitracin
            #
            # Retain the full component for keyword matching, but also inspect
            # the text after the final colon when deciding whether the value is
            # merely non-class metadata.
            value_text = text.rsplit(":", 1)[-1].strip()

            if value_text in non_class_values:
                continue

            # Normalize punctuation for matching only. For example:
            #
            #     beta-lactam    -> beta lactam
            #     beta_lactam    -> beta lactam
            #     fusidic-acid   -> fusidic acid
            #
            # Compact spellings such as ``betalactam`` remain compact and are
            # handled explicitly below.
            search_text = re.sub(r"[-_/]+", " ", text)
            search_text = re.sub(r"\s+", " ", search_text).strip()

            compact_text = re.sub(
                r"[^a-z0-9]+",
                "",
                value_text,
            )

            # --------------------------------------------------------------
            # Explicit combined source terminology
            # --------------------------------------------------------------
            # Preserve the individual broad classes here. A combined display
            # label can be derived later without destroying these memberships.

            if compact_text in {"mls", "mlsb"}:
                add("Macrolide")
                add("Lincosamide")
                add("Streptogramin")

            if compact_text == "phlopsa":
                add("Phenicol")
                add("Lincosamide")
                add("Oxazolidinone")
                add("Pleuromutilin")
                add("Streptogramin")

            # --------------------------------------------------------------
            # NCBI AMRFinderPlus broad AMR classes
            # --------------------------------------------------------------

            # Aminocoumarin
            if "aminocoumarin" in search_text:
                add("Aminocoumarin")

            # Aminoglycoside
            if any(term in search_text for term in (
                "aminoglycoside",
                "amikacin",
                "apramycin",
                "gentamicin",
                "hygromycin",
                "kanamycin",
                "kasugamycin",
                "neomycin",
                "paromomycin",
                "plazomicin",
                "ribostamycin",
                "sisomicin",
                "spectinomycin",
                "streptomycin",
                "tobramycin",
            )):
                add("Aminoglycoside")

            # Avilamycin
            if "avilamycin" in search_text:
                add("Avilamycin")

            # Bacitracin
            if "bacitracin" in search_text:
                add("Bacitracin")

            # --------------------------------------------------------------
            # Beta-lactam
            # --------------------------------------------------------------
            # AMRFinderPlus places penicillin, cephalosporin, carbapenem,
            # cephamycin and monobactam terminology under broad BETA-LACTAM.
            #
            # Both separated and compact source spellings are accepted:
            #
            #     beta-lactam
            #     beta lactam
            #     betalactam
            #     betalactams

            beta_lactam = any(term in search_text for term in (
                "beta lactam",
                "betalactam",
                "carbapenem",
                "cephalosporin",
                "cephamycin",
                "monobactam",
                "penicillin",
                "aztreonam",
                "temocillin",
                "imipenem",
                "meropenem",
                "ertapenem",
                "doripenem",
            ))

            # Also recognize compact spelling after all punctuation has been
            # removed, e.g. ``betalactams`` and ``betalactamase``.
            if "betalactam" in compact_text:
                beta_lactam = True

            # Common penicillin drug names.
            if re.search(
                r"\b[a-z0-9]*cillin\b",
                search_text,
            ):
                beta_lactam = True

            # Common cephalosporin drug-name prefixes.
            if re.search(
                r"\b(?:cef|ceph)[a-z0-9]*\b",
                search_text,
            ):
                beta_lactam = True

            if beta_lactam:
                add("Beta-lactam")

            # Bleomycin
            if any(term in search_text for term in (
                "bleomycin",
                "zorbamycin",
            )):
                add("Bleomycin")

            # Colistin / polymyxin
            if any(term in search_text for term in (
                "colistin",
                "polymyxin",
            )):
                add("Colistin")


            # Efflux
            if "efflux" in search_text:
                add("Efflux")


            # Edeine
            if "edeine" in search_text:
                add("Edeine")

            # Fosfomycin
            if "fosfomycin" in search_text:
                add("Fosfomycin")

            # Fosmidomycin
            if "fosmidomycin" in search_text:
                add("Fosmidomycin")

            # Fusidic acid
            #
            # CARD can use the pharmacological family term ``fusidane``.
            if any(term in search_text for term in (
                "fusidic",
                "fusidane",
            )):
                add("Fusidic acid")

            # Glycopeptide
            if any(term in search_text for term in (
                "glycopeptide",
                "vancomycin",
                "teicoplanin",
                "dalbavancin",
                "oritavancin",
                "telavancin",
            )):
                add("Glycopeptide")

            # Ionophore
            if any(term in search_text for term in (
                "ionophore",
                "maduramicin",
                "narasin",
                "salinomycin",
            )):
                add("Ionophore")

            # Lincosamide
            if any(term in search_text for term in (
                "lincosamide",
                "clindamycin",
                "lincomycin",
            )):
                add("Lincosamide")

            # Lipopeptide
            if any(term in search_text for term in (
                "lipopeptide",
                "daptomycin",
            )):
                add("Lipopeptide")

            # Macrolide
            if any(term in search_text for term in (
                "macrolide",
                "azithromycin",
                "clarithromycin",
                "erythromycin",
                "fidaxomicin",
                "oleandomycin",
                "spiramycin",
                "telithromycin",
                "tylosin",
            )):
                add("Macrolide")

            # Multidrug is an explicit AMRFinderPlus Class value.
            #
            # Do not map generic ``multi-drug resistance`` MEGARes hierarchy
            # terminology here. The compact spelling ``multidrug`` is required.
            if compact_text == "multidrug":
                add("Multidrug")

            # Mupirocin
            if "mupirocin" in search_text:
                add("Mupirocin")

            # Nitrofuran
            if any(term in search_text for term in (
                "nitrofuran",
                "nitrofurantoin",
            )):
                add("Nitrofuran")

            # Nitroimidazole
            if any(term in search_text for term in (
                "nitroimidazole",
                "metronidazole",
            )):
                add("Nitroimidazole")

            # Oxazolidinone
            if any(term in search_text for term in (
                "oxazolidinone",
                "linezolid",
                "tedizolid",
            )):
                add("Oxazolidinone")

            # Phenicol
            if any(term in search_text for term in (
                "phenicol",
                "chloramphenicol",
                "florfenicol",
                "thiamphenicol",
            )):
                add("Phenicol")

            # Pleuromutilin
            if any(term in search_text for term in (
                "pleuromutilin",
                "tiamulin",
                "retapamulin",
                "lefamulin",
            )):
                add("Pleuromutilin")

            # Polyketide
            if any(term in search_text for term in (
                "polyketide",
                "kirromycin",
                "pulvomycin",
            )):
                add("Polyketide")

            # --------------------------------------------------------------
            # Quinolone
            # --------------------------------------------------------------
            # AMRFinderPlus uses QUINOLONE as the broad class. Therefore
            # fluoroquinolones are intentionally displayed as Quinolone.

            if any(term in search_text for term in (
                "quinolone",
                "fluoroquinolone",
                "ciprofloxacin",
                "levofloxacin",
                "moxifloxacin",
                "norfloxacin",
                "ofloxacin",
                "nalidixic acid",
                "nitroxoline",
            )):
                add("Quinolone")

            # Rifamycin
            if any(term in search_text for term in (
                "rifamycin",
                "rifampin",
                "rifampicin",
                "rifabutin",
                "rifapentine",
                "rifaximin",
            )):
                add("Rifamycin")

            # Spiropyrimidinetrione
            if any(term in search_text for term in (
                "spiropyrimidinetrione",
                "zoliflodacin",
            )):
                add("Spiropyrimidinetrione")

            # Streptogramin
            if any(term in search_text for term in (
                "streptogramin",
                "pristinamycin",
                "virginiamycin",
                "quinupristin",
                "dalfopristin",
                "ostreogrycin",
            )):
                add("Streptogramin")

            # Streptothricin
            if "streptothricin" in search_text:
                add("Streptothricin")

            # --------------------------------------------------------------
            # Trimethoprim-sulfamethoxazole
            # --------------------------------------------------------------
            # The fixed combination can be represented as its own broad display
            # class, while independently reported trimethoprim/sulfonamide
            # annotations remain separate.

            tmp_smx = any(term in search_text for term in (
                "trimethoprim sulfamethoxazole",
                "co trimoxazole",
                "cotrimoxazole",
            ))

            if tmp_smx:
                add("Trimethoprim-sulfamethoxazole")

            if not tmp_smx and "trimethoprim" in search_text:
                add("Trimethoprim")

            if not tmp_smx and any(term in search_text for term in (
                "sulfonamide",
                "sulfamethoxazole",
                "sulfadiazine",
                "sulfisoxazole",
            )):
                add("Sulfonamide")

            # Tetracycline
            if any(term in search_text for term in (
                "tetracycline",
                "doxycycline",
                "minocycline",
                "tigecycline",
                "eravacycline",
                "omadacycline",
            )):
                add("Tetracycline")

            # Tetracenomycin
            if "tetracenomycin" in search_text:
                add("Tetracenomycin")

            # Thiostrepton
            if "thiostrepton" in search_text:
                add("Thiostrepton")

            # Tuberactinomycin
            if any(term in search_text for term in (
                "tuberactinomycin",
                "capreomycin",
                "viomycin",
            )):
                add("Tuberactinomycin")

            # --------------------------------------------------------------
            # HarmonizeAMR extension
            # --------------------------------------------------------------
            # This remains useful for source annotations describing biocide
            # resistance but is not presented as an AMRFinderPlus antibiotic
            # Class.

            if (
                "antiseptic" in search_text
                or "disinfect" in search_text
            ):
                add("Antiseptic/disinfectant")


            # Preserve a legitimate explicit source class when no canonical mapping exists.
            #
            # This is used only for the primary resistance-class field. It prevents valid
            # CARD or other database classes from disappearing merely because
            # AMRFinderPlus has no equivalent broad Class.
            #
            # Phenotype fallback values are handled more strictly below and are NOT
            # automatically promoted to classes.
            if not component_matches and preserve_unmapped:
                raw_label = component.rsplit(":", 1)[-1].strip()

                label_key = raw_label.casefold()

                if (
                    raw_label
                    and label_key not in non_class_values
                    and label_key not in broad_non_antibiotic_categories
                ):
                    # Clean formatting only; do not reinterpret the biological meaning.
                    raw_label = re.sub(r"\s+", " ", raw_label.replace("_", " ")).strip()

                    if raw_label:
                        add(raw_label[:1].upper() + raw_label[1:])
            
        return tuple(classes)

    # ``value`` is an explicit source resistance-class annotation. If it is a
    # legitimate class without a known AMRFinderPlus-equivalent mapping, retain
    # the source-defined class rather than silently discarding it.
    classes = classes_from_value(
        value,
        preserve_unmapped=True,
    )

    # ``fallback`` is usually phenotype/drug/mechanism information. It is handled
    # conservatively: only terminology explicitly recognized by the mappings above
    # may become a display class. Arbitrary phenotype/status text must not be
    # promoted automatically.
    if not classes and fallback is not None:
        classes = classes_from_value(
            fallback,
            preserve_unmapped=False,
        )

    return classes

# =============================================================================
# RETURN A CURATED BIOLOGICAL DISPLAY ORDER FOR ANTIBIOTIC CLASSES
# =============================================================================
# Purpose:
#     Return a curated biological display order for antibiotic classes.
#
#     Assigns a stable biological presentation order to display classes so
#     figures are reproducible and easier to scan.
#
# Inputs:
#     class_name (str): input used by this operation.
#
# Returns:
#     int.
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def antibiotic_class_sort_rank(class_name: str) -> int:
    """Return a curated biological display order for antibiotic classes."""

    normalized = class_name.casefold()
    if "beta-lactam" in normalized:
        return 10
    if "aminoglycoside" in normalized:
        return 20
    if "streptothricin" in normalized:
        return 25
    if (
        normalized.startswith("mls")
        or normalized == "phlopsa"
        or any(term in normalized for term in (
            "macrolide", "lincosamide", "streptogramin",
            "oxazolidinone", "phenicol", "pleuromutilin",
        ))
    ):
        return 30
    if normalized.startswith("quinolone"):
        return 40
    if "fluoroquinolone" in normalized:
        return 41
    if "tetracycline" in normalized:
        return 50
    if "glycopeptide" in normalized:
        return 60
    if "nitroimidazole" in normalized:
        return 70
    if class_name == "No class annotation":
        return 1000
    return 900

# =============================================================================
# CHOOSE A CONCISE CANONICAL LABEL FOR COHORT VISUALIZATIONS
# =============================================================================
# Purpose:
#     Choose a concise canonical label for cohort visualizations.
#
#     Integrated sequence variants use their canonical HarmonizeAMR variant
#     notation (for example ``ompK36:p.N304E``). Interval determinants retain
#     the representative determinant/family labeling used for integrated loci.
#
#     Chooses one concise visual label per integrated record, preferring
#     canonical variant notation for sequence variants and representative
#     determinant/family labels for interval loci.
#
# Inputs:
#     locus (Mapping[str, object]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def determinant_figure_label(locus: Mapping[str, object]) -> str:
    """Choose a concise canonical label for cohort visualizations.

    Integrated sequence variants use their canonical HarmonizeAMR variant
    notation (for example ``ompK36:p.N304E``). Interval determinants retain
    the representative determinant/family labeling used for integrated loci.
    """

    feature_type = str(locus.get("feature_type", "")).strip().casefold()

    if feature_type == "variant":
        label = str(locus.get("canonical_variant", "")).strip()
        if label:
            return label

    label = str(locus.get("representative_determinant", "")).strip()

    if not label:
        label = str(locus.get("representative_family", "")).strip()

    if not label:
        label = "Unlabelled determinant"

    return label


# =============================================================================
# ADD CASE INSENSITIVE
# =============================================================================
# Purpose:
#     Append figure classes once, ignoring capitalization/whitespace duplicates.
#
#     Prevents whitespace/capitalization variants of the same display class from
#     appearing as duplicate figure categories.
#
# Inputs:
#     destination (List[str]): input used by this operation.
#     seen (set[str]): input used by this operation.
#     values: collection of input values.
#
# Returns:
#     None.
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def _add_case_insensitive(destination: List[str], seen: set[str], values) -> None:
    """Append figure classes once, ignoring capitalization/whitespace duplicates."""
    for value in values:
        label = re.sub(r"\s+", " ", str(value or "")).strip()
        if not label:
            continue
        key = label.casefold()
        if key not in seen:
            seen.add(key)
            destination.append(label)


# =============================================================================
# DERIVE FIGURE-ONLY DISPLAY CLASSES FROM RAW LOCUS EVIDENCE
# =============================================================================
# Purpose:
#     Derive figure-only display classes from raw locus evidence.
#
#     MEGARes broad hierarchy categories remain untouched in tables but may use
#     a recognized mechanism such as Efflux for figure grouping.
#
#     Derives figure classes from raw locus evidence. MEGARes broad categories
#     may fall back to a recognized mechanism such as Efflux only within this
#     presentation layer.
#
# Inputs:
#     locus_evidence_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#
# Returns:
#     Dict[str, Tuple[str, ...]].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def locus_display_class_map(
    locus_evidence_rows: Sequence[Mapping[str, object]],
) -> Dict[str, Tuple[str, ...]]:
    """Derive figure-only display classes from raw locus evidence.

    MEGARes broad hierarchy categories remain untouched in tables but may use a
    recognized mechanism such as Efflux for figure grouping.
    """
    grouped: Dict[str, List[str]] = defaultdict(list)
    seen: Dict[str, set[str]] = defaultdict(set)

    for row in locus_evidence_rows:
        locus_id = str(row.get("locus_id", "")).strip()
        if not locus_id:
            continue
        source = str(row.get("source", "")).strip()
        raw_class = row.get("resistance_class", "")
        mechanism = row.get("resistance_mechanism", "")

        if source == "ABRicate-MEGARES" and _megares_class_is_broad(raw_class):
            classes = display_antibiotic_classes("", fallback=mechanism)
        else:
            classes = display_antibiotic_classes(raw_class)

        _add_case_insensitive(grouped[locus_id], seen[locus_id], classes)

    result: Dict[str, Tuple[str, ...]] = {}
    for locus_id, classes in grouped.items():
        classes.sort(key=lambda name: (antibiotic_class_sort_rank(name), name.casefold()))
        result[locus_id] = tuple(classes)
    return result


# =============================================================================
# DERIVE FIGURE-ONLY DISPLAY CLASSES FROM RAW VARIANT EVIDENCE
# =============================================================================
# Purpose:
#     Derive figure-only display classes from raw variant evidence.
#
#     The raw source class is preferred. Phenotype is used only as a fallback,
#     which supports PointFinder rows whose class is non-biological metadata
#     such as ``Under development`` while a drug phenotype is available.
#
#     Derives figure classes from raw variant evidence, using source class first
#     and phenotype only as a conservative fallback.
#
# Inputs:
#     variant_evidence_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#
# Returns:
#     Dict[str, Tuple[str, ...]].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def variant_display_class_map(
    variant_evidence_rows: Sequence[Mapping[str, object]],
) -> Dict[str, Tuple[str, ...]]:
    """Derive figure-only display classes from raw variant evidence.

    The raw source class is preferred. Phenotype is used only as a fallback,
    which supports PointFinder rows whose class is non-biological metadata such
    as ``Under development`` while a drug phenotype is available.
    """
    grouped: Dict[str, List[str]] = defaultdict(list)
    seen: Dict[str, set[str]] = defaultdict(set)

    for row in variant_evidence_rows:
        variant_id = str(row.get("variant_id", "")).strip()
        if not variant_id:
            continue
        source = str(row.get("source", "")).strip().casefold()
        raw_class = row.get("resistance_class", "")
        if source == "pointfinder":
            phenotype = row.get("pointfinder_reported_phenotype", "")
        else:
            phenotype = row.get("reported_phenotype", "")

        classes = display_antibiotic_classes(raw_class, fallback=phenotype)
        _add_case_insensitive(grouped[variant_id], seen[variant_id], classes)

    result: Dict[str, Tuple[str, ...]] = {}
    for variant_id, classes in grouped.items():
        classes.sort(key=lambda name: (antibiotic_class_sort_rank(name), name.casefold()))
        result[variant_id] = tuple(classes)
    return result


# =============================================================================
# CREATE DETERMINANT ROWS FOR VISUALIZATION WITHOUT MODIFYING CORE RECORDS
# =============================================================================
# Purpose:
#     Create determinant rows for visualization without modifying core records.
#
#     Aggregates already integrated loci/variants into determinant-level cohort
#     rows and inserts class-heading rows expected by the renderer; it does not
#     mutate the core results.
#
# Inputs:
#     loci (Sequence[Mapping[str, object]]): already integrated interval-
#         locus records.
#     variants (Sequence[Mapping[str, object]]): already integrated
#         sequence-variant records.
#     locus_classes (Mapping[str, Sequence[str]]): input used by this
#         operation.
#     variant_classes (Mapping[str, Sequence[str]]): input used by this
#         operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def build_amr_figure_rows(
    loci: Sequence[Mapping[str, object]],
    variants: Sequence[Mapping[str, object]],
    locus_classes: Mapping[str, Sequence[str]],
    variant_classes: Mapping[str, Sequence[str]],
    priority: Mapping[str, int],
) -> List[Dict[str, object]]:
    """Create determinant rows for visualization without modifying core records."""
    aggregated: Dict[Tuple[str, str], Dict[str, object]] = {}
    combined_records: List[Mapping[str, object]] = [*loci, *variants]

    for record_number, record_in in enumerate(combined_records):
        determinant = determinant_figure_label(record_in)
        feature_type = str(record_in.get("feature_type", ""))
        key = (feature_type, normalize_label(determinant))

        if feature_type.casefold() == "variant":
            record_classes = tuple(
                variant_classes.get(str(record_in.get("variant_id", "")), ())
            )
            if not record_classes:
                record_classes = display_antibiotic_classes(
                    record_in.get("resistance_class", ""),
                    fallback=record_in.get("resistance_phenotype", ""),
                )
        else:
            record_classes = tuple(
                locus_classes.get(str(record_in.get("locus_id", "")), ())
            )
            if not record_classes:
                record_classes = display_antibiotic_classes(
                    record_in.get("representative_class", "")
                )

        aggregate = aggregated.setdefault(
            key,
            {
                "determinant": determinant,
                "class": "",
                "family": "",
                "locus_count": 0,
                "samples": set(),
                "source_counts": Counter(),
                "annotations": [],
                "first_seen": record_number,
            },
        )
        aggregate["locus_count"] += 1
        aggregate["samples"].add(str(record_in.get("sample", "")))
        aggregate["annotations"].append(
            {
                "source": str(record_in.get("representative_source", "")),
                "determinant": determinant,
                "family": str(record_in.get("representative_family", "")),
                "classes": record_classes,
                "first_seen": record_number,
            }
        )

        supported_sources = {
            source.strip()
            for source in str(
                record_in.get("support_pattern", record_in.get("supporting_sources", ""))
            ).split("|")
            if source.strip()
        }
        for source in supported_sources:
            aggregate["source_counts"][source] += 1

    def preferred(record: Mapping[str, object], field: str):
        """Choose the preferred nonempty annotation field for one aggregated figure row.

        Source priority and first-seen order are used only to choose concise
        presentation labels; the function does not alter the underlying integrated
        records or source evidence.
        """
        candidates = [
            annotation
            for annotation in record["annotations"]
            if annotation[field]
        ]
        if not candidates:
            return ""
        best = min(
            candidates,
            key=lambda annotation: (
                source_rank(annotation["source"], priority),
                annotation["first_seen"],
            ),
        )
        return best[field]

    for aggregate in aggregated.values():
        aggregate["determinant"] = preferred(aggregate, "determinant")
        aggregate["family"] = preferred(aggregate, "family")

        classes: List[str] = []
        seen_class_keys: set[str] = set()
        for annotation in aggregate["annotations"]:
            _add_case_insensitive(
                classes,
                seen_class_keys,
                annotation["classes"],
            )
        classes.sort(key=lambda name: (antibiotic_class_sort_rank(name), name.casefold()))
        memberships = tuple(classes) or ("No class annotation",)
        aggregate["classes"] = memberships
        aggregate["class"] = "; ".join(memberships)

    by_class: Dict[str, List[Dict[str, object]]] = defaultdict(list)
    for aggregate in aggregated.values():
        by_class[str(aggregate["class"])].append(aggregate)

    class_first_seen = {
        class_name: min(record["first_seen"] for record in records)
        for class_name, records in by_class.items()
    }
    class_names = sorted(
        by_class,
        key=lambda name: (
            antibiotic_class_sort_rank(name),
            class_first_seen[name],
            name.casefold(),
        ),
    )

    row_entries: List[Dict[str, object]] = []
    for class_name in class_names:
        row_entries.append({"kind": "class", "label": class_name})
        records = sorted(
            by_class[class_name],
            key=lambda record: (
                -len(record["samples"]),
                -record["locus_count"],
                record["first_seen"],
            ),
        )
        row_entries.extend(
            {"kind": "determinant", **record}
            for record in records
        )
    return row_entries


# =============================================================================
# BUILD AMR PROFILES
# =============================================================================
# Purpose:
#     Build figure-only AMR profiles from displayed determinant
#     presence/absence.
#
#     Constructs presence/absence vectors over displayed determinants and groups
#     samples with identical vectors into profile IDs used only by presentation
#     outputs.
#
# Inputs:
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def build_amr_profiles(
    row_entries: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
) -> List[Dict[str, object]]:
    """Build figure-only AMR profiles from displayed determinant presence/absence."""
    determinant_rows = [row for row in row_entries if row.get("kind") == "determinant"]
    grouped: MutableMapping[Tuple[int, ...], List[str]] = defaultdict(list)
    for sample in sample_names:
        vector = tuple(int(sample in row["samples"]) for row in determinant_rows)
        grouped[vector].append(str(sample))
    if not grouped:
        return []

    remaining = [
        {"vector": vector, "samples": sorted(profile_samples)}
        for vector, profile_samples in grouped.items()
    ]
    remaining.sort(
        key=lambda profile: (
            -len(profile["samples"]),
            -sum(profile["vector"]),
            profile["vector"],
        )
    )
    ordered = [remaining.pop(0)]
    while remaining:
        previous = ordered[-1]["vector"]
        next_index = min(
            range(len(remaining)),
            key=lambda index: (
                sum(a != b for a, b in zip(previous, remaining[index]["vector"])),
                -len(remaining[index]["samples"]),
                -sum(remaining[index]["vector"]),
                remaining[index]["vector"],
            ),
        )
        ordered.append(remaining.pop(next_index))

    profiles: List[Dict[str, object]] = []
    for profile_number, profile in enumerate(ordered, start=1):
        profiles.append(
            {
                "profile_id": f"P{profile_number:02d}",
                "samples": profile["samples"],
                "sample_count": len(profile["samples"]),
                "vector": profile["vector"],
            }
        )
    return profiles


# =============================================================================
# RETURN THE PORTABLE PROFILE ROWS DERIVED FROM FIGURE PROFILE DATA
# =============================================================================
# Purpose:
#     Return the portable profile rows derived from figure profile data.
#
#     These rows are presentation-derived data. They are kept in this module so
#     AMR profile construction never influences the integrated locus, variant or
#     evidence records.
#
#     Converts internal profile vectors to the portable amr_profiles.tsv
#     representation while leaving the biological integration tables unchanged.
#
# Inputs:
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#
# Returns:
#     List[Dict[str, object]].
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def amr_profile_rows(
    profiles: Sequence[Mapping[str, object]],
    row_entries: Sequence[Mapping[str, object]],
) -> List[Dict[str, object]]:
    """Return the portable profile rows derived from figure profile data.

    These rows are presentation-derived data. They are kept in this module so
    AMR profile construction never influences the integrated locus, variant or
    evidence records.
    """

    determinants = [
        row for row in row_entries
        if row.get("kind") == "determinant"
    ]

    rows: List[Dict[str, object]] = []

    for profile in profiles:
        vector = tuple(int(value) for value in profile["vector"])
        present = [
            str(determinants[index].get("determinant", ""))
            for index, value in enumerate(vector)
            if value
        ]

        rows.append(
            {
                "profile_id": profile["profile_id"],
                "sample_count": profile["sample_count"],
                "samples": "; ".join(
                    str(sample) for sample in profile["samples"]
                ),
                "determinant_count": len(present),
                "determinants": "; ".join(present),
            }
        )

    return rows


@dataclass(frozen=True)
class FigureData:
    """Data bundle produced exclusively for figure/profile presentation."""

    row_entries: Sequence[Mapping[str, object]]
    profiles: Sequence[Mapping[str, object]]
    profile_rows: Sequence[Mapping[str, object]]


# =============================================================================
# PREPARE ALL DATA REQUIRED BY THE FIGURE RENDERER AND NOTHING ELSE
# =============================================================================
# Purpose:
#     Prepare all data required by the figure renderer and nothing else.
#
#     Single public entrypoint for all figure-derived data. The main script
#     calls this only after core integration/evidence records are complete.
#
# Inputs:
#     loci (Sequence[Mapping[str, object]]): already integrated interval-
#         locus records.
#     variants (Sequence[Mapping[str, object]]): already integrated
#         sequence-variant records.
#     locus_evidence_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     variant_evidence_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     FigureData.
#
# Module boundary:
#     Presentation-data layer; transformed display classes/profiles must never
#     be written back into core biological records.
# =============================================================================
def prepare_figure_data(
    loci: Sequence[Mapping[str, object]],
    variants: Sequence[Mapping[str, object]],
    locus_evidence_rows: Sequence[Mapping[str, object]],
    variant_evidence_rows: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
    priority: Mapping[str, int],
) -> FigureData:
    """Prepare all data required by the figure renderer and nothing else."""
    locus_classes = locus_display_class_map(locus_evidence_rows)
    variant_classes = variant_display_class_map(variant_evidence_rows)
    row_entries = build_amr_figure_rows(
        loci,
        variants,
        locus_classes,
        variant_classes,
        priority,
    )
    profiles = build_amr_profiles(row_entries, sample_names)
    profile_rows = amr_profile_rows(profiles, row_entries)
    return FigureData(
        row_entries=row_entries,
        profiles=profiles,
        profile_rows=profile_rows,
    )
