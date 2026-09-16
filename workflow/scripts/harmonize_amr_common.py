#!/usr/bin/env python3
"""Shared low-level helpers for HarmonizeAMR modules.

This module contains only small caller-independent utilities shared by the
main orchestrator, interval-locus branch, variant branch and figure-data layer.
It does not perform integration or produce outputs.
"""

import re
from typing import Iterable, List, Mapping

MISSING_VALUES = {"", ".", "-", "na", "n/a", "none", "null"}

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

DEFAULT_VARIANT_SOURCE_PRIORITY = ("AMRFinderPlus", "PointFinder", "CARD-RGI")
VARIANT_INPUT_FEATURE_TYPES = {"point_mutation", "mutation_set", "variant"}

# Public one-column annotation-status vocabulary. The comparison level is
# encoded directly in the status text so no separate annotation-basis column
# is required in integrated outputs.
ANNOTATION_CONSISTENT_DETERMINANT = "Consistent determinant annotation"
ANNOTATION_CONSISTENT_VARIANT = "Consistent variant annotation"
ANNOTATION_CONSISTENT_CLASS = "Consistent class annotation"
ANNOTATION_VARIABLE = "Variable annotation"
ANNOTATION_NOT_ASSESSABLE = "Not assessable - single source"
ANNOTATION_INSUFFICIENT = "Insufficient annotation"

# Conservative aliases used only when comparing source-reported resistance
# classes. Original source text is retained in integrated/evidence outputs.
CLASS_COMPONENT_ALIASES = {
    "betalactam": "beta_lactam",
    "betalactams": "beta_lactam",
    "betalactamase": "beta_lactam",
    "aminoglycosides": "aminoglycoside",
    "glycopeptides": "glycopeptide",
    "lincosamides": "lincosamide",
    "macrolides": "macrolide",
    "nitroimidazoles": "nitroimidazole",
    "oxazolidinones": "oxazolidinone",
    "phenicols": "phenicol",
    "pleuromutilins": "pleuromutilin",
    "polymyxins": "polymyxin",
    "quinolones": "quinolone",
    "rifamycins": "rifamycin",
    "streptogramins": "streptogramin",
    "sulfonamides": "sulfonamide",
    "tetracyclines": "tetracycline",
}


class IntegrationError(RuntimeError):
    """Raised when input validation or integration cannot be completed safely."""


# =============================================================================
# RETURN STRIPPED TEXT AND NORMALIZE RECOGNIZED GENERIC MISSING MARKERS
# =============================================================================
# Purpose:
#     Return stripped text and normalize recognized generic missing markers.
#
#     Shared by every branch so missing markers are interpreted consistently
#     before comparison, grouping or reporting.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def clean_text(value: object) -> str:
    """Return stripped text and normalize recognized generic missing markers."""
    text = "" if value is None else str(value).strip()
    return "" if text.lower() in MISSING_VALUES else text


# =============================================================================
# RETURN A COMPACT CASE/PUNCTUATION-INSENSITIVE COMPARISON KEY
# =============================================================================
# Purpose:
#     Return a compact case/punctuation-insensitive comparison key.
#
#     Creates comparison-only keys. Original source labels remain untouched in
#     evidence and integrated output fields.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def normalize_label(value: str) -> str:
    """Return a compact case/punctuation-insensitive comparison key."""
    return re.sub(r"[^a-z0-9]+", "", str(value or "").lower())


# =============================================================================
# NORMALIZE STRAND SYMBOLS TO ``+``, ``-`` OR ``.``
# =============================================================================
# Purpose:
#     Normalize strand symbols to ``+``, ``-`` or ``.``.
#
#     Converts common strand spellings into the three-value vocabulary expected
#     by interval and variant integration.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def normalize_strand(value: str) -> str:
    """Normalize strand symbols to ``+``, ``-`` or ``.``."""
    text = str(value or "").strip().lower()
    if text in {"+", "plus", "forward", "1"}:
        return "+"
    if text in {"-", "minus", "reverse", "-1"}:
        return "-"
    return "."


# =============================================================================
# PARSE AN OPTIONAL PERCENTAGE ON THE NORMALIZED 0-100 SCALE
# =============================================================================
# Purpose:
#     Parse an optional percentage on the normalized 0-100 scale.
#
#     Performs defensive boundary validation at integration time even though
#     caller-specific conversion already occurred during normalization.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#     field (str): input used by this operation.
#     context (str): input used by this operation.
#
# Returns:
#     implicit/unspecified.
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def parse_percentage(value: str, field: str, context: str):
    """Parse an optional percentage on the normalized 0-100 scale."""
    text = clean_text(value).rstrip("%")
    if not text:
        return None
    try:
        number = float(text)
    except ValueError as exc:
        raise IntegrationError(
            f"{context}: {field} must be numeric, found {text!r}"
        ) from exc
    if not 0 <= number <= 100:
        raise IntegrationError(
            f"{context}: {field} must be between 0 and 100, found {number}"
        )
    return number


# =============================================================================
# RETURN CONFIGURED SOURCE RANK; UNLISTED SOURCES RANK LAST
# =============================================================================
# Purpose:
#     Return configured source rank; unlisted sources rank last.
#
#     Provides deterministic representative selection from a configured source-
#     priority mapping while placing unknown sources after configured ones.
#
# Inputs:
#     source (str): input used by this operation.
#     priority (Mapping[str, int]): mapping from source name to
#         representative-selection rank.
#
# Returns:
#     int.
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def source_rank(source: str, priority: Mapping[str, int]) -> int:
    """Return configured source rank; unlisted sources rank last."""
    return priority.get(source, len(priority))


# =============================================================================
# RETURN NONEMPTY VALUES ONCE WHILE PRESERVING FIRST-SEEN ORDER
# =============================================================================
# Purpose:
#     Return nonempty values once while preserving first-seen order.
#
#     Preserves first-seen presentation order while removing exact duplicate
#     nonempty values.
#
# Inputs:
#     values (Iterable[str]): collection of input values.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Shared caller-independent utility layer; functions here must not perform
#     locus/variant integration or source-specific interpretation.
# =============================================================================
def ordered_unique(values: Iterable[str]) -> List[str]:
    """Return nonempty values once while preserving first-seen order."""
    result=[]
    seen=set()
    for value in values:
        if value and value not in seen:
            seen.add(value)
            result.append(value)
    return result


# =============================================================================
# NORMALIZE SOURCE-REPORTED RESISTANCE CLASSES FOR COMPARISON ONLY
# =============================================================================
def normalize_resistance_class_component(value: str) -> str:
    """Return a conservative comparison key for one resistance-class term.

    This removes harmless formatting, generic ``antibiotic``/``resistance``
    wording and a small set of singular/plural aliases. It does not rewrite the
    source value stored in HarmonizeAMR result or evidence tables.
    """

    text = clean_text(value).replace("_", " ").casefold().replace("β", "beta")
    text = re.sub(r"\b(?:antimicrobial|antibiotic)\b", " ", text)
    text = re.sub(r"\bresistance\b", " ", text)
    key = normalize_label(text)
    if not key:
        return ""
    return CLASS_COMPONENT_ALIASES.get(key, key)


def resistance_class_key(value: str):
    """Return an order-independent comparison tuple for a class annotation."""

    text = clean_text(value)
    if not text:
        return ()
    components = re.split(r"\s*(?:;|\||,|/)\s*", text)
    normalized = {
        normalize_resistance_class_component(component)
        for component in components
    }
    normalized.discard("")
    return tuple(sorted(normalized))
