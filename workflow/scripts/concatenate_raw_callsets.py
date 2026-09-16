#!/usr/bin/env python3
"""Concatenate native per-sample tabular caller outputs into one cohort table.

The script deliberately does not normalize biological fields.  It only adds a
``sample`` column and preserves the caller's native columns.  Native tables
with small textual preambles are supported by locating the first tab-delimited
header row.  Headerless tables (for example the custom BLAST outfmt 6 output)
can supply explicit field names.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Iterable, List, Sequence, Tuple

VERSION = "1.0.0"


# =============================================================================
# SPLIT SPEC
# =============================================================================
# Purpose:
#     Parses the SAMPLE=PATH syntax used to associate each native per-sample
#     file with its sample identifier before cohort concatenation.
#
# Inputs:
#     value (str): input value to validate, normalize or serialize.
#
# Returns:
#     Tuple[str, Path].
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def split_spec(value: str) -> Tuple[str, Path]:
    """Parse one SAMPLE=PATH argument into a sample identifier and filesystem path,
    rejecting malformed or empty components.
    """
    if "=" not in value:
        raise argparse.ArgumentTypeError(f"Expected SAMPLE=PATH, received: {value!r}")
    sample, path = value.split("=", 1)
    sample = sample.strip()
    path = path.strip()
    if not sample or not path:
        raise argparse.ArgumentTypeError(f"Expected SAMPLE=PATH, received: {value!r}")
    return sample, Path(path).expanduser()


# =============================================================================
# NONEMPTY LINES
# =============================================================================
# Purpose:
#     Reads text safely with UTF-8 BOM handling and removes blank lines while
#     preserving all nonempty native content.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def nonempty_lines(path: Path) -> List[str]:
    """Read a text file with UTF-8 BOM handling and return only nonblank lines while
    preserving their original nonempty content.
    """
    if not path.is_file():
        raise FileNotFoundError(path)
    return [line.rstrip("\r\n") for line in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if line.strip()]


# =============================================================================
# PARSE HEADERED
# =============================================================================
# Purpose:
#     Finds the first delimited multi-column line as the native header, allowing
#     caller files that begin with short textual preambles.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     delimiter (str): input used by this operation.
#
# Returns:
#     Tuple[List[str], List[List[str]]].
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def parse_headered(path: Path, delimiter: str) -> Tuple[List[str], List[List[str]]]:
    """Locate the first multi-column delimited line as the native header and return all
    subsequent data rows, allowing short textual preambles before the table.
    """
    lines = nonempty_lines(path)
    if not lines:
        return [], []

    header_index = None
    header: List[str] = []
    for index, line in enumerate(lines):
        cells = next(csv.reader([line], delimiter=delimiter))
        if len(cells) >= 2:
            header_index = index
            header = [cell.strip() for cell in cells]
            break
    if header_index is None:
        return [], []

    rows: List[List[str]] = []
    for line in lines[header_index + 1 :]:
        cells = next(csv.reader([line], delimiter=delimiter))
        if len(cells) == 1 and not cells[0].strip():
            continue
        rows.append(cells)
    return header, rows


# =============================================================================
# PARSE HEADERLESS
# =============================================================================
# Purpose:
#     Reads every nonempty line using user-supplied field names, supporting
#     formats such as custom BLAST outfmt 6 tables.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     delimiter (str): input used by this operation.
#     fields (Sequence[str]): input used by this operation.
#
# Returns:
#     Tuple[List[str], List[List[str]]].
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def parse_headerless(path: Path, delimiter: str, fields: Sequence[str]) -> Tuple[List[str], List[List[str]]]:
    """Read a headerless native table using explicit user-supplied field names and return
    the resulting rows unchanged.
    """
    rows: List[List[str]] = []
    for line in nonempty_lines(path):
        rows.append(next(csv.reader([line], delimiter=delimiter)))
    return list(fields), rows


# =============================================================================
# EXTEND UNION
# =============================================================================
# Purpose:
#     Builds the cohort-wide union of native columns while preserving first-seen
#     order and reserving the added sample column.
#
# Inputs:
#     target (List[str]): input used by this operation.
#     values (Iterable[str]): collection of input values.
#
# Returns:
#     None.
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def extend_union(target: List[str], values: Iterable[str]) -> None:
    """Extend the cohort-wide native column union in first-seen order while excluding the
    reserved sample field and duplicate names.
    """
    seen = set(target)
    for value in values:
        value = value.strip()
        if value and value != "sample" and value not in seen:
            target.append(value)
            seen.add(value)


# =============================================================================
# BUILD PARSER
# =============================================================================
# Purpose:
#     Defines the concatenation command-line interface; no biological
#     normalization is performed here.
#
# Returns:
#     argparse.ArgumentParser.
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def build_parser() -> argparse.ArgumentParser:
    """Construct the command-line interface for cohort concatenation. This utility only
    combines native tables and does not normalize biological fields.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs="+", required=True, metavar="SAMPLE=PATH")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--delimiter", default="\t")
    parser.add_argument(
        "--fieldnames",
        nargs="*",
        default=[],
        help="Explicit native columns for headerless input tables.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    return parser


# =============================================================================
# MAIN
# =============================================================================
# Purpose:
#     Coordinates parsing of all per-sample files, creates the union schema,
#     writes sample-tagged rows atomically via a temporary file and returns a
#     process exit code.
#
# Returns:
#     int.
#
# Module boundary:
#     Pre-normalization file utility; it concatenates native tables and
#     deliberately does not harmonize biological fields.
# =============================================================================
def main() -> int:
    """Run the concatenation workflow: parse sample/file specifications, read native
    tables, build the union schema, write sample-tagged rows to a temporary file and
    atomically publish the output.
    """
    args = build_parser().parse_args()
    specs = [split_spec(value) for value in args.input]

    parsed = []
    union_fields: List[str] = []
    for sample, path in specs:
        if args.fieldnames:
            header, rows = parse_headerless(path, args.delimiter, args.fieldnames)
        else:
            header, rows = parse_headered(path, args.delimiter)
        extend_union(union_fields, header)
        parsed.append((sample, path, header, rows))

    output_fields = ["sample", *union_fields]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temp = args.output.with_suffix(args.output.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample, _path, header, rows in parsed:
            for cells in rows:
                record = {field: "" for field in output_fields}
                record["sample"] = sample
                for index, field in enumerate(header):
                    if field == "sample":
                        continue
                    if index < len(cells) and field in record:
                        record[field] = cells[index]
                writer.writerow(record)
    temp.replace(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
