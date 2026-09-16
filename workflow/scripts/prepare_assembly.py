#!/usr/bin/env python3
"""Prepare one assembly for coordinate-consistent AMR analysis.

Every caller receives the same normalized FASTA: headers are reduced to the
first whitespace-delimited token, sequences are upper-cased, gap characters
(`-` and `.`) are converted to `N` without changing sequence length, and output
is wrapped to 80 columns. Duplicate identifiers after header normalization are
rejected rather than silently merged.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import tempfile
from pathlib import Path
from typing import Iterator, TextIO, Tuple

IUPAC_DNA = set("ACGTRYSWKMBDHVN.-")


def open_text(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="strict")
    return path.open("r", encoding="utf-8")


def fasta_records(path: Path) -> Iterator[Tuple[str, str, str]]:
    """Yield normalized ID, original header and length-preserving sequence."""

    header = None
    seqid = None
    sequence_parts = []
    seen = set()

    def emit() -> Tuple[str, str, str]:
        assert header is not None and seqid is not None
        sequence = "".join(sequence_parts).upper()
        bad = sorted(set(sequence) - IUPAC_DNA)
        if bad:
            raise SystemExit(
                f"Unsupported FASTA character(s) {bad} in record {seqid!r} from {path}"
            )
        # Some tools reject alignment-style gap symbols in assembly FASTA.
        # N preserves both sequence length and downstream genomic coordinates.
        sequence = sequence.replace("-", "N").replace(".", "N")
        if not sequence:
            raise SystemExit(f"FASTA record {seqid!r} has no sequence in {path}")
        return seqid, header, sequence

    with open_text(path) as handle:
        for line_no, line in enumerate(handle, start=1):
            if line.startswith(">"):
                if header is not None:
                    yield emit()
                header = line[1:].strip()
                if not header:
                    raise SystemExit(f"Empty FASTA header at {path}:{line_no}")
                seqid = header.split(None, 1)[0]
                if seqid in seen:
                    raise SystemExit(
                        f"Duplicate FASTA identifier after normalization: {seqid!r}"
                    )
                seen.add(seqid)
                sequence_parts = []
                continue

            sequence = "".join(line.split())
            if not sequence:
                continue
            if header is None:
                raise SystemExit(
                    f"Sequence found before first FASTA header at {path}:{line_no}"
                )
            sequence_parts.append(sequence)

    if header is not None:
        yield emit()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--map", required=True)
    args = parser.parse_args()

    source = Path(args.input)
    output = Path(args.output)
    mapping = Path(args.map)
    if len({source.resolve(), output.resolve(), mapping.resolve()}) != 3:
        raise SystemExit("Input FASTA, prepared FASTA and header map must be different paths")
    if not source.is_file():
        raise SystemExit(f"Assembly FASTA does not exist: {source}")

    output.parent.mkdir(parents=True, exist_ok=True)
    mapping.parent.mkdir(parents=True, exist_ok=True)

    records = 0
    bases = 0
    fasta_temp: Path | None = None
    mapping_temp: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            "w", encoding="utf-8", dir=output.parent, delete=False
        ) as fasta, tempfile.NamedTemporaryFile(
            "w", encoding="utf-8", newline="", dir=mapping.parent, delete=False
        ) as header_map:
            fasta_temp = Path(fasta.name)
            mapping_temp = Path(header_map.name)
            writer = csv.writer(header_map, delimiter="\t", lineterminator="\n")
            writer.writerow(("normalized_id", "original_header"))
            for seqid, original_header, sequence in fasta_records(source):
                records += 1
                bases += len(sequence)
                fasta.write(f">{seqid}\n")
                for offset in range(0, len(sequence), 80):
                    fasta.write(sequence[offset : offset + 80] + "\n")
                writer.writerow((seqid, original_header))

        if records == 0:
            raise SystemExit(f"No FASTA records found in {source}")
        os.replace(fasta_temp, output)
        os.replace(mapping_temp, mapping)
    except BaseException:
        if fasta_temp is not None:
            fasta_temp.unlink(missing_ok=True)
        if mapping_temp is not None:
            mapping_temp.unlink(missing_ok=True)
        raise

    print(f"records={records}\tbases={bases}\tinput={source}\toutput={output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
