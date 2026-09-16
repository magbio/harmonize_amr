#!/usr/bin/env python3
"""Validate HarmonizeAMR atomic-variant callsets before integration."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
from pathlib import Path
from typing import Dict, List
from workflow_runtime import atomic_text
from validate_callsets import read_samples as read_sample_paths, fasta_lengths


def load_variant_fields() -> List[str]:
    module_path = Path(__file__).resolve().with_name("normalize_variants.py")
    spec = importlib.util.spec_from_file_location("harmonize_normalize_variants", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load variant schema from {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return list(module.VARIANT_FIELDS)


VARIANT_FIELDS = load_variant_fields()
EXPECTED_SOURCE_BY_FILE = {
    "amrfinderplus.tsv": "AMRFinderPlus",
    "card_rgi.tsv": "CARD-RGI",
    "pointfinder.tsv": "PointFinder",
}


def read_samples(path: Path) -> set[str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {(row.get("sample") or "").strip() for row in reader if (row.get("sample") or "").strip()}


def integer_or_empty(value: str) -> bool:
    value = (value or "").strip()
    if not value:
        return True
    try:
        int(value)
        return True
    except ValueError:
        return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--callset", nargs="*", type=Path, default=[])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check-genomic", action="store_true",
                        help="Check mapped target intervals against the original assemblies; no FASTA copies")
    args = parser.parse_args()

    samples = read_samples(args.samples)
    issues: List[Dict[str, str]] = []
    seen_ids: set[str] = set()
    contigs = None
    if args.check_genomic:
        try:
            contigs = {sample: fasta_lengths(path) for sample, path in read_sample_paths(args.samples.resolve()).items()}
        except (OSError, ValueError) as exc:
            issues.append({"severity": "ERROR", "code": "ASSEMBLY_INPUT", "file": str(args.samples),
                           "line": "", "sample": "", "source": "", "message": str(exc)})

    for path in args.callset:
        expected_source = EXPECTED_SOURCE_BY_FILE.get(path.name, "")
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if list(reader.fieldnames or []) != VARIANT_FIELDS:
                issues.append({
                    "severity": "ERROR", "code": "SCHEMA", "file": str(path), "line": "1",
                    "sample": "", "source": "",
                    "message": f"Variant callset header does not match normalize_variants.py schema: {reader.fieldnames!r}",
                })
                continue
            for line_no, row in enumerate(reader, start=2):
                if None in row or any(value is None for value in row.values()):
                    issues.append({"severity": "ERROR", "code": "ROW_WIDTH", "file": str(path), "line": str(line_no),
                                   "sample": row.get("sample") or "", "source": row.get("source") or "",
                                   "message": "Row has fewer or more cells than its header"})
                    continue
                sample = (row.get("sample") or "").strip()
                source = (row.get("source") or "").strip()
                source_id = (row.get("source_variant_id") or "").strip()
                canonical = (row.get("canonical_variant") or "").strip()
                reported = (row.get("reported_variant") or "").strip()
                if sample not in samples:
                    issues.append({"severity":"ERROR","code":"UNKNOWN_SAMPLE","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":"Sample is not present in samples.tsv"})
                if expected_source and source != expected_source:
                    issues.append({"severity":"ERROR","code":"SOURCE_MISMATCH","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":f"Expected source {expected_source!r} for {path.name}"})
                if not source_id:
                    issues.append({"severity":"ERROR","code":"MISSING_ID","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":"source_variant_id is required"})
                elif source_id in seen_ids:
                    issues.append({"severity":"ERROR","code":"DUPLICATE_ID","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":f"Duplicate source_variant_id {source_id}"})
                else:
                    seen_ids.add(source_id)
                if not (canonical or reported):
                    issues.append({"severity":"ERROR","code":"MISSING_VARIANT","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":"canonical_variant or reported_variant is required"})
                for field in ("genomic_start", "genomic_end", "variant_start", "variant_end"):
                    if not integer_or_empty(row.get(field, "")):
                        issues.append({"severity":"ERROR","code":"INVALID_COORDINATE","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":f"{field} must be an integer or empty"})
                has_gstart = bool((row.get("genomic_start") or "").strip())
                has_gend = bool((row.get("genomic_end") or "").strip())
                if has_gstart != has_gend:
                    issues.append({"severity":"ERROR","code":"PARTIAL_GENOMIC_INTERVAL","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":"genomic_start and genomic_end must be present together"})
                if has_gstart and has_gend and all(integer_or_empty(row.get(f, "")) for f in ("genomic_start", "genomic_end")):
                    start, end = sorted((int(row["genomic_start"]), int(row["genomic_end"])))
                    contig = (row.get("contig") or "").strip()
                    message = ""
                    if start < 1:
                        message = "Genomic coordinates must be positive and one-based"
                    elif not contig:
                        message = "A genomic interval requires a contig identifier"
                    elif contigs is not None and sample in contigs:
                        if contig not in contigs[sample]:
                            message = f"Unknown contig {contig!r}"
                        elif end > contigs[sample][contig]:
                            message = f"Genomic target interval exceeds contig length {contigs[sample][contig]}"
                    if message:
                        issues.append({"severity": "ERROR", "code": "GENOMIC_BOUNDS", "file": str(path), "line": str(line_no),
                                       "sample": sample, "source": source, "message": message})
                if source == "PointFinder" and not (row.get("reference_accession") or "").strip():
                    issues.append({"severity":"WARNING","code":"PF_REFERENCE_MISSING","file":str(path),"line":str(line_no),"sample":sample,"source":source,"message":"PointFinder variant lacks a reference accession"})

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["severity", "code", "file", "line", "sample", "source", "message"]
    import io
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(issues)
    atomic_text(args.output, handle.getvalue())

    errors = sum(issue["severity"] == "ERROR" for issue in issues)
    if errors:
        raise SystemExit(f"Variant callset validation failed with {errors} error(s); see {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
