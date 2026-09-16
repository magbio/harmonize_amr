#!/usr/bin/env python3
"""Collect compact software/database provenance for the final report."""
from __future__ import annotations
import argparse
import csv
import hashlib
import os
import re
import tempfile
from pathlib import Path


def harmonize_version(path: Path) -> str:
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r'^VERSION\s*=\s*["\']([^"\']+)["\']', text, flags=re.M)
    return match.group(1) if match else "unknown"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def component_version(path: Path) -> str:
    text = path.read_text(encoding="utf-8", errors="replace")
    matches = re.findall(
        r'^(?:[A-Z][A-Z0-9_]*_VERSION|VERSION)\s*=\s*["\']([^"\']+)["\']',
        text,
        flags=re.M,
    )
    return "; ".join(dict.fromkeys(matches)) if matches else "source checksum recorded"


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True)
    p.add_argument("--workflow-version", required=True)
    p.add_argument("--harmonize-script", required=True)
    p.add_argument("--software", action="append", default=[], metavar="NAME=PATH")
    p.add_argument("inputs", nargs="*")
    args = p.parse_args()

    rows = [
        ("workflow", "HarmonizeAMR Snakemake workflow", args.workflow_version, "VERSION", ""),
        (
            "software", "HarmonizeAMR", harmonize_version(Path(args.harmonize_script)),
            args.harmonize_script, sha256_file(Path(args.harmonize_script)),
        ),
    ]
    for spec in args.software:
        if "=" not in spec:
            raise SystemExit(f"--software expects NAME=PATH, found {spec!r}")
        component, raw_path = spec.split("=", 1)
        path = Path(raw_path)
        if not component.strip() or not path.is_file():
            raise SystemExit(f"invalid --software entry: {spec!r}")
        rows.append((
            "software", component.strip(), component_version(path),
            str(path), sha256_file(path),
        ))
    for name in args.inputs:
        path = Path(name)
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8", errors="replace").strip()
        if not text:
            continue
        if path.name == "abricate_manifest.tsv":
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                for record in reader:
                    database = (record.get("DATABASE") or record.get("database") or "").strip()
                    if not database:
                        continue
                    date = (record.get("DATE") or record.get("date") or "").strip()
                    seqs = (record.get("SEQUENCES") or record.get("sequences") or "").strip()
                    value = "; ".join(x for x in [date, f"{seqs} sequences" if seqs else ""] if x)
                    rows.append((
                        "database", f"ABRicate-{database.upper()}", value or "installed",
                        str(path), sha256_file(path),
                    ))
        else:
            label = path.parent.name if path.name == "version.txt" else path.stem
            compact = "; ".join(line.strip() for line in text.splitlines() if line.strip())
            rows.append((
                "software_or_database", label, compact, str(path), sha256_file(path),
            ))

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", newline="", dir=out.parent, delete=False
    ) as handle:
        temporary = Path(handle.name)
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "type", "component", "version_or_database", "provenance_file", "sha256",
        ])
        writer.writerows(rows)
    os.replace(temporary, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
