#!/usr/bin/env python3
"""Collect software and database versions in a three-column TSV table."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def harmonize_version(path: Path) -> str:
    """Read the VERSION constant from harmonize_amr.py."""
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(
        r'^VERSION\s*=\s*["\']([^"\']+)["\']',
        text,
        flags=re.MULTILINE,
    )
    return match.group(1) if match else "unknown"


def split_version_line(line: str, fallback_component: str) -> tuple[str, str]:
    """Split a version-file line into a component name and version."""
    line = line.strip()

    if "\t" in line:
        component, version = line.split("\t", 1)
        return component.strip(), version.strip()

    if ":" in line:
        component, version = line.split(":", 1)
        component = re.sub(
            r"\s+version$",
            "",
            component.strip(),
            flags=re.IGNORECASE,
        )
        return component, version.strip()

    match = re.match(
        r"^(.+?)\s+(v?\d.*)$",
        line,
        flags=re.IGNORECASE,
    )
    if match:
        return match.group(1).strip(), match.group(2).strip()

    return fallback_component, line


def component_type(component: str) -> str:
    """Return whether a component is software or a database."""
    name = component.casefold()

    database_names = {
        "card",
        "resfinder_db",
        "pointfinder_db",
        "disinfinder_db",
        "custom_blast",
    }

    if (
        name in database_names
        or name.startswith("abricate-")
        or name.endswith("_db")
        or " database" in name
        or " db" in name
    ):
        return "database"

    return "software"


def collect_text_versions(path: Path) -> list[tuple[str, str, str]]:
    """Read versions from a regular text version file."""
    lines = [
        line.strip()
        for line in path.read_text(
            encoding="utf-8",
            errors="replace",
        ).splitlines()
        if line.strip()
    ]

    if not lines:
        return []

    fallback_component = (
        path.parent.name
        if path.name == "version.txt"
        else path.stem.removesuffix("_version")
    )

    # The custom BLAST file contains database and software details together.
    # Keep it as one database-version entry.
    if path.name == "custom_blast_version.txt":
        return [
            (
                "database",
                fallback_component,
                "; ".join(lines),
            )
        ]

    rows = []

    for line in lines:
        component, version = split_version_line(
            line,
            fallback_component,
        )

        rows.append(
            (
                component_type(component),
                component,
                version,
            )
        )

    return rows


def collect_abricate_databases(
    path: Path,
) -> list[tuple[str, str, str]]:
    """Read database versions from an ABRicate manifest."""
    rows = []

    with path.open(
        "r",
        encoding="utf-8-sig",
        newline="",
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for record in reader:
            database = (
                record.get("DATABASE")
                or record.get("database")
                or ""
            ).strip()

            version = (
                record.get("DATE")
                or record.get("date")
                or "installed"
            ).strip()

            if database:
                rows.append(
                    (
                        "database",
                        f"ABRicate-{database.upper()}",
                        version,
                    )
                )

    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    parser.add_argument("--workflow-version", required=True)
    parser.add_argument("--harmonize-script", required=True)
    parser.add_argument("inputs", nargs="*")
    args = parser.parse_args()

    rows = [
        (
            "software",
            "HarmonizeAMR workflow",
            args.workflow_version,
        ),
        (
            "software",
            "HarmonizeAMR",
            harmonize_version(Path(args.harmonize_script)),
        ),
    ]

    for filename in args.inputs:
        path = Path(filename)

        if not path.is_file():
            continue

        if path.name == "abricate_manifest.tsv":
            rows.extend(collect_abricate_databases(path))
        else:
            rows.extend(collect_text_versions(path))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["type", "component", "version"])
        writer.writerows(rows)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())