#!/usr/bin/env python3
"""Resolve the version of a ResFinder-family database."""

import subprocess
from pathlib import Path


def resfinder_database_version(database: Path) -> str:
    """Return VERSION when available, otherwise the Git commit."""

    version_file = database / "VERSION"

    if version_file.is_file():
        version = version_file.read_text(
            encoding="utf-8",
            errors="replace",
        ).strip()

        if version:
            return version.splitlines()[0].strip()

    return subprocess.check_output(
        [
            "git",
            "-C",
            str(database),
            "rev-parse",
            "HEAD",
        ],
        text=True,
    ).strip()