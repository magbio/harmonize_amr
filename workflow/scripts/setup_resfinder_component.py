#!/usr/bin/env python3
"""Install or update a ResFinder-family database."""

import subprocess
import sys
from pathlib import Path

from resfinder_version import resfinder_database_version


def run(*args, cwd=None):
    """Run a command and append output to the Snakemake log."""
    with open(snakemake.log[0], "a", encoding="utf-8") as log:
        subprocess.run(
            args,
            cwd=cwd,
            check=True,
            stdout=log,
            stderr=subprocess.STDOUT,
        )


database = Path(snakemake.output.db)
version_file = Path(snakemake.output.version)
log_file = Path(snakemake.log[0])

database.parent.mkdir(parents=True, exist_ok=True)
version_file.parent.mkdir(parents=True, exist_ok=True)
log_file.parent.mkdir(parents=True, exist_ok=True)

if (database / ".git").is_dir():
    run(
        "git",
        "-C",
        str(database),
        "fetch",
        "--tags",
        "--prune",
    )
else:
    run(
        "git",
        "clone",
        snakemake.params.url,
        str(database),
    )

run(
    "git",
    "-C",
    str(database),
    "checkout",
    "--force",
    snakemake.params.revision,
)

subprocess.run(
    [
        "git",
        "-C",
        str(database),
        "reset",
        "--hard",
        f"origin/{snakemake.params.revision}",
    ],
    stdout=subprocess.DEVNULL,
    stderr=subprocess.DEVNULL,
)

run(
    sys.executable,
    "INSTALL.py",
    cwd=database,
)

version = resfinder_database_version(database)

version_file.write_text(
    f"{snakemake.wildcards.component}\t{version}\n",
    encoding="utf-8",
)