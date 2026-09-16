#!/usr/bin/env python3
"""Validate an existing HarmonizeAMR-wf run without running callers or copying FASTA."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import yaml
from workflow_runtime import atomic_text, run_lock


def expected_callsets(config):
    tools = config.get("tools", {})
    loci, variants = [], []
    for tool, source in (("amrfinderplus", "amrfinderplus"), ("card_rgi", "card_rgi"),
                         ("resfinder", "resfinder"), ("custom_blast", "custom_blast")):
        if tools.get(tool, {}).get("enabled", False):
            loci.append(source + ".tsv")
            if tool in {"amrfinderplus", "card_rgi", "resfinder"}:
                variants.append(("pointfinder" if tool == "resfinder" else source) + ".tsv")
    if tools.get("abricate", {}).get("enabled", False):
        loci.extend(f"abricate_{db}.tsv" for db in tools["abricate"]["databases"])
    loci.extend(Path(p).name for p in config.get("extra_normalized_callsets", []))
    return loci, variants


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", "-r", type=Path, required=True)
    p.add_argument("--samples", type=Path, help="Override sample sheet, e.g. when original paths moved")
    p.add_argument("--output-dir", type=Path, help="Default: RESULTS_DIR/validation")
    args = p.parse_args()
    root = args.results_dir.resolve()
    scripts = Path(__file__).resolve().parent
    out = (args.output_dir or root / "validation").resolve()
    try:
        if not root.is_dir():
            raise ValueError(f"Run directory does not exist: {root}")
        with run_lock(root):
            config = yaml.safe_load((root / "workflow_config/config.yaml").read_text())
            samples = (args.samples or root / "workflow_config/samples.tsv").resolve()
            loci, variants = expected_callsets(config)
            loci = [root / "normalized/callsets/loci" / name for name in loci]
            variants = [root / "normalized/callsets/variants" / name for name in variants]
            missing = [str(path) for path in [samples, *loci, *variants] if not path.is_file()]
            if missing:
                raise ValueError("Expected validation input missing: " + ", ".join(missing))
            if not loci:
                raise ValueError("No expected locus callsets in saved configuration")
            out.mkdir(parents=True, exist_ok=True)
            commands = {
                "callsets": [sys.executable, str(scripts / "validate_callsets.py"),
                             "--samples", str(samples), "--callset", *map(str, loci),
                             "--harmonize-script", str(scripts / "harmonize_amr.py"),
                             "--output", str(out / "callset_validation.tsv")],
                "variants": [sys.executable, str(scripts / "validate_variant_callsets.py"),
                             "--samples", str(samples), "--callset", *map(str, variants),
                             "--check-genomic", "--output", str(out / "variant_callset_validation.tsv")],
            }
            status = {}
            for name, command in commands.items():
                with (out / f"{name}.log").open("w") as log:
                    status[name] = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                                  check=False).returncode
            atomic_text(out / "validation_summary.json", json.dumps({
                "results_dir": str(root), "samples": str(samples), "exit_codes": status,
                "status": "passed" if not any(status.values()) else "failed",
                "scope": "normalized tables, sample identities, FASTA structure and genomic bounds; not AST validation",
            }, indent=2) + "\n")
            print(f"Validation {'FAILED' if any(status.values()) else 'passed'}: {out}")
            return 1 if any(status.values()) else 0
    except (OSError, ValueError, yaml.YAMLError) as exc:
        print(f"Validation error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
