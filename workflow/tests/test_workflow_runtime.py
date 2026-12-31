"""No database downloads. Real Snakemake DAG, with a deterministic fake BLAST caller."""
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from workflow_runtime import run_lock, write_metadata


class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="harmonize-test-")
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)

    def test_stable_metadata_and_all_or_nothing_guard(self):
        a, b = self.base / "a", self.base / "b"
        write_metadata({a: "a", b: "b"})
        before = a.stat().st_mtime_ns
        write_metadata({a: "a", b: "b"})
        self.assertEqual(before, a.stat().st_mtime_ns)
        with self.assertRaises(ValueError):
            write_metadata({a: "new a", b: "new b"})
        self.assertEqual(a.read_text(), "a")
        self.assertEqual(b.read_text(), "b")
        write_metadata({a: "new a", b: "new b"}, True)
        self.assertEqual(a.with_suffix(".previous").read_text(), "a")

    def test_lock_blocks_concurrent_launcher(self):
        with run_lock(self.base):
            with self.assertRaises(ValueError):
                with run_lock(self.base):
                    pass

    def test_separate_result_directories_can_share_database(self):
        first, second = self.base / "run1", self.base / "run2"
        first.mkdir(); second.mkdir()
        with run_lock(first), run_lock(second):
            self.assertFalse((self.base / "databases/.update.lock").exists())
        # Neither entry point uses the legacy persistent database lock file.
        updater = (ROOT / "bin/update_databases.sh").read_text()
        launcher = (SCRIPTS / "run_harmonize_amr.py").read_text()
        self.assertNotIn(".update.lock", updater)
        self.assertNotIn("database_lock(", launcher)

    def test_database_updater_rejects_an_option_as_a_directory_value(self):
        updater = ROOT / "bin/update_databases.sh"
        for option in ("--database-dir", "--conda-prefix"):
            with self.subTest(option=option):
                result = subprocess.run(
                    ["bash", str(updater), option, "--force"],
                    capture_output=True,
                    text=True,
                )
                self.assertEqual(result.returncode, 2)
                self.assertIn(f"{option} requires a directory", result.stderr)

    def test_prepare_rejects_input_overwrite_and_bad_fasta(self):
        fasta = self.base / "input.fasta"
        fasta.write_text(">same header\nacg-.\n>same second\nACT\n")
        original = fasta.read_bytes()
        command = [sys.executable, str(SCRIPTS / "prepare_assembly.py"), "--input", str(fasta),
                   "--output", str(fasta), "--map", str(self.base / "map.tsv")]
        self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
        self.assertEqual(original, fasta.read_bytes())
        command[command.index("--output") + 1] = str(self.base / "prepared.fasta")
        self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
        self.assertFalse((self.base / "prepared.fasta").exists())

    def launch(self, args, expected=0):
        result = subprocess.run([sys.executable, str(SCRIPTS / "run_harmonize_amr.py"), *args],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, expected, result.stdout[-3000:] + result.stderr[-4000:])
        return result

    def test_launcher_resume_and_changed_configuration(self):
        fasta = self.base / "original with spaces.fasta"
        fasta.write_text(">ctg\nACGT\n")
        out = self.base / "run with spaces"
        args = ["-i", "S=" + str(fasta), "-o", str(out), "--tools", "amrfinderplus", "--config-only"]
        self.launch(args)
        config = out / "workflow_config/config.yaml"
        mtime = config.stat().st_mtime_ns
        self.launch(args)
        self.launch(["--resume", "-o", str(out), "--config-only", "-t", "2"])
        self.assertEqual(mtime, config.stat().st_mtime_ns)
        self.launch(args + ["--overlap-cutoff", "0.8"], expected=2)
        self.assertEqual(mtime, config.stat().st_mtime_ns)
        self.launch(["--resume", "-o", str(out), "--config-only", "--no-excel"], expected=2)
        command = (out / "workflow_config/snakemake_command.txt").read_text()
        self.assertIn("--directory", command)
        self.assertIn("--rerun-incomplete", command)
        self.assertFalse((out / "tmp/assemblies").exists())

    def test_launcher_uses_installation_database_tree_by_default(self):
        fasta = self.base / "input.fasta"
        fasta.write_text(">ctg\nACGT\n")
        out = self.base / "run"

        self.launch([
            "-i", str(fasta), "-o", str(out), "--tools", "amrfinderplus",
            "--config-only",
        ])

        config = (out / "workflow_config/config.yaml").read_text(encoding="utf-8")
        self.assertIn(
            f"database_dir: {ROOT / 'resources/databases'}\n",
            config,
        )

    def test_launcher_honors_explicit_database_tree(self):
        fasta = self.base / "input.fasta"
        fasta.write_text(">ctg\nACGT\n")
        out = self.base / "run"
        database_dir = self.base / "shared databases"

        self.launch([
            "-i", str(fasta), "-o", str(out), "--tools", "amrfinderplus",
            "--database-dir", str(database_dir), "--config-only",
        ])

        config = (out / "workflow_config/config.yaml").read_text(encoding="utf-8")
        self.assertIn(f"database_dir: {database_dir}\n", config)

    def test_custom_blast_reverse_subject_strand(self):
        raw = self.base / "blast.tsv"
        out = self.base / "normalized.tsv"
        raw.write_text("ctg\tgeneX\t1\t30\t30\t1\t100\t30\t30\t1e-20\t100\tgeneX\n")
        result = subprocess.run([sys.executable, str(SCRIPTS / "normalize_hits.py"),
                                 "--format", "blast", "--sample", "S", "--input", str(raw),
                                 "--output", str(out)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        with out.open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual((row["start"], row["end"], row["strand"]), ("1", "30", "-"))

    @unittest.skipUnless(shutil.which("snakemake"), "Snakemake not installed")
    def test_resfinder_species_and_other_dags(self):
        fasta = self.base / "S.fasta"
        fasta.write_text(">ctg\nACGT\n")
        for species in ("Other", "Escherichia coli"):
            out = self.base / species.replace(" ", "_")
            self.launch(["-i", str(fasta), "-o", str(out), "--tools", "resfinder",
                         "--resfinder-species", species, "--config-only", "--no-figures", "--no-excel"])
            env = os.environ | {"HARMONIZE_AMR_ROOT": str(ROOT),
                               "HARMONIZE_AMR_CONFIG": str(out / "workflow_config/config.yaml")}
            result = subprocess.run(["snakemake", "--snakefile", str(ROOT / "workflow/Snakefile"),
                                     "--directory", str(out), "--cores", "1", "--dry-run"],
                                    cwd=out, env=env, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr[-4000:])
            self.assertIn("raw_callset_pointfinder", result.stdout + result.stderr)
            self.assertNotIn("localrule validate_callsets", result.stdout + result.stderr)

    def test_variant_validation_checks_genomic_bounds(self):
        from normalize_variants import VARIANT_FIELDS
        fasta = self.base / "S.fasta"
        fasta.write_text(">ctg\nACGT\n")
        samples = self.base / "samples.tsv"
        samples.write_text("sample\tassembly\nS\tS.fasta\n")
        table = self.base / "amrfinderplus.tsv"
        row = dict.fromkeys(VARIANT_FIELDS, "")
        row.update(sample="S", source="AMRFinderPlus", source_variant_id="v1", canonical_variant="g:p.S1L",
                   contig="ctg", genomic_start="1", genomic_end="10")
        with table.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=VARIANT_FIELDS, delimiter="\t")
            writer.writeheader(); writer.writerow(row)
        report = self.base / "issues.tsv"
        result = subprocess.run([sys.executable, str(SCRIPTS / "validate_variant_callsets.py"),
                                 "--samples", str(samples), "--callset", str(table), "--check-genomic",
                                 "--output", str(report)], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("GENOMIC_BOUNDS", report.read_text())

    @unittest.skipUnless(shutil.which("snakemake"), "Snakemake not installed")
    def test_real_dag_failure_resume_cleanup_and_validation(self):
        self.exercise_failure_resume(remove_prepared=False)

    @unittest.skipUnless(shutil.which("snakemake"), "Snakemake not installed")
    def test_real_dag_resume_recreates_missing_prepared_fasta(self):
        self.exercise_failure_resume(remove_prepared=True)

    def exercise_failure_resume(self, remove_prepared):
        fakebin = self.base / "fakebin"
        fakebin.mkdir()
        makeblast = fakebin / "makeblastdb"
        makeblast.write_text("#!/usr/bin/env python3\nprint('makeblastdb: test stub')\n")
        blast = fakebin / "blastn"
        blast.write_text('''#!/usr/bin/env python3
import os, sys
from pathlib import Path
query = Path(sys.argv[sys.argv.index('-query') + 1])
root = Path(os.environ['SMOKE_ROOT'])
with (root / 'attempts.txt').open('a') as f: f.write(query.stem + '\\n')
if query.stem == 'B' and not (root / 'failed_once').exists():
    (root / 'failed_once').touch()
    sys.exit(42)
print('ctg\\tgeneX\\t1\\t30\\t1\\t30\\t100\\t30\\t30\\t1e-25\\t100\\tgeneX')
''')
        for executable in (makeblast, blast):
            executable.chmod(0o755)
        a, b, db = (self.base / name for name in ("A.fasta", "B.fasta", "custom.fasta"))
        for fasta in (a, b, db):
            fasta.write_text(">ctg header\n" + "acgt" * 30 + "\n")
        out = self.base / "run with spaces"
        self.launch(["-i", str(a), str(b), "-o", str(out), "--tools", "custom_blast",
                     "--custom-db", str(db), "--no-figures", "--no-excel", "--config-only"])
        env = os.environ | {"PATH": str(fakebin) + os.pathsep + os.environ["PATH"],
                           "HARMONIZE_AMR_ROOT": str(ROOT), "SMOKE_ROOT": str(self.base),
                           "HARMONIZE_AMR_CONFIG": str(out / "workflow_config/config.yaml")}
        # No --sdm conda here: test stubs intentionally replace external callers.
        command = ["snakemake", "--snakefile", str(ROOT / "workflow/Snakefile"),
                   "--directory", str(out), "--cores", "1", "--rerun-incomplete", "--keep-going"]
        first = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        self.assertNotEqual(first.returncode, 0)
        self.assertTrue((out / "raw/custom_blast/A.tsv").is_file(), first.stderr[-6000:])
        self.assertTrue((out / "tmp/assemblies/B.fasta").is_file())
        if remove_prepared:
            (out / "tmp/assemblies/B.fasta").unlink()
        before = (out / "raw/custom_blast/A.tsv").stat().st_mtime_ns
        second = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        self.assertEqual(second.returncode, 0, second.stdout[-4000:] + second.stderr[-6500:])
        self.assertEqual(before, (out / "raw/custom_blast/A.tsv").stat().st_mtime_ns)
        self.assertFalse(list((out / "tmp").rglob("*.fasta")))
        self.assertFalse((out / "validation").exists())
        attempts = (self.base / "attempts.txt").read_text().splitlines()
        self.assertEqual(attempts.count("A"), 1)
        self.assertEqual(attempts.count("B"), 2)
        third = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        if third.returncode and "LockException" in third.stderr:
            # Explicit stale-lock recovery is safe in this isolated fixture:
            # every child has exited and no other workflow owns this directory.
            print("NOTE: follow-up run hit Snakemake LockException; testing explicit --unlock recovery", file=sys.stderr)
            unlocked = subprocess.run(command + ["--unlock"], cwd=out, env=env, capture_output=True, text=True)
            self.assertEqual(unlocked.returncode, 0, unlocked.stderr)
            third = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        self.assertEqual(third.returncode, 0, third.stderr[-4000:])
        self.assertEqual(attempts, (self.base / "attempts.txt").read_text().splitlines())
        # Deleting temp FASTA must not hide a subsequent change to the ORIGINAL.
        a.write_text(">ctg header\n" + "tgca" * 30 + "\n")
        changed = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        if changed.returncode and "LockException" in changed.stderr:
            print("NOTE: changed-input run required explicit --unlock in this test environment", file=sys.stderr)
            unlocked = subprocess.run(command + ["--unlock"], cwd=out, env=env, capture_output=True, text=True)
            self.assertEqual(unlocked.returncode, 0, unlocked.stderr)
            changed = subprocess.run(command, cwd=out, env=env, capture_output=True, text=True)
        self.assertEqual(changed.returncode, 0, changed.stderr[-4000:])
        attempts = (self.base / "attempts.txt").read_text().splitlines()
        self.assertEqual(attempts.count("A"), 2)
        self.assertEqual(attempts.count("B"), 2)
        validation = subprocess.run([sys.executable, str(SCRIPTS / "validate_workflow.py"),
                                     "--results-dir", str(out)], capture_output=True, text=True)
        errors = "\n".join(p.read_text() for p in (out / "validation").glob("*.log"))
        self.assertEqual(validation.returncode, 0, validation.stderr + errors)
        self.assertFalse(list((out / "tmp").rglob("*.fasta")))
        with (out / "versions/software_and_databases.tsv").open() as handle:
            versions = {r["component"]: r["version"] for r in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(versions["HarmonizeAMR workflow"], (ROOT / "VERSION").read_text().strip())
        self.assertRegex(versions["HarmonizeAMR"], r"^\d+\.\d+")
        self.assertIn("custom_blast", versions)


if __name__ == "__main__":
    unittest.main()
