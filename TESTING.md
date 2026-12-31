# Testing HarmonizeAMR

The tests need Snakemake and PyYAML, which are part of the environment in `environment.yaml`. They use small synthetic inputs and download no databases. Run them from the root of the repository:

```bash
python -B -m unittest discover -s workflow/tests -v
```

`-B` stops Python from writing cache files into the repository. The complete set takes about a minute.

| Test file | What it checks |
|---|---|
| `test_raw_callset_concatenation.py` | Joining the original result tables of several samples. |
| `test_variant_normalization.py` | Converting mutations and PointFinder rules to the shared record format. |
| `test_workflow_runtime.py` | A complete Snakemake run with a stand-in BLAST tool, including failure, resume and cleanup. |

## Check a completed run

`validate_workflow.py` checks the normalized tables of an existing results directory without running the AMR detection tools again:

```bash
python -B workflow/scripts/validate_workflow.py --results-dir /path/to/results
```

A full test of the AMR detection tools needs their Conda environments, the databases and real assemblies.
