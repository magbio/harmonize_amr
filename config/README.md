# Configuration

`run_harmonize_amr` writes the sample table and configuration of each run to `workflow_config/` in the results directory. You only need the files in this folder to run Snakemake directly.

## Sample table

`samples.tsv` is a tab-separated table with one row per assembly. See [samples.example.tsv](samples.example.tsv) for a filled-in example.

| Column | Required | Meaning |
|---|---|---|
| `sample` | Yes | Unique sample ID. Letters, digits, `.`, `_` and `-` are allowed. |
| `assembly` | Yes | Path to the assembled genome in FASTA format. Relative paths start from the folder of the table. |
| `amrfinder_organism` | No | AMRFinderPlus organism, needed for its species-specific mutations. |
| `resfinder_species` | No | ResFinder species, needed for PointFinder. The default is `Other`. |

## Settings

Relative paths in `config.yaml` start from the root of the repository.

| Setting | Meaning |
|---|---|
| `samples` | Path to the sample table. |
| `results_dir` | Folder for the results. |
| `database_dir` | Folder with the databases prepared by `update_databases.sh`. |
| `extra_normalized_callsets` | Additional results that are already in the HarmonizeAMR record format. |
| `extra_provenance_files` | Text files that describe the versions of those additional results. |
| `tools` | Turns each AMR detection tool on or off and sets its threads, identity and coverage thresholds. |
| `databases` | Sources and revisions of the databases. |
| `harmonize` | Overlap threshold, order of preferred sources, Excel workbook and figures. |
| `report` | Title of the HTML report. |

The comments in [config.yaml](config.yaml) describe the individual values.

## Run Snakemake directly

From the root of the repository, after editing `config/samples.tsv` and `config/config.yaml`:

```bash
export HARMONIZE_AMR_ROOT=$PWD
snakemake -s workflow/Snakefile --cores 16 --sdm conda --dry-run
snakemake -s workflow/Snakefile --cores 16 --sdm conda
```

To use a configuration file in another place, set `HARMONIZE_AMR_CONFIG` to its path.
