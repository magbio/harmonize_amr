# Database setup

## Download or update the databases

By default, HarmonizeAMR stores databases in `resources/databases` inside its own installation directory. For shared or repeated use, define an explicit database path instead, and pass the same path to `run_harmonize_amr` with `--database-dir`.

```bash
update_databases.sh --conda-prefix /path/to/conda-envs /path/to/amr-databases
```

From a cloned repository, run `bash bin/update_databases.sh` with the same arguments.

The script prepares and updates the databases required by the AMR detection tools. Use `--help` to view additional options. If the database directory already exists, the script stops unless `--force` is given.

## Update steps

`update_databases.sh` prepares the four sets of databases independently of each other, then writes their versions to one manifest.

[![Database update with separate steps for AMRFinderPlus, CARD, ResFinder and ABRicate, ending in one manifest](../assets/figures/harmonizeamr-databases.svg)](../assets/figures/harmonizeamr-databases.svg "Open figure at full size"){ .manual-figure target="_blank" rel="noopener" }

The script runs these Snakemake rules:

[![Snakemake rule graph of the database update](../assets/figures/harmonizeamr-databases-dag.svg)](../assets/figures/harmonizeamr-databases-dag.svg "Open figure at full size"){ .manual-figure target="_blank" rel="noopener" }

| Rule | What it does |
|---|---|
| `setup_amrfinderplus_db` | Downloads the AMRFinderPlus database, checks it, and records its version. |
| `setup_card_db` | Downloads CARD and records the RGI and CARD versions. |
| `init_card_rgi` | Runs RGI once on a short test sequence, so that its BLAST database is ready before samples run in parallel. |
| `setup_resfinder_component` | Downloads and installs the ResFinder, PointFinder and DisinFinder databases, one job each. |
| `setup_resfinder_db` | Marks the three databases as ready and records their versions. |
| `setup_abricate_db` | Downloads the ABRicate databases, one job each. If a download fails, the copy bundled with ABRicate is used. |
| `abricate_manifest` | Checks and lists the ABRicate databases and records their versions. |

The maps were drawn with [SlitherFlow](https://github.com/mikemartinez99/slitherFlow) and [SnakeVision](https://github.com/OpenOmics/snakevision).

## Databases included

HarmonizeAMR prepares resources for:

* **AMRFinderPlus / NCBI**
* **CARD / RGI**
* **ResFinder**
* **PointFinder**
* **ABRicate databases**

CARD is prepared locally for RGI and BLAST-based use. ResFinder resources include the acquired-gene database and PointFinder mutation database.

AMRFinderPlus database updating is disabled by default in the launcher, so a new database directory should first be prepared with `update_databases.sh` or by enabling `--amrfinder-db-update`.

Database versions may differ depending on when they were downloaded. For reproducibility, keep the recorded versions together with the analysis results: each run writes them to `versions/software_and_databases.tsv`, and each update writes `database_update_manifest.txt` to the database directory.
