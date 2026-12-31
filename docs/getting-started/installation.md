# Installation

HarmonizeAMR is available through [Bioconda](https://bioconda.github.io/recipes/harmonize_amr/README.html). **Pixi is the recommended installation method**, but Conda, Mamba, Micromamba, and Docker are also supported.

## Requirements

- Linux with Bash
- Pixi or a Conda-compatible package manager
- Internet access for initial database setup

## Install with Pixi

Install HarmonizeAMR globally:

```bash
pixi global install -c conda-forge -c bioconda harmonize_amr
```

Alternatively, install it into a Pixi project:

```bash
pixi init harmonize-amr
cd harmonize-amr
pixi workspace channel add bioconda
pixi add harmonize_amr
```

Run using:

```bash
pixi run run_harmonize_amr --help
```

## Install with Conda

Create a new environment:

```bash
conda create -n harmonize_amr -c conda-forge -c bioconda harmonize_amr
conda activate harmonize_amr
```

## Install with Mamba or Micromamba

For faster dependency resolution:

```bash
mamba create -n harmonize_amr -c conda-forge -c bioconda harmonize_amr
mamba activate harmonize_amr
```

You can also use `micromamba` instead of `mamba`.

## Install from source

```bash
git clone https://github.com/magbio/harmonize_amr.git
cd harmonize_amr

conda env create -f environment.yaml
conda activate harmonize-amr-workflow

bash bin/run_harmonize_amr --help
```

## Use the Docker container

Pull the Bioconda container:

```bash
docker pull quay.io/biocontainers/harmonize_amr:<tag>
```

Replace `<tag>` with an available version from [Quay.io](https://quay.io/repository/biocontainers/harmonize_amr?tab=tags).

## Verify the installation

For global Pixi, Conda, or Mamba installations:

```bash
run_harmonize_amr --help
```

## Environments and threads

- Snakemake automatically creates the required AMR-tool environments.
- `--conda-prefix` specifies their storage location (default: `~/.harmonize-amr/conda`).
- `--threads` controls the CPU resources available to Snakemake.
- Initial database setup requires internet access.

## Use the core only

To process existing AMR results without running the full workflow, use the core command and the normalization scripts. The package installs `harmonize_amr`; the normalization scripts are run from a cloned repository:

```bash
python workflow/scripts/normalize_hits.py --help
python workflow/scripts/normalize_variants.py --help
bash bin/harmonize_amr --help
```

Figure generation additionally requires Matplotlib and Pillow.
