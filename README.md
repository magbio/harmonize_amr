<a href="logo/harmonizeamr_logo_readme.svg" target="_blank">
  <img src="logo/harmonizeamr_logo_readme.svg" width="1000" alt="HarmonizeAMR">
</a>

[![stablity](https://img.shields.io/badge/Stability-stable-brightgreen.svg?style=flat-square)](https://gitlab.com/FLI_Bioinfo/harmonize_amr/-/releases) 
[![os](https://img.shields.io/badge/OS-Linux|WSL-brightgreen)]()
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/harmonize_amr/README.html)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/harmonize_amr/badges/latest_release_date.svg)](https://anaconda.org/bioconda/harmonize_amr)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/harmonize_amr/badges/platforms.svg)](https://anaconda.org/bioconda/harmonize_amr)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/harmonize_amr/badges/license.svg)](https://anaconda.org/bioconda/harmonize_amr)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/harmonize_amr/badges/version.svg)](https://anaconda.org/bioconda/harmonize_amr) 
[![Anaconda-Server Badge](https://anaconda.org/bioconda/harmonize_amr/badges/downloads.svg)](https://anaconda.org/bioconda/harmonize_amr)
[![doc](https://img.shields.io/badge/Documentation%20-available-brightgreen)](https://magbio.github.io/harmonize_amr/)



**HarmonizeAMR** (we call it also AMRmony) integrates antimicrobial resistance (AMR) results from multiple detection tools into a unified and interpretable representation.

AMR tools often describe the same biological finding in different ways. Gene names, resistance classes, genomic coordinates, and mutation descriptions may differ between databases and prediction methods. This can make direct comparison difficult and may lead to repeated reporting of the same underlying resistance determinant.

HarmonizeAMR brings these results together while preserving the evidence from each source. It organizes overlapping calls into common loci, harmonizes determinant and variant descriptions, and summarizes agreement between tools. The resulting output is designed to remain traceable to the original predictions while being easier to interpret for microbiologists and downstream analyses.

HarmonizeAMR supports the integration of results from tools and databases such as AMRFinderPlus, CARD, ResFinder/PointFinder, and ABRicate-based databases.

**[User manual](https://magbio.github.io/harmonize_amr/)** · [Quick start](docs/getting-started/quick-start.md) · [Data interpretation](docs/guide/interpretation.md) · [Changelog](CHANGELOG.md)

## Installation

HarmonizeAMR runs on Linux and WSL and is available from [Bioconda](https://bioconda.github.io/recipes/harmonize_amr/README.html). Install it with [Pixi](https://pixi.prefix.dev/latest/installation/):

```bash
pixi global install -c conda-forge -c bioconda harmonize_amr
```

<details>
<summary>Install with Conda or Mamba</summary>

```bash
conda create -n harmonize_amr -c conda-forge -c bioconda harmonize_amr
conda activate harmonize_amr
```

</details>

<details>
<summary>Install from source</summary>

```bash
git clone https://github.com/magbio/harmonize_amr.git
cd harmonize_amr
conda env create -f environment.yaml
conda activate harmonize-amr-workflow
bash bin/run_harmonize_amr --help
```

</details>

The [installation guide](docs/getting-started/installation.md) also covers Pixi projects and the Docker container.

## Quick start

Download the databases once, then analyze one or more genome assemblies:

```bash
update_databases.sh /path/to/amr-databases
run_harmonize_amr -i sample1.fasta -o results --database-dir /path/to/amr-databases -t 16
```

Open `results/harmonizeamr_results/harmonize_amr_report.html` for an overview of the results. To detect species-specific mutations, [set the species of each sample](docs/getting-started/inputs.md#species-selection).

## Workflow

HarmonizeAMR is a Snakemake workflow. All AMR detection tools analyze the same prepared assembly, and their results are converted to one format. Genes are then integrated as genomic loci, and mutations as sequence variants.

![HarmonizeAMR workflow from assemblies through the AMR detection tools and normalization to integrated loci, variants and the report](docs/assets/figures/harmonizeamr-workflow.svg)

<details>
<summary>Database update</summary>

![Database update with separate steps for AMRFinderPlus, CARD, ResFinder and ABRicate](docs/assets/figures/harmonizeamr-databases.svg)

[Database setup](docs/getting-started/databases.md)

</details>

<details>
<summary>Snakemake rules</summary>

<img src="docs/assets/figures/harmonizeamr-workflow-dag.svg" alt="Snakemake rule graph of the analysis workflow" width="700">

[Rules and software modules](docs/getting-started/overview.md)

</details>

If you already have results from AMR detection tools, `harmonize_amr` integrates them without running the tools again. See [the tutorials](docs/getting-started/tutorials.md#2-start-from-existing-amr-results).

## Example output

HarmonizeAMR generates summary tables and figures that
provide complementary views of the integrated AMR results.

### AMR source support patterns

The AMR source support plot summarizes how integrated AMR determinants are
supported across the included detection tools and reference databases.
Each pattern represents a distinct combination of supporting sources, while
the bar above shows the number of integrated determinants associated with
that pattern.

![AMR source support patterns](docs/images/database_support_patterns.webp)

### Integrated AMR profile overview

The integrated AMR profile overview combines determinant prevalence, source
support, and the AMR profiles observed across samples. It provides a compact
view of which determinants are common, how they are supported by the different
sources, and how they contribute to distinct AMR profiles.

![Integrated AMR profile overview](docs/images/amr_profile_overview.webp)

## Documentation

The [user manual](https://magbio.github.io/harmonize_amr/) is also available as a [PDF](https://magbio.github.io/harmonize_amr/harmonizeamr-manual.pdf). Its source is in [docs](docs/index.md).

- [Database setup](docs/getting-started/databases.md) and [inputs](docs/getting-started/inputs.md)
- [AMR detection tools and their settings](docs/getting-started/callers.md)
- [Integration methods](docs/guide/methods.md)
- [Output files](docs/guide/outputs.md) and [description of every table column](docs/guide/interpretation.md#field-dictionary)
- [Similar tools](docs/getting-started/related-tools.md)

## Project history

Version 1.0.0 was originally developed on [GitLab](https://gitlab.com/FLI_Bioinfo/harmonize_amr). The whole project has since moved to [GitHub](https://github.com/magbio/harmonize_amr).

## Contributing

Contributions and discussions follow the [code of conduct](CODE_OF_CONDUCT.md). See [TESTING.md](TESTING.md) for running the tests.

## License

[BSD 3-Clause](LICENSE) · Mostafa Abdel-Glil
