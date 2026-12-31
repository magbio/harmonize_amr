# Software architecture

## HarmonizeAMR and HarmonizeAMR-wf

**HarmonizeAMR-wf**, started with `run_harmonize_amr`, is an assembly-to-results workflow that automates the complete AMR analysis. Starting from assembled genomes, it runs the configured AMR detection tools, standardizes their outputs, and then passes the normalized results to **HarmonizeAMR**, the core integration software. HarmonizeAMR combines predictions from different AMR detection tools and databases when they refer to the same genomic locus or sequence variant.

!!! note
    The core **HarmonizeAMR** script can be used independently of HarmonizeAMR-wf to integrate results from supported AMR detection tools. However, native tool outputs must first be converted into the standardized HarmonizeAMR input formats using `normalize_hits.py` and, for mutation-related evidence, `normalize_variants.py`. HarmonizeAMR-wf automates these preprocessing steps before running the integration.

## Software modules

| Module | Main responsibility |
|---|---|
| `prepare_assembly.py` | Standardizes FASTA identifiers while preserving sequence coordinates. |
| `concatenate_raw_callsets.py` | Combines native result tables across samples without biological integration. |
| `normalize_hits.py` | Converts outputs from different AMR detection tools into a common interval-based format while preserving source information. |
| `normalize_variants.py` | Standardizes resistance-associated sequence variants and PointFinder/CARD interpretation rules. |
| `validate_callsets.py` | Checks interval tables, sample names, contigs, coordinates, and assembly bounds. |
| `validate_variant_callsets.py` | Checks variant records, identifiers, sample/source consistency, and coordinate syntax. |
| **`harmonize_amr.py`** | **Core integration step.** Groups compatible overlapping AMR predictions into integrated genomic loci, combines equivalent sequence variants, preserves source evidence, and summarizes annotation agreement and source support. It produces the main TSV results used for interpretation. |
| `harmonize_amr_excel.py` | Creates the optional formatted Excel workbook. |
| `harmonize_amr_figures.py` | Generates optional AMR profile, antimicrobial-class, and source-support figures. |
| `collect_versions.py` | Records software and database versions for reproducibility. |
| `render_report.py` | Builds the final HTML report from completed HarmonizeAMR outputs. |

## Workflow map

`run_harmonize_amr` starts from one assembly per sample. The selected AMR detection tools all analyze the same prepared assembly, and their results are converted to one record format. Genes and other intervals are then integrated as genomic loci, and mutations as sequence variants. Both end in the same result tables and report.

[![HarmonizeAMR workflow from assemblies through the AMR detection tools and normalization to integrated loci, variants and the report](../assets/figures/harmonizeamr-workflow.svg)](../assets/figures/harmonizeamr-workflow.svg "Open figure at full size"){ .manual-figure target="_blank" rel="noopener" }

The map was drawn with [SlitherFlow](https://github.com/mikemartinez99/slitherFlow). The preparation of the databases is shown under [Database setup](databases.md#update-steps).

## Rule graph

The rule graph shows each Snakemake rule and the rules it depends on. Select the figure to open the interactive version, where you can hover over a rule to highlight its dependencies and select it to read its purpose.

[![Snakemake rule graph of the analysis workflow](../assets/figures/harmonizeamr-workflow-dag.svg)](../assets/figures/harmonizeamr-workflow-dag-interactive.svg "Explore the interactive rule graph"){ .manual-figure target="_blank" rel="noopener" }

The example uses the four tools that are enabled by default and a sample with a species, so PointFinder is included. The graph was drawn with [SnakeVision](https://github.com/OpenOmics/snakevision).

Rules that do the same job for different tools share a prefix:

| Rules | Purpose |
|---|---|
| `prepare_assembly` | Standardizes the FASTA identifiers of each assembly. |
| `setup_*`, `init_card_rgi`, `abricate_manifest` | Prepare the databases if they are missing. |
| `run_*`, `amrfinderplus_prodigal` | Run each AMR detection tool on each assembly. |
| `raw_callset_*` | Join the original results of all samples, one table per source. |
| `normalize_*` | Convert the results of each sample to the shared record format. |
| `detail_summary_*` | Join the normalized results of all samples, one table per source. |
| `organize_locus_callsets` | Selects the gene and interval records for locus integration. |
| `normalize_variant_callsets` | Selects the mutations and PointFinder rules for variant integration. |
| `harmonize_amr` | Integrates loci and variants and writes the results. |
| `collect_versions`, `render_harmonize_report` | Record the versions and create the HTML report. |
