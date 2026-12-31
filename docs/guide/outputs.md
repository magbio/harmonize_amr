# Output files

## Run directory

When HarmonizeAMR-wf is used, the directory specified with `-o` contains the complete workflow run, including persistent intermediate tables, logs and final outputs. Validation reports are generated separately, as described under [Validate a completed run](#validate-a-completed-run).

```text
raw/                    native caller outputs
normalized/             standardized persistent evidence
validation/             optional, separately generated checks
harmonizeamr_results/   final HarmonizeAMR products
logs/                   execution logs and header maps
versions/               software/database provenance
tmp/                    disposable workflow intermediates
```

| Processing step             | File or directory                                                                                      | Values                                                                            |
| --------------------------- | ------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------- |
| Run configuration           | `workflow_config/`                                                                                     | Sample information, effective workflow settings, and the Snakemake command used for the run |
| Prepared assemblies         | `tmp/assemblies/<sample>.fasta`                                                                        | Temporary standardized assemblies; removed after successful completion                                     |
| FASTA header mapping        | `logs/header_maps/<sample>.header_map.tsv`                                                             | Links standardized contig IDs to the original FASTA headers                                 |
| **Native AMR results**          | `raw/amrfinderplus/`, `raw/card_rgi/`, `raw/resfinder/`, `raw/abricate/`, optional `raw/custom_blast/` | Original output from each AMR detection tool/database                                       |
| Standardized AMR results    | `normalized/`                                                                                          | Results converted into the common HarmonizeAMR input formats                                |
| Standardized locus inputs   | `normalized/callsets/loci/`                                                                            | Gene and other interval-based predictions used for locus integration                        |
| Standardized variant inputs | `normalized/callsets/variants/`                                                                        | Resistance-associated sequence variants used for variant integration                        |
| PointFinder rules           | `normalized/variant_rules/pointfinder.tsv`                                                             | Species-specific mutation interpretation rules                                              |
| Logs                        | `logs/`                                                                                                | Messages from AMR detection, normalization, validation, and integration steps               |

The native results in `raw/` are especially useful when a result requires closer inspection, for example to review the original alignment, allele name, or phenotype annotation reported by an AMR tool.

## 1. Integrated results

The main integrated HarmonizeAMR results are collected under `harmonizeamr_results/`. When `harmonize_amr.py` is run directly, the integrated files are written to the directory specified with `--output-dir`.

```text
harmonizeamr_results/
├── integrated_loci.tsv
├── integrated_variants.tsv
├── amr_profiles.tsv
├── harmonize_amr_results.xlsx
├── harmonize_amr_report.html
├── evidence/
│   ├── locus_evidence.tsv
│   ├── variant_evidence.tsv
│   ├── duplicated_hits.tsv
│   └── database_support.tsv
└── figures/
    ├── amr_profile_overview.*
    ├── database_support_patterns.*
    └── amr_by_antibiotic_class.pdf
```

| Output                                               | Main use                                                                  |
| ---------------------------------------------------- | ------------------------------------------------------------------------- |
| `harmonizeamr_results/integrated_loci.tsv`           | Final integrated gene/locus results; one row per integrated genomic locus: Summarizes predictions from different sources that HarmonizeAMR considers to represent the same genomic region |
| `harmonizeamr_results/integrated_variants.tsv`       | Final integrated resistance-associated variant results: Summarizes equivalent resistance-associated sequence variants across sources                  |
| `harmonizeamr_results/evidence/locus_evidence.tsv`   | Individual source predictions contributing to each integrated locus       |
| `harmonizeamr_results/evidence/variant_evidence.tsv` | Individual source observations contributing to integrated variants        |
| `harmonizeamr_results/evidence/duplicated_hits.tsv`  | Repeated interval records removed before integration                      |
| `harmonizeamr_results/evidence/database_support.tsv` | Source-support patterns and comparisons between AMR sources               |
| `harmonizeamr_results/amr_profiles.tsv`              | AMR profiles observed across the analyzed dataset                         |
| `harmonizeamr_results/harmonize_amr_results.xlsx`    | Filterable Excel summary of the integrated results                        |
| `harmonizeamr_results/figures/`                      | AMR profile, antimicrobial-class, and source-support figures              |
| `harmonizeamr_results/harmonize_amr_report.html`     | Main HTML overview of the analysis                                        |

### Where to start

For most analyses, start with:

1. **`harmonize_amr_report.html`** for an overview of the dataset.
2. **`harmonize_amr_results.xlsx`** for filtering and manual exploration.
    - The **Integrated Loci** sheet for complete locus-level results.
    - The **Integrated Variants** sheet for complete mutation/variant results.
    - The corresponding **evidence** sheets when you need to see exactly which AMR tools or databases support a result.

### Example figures

The source-support plot shows which combinations of tools and databases support the integrated determinants. The bar above each pattern gives the number of determinants with that pattern.

![AMR source support patterns](../images/database_support_patterns.webp)

The profile overview combines determinant prevalence, source support, and the AMR profiles observed across samples.

![Integrated AMR profile overview](../images/amr_profile_overview.webp)

## 2. Native tool results

Original outputs from each AMR detection tool/database are saved under `raw/<caller>/`.

```text
raw/
├── abricate
├── amrfinderplus
├── card_rgi
├── resfinder
└── custom_blast            # when enabled
```

In addition, the workflow creates concatenations under `raw/callsets/`.

```text
raw/callsets/
├── abricate_<database>.tsv
├── amrfinderplus.tsv
├── card_rgi.tsv
├── pointfinder.tsv
├── resfinder.tsv
└── custom_blast.tsv        # when enabled
```

## 3. Normalized results

Normalized data are divided according to biological evidence types and organized as follows:

```text
normalized/callsets/
├── loci/
│   ├── amrfinderplus.tsv
│   ├── card_rgi.tsv
│   ├── resfinder.tsv
│   ├── abricate_<database>.tsv
│   └── custom_blast.tsv    # when enabled
└── variants/
    ├── amrfinderplus.tsv
    ├── card_rgi.tsv
    └── pointfinder.tsv
```

`loci/` contains interval-based gene/determinant evidence only. `variants/` contains resistance-associated variants.

### PointFinder rules

PointFinder genotype-to-phenotype rules are normalized separately from observed variant calls because they are database knowledge, not sample detections. The persistent rule table is:

```text
normalized/variant_rules/pointfinder.tsv
```

Rules remain sample/species scoped in mixed-species runs. `phenotypes.txt` is preferred when available and `resistens-overview.txt` is used only as a legacy fallback. Structured `Required mutation` logic is evaluated after cross-caller variant integration. Free-text notes are retained but are not converted automatically into formal Boolean requirements.

## Field descriptions

Every column of these tables is described in the [field dictionary](interpretation.md#field-dictionary).

## Validate a completed run

The validation script checks the normalized tables of an existing run without running the AMR tools again. It is useful when a source is unexpectedly absent or when genomic coordinates appear inconsistent. From a cloned repository, with the HarmonizeAMR environment active:

```bash
python workflow/scripts/validate_workflow.py --results-dir /path/to/results
```

The reports are written to `validation/` inside the results directory: `callset_validation.tsv` for loci and `variant_callset_validation.tsv` for variants. Use `--output-dir` to write them elsewhere.
