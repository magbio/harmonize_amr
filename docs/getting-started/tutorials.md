# Tutorials

## Choose a route

HarmonizeAMR can be used in two main ways:

| Route                                | Command entry                     | Starting point                    | When to use it                                                                                             |
| ------------------------------------ | --------------------------------- | --------------------------------- | ---------------------------------------------------------------------------------------------------------- |
| **1. HarmonizeAMR-wf (recommended)** | `run_harmonize_amr` | Assembled genomes                 | Run the complete analysis from genome assemblies to integrated AMR results and reports                     |
| **2. HarmonizeAMR core** | `harmonize_amr` | Existing AMR-tool results         | Standardize existing results and perform the integration without rerunning the AMR searches                |

!!! important
    For a first analysis, start with [Installation](installation.md), [Database setup](databases.md), and [Inputs and species selection](inputs.md).

## 1. Start from genome assemblies

This is the **recommended route** when starting from assembled genomes.

HarmonizeAMR-wf performs the complete analysis:

1. prepares the genome assemblies,
2. runs the selected AMR detection tools,
3. standardizes their outputs,
4. runs HarmonizeAMR to integrate predictions representing the same genomic loci or resistance-associated mutations, and
5. generates the final tables, figures, Excel workbook, and HTML report.

For large datasets or datasets containing several species, a [sample metadata table](inputs.md) is recommended.

```bash
run_harmonize_amr \
  -i /data/samples.tsv \
  -o /data/dataset_run \
  --database-dir /data/amr-databases \
  --conda-prefix /data/conda-envs \
  --tools amrfinderplus,card_rgi,resfinder,abricate \
  --abricate-databases ncbi,card,resfinder,argannot,megares \
  --overlap-cutoff 0.70 \
  -t 16
```

This example runs AMRFinderPlus, CARD/RGI, ResFinder/PointFinder, and ABRicate against the selected databases.

HarmonizeAMR then compares their predictions and determines which results refer to the same genomic locus or resistance-associated mutation.

`--overlap-cutoff 0.70` sets the default **70% reciprocal-overlap threshold** used when grouping compatible gene/locus predictions.

!!! note
    `--conda-prefix` specifies where the reusable Snakemake Conda environments are stored. If omitted, HarmonizeAMR-wf uses `$HOME/.harmonize-amr/conda`.

If an AMR detection tool is not selected, its results will not contribute to the final integration. A source may also be absent from the final results simply because it did not detect any retained AMR determinants.

## 2. Start from existing AMR results

The native AMR-tool outputs must first be converted into the standardized formats expected by HarmonizeAMR. Run the `python workflow/scripts/...` commands below from a [cloned repository](installation.md).

All results for a sample must refer to the **same genome assembly**, because genomic coordinates are used to determine whether predictions describe the same locus.

### 2.1 Standardize genes and loci

Different AMR tools use different columns, terminology, and output formats. `normalize_hits.py` converts these results into a common format while retaining the original source information.

```bash
mkdir -p normalized integrated

python workflow/scripts/normalize_hits.py \
  --format amrfinder \
  --sample isolate_01 \
  --input native/amrfinder.tsv \
  --output normalized/amrfinder.tsv

python workflow/scripts/normalize_hits.py \
  --format rgi \
  --sample isolate_01 \
  --input native/rgi.txt \
  --output normalized/card_rgi.tsv \
  --card-json /data/amr-databases/card_rgi/localDB/card.json \
  --no-fix-card-contig-suffix

python workflow/scripts/normalize_hits.py \
  --format resfinder \
  --sample isolate_01 \
  --input native/ResFinder_results_tab.txt \
  --output normalized/resfinder.tsv \
  --resfinder-json native/isolate_01.json

python workflow/scripts/normalize_hits.py \
  --format abricate \
  --sample isolate_01 \
  --input native/abricate_ncbi.tsv \
  --output normalized/abricate_ncbi.tsv
```

At this stage, the different predictions have been standardized, but they have **not yet been grouped into integrated loci**.

### 2.2 Standardize mutations

Resistance-associated mutations are handled separately from gene-presence predictions.

If mutation evidence is available, run:

```bash
python workflow/scripts/normalize_variants.py \
  --callset normalized/amrfinder.tsv normalized/card_rgi.tsv normalized/resfinder.tsv \
  --pointfinder-json isolate_01=native/isolate_01.json \
  --sample-species 'isolate_01=Escherichia coli' \
  --amrfinder-species isolate_01=Escherichia \
  --pointfinder-db-root /data/amr-databases/resfinder_db/pointfinder_db \
  --card-json /data/amr-databases/card_rgi/localDB/card.json \
  --output-source-dir normalized/variants \
  --output-variants normalized/combined_variants.tsv \
  --output-rules normalized/pointfinder_rules.tsv
```

This step places mutation evidence from different sources into a common representation so that equivalent resistance-associated variants can be compared.

### 2.3 Run the integration

After standardization, run the main integration:

```bash
harmonize_amr \
  --input normalized/amrfinder.tsv \
          normalized/card_rgi.tsv \
          normalized/resfinder.tsv \
          normalized/abricate_ncbi.tsv \
  --variants normalized/combined_variants.tsv \
  --variant-rules normalized/pointfinder_rules.tsv \
  --expected-sample isolate_01 \
  --output-dir integrated
```

HarmonizeAMR will:

* group compatible predictions that represent the same genomic locus,
* retain the annotation and evidence from each contributing AMR source,
* summarize their agreement or disagreement, and
* separately combine equivalent resistance-associated variants.

!!! important
    If mutation evidence is available, include the normalized variant files. Gene/locus predictions and resistance-associated mutations are intentionally integrated separately.

Keep database-version information together with the analysis results for reproducibility.

## 3. Reuse a completed run

A completed HarmonizeAMR-wf run stores the standardized AMR results. These can be reused without repeating the original AMR searches.

This is useful when you want to test different integration settings, add another source of AMR evidence, or change which annotation is displayed in summary outputs.

### 3.1 Change the overlap threshold

You can rerun HarmonizeAMR using the standardized results from a completed workflow. The workflow keeps one variant table per source, so join them into a single table first:

```bash
mkdir -p reanalysis

# Keep the header of the first table only
awk 'FNR==1 && NR!=1 {next} 1' \
  /data/completed_run/normalized/callsets/variants/*.tsv \
  > reanalysis/combined_variants.tsv

harmonize_amr \
  --input /data/completed_run/normalized/callsets/loci/*.tsv \
  --variants reanalysis/combined_variants.tsv \
  --variant-rules /data/completed_run/normalized/variant_rules/pointfinder.tsv \
  --expected-sample isolate_01 \
  --expected-sample isolate_02 \
  --overlap-cutoff 0.70 \
  --output-dir reanalysis/integrated
```

Include all samples belonging to the dataset using `--expected-sample`.

If no resistance-associated variants or PointFinder rules were generated, omit the corresponding options.

To examine how the overlap threshold affects locus grouping, the same standardized results can be analyzed separately with, for example:

```text
0.60
0.70
0.80
```

A lower or higher threshold may change which overlapping predictions are considered part of the same genomic locus.

### 3.2 Add another AMR source

Results from another AMR detection tool or database can be added as an additional source of evidence.

The external results must first follow the [HarmonizeAMR normalized input format](../guide/interpretation.md#normalized-loci-table).

If the table already follows this format:

```bash
python workflow/scripts/normalize_hits.py \
  --format normalized \
  --input external_hits.tsv \
  --output external_normalized.tsv
```

It can then be included in a workflow analysis:

```bash
run_harmonize_amr \
  -i /data/samples.tsv \
  -o /data/extended_run \
  --database-dir /data/amr-databases \
  --extra-callset external_normalized.tsv \
  --extra-provenance external_versions.txt
```

The external results must refer to the **same genome assembly** used by the other AMR detection tools. Matching gene names alone are not sufficient to determine that two predictions describe the same locus.

Give each additional tool/database combination a distinct `source` label so that its contribution remains traceable.

!!! note
    Resistance-associated mutations require the [variant-specific HarmonizeAMR format](../guide/interpretation.md#normalized-variants-table). A gene/locus table cannot be used directly as mutation evidence.

The optional custom BLAST route can also be used to add evidence from a user-supplied nucleotide reference database.

### 3.3 Change the preferred annotation

When several AMR tools identify the same genomic locus, HarmonizeAMR retains **all contributing annotations**. One annotation is nevertheless selected as the representative label used in summary tables and AMR profiles.

The preferred source order can be changed:

```bash
harmonize_amr \
  --input /data/completed_run/normalized/callsets/loci/*.tsv \
  --source-priority CARD-RGI,AMRFinderPlus,ResFinder \
  --output-dir alternative_display
```

In this example, CARD/RGI annotations are preferred first, followed by AMRFinderPlus and ResFinder.

!!! important
    `--source-priority` changes **which annotation is displayed as representative**. It does not change which predictions are grouped into the same genomic locus.

Because the representative annotation is also used in AMR profiles, changing the priority can change the names displayed in summary outputs.

Resistance-associated variants use a separate option:

```text
--variant-source-priority
```
