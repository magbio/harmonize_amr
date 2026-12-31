# Integration methods

## Workflow overview

The figure summarizes the complete analysis: HarmonizeAMR-wf runs and standardizes the AMR detection tools, while the HarmonizeAMR core separately integrates genomic loci and resistance-associated variants before producing source-support summaries and AMR profiles.

![HarmonizeAMR workflow](../images/workflow.jpg)

The [workflow map](../getting-started/overview.md#workflow-map) and the [rule graph](../getting-started/overview.md#rule-graph) show the individual steps.

## 1. Use one coordinate system

All enabled AMR detection tools analyze the same prepared genome assembly. This is important because HarmonizeAMR uses genomic coordinates to determine whether predictions from different tools refer to the same locus.

Assembly preparation standardizes FASTA identifiers and sequence formatting while preserving sequence length and coordinates. Original FASTA headers are retained for traceability.

## 2. Standardize tool outputs

AMRFinderPlus, CARD/RGI, ResFinder/PointFinder, ABRicate, and other sources report their results in different formats.

`normalize_hits.py` converts gene and locus predictions into a common structure containing information such as:

* sample and contig,
* genomic start and end,
* strand,
* AMR determinant and annotation,
* source tool/database,
* identity and coverage where available.

This step **standardizes the results but does not yet combine predictions into loci**.

Mutation-related records are identified so that they can be processed separately by the variant-integration branch.

## 3. Remove duplicate records

Repeated copies of the same prediction from the same source are removed before integration.

Predictions from different AMR tools or databases are **not** treated as duplicates. They are separate analytical evidence, but are not statistically independent measurements because databases and methods can overlap.

Resistance-associated variants are deduplicated separately during variant normalization.

## 4. Integrate overlapping loci

HarmonizeAMR compares predictions within the same **sample, contig, and feature type**.

For two genomic intervals, reciprocal overlap is calculated as:

```text
reciprocal overlap =
minimum(
    shared length / length of prediction A,
    shared length / length of prediction B
)
```

The default threshold is:

```text
70% reciprocal overlap
```

This means that at least 70% of **both predictions** must overlap before they can be considered compatible.

HarmonizeAMR then applies **complete-linkage clustering**. Every prediction within an integrated locus must be compatible with every other prediction in that locus.

For example:

```text
A overlaps B sufficiently
B overlaps C sufficiently
A does NOT overlap C sufficiently
```

A, B, and C will **not** all be merged into one locus.

This prevents a chain of partly overlapping predictions from incorrectly joining distinct neighboring regions.

Predictions on opposite known strands are kept separate unless strand comparison is explicitly disabled.

!!! important
    Locus integration is based primarily on genomic position. Matching gene names alone do not cause two predictions to be merged.

## 5. Select an annotation and assess agreement

After predictions are grouped into a locus, HarmonizeAMR retains **all contributing source annotations** but selects one annotation as the representative label used in summary outputs.

By default, interval annotations are prioritized as:

```text
AMRFinderPlus
> CARD-RGI
> ResFinder
> ABRicate-NCBI
> ABRicate-CARD
> ABRicate-RESFINDER
> ABRicate-ARGANNOT
> ABRicate-MEGARES
```

Within the same priority level, higher coverage is preferred, then higher sequence identity.

The representative annotation is used for display and reporting; it does **not** determine which predictions belong to the locus.

HarmonizeAMR also compares the annotations reported by the contributing sources. The main agreement categories are:

| Category                         | Meaning                                                                    |
| -------------------------------- | -------------------------------------------------------------------------- |
| `Not assessable - single source` | Only one source supports the locus                                         |
| `Consistent determinant annotation` | Sources report the same normalized AMR determinant |
| `Consistent class annotation` | Determinant names differ, but the sources agree on the antimicrobial class |
| `Variable annotation` | Determinant names differ and the sources report different antimicrobial classes |
| `Insufficient annotation` | Determinant names differ and there is not enough class information to compare |

Gene-family information can also be retained in the results, but family-level agreement is not used as a separate agreement category in the current implementation.

HarmonizeAMR applies only limited name normalization and does **not** systematically remap all annotations to CARD/ARO. Original source annotations remain available for review.

## 6. Integrate variants

Resistance-associated mutations are handled separately from gene-presence predictions because they represent a different biological unit.

HarmonizeAMR can normalize supported:

* amino-acid substitutions,
* nucleotide substitutions,
* nonsense mutations,
* insertions,
* deletions,
* frameshifts,
* rRNA variants,
* promoter variants.

Equivalent variants reported by different sources are first matched according to their biological description, including the target gene/region, event type, position, and reference/alternative states where available.

When genomic target intervals are available, HarmonizeAMR also distinguishes separate occurrences of the same mutation in different genomic copies.

The variant branch uses its own grouping logic and is **independent of the 70% interval-overlap threshold** used for gene/locus integration.

In `harmonize_variants.py`, resolved occurrences require the same contig and at least **50% reciprocal overlap of the reported target intervals**. This is an overlap fraction, not a ±50 bp distance rule. It is applied only after biological variant identity matches. `--overlap-cutoff` does not control this separate occurrence threshold.

Variant representatives use a separate default source order:

```text
AMRFinderPlus > PointFinder > CARD-RGI
```

## 7. Evaluate PointFinder rules

Some resistance phenotypes depend on a **combination of mutations** rather than on a single variant.

HarmonizeAMR therefore reads PointFinder interpretation rules and evaluates them against the integrated mutation set.

For example, a rule may require:

```text
mutation A AND mutation B
```

or:

```text
mutation A OR mutation C
```

This allows PointFinder knowledge about mutation combinations to be applied after equivalent variants from different AMR tools have been integrated.

A mutation detected by another source may therefore satisfy a PointFinder rule. This transfers the **interpretation rule**, but does not mean PointFinder itself detected that mutation.

## 8. Build profiles and source summaries

After locus and variant integration, HarmonizeAMR summarizes the AMR content across the analyzed dataset.

AMR profiles are based on the **presence or absence of integrated determinant labels and resistance-associated variants** in each sample.

Multiple copies of the same displayed determinant contribute only one profile feature.

Profile identifiers such as:

```text
P01
P02
P03
```

are generated for the current analysis. They are **not sequence types, phylogenetic clusters, or universally stable AMR types**.

HarmonizeAMR also summarizes which AMR tools and databases support each integrated result and provides source-comparison tables.

These comparisons describe agreement between analytical sources and should not be interpreted as independent experimental validation.
