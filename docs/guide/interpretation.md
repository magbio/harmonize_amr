# Data interpretation

!!! tip "Interpretation principle"
    HarmonizeAMR reports **what was detected, where it was detected, which sources support it, and how those sources agree**. Resistance should still be interpreted in the context of the organism, the underlying mechanism, gene or variant integrity, and available phenotypic susceptibility data.

## Where to start

For routine review:

| Output                    | Recommended use                                           |
| ------------------------- | --------------------------------------------------------- |
| **HTML report**           | Quick overview of the dataset                             |
| **Excel workbook**        | Filtering and manual exploration                          |
| `integrated_loci.tsv`     | Complete integrated gene/locus results                    |
| `integrated_variants.tsv` | Complete integrated resistance-associated variant results |
| Evidence tables           | Detailed inspection of the individual source predictions  |

The integrated tables and their evidence tables should be used when detailed biological interpretation is required.

## Key terms

HarmonizeAMR summarizes AMR evidence at two main levels: **integrated genomic loci** and **resistance-associated variants**. For each result, it records which AMR tools or databases contributed evidence, which annotation is used for display, and whether the contributing sources agree or disagree.

| Term                              | Meaning in HarmonizeAMR                                       |
| --------------------------------- | ------------------------------------------------------------- |
| **Prediction / hit**              | One AMR result reported by a tool or database                 |
| **Source**                        | The AMR tool/database that produced the result                |
| **Integrated locus**              | Predictions / hits considered to represent the same genomic region   |
| **Determinant**                   | A reported AMR-associated gene, feature, or sequence variant  |
| **Resistance-associated variant** | A specific sequence change associated with AMR                |
| **Representative annotation**     | The source annotation selected for display in summaries       |
| **Source support**                | The AMR sources contributing evidence to an integrated result |
| **Annotation agreement**          | How well the annotations from different sources agree         |
| **AMR profile**                   | The set of displayed AMR features detected in a sample        |

## Integrated loci

### Read a locus

`integrated_loci.tsv` contains the final locus-level results.

For a locus of interest, interpret the following together:

* `representative_determinant`
* `reported_determinants`
* source support
* `annotation_status`

The corresponding records in `evidence/locus_evidence.tsv` show the individual predictions that were grouped into that locus.

When the exact allele, truncation, gene integrity, or biological function is important, also examine the source-specific identity, coverage, genomic boundaries, descriptions, and native AMR-tool results.

The representative determinant is selected for reporting according to the configured source priority and available quantitative evidence. It is **not** a consensus sequence, majority vote, or experimentally validated annotation.

!!! note
    `feature_type=acquired_gene` is the HarmonizeAMR category used for interval-based gene predictions. It does **not** demonstrate that the gene was recently acquired, plasmid-borne, mobile, or horizontally transferred. Intrinsic chromosomal determinants, regulators, and efflux-related genes may also appear in this category.

### Annotation agreement

When several AMR sources contribute to the same locus, HarmonizeAMR compares their annotations.

| `annotation_status`              | Interpretation                                                                   |
| -------------------------------- | -------------------------------------------------------------------------------- |
| `Not assessable - single source` | Only one source supports the locus, so cross-source agreement cannot be assessed |
| `Consistent determinant annotation` | Multiple sources report the same normalized determinant |
| `Consistent class annotation` | Determinant names differ, but the antimicrobial-class annotations agree |
| `Variable annotation` | Determinant names differ and the sources report different antimicrobial classes |
| `Insufficient annotation` | Determinant names differ and there is not enough comparable class information to assess agreement |

`Variable annotation` does **not** necessarily mean that the locus itself is incorrect. Different databases may describe the same genomic region using different gene names, allele names, or resistance classifications.

Similarly, `Consistent determinant annotation` indicates agreement of the reported determinant names under the implemented normalization rules.

### Family and class information

HarmonizeAMR retains family and antimicrobial-class information to make results easier to interpret.

Different AMR databases may describe resistance at different levels. For example:

```text
doxycycline
```

and

```text
tetracycline
```

may refer to a specific drug and a broader antimicrobial class.

Integrated TSVs and evidence tables retain class text from the normalized sources. Simplified drug/class mappings are used separately for figure/profile presentation. These display transformations are not written back into the biological evidence tables.

The representative class shown in summary tables comes from the **representative source**. It is not automatically the union of all classes reported by every source.

The agreement check uses internal comparison keys, which differ from both retained source text and figure display categories. Inspect `normalized_class_key` in locus evidence when investigating class-level agreement.

When the source-specific interpretation matters, inspect:

```text
reported_classes
```

or the corresponding evidence table.

## Resistance-associated variants

Resistance-associated variants are handled separately from gene-presence predictions.

Supported variant types include:

* amino-acid substitutions,
* nucleotide substitutions,
* nonsense mutations,
* insertions,
* deletions,
* frameshifts,
* promoter variants,
* rRNA variants.

Equivalent variants reported by different sources can be combined into one integrated result. As for loci, `annotation_status` summarizes how well the sources agree.

| `annotation_status` | Interpretation |
| --- | --- |
| `Not assessable - single source` | The variant is supported by one source |
| `Consistent variant annotation` | Multiple sources report the same normalized variant |
| `Consistent class annotation` | The normalized variant labels differ, but the antimicrobial-class annotations agree |
| `Variable annotation` | The normalized variant labels differ and the sources report different antimicrobial classes |
| `Insufficient annotation` | The normalized variant labels differ and there is not enough class information to compare |

This status does not describe whether the sources located the variant in the same genomic copy. That is recorded separately in [`occurrence_assignment`](#assignment-to-genomic-occurrences).

`Consistent variant annotation` indicates agreement of the normalized variant representation. It does not necessarily mean that every source used the same reference accession, codon representation, or underlying nucleotide description.

For detailed interpretation, consider the gene or target region, coordinate system, position, reference and alternative states, and the original source notation.

### Variants in several gene copies

The same biological variant may occur in more than one genomic copy of a gene or target region.

When sufficient genomic information is available, HarmonizeAMR attempts to keep these occurrences separate.

If the available evidence cannot be assigned reliably to one copy, the occurrence may remain unresolved or ambiguous rather than being assigned automatically.

Current variant support summaries can use sources from the whole biological group. Do not assume every listed source detected every genomic copy. Review occurrence assignments and source intervals.

### Assignment to genomic occurrences

When the same gene or target region occurs more than once in a genome, HarmonizeAMR records how confidently each source observation could be linked to a specific occurrence.

| `occurrence_assignment`               | Interpretation                                                                                                            |
| ------------------------------------- | ------------------------------------------------------------------------------------------------------------------------- |
| `exact_occurrence`                    | The variant could be linked to a specific genomic occurrence using the reported contig and target interval                |
| `consequence_level_single_occurrence` | Exact location information was incomplete, but only one compatible occurrence was available                               |
| `ambiguous_multi_locus`               | More than one compatible genomic occurrence was present, so the variant could not be assigned confidently to one location |
| `unresolved_occurrence`               | No specific genomic occurrence could be resolved from the available information                                           |

!!! note
    `exact_occurrence` means that the evidence could be assigned to a particular genomic occurrence. It does not mean that all AMR tools reported exactly the same genomic boundaries.

### Mutation combinations

Some resistance phenotypes depend on **combinations of mutations** rather than a single sequence change.

HarmonizeAMR can evaluate PointFinder rules against the integrated variants detected in a sample.

For example:

```text
mutation A AND mutation B
```

or:

```text
mutation A OR mutation C
```

| `combination_status` | Interpretation                                                                             |
| -------------------- | ------------------------------------------------------------------------------------------ |
| `Satisfied`          | The required mutation combination was detected                                             |
| `Incomplete`         | Some relevant mutations were detected, but the complete required combination was not found |
| `Context unresolved` | The database describes an additional condition that could not be evaluated automatically   |
| Blank                | No applicable combination status was assigned                                              |

A satisfied rule means that the required mutations were found among the integrated observations. It does **not** prove that they occur in the same physical gene copy, and it should not be interpreted as a clinical susceptibility result.

An incomplete rule means that the required combination was not established from the available evidence; it does not prove that a missing mutation is biologically absent.

Summary precedence is `Satisfied`, then `Incomplete`, then `Context unresolved`. Lower-priority context can therefore be hidden by a satisfied rule. Source-reported phenotype text can remain even when a related combination is incomplete; it must not be interpreted as a confirmed resistance phenotype.

## Identity, coverage and overlap

Identity, coverage, and genomic overlap describe different properties of an AMR prediction.

| Measure                  | Meaning                                                                                    |
| ------------------------ | ------------------------------------------------------------------------------------------ |
| **Identity**             | Sequence similarity between the detected sequence and the reference used by the AMR source |
| **Coverage**             | Proportion of the reference represented by the detected alignment                          |
| **Reciprocal overlap**   | How much two genomic predictions overlap each other                                        |
| **Source support count** | Number of AMR source labels contributing evidence                                          |

These measures should not be interpreted interchangeably.

For example, two tools can identify nearly the same genomic region while reporting slightly different gene annotations. HarmonizeAMR may integrate them into one locus because their coordinates agree, while still reporting annotation disagreement.

Reciprocal overlap is used to determine whether predictions refer to the same genomic region. It does **not** measure sequence identity or the probability that a resistance phenotype is present.

When exact allele identity or gene integrity is important, review the original AMR-tool alignment or native output.

## Profiles and figures

HarmonizeAMR profiles summarize the **presence or absence of displayed AMR determinants and resistance-associated variants across the dataset**.

Profile identifiers such as:

```text
P01
P02
P03
```

are generated for the current analysis.

They are **not**:

* sequence types,
* phylogenetic clusters,
* transmission groups,
* antibiograms,
* or measures of resistance severity.

Two samples with the same AMR profile may still differ in gene copy number, allele sequence, genomic context, or phenotypic susceptibility.

### Antimicrobial-class figures

A determinant can be associated with more than one antimicrobial class. Class totals should therefore not automatically be added together as counts of independent AMR determinants.

Figures are intended as dataset-level summaries. For interpretation of an individual gene, locus, or mutation, return to the integrated tables and supporting evidence.

## Field dictionary

The tables below describe every column HarmonizeAMR writes, starting with the integrated results, followed by the evidence tables, the normalized inputs and the native tool fields. Use the table of contents to jump to a table.

### Missing values

Blank cells usually mean that a value was **not available, not applicable, or not reported by that source**. They should not automatically be interpreted as zero.

Common examples include:

* missing sequence coverage,
* unavailable gene family or antimicrobial-class annotations,
* unresolved strand information,
* missing genomic occurrence information for a variant.

An explicit `0` should be interpreted as a recorded numerical value, whereas a blank field indicates missing or unavailable information.

Several fields may contain more than one value because HarmonizeAMR retains information from multiple sources. When detailed interpretation is required, use the evidence tables to recover the original source-specific information.

### Integrated loci table

**File:** `harmonizeamr_results/integrated_loci.tsv`

Exactly 18 columns; one row per interval locus. Start, end and strand are representative reporting values.

| Field | Definition and values |
|---|---|
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `locus_id` | Sample-specific integrated interval ID: `AMR-<sample>-<five-digit number>`. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `start` | Positive one-based inclusive genomic start; the smaller endpoint. |
| `end` | Positive one-based inclusive genomic end; the larger endpoint. |
| `strand` | `+` forward, `-` reverse, `.` unknown after core normalization. Native/PointFinder-normalized evidence can be blank. |
| `feature_type` | Interval-presence category normally `acquired_gene`; adapter-recognized `protein_domain` and other normalized external types remain separate. Variant routing uses `variant`; legacy `point_mutation` and `mutation_set` inputs are also excluded from interval clustering. |
| `representative_source` | Source chosen by the configured priority and tie-breaks. Its selection is a reporting decision. |
| `representative_determinant` | Chosen source determinant label. The displayed name need not be shared literally by all sources. |
| `representative_class` | Unmodified class text from the representative normalized source; may be blank. |
| `annotation_status` | One of the five [interval annotation statuses](#annotation-agreement); not a biological confidence score. |
| `reported_determinants` | Unique source determinant labels, separated by semicolons. |
| `reported_classes` | Class labels grouped as `Source: classes // Source: classes`, preserving normalized source terminology. Raw text remains in locus evidence. |
| `supporting_source_count` | Number of distinct source labels contributing to this interval locus, not the number of evidence rows. |
| `supporting_sources` | Contributing source labels. Most tables use semicolons; source-pattern rows use vertical bars. Variant rows currently use biological-group sources. |
| `minimum_pairwise_reciprocal_overlap` | Smallest pairwise overlap fraction in an interval cluster (0–1); blank for a single call. |
| `best_identity_percent` | Maximum available identity among the occurrence/locus members. Not necessarily from the representative or the best-coverage call. |
| `best_coverage_percent` | Maximum available standard coverage among members. CARD native length percentages are excluded; can be blank. |

### Integrated variants table

**File:** `harmonizeamr_results/integrated_variants.tsv`

Exactly 22 columns. Here `resistance_class` is the representative-source class text, not the union of all sources. The genomic endpoints describe the target interval.

| Field | Definition and values |
|---|---|
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `variant_id` | Sample-specific integrated variant record ID: `VAR-<sample>-<five-digit number>`. Blank for ambiguous source evidence without one occurrence assignment. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `genomic_start` | Reported target-interval start in assembly coordinates, or blank. A variant target interval may span a whole gene and native orientation can be descending. |
| `genomic_end` | Reported target-interval end in assembly coordinates, or blank. It is not necessarily the last mutated base. |
| `gene` | Variant target-gene label inferred/preserved by the normalizer; used in biological identity. Alias/reference equivalence is limited. |
| `canonical_variant` | Internal normalized variant label, usually gene plus HGVS-like notation. Unsupported complex forms can retain the reported text. |
| `variant_type` | Built-in parsed values: `substitution`, `nonsense`, `deletion`, `insertion`, `frameshift`, `complex_unresolved`. External values are not fully constrained by the validator. |
| `variant_region` | Built-in values: `coding_protein`, `coding_nucleotide`, `rRNA`, `promoter`. Incomplete external inputs can be blank. |
| `representative_source` | Source chosen by the configured priority and tie-breaks. Its selection is a reporting decision. |
| `resistance_class` | Source annotation in normalized evidence; open vocabulary. Integrated/display semantics are explained under [Class interpretation](#family-and-class-information). |
| `resistance_phenotype` | Union of retained source phenotype text, direct rule annotations and satisfied combination annotations. Does not distinguish all origins in the public column. |
| `combination_context` | Readable satisfied combination, otherwise incomplete or unresolved context. Current priority suppresses lower-priority context categories. |
| `combination_status` | Blank, `Satisfied`, `Incomplete`, or `Context unresolved`; see [combination interpretation and precedence](#mutation-combinations). |
| `annotation_status` | `Not assessable - single source`, `Consistent variant annotation`, `Consistent class annotation`, `Variable annotation`, or `Insufficient annotation`; see [variant interpretation](#resistance-associated-variants). |
| `all_reported_variants` | Unique reported variant strings across the biological group, potentially including evidence for different copies. |
| `all_reported_classes` | Source-reported class annotations grouped by evidence/rule source across the biological group; not the detecting-source list. |
| `source_count` | Number of distinct source labels. In integrated variants it currently counts biological-group support; in source patterns it is the pattern size. |
| `supporting_sources` | Contributing source labels. Most tables use semicolons; source-pattern rows use vertical bars. Variant rows currently use biological-group sources. |
| `reference_accessions` | Union of source reference identifiers across the biological group. Sequence accessions and ARO identifiers can coexist. |
| `best_identity_percent` | Maximum available identity among the occurrence/locus members. Not necessarily from the representative or the best-coverage call. |
| `best_coverage_percent` | Maximum available standard coverage among members. CARD native length percentages are excluded; can be blank. |

### AMR profiles table

**File:** `harmonizeamr_results/amr_profiles.tsv`

Exactly five columns. All-negative samples are included when expected sample IDs are supplied.

| Field | Definition and values |
|---|---|
| `profile_id` | Run-specific profile label `P01`, `P02`, etc.; not comparable as an identifier across independent runs. |
| `sample_count` | Number of samples assigned to this binary determinant profile. |
| `samples` | Semicolon-separated profile member sample IDs. |
| `determinant_count` | Number of present displayed determinant features in the profile; repeated copies are counted once. |
| `determinants` | Semicolon-separated displayed labels present in this profile. Feature type participates internally in the grouping. |

### Locus evidence table

**File:** `harmonizeamr_results/evidence/locus_evidence.tsv`

Exactly 26 columns. Join to integrated loci using `locus_id`. Raw source class text remains in `resistance_class`.

| Field | Definition and values |
|---|---|
| `locus_id` | Sample-specific integrated interval ID: `AMR-<sample>-<five-digit number>`. |
| `locus_annotation_status` | Assigned locus annotation status repeated on every supporting evidence row. |
| `locus_representative_determinant` | Representative locus label repeated on supporting evidence rows. |
| `clustering_assessment` | Generated text: `Not applicable (single call)`, `Pairwise overlap passed (...)`, `Complete-linkage passed (...)`, or `Complete-linkage partitioned overlap-connected group (...)`. Parentheses report sizes, overlaps and cutoff. |
| `overlap_to_locus_anchor` | Reciprocal overlap fraction to the cluster anchor. Blank for single-source loci in this implementation. |
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `start` | Positive one-based inclusive genomic start; the smaller endpoint. |
| `end` | Positive one-based inclusive genomic end; the larger endpoint. |
| `strand` | `+` forward, `-` reverse, `.` unknown after core normalization. Native/PointFinder-normalized evidence can be blank. |
| `feature_type` | Interval-presence category normally `acquired_gene`; adapter-recognized `protein_domain` and other normalized external types remain separate. Variant routing uses `variant`; legacy `point_mutation` and `mutation_set` inputs are also excluded from interval clustering. |
| `source` | Exact evidence-source label; open vocabulary. Built-in source names are listed under [AMR detection tools](../getting-started/callers.md). |
| `determinant` | Caller-reported determinant label; required for interval input. It is not automatically the correct allele. |
| `determinant_family` | Source-provided family/hierarchy annotation, or blank. No current family-concordance status is derived from it. |
| `resistance_class` | Source annotation in normalized evidence; open vocabulary. Integrated/display semantics are explained under [Class interpretation](#family-and-class-information). |
| `resistance_mechanism` | Source-provided mechanism, such as target alteration or inactivation, when available. Blank means unavailable. |
| `normalized_determinant_key` | Case/punctuation-normalized determinant comparison key after implemented source-specific cleanup and equivalences. |
| `normalized_class_key` | Comparable class keys joined by ` + `; blank for missing or specifically excluded broad MEGARes annotations. |
| `identity_percent` | Normalized source identity on a 0–100 scale, or blank. Read the source method to identify sequence type. |
| `coverage_percent` | Standard coverage when available, otherwise the retained native coverage-like value. CARD values can exceed 100; the metric label is omitted from this export. |
| `database_version` | Database version/date/commit or source database label. May contain several provenance components; blank if unavailable. |
| `native_method` | Unmodified or compacted caller method/model description. This is an open vocabulary; examples are explained under [Native tool fields](#native-tool-fields). |
| `accession` | Source identifier. For CARD, an `ARO:` identifier; for other callers it may be a reference sequence accession. |
| `description` | Source description or retained provenance notes. For PointFinder variants this also records the JSON record key. |
| `input_file` | Exact normalized interval input path used by the core. This is not necessarily the native caller file. |
| `input_line` | One-based line in that normalized interval file, including the header. |

### Variant evidence table

**File:** `harmonizeamr_results/evidence/variant_evidence.tsv`

Exactly 37 columns, in the order below. Each row is one source observation. Join assigned observations to `integrated_variants.tsv` using `variant_id`; an ambiguous observation can have no ID. A blank value does not mean absence or susceptibility.

| Field | Definition and values |
|---|---|
| `variant_id` | Integrated occurrence ID, `VAR-<sample>-<five digits>`; blank if no unique occurrence assignment. |
| `sample` | Input sample ID. |
| `canonical_variant` | Standardized variant label, usually gene plus protein/nucleotide or promoter-relative notation. Unsupported complex forms may retain reported text. |
| `annotation_status` | Status of the associated integrated variant: `Not assessable - single source`, `Consistent variant annotation`, `Consistent class annotation`, `Variable annotation`, or `Insufficient annotation`; multiple associated records can produce a joined status summary. |
| `source` | Detecting source, such as `AMRFinderPlus`, `CARD-RGI` or `PointFinder`; external labels are allowed. |
| `reference_region` | Source target-region name, such as a gene, rRNA or promoter region. |
| `variant_type` | `substitution`, `nonsense`, `deletion`, `insertion`, `frameshift` or `complex_unresolved`; external inputs may use other values. |
| `variant_region` | `coding_protein`, `coding_nucleotide`, `rRNA`, `promoter`, or blank when unresolved. |
| `resistance_class` | Source-reported class text retained from normalization. Not an ontology-remapped consensus. |
| `native_method` | Caller method/model description; open vocabulary. |
| `pointfinder_reported_phenotype` | PointFinder-associated drug/phenotype text; populated only for PointFinder observations. Not measured AST. |
| `pointfinder_reported_mechanism` | PointFinder evidence/rule mechanism text, or blank. |
| `pointfinder_combination_context` | Relevant PointFinder combination/context text, or blank. Rules can use variants detected by other sources. |
| `pointfinder_combination_status` | PointFinder-linked `Satisfied`, `Incomplete`, `Context unresolved`, or blank; multiple applicable summaries can be joined. |
| `pointfinder_notes` | PointFinder source/context notes, or blank. |
| `card_parent_model_id` | Parent CARD model ID, or blank for other sources/unavailable metadata. |
| `card_parent_model_label` | Parent CARD model/ARO description. |
| `card_parent_variant_set` | Variant tokens reported together by CARD/RGI; not every variant in the database model. |
| `card_parent_variant_set_semantics` | Usually `CARD model set; atomic variants retained for comparison, set logic not inferred`, or blank. |
| `occurrence_assignment` | `exact_occurrence`, `consequence_level_single_occurrence`, `ambiguous_multi_locus`, or `unresolved_occurrence`; see [interpretation](#assignment-to-genomic-occurrences). |
| `contig` | Assembly sequence ID; blank for unresolved occurrence information. |
| `genomic_start` | One-based assembly target-interval endpoint, or blank. Can delimit an entire gene rather than the changed base. |
| `genomic_end` | Other target-interval endpoint, or blank; native orientation can be descending. |
| `strand` | `+`, `-`, or `.` for unknown after core normalization. |
| `identity_percent` | Caller identity percentage, or blank; protein/nucleotide meaning depends on the source. |
| `coverage_percent` | Standard coverage when available; otherwise a caller-native coverage/length metric. CARD native ratios can exceed 100. Consult normalized `coverage_metric`. |
| `reported_variant` | Original or source-derived variant notation retained for audit. |
| `reference_accession` | Caller reference identifier; a CARD ARO ID is not necessarily a sequence accession. |
| `database_species` | Species/taxon used for variant analysis, or blank. Not a new species-identification result. |
| `database_version` | Version, date, commit or source label; can contain multiple components or be blank. |
| `description` | Retained description/provenance; PointFinder entries can include a JSON record key. |
| `input_file` | Provenance path: normalized source callset or native JSON depending on the adapter. |
| `input_line` | One-based TSV line number when available; usually blank for JSON evidence. |
| `gene` | Machine-readable target-gene label. Retained in TSV, omitted from the Variant Evidence Excel sheet. |
| `reported_phenotype` | Non-PointFinder phenotype text; blank on PointFinder rows, which use the dedicated column. |
| `mechanism` | Non-PointFinder mechanism text, or blank. |
| `notes` | Non-PointFinder notes, or blank. |

Excel uses human-readable labels, including `Input file`, `Input line` and PointFinder-prefixed labels. The first three columns are frozen. Empty generic non-PointFinder columns can be hidden. Evidence data rows use the same shared default height as other sheets; no special automatic-height calculation is applied.

Reference-relative coordinates/alleles remain in normalized machine inputs because variant matching needs them. They are not repeated in this final evidence table. PMID, duplicate protein-change and separate frameshift-detail columns are no longer exported here.

### Removed duplicates table

**File:** `harmonizeamr_results/evidence/duplicated_hits.tsv`

Exactly 13 columns. A header-only file means no interval duplicates were removed. The retained row ID cannot be joined to the locus evidence table.

| Field | Definition and values |
|---|---|
| `duplicate_of_row_id` | Internal ID of the retained interval call, such as `H00000001`. That ID is not included in the locus-evidence rows. |
| `row_id` | Internal ID of a removed duplicate interval row. IDs reflect ingestion order and are not biological identifiers. |
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `reported_contig` | Contig text retained before contig normalization; use it to investigate identifier changes. |
| `start` | Positive one-based inclusive genomic start; the smaller endpoint. |
| `end` | Positive one-based inclusive genomic end; the larger endpoint. |
| `strand` | `+` forward, `-` reverse, `.` unknown after core normalization. Native/PointFinder-normalized evidence can be blank. |
| `feature_type` | Interval-presence category normally `acquired_gene`; adapter-recognized `protein_domain` and other normalized external types remain separate. Variant routing uses `variant`; legacy `point_mutation` and `mutation_set` inputs are also excluded from interval clustering. |
| `source` | Exact evidence-source label; open vocabulary. Built-in source names are listed under [AMR detection tools](../getting-started/callers.md). |
| `determinant` | Caller-reported determinant label; required for interval input. It is not automatically the correct allele. |
| `input_file` | Exact normalized interval input path used by the core. This is not necessarily the native caller file. |
| `input_line` | One-based line in that normalized interval file, including the header. |

### Database support table

**File:** `harmonizeamr_results/evidence/database_support.tsv`

Exactly 14 columns; three row types. Columns irrelevant to that row type are blank. Self-comparisons are included, and each unordered source pair appears once.

| Field | Definition and values |
|---|---|
| `summary_type` | `source_pattern`, `pairwise_locus_overlap`, or `pairwise_variant_overlap`. |
| `record_id` | Summary-row ID: `P001` etc. for source patterns; `L001` etc. for locus pairs; `V001` etc. for variant pairs. Not an AMR profile ID. |
| `determinant_type` | `all` for source patterns, `locus` for interval pairs, `variant` for variant pairs. |
| `supporting_sources` | Contributing source labels. Most tables use semicolons; source-pattern rows use vertical bars. Variant rows currently use biological-group sources. |
| `source_count` | Number of distinct source labels. In integrated variants it currently counts biological-group support; in source patterns it is the pattern size. |
| `integrated_determinant_count` | Number of integrated interval-plus-variant records with this exact source pattern; only populated for source-pattern rows. |
| `percent_of_integrated_determinants` | Despite its name, the TSV stores a **fraction from 0 to 1**. Multiply by 100 for percent; the workbook formats it as percent. Denominator: all integrated loci plus variants. |
| `source_a` | First source in a pairwise comparison, including self-comparison rows. |
| `source_b` | Second source in a pairwise comparison. |
| `determinants_source_a` | Number of integrated records assigned to source A in the indicated biological branch. |
| `determinants_source_b` | Number of integrated records assigned to source B in the indicated biological branch. |
| `shared_determinants` | Size of the intersection of the two integrated-record sets. |
| `union_determinants` | Size of their union; A count + B count − shared count. |
| `jaccard_similarity` | Intersection/union, on a 0–1 scale. Code uses 0 for an empty union; contributing-source self-comparisons are normally 1. |

### Normalized loci table

**File:** `normalized/callsets/loci/*.tsv`

Exactly 20 columns, in this order. `normalized/callsets/loci/` uses the same schema after excluding mutation-oriented rows.

| Field | Definition and values |
|---|---|
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `reported_contig` | Contig text retained before contig normalization; use it to investigate identifier changes. |
| `start` | Positive one-based inclusive genomic start; the smaller endpoint. |
| `end` | Positive one-based inclusive genomic end; the larger endpoint. |
| `strand` | `+` forward, `-` reverse, `.` unknown after core normalization. Native/PointFinder-normalized evidence can be blank. |
| `feature_type` | Interval-presence category normally `acquired_gene`; adapter-recognized `protein_domain` and other normalized external types remain separate. Variant routing uses `variant`; legacy `point_mutation` and `mutation_set` inputs are also excluded from interval clustering. |
| `source` | Exact evidence-source label; open vocabulary. Built-in source names are listed under [AMR detection tools](../getting-started/callers.md). |
| `determinant` | Caller-reported determinant label; required for interval input. It is not automatically the correct allele. |
| `determinant_family` | Source-provided family/hierarchy annotation, or blank. No current family-concordance status is derived from it. |
| `resistance_class` | Source annotation in normalized evidence; open vocabulary. Integrated/display semantics are explained under [Class interpretation](#family-and-class-information). |
| `resistance_mechanism` | Source-provided mechanism, such as target alteration or inactivation, when available. Blank means unavailable. |
| `identity` | Optional normalized sequence identity on a 0–100 scale. The underlying alignment can be protein or nucleotide. |
| `coverage` | Optional standard coverage on a 0–100 scale. RGI leaves this blank; it is not read depth. |
| `reported_coverage` | Original/native coverage-like value, retained separately. CARD reference-length percentages can exceed 100. |
| `coverage_metric` | `reference_coverage_percent`, `percentage_length_of_reference_sequence`, or blank in built-in outputs; external metadata can differ. PointFinder JSON normalization currently leaves it blank. |
| `database_version` | Database version/date/commit or source database label. May contain several provenance components; blank if unavailable. |
| `native_method` | Unmodified or compacted caller method/model description. This is an open vocabulary; examples are explained under [Native tool fields](#native-tool-fields). |
| `accession` | Source identifier. For CARD, an `ARO:` identifier; for other callers it may be a reference sequence accession. |
| `description` | Source description or retained provenance notes. For PointFinder variants this also records the JSON record key. |

### Normalized variants table

**File:** `normalized/callsets/variants/*.tsv`

Exactly 44 columns. These are persistent source observations before cross-source variant integration.

| Field | Definition and values |
|---|---|
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `source` | Exact evidence-source label; open vocabulary. Built-in source names are listed under [AMR detection tools](../getting-started/callers.md). |
| `source_variant_id` | Normalized observation ID, currently `NV-` plus eight digits. Unique within the combined normalization run; absent from the final variant-evidence export. |
| `contig` | Assembly sequence identifier. Empty only when variant occurrence is unresolved. It is not a gene name. |
| `genomic_start` | Reported target-interval start in assembly coordinates, or blank. A variant target interval may span a whole gene and native orientation can be descending. |
| `genomic_end` | Reported target-interval end in assembly coordinates, or blank. It is not necessarily the last mutated base. |
| `strand` | `+` forward, `-` reverse, `.` unknown after core normalization. Native/PointFinder-normalized evidence can be blank. |
| `gene` | Variant target-gene label inferred/preserved by the normalizer; used in biological identity. Alias/reference equivalence is limited. |
| `reference_region` | Source reference-region label, which can distinguish an rRNA or promoter target from a conventional protein target. |
| `reported_variant` | Original or source-derived mutation notation, retained for comparison and audit. |
| `canonical_variant` | Internal normalized variant label, usually gene plus HGVS-like notation. Unsupported complex forms can retain the reported text. |
| `variant_type` | Built-in parsed values: `substitution`, `nonsense`, `deletion`, `insertion`, `frameshift`, `complex_unresolved`. External values are not fully constrained by the validator. |
| `variant_region` | Built-in values: `coding_protein`, `coding_nucleotide`, `rRNA`, `promoter`. Incomplete external inputs can be blank. |
| `coordinate_system` | `protein` (amino-acid position), `nucleotide` (reference nucleotide position), or `promoter_relative` (signed promoter-relative position). |
| `variant_start` | Reference-relative start position; amino acid or nucleotide according to coordinate system. Promoter positions can be negative; blank if unresolved. |
| `variant_end` | Reference-relative end position. Usually equals start for a substitution; some indels span several positions. |
| `ref` | Reference state: amino acid(s) or nucleotide(s). Can be blank for an insertion or unavailable sequence. |
| `alt` | Alternative state. Can be blank for a deletion/unresolved state. `Ter` represents a stop in supported canonical forms. |
| `ref_nt` | Reference nucleotide state when explicitly available in this normalized representation; otherwise blank. |
| `alt_nt` | Alternative nucleotide state when explicitly available; otherwise blank. |
| `ref_codon` | Reference codon from structured caller evidence, when available; not inferred by the harmonizer. |
| `alt_codon` | Alternative codon from structured caller evidence, when available. |
| `codon_change` | Source-provided codon-change description, when available. |
| `ref_aa` | Reference amino acid(s), when available. |
| `alt_aa` | Alternative amino acid(s), including `Ter` for a parsed stop, when available. |
| `resistance_class` | Source annotation in normalized evidence; open vocabulary. Integrated/display semantics are explained under [Class interpretation](#family-and-class-information). |
| `reported_phenotype` | Source-associated drug/class phenotype text. It is neither a measured AST result nor necessarily a satisfied combination. |
| `identity` | Optional normalized sequence identity on a 0–100 scale. The underlying alignment can be protein or nucleotide. |
| `coverage` | Optional standard coverage on a 0–100 scale. RGI leaves this blank; it is not read depth. |
| `reported_coverage` | Original/native coverage-like value, retained separately. CARD reference-length percentages can exceed 100. |
| `coverage_metric` | `reference_coverage_percent`, `percentage_length_of_reference_sequence`, or blank in built-in outputs; external metadata can differ. PointFinder JSON normalization currently leaves it blank. |
| `native_method` | Unmodified or compacted caller method/model description. This is an open vocabulary; examples are explained under [Native tool fields](#native-tool-fields). |
| `reference_accession` | Reference identifier supplied by the caller. CARD-derived values can be ARO IDs rather than a reference-sequence accession. |
| `database_species` | Species/taxon used for the source mutation analysis, when retained. It does not represent a new species-identification result. |
| `database_version` | Database version/date/commit or source database label. May contain several provenance components; blank if unavailable. |
| `mechanism` | Source mutation/rule mechanism text. Coverage depends on the parser and source metadata; not universally populated. |
| `notes` | Source notes, including biological conditions that may not be formally evaluated. |
| `parent_model_id` | CARD parent-model identifier when resolved from metadata; blank for other sources or missing lookup. |
| `parent_model_label` | CARD parent-model/ARO label associated with the reported mutation set. |
| `parent_variant_set` | Observed mutation tokens reported together by CARD/RGI. Not all variants in the database definition. |
| `parent_variant_set_semantics` | For CARD sets: `CARD model set; atomic variants retained for comparison, set logic not inferred`; otherwise usually blank. |
| `source_input_file` | Persistent source path. Caller-derived atomic evidence is redirected to its normalized per-source variant callset; PointFinder retains its native JSON path. |
| `source_input_line` | TSV line number when available. Blank for PointFinder JSON; its object key is in description. |
| `description` | Source description or retained provenance notes. For PointFinder variants this also records the JSON record key. |

### PointFinder rules table

**File:** `normalized/variant_rules/pointfinder.tsv`

Exactly 23 columns. A rule-table row is not a detected variant. The JSON arrays preserve trigger alternatives and required groups.

| Field | Definition and values |
|---|---|
| `rule_id` | PointFinder rule identifier, currently `PF-<sample>-<species_db_key>-<line padded to five digits>`. |
| `rule_source` | Rule-provider label, currently `PointFinder`. It is distinct from the source that detected a variant. |
| `sample` | Sample identifier. Must match the analysis sample sheet or expected sample list. |
| `species` | Sample species selection used to load rules. |
| `species_db_key` | Resolved PointFinder database directory key, such as `escherichia_coli`. |
| `trigger_gene` | Gene whose observed variant activates consideration of this rule. |
| `trigger_variant_type` | Required trigger value. Built-in parsed values: `substitution`, `nonsense`, `deletion`, `insertion`, `frameshift`, `complex_unresolved`. External values are not fully constrained by the validator. |
| `trigger_variant_region` | Required trigger value. Built-in values: `coding_protein`, `coding_nucleotide`, `rRNA`, `promoter`. Incomplete external inputs can be blank. |
| `trigger_coordinate_system` | Required trigger value. `protein` (amino-acid position), `nucleotide` (reference nucleotide position), or `promoter_relative` (signed promoter-relative position). |
| `trigger_start` | Required trigger reference position; signed for promoter-relative coordinates. |
| `trigger_end` | Required trigger reference endpoint. Retained but currently not checked by the rule matcher. |
| `trigger_ref` | Required trigger reference state, or blank for an unrestricted/missing state. |
| `trigger_alt_set_json` | JSON array of permitted alternative states; `[]` means no alternative-state restriction in the matcher. |
| `phenotype` | Drug or phenotype label associated with this database rule; not an observed susceptibility result. |
| `resistance_class` | Source annotation in normalized evidence; open vocabulary. Integrated/display semantics are explained under [Class interpretation](#family-and-class-information). |
| `required_mutation_raw` | Original required-mutation expression from the database, or blank. |
| `required_groups_json` | Nested arrays: outer groups are alternatives (OR); members inside one group are joint requirements (AND). `[]` means no encoded required group. |
| `condition_status` | `explicit_unconditional`, `explicit_required_mutations`, or `context_noted_unresolved`. Derived from encoded requirements and a limited notes heuristic. |
| `mechanism` | Source mutation/rule mechanism text. Coverage depends on the parser and source metadata; not universally populated. |
| `notes` | Source notes, including biological conditions that may not be formally evaluated. |
| `min_abundance_percent` | Database minimum mutant-abundance requirement, or blank. Preserved in the rule table but ignored by the current integration engine. |
| `source_file` | Path to the PointFinder phenotype/legacy rule file. |
| `source_line` | One-based TSV line number in the rule database, including the header. |

### Native tool fields

The native formats are owned by their callers and can change with versions. The [normalized and evidence schemas](#field-dictionary) are the interface expected by HarmonizeAMR. Consult the original report for native fields that are not retained.

| Native source information | Interpretation |
|---|---|
| AMRFinderPlus `Method`: `EXACTP/X`, `ALLELEP/X` | Exact protein match or an allele assignment under the caller's definitions; `P` refers to protein input, `X` to translated genomic evidence |
| `BLASTP/X` | BLAST-supported sequence match under caller thresholds |
| `PARTIALP/X`, `PARTIAL_CONTIG_ENDP/X` | Incomplete reference coverage; a contig boundary can explain truncation |
| `INTERNAL_STOP` | Internal stop noted by the caller; review potential loss of function |
| `HMM` | Profile-HMM evidence; quantitative fields can be unavailable |
| `POINTP`, `POINTX`, `POINTN` | Reported mutation evidence from protein, translated genomic or nucleotide analysis |
| AMRFinderPlus Type/Subtype, Class/Subclass, sequence name and reference accession | Native feature/function classification. The hit normalizer uses selected fields and does not preserve every native column. |
| RGI `Cut_Off`, `Model_type`, `Best_Hit_ARO`, `ARO` | Caller category, detection model, model/ARO label and ontology ID. `native_method` joins the cutoff and model type. |
| RGI `SNPs_in_Best_Hit_ARO` | Observed mutation tokens used by the variant normalizer when available |
| RGI `AMR Gene Family`, `Drug Class`, `Resistance Mechanism` | Source annotations; not universal independent truth labels |
| RGI `Best_Identities`, `Percentage Length of Reference Sequence` | Source identity and native length percentage; the latter is not the harmonizer's standard coverage |
| ResFinder resistance gene, identity, coverage, contig position, phenotype, accession | Native acquired-gene evidence. Unknown strand stays unknown; ascending coordinates do not imply forward strand. |
| PointFinder JSON `seq_variations`, `seq_regions`, `phenotypes` | Linked variant, reference/query target and phenotype metadata. The parser currently uses the first associated sequence region of a variation. |
| ABRicate `GENE`, `%IDENTITY`, `%COVERAGE`, `RESISTANCE`, `PRODUCT`, `DATABASE`, `ACCESSION` | Nucleotide match and database description. A CARD-derived ABRicate hit is not an RGI mutation/model result. |
| Custom BLAST `q*`, `s*`, `pident`, `length`, `slen`, `evalue`, `bitscore`, `stitle` | Query/assembly and subject/reference coordinates, identity, aligned length, reference length and search statistics. The adapter does not infer gene family or drug class. |

See the [AMRFinderPlus methods guide](https://github.com/ncbi/amr/wiki/Interpreting-results), [RGI repository](https://github.com/arpcard/rgi), [ResFinder repository](https://github.com/genomicepidemiology/resfinder) and [ABRicate output documentation](https://github.com/tseemann/abricate) for native-format definitions and additional caller-specific values.
