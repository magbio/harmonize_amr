# AMR detection tools

HarmonizeAMR currently supports several AMR detection tools and databases. The settings below are the **workflow defaults** for this version and can be changed when appropriate for a particular analysis.

!!! note
    Detection thresholds used by individual AMR tools are different from the **70% reciprocal-overlap threshold** used later by HarmonizeAMR to determine whether predictions represent the same genomic locus.

## Default settings

| Tool / database               | Analysis                                                          | Default settings                                                                                           | Source label in HarmonizeAMR                                                                    |
| ----------------------------- | ----------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------- |
| **AMRFinderPlus / NCBI**      | Assembly-based AMR detection, with protein prediction by Prodigal | AMRFinderPlus curated identity settings; minimum coverage `50%`; `--plus` off; organism not set by default | `AMRFinderPlus`                                                                                 |
| **CARD / RGI**                | RGI analysis of assembled contigs using CARD                      | `wgs`; Loose hits, nudge, and low-quality options off                                                      | `CARD-RGI`                                                                                      |
| **ResFinder**                 | Acquired resistance genes                                         | Identity `90%`; coverage `60%`                                                                             | `ResFinder`                                                                                     |
| **PointFinder**               | Species-specific resistance mutations                             | Uses the ResFinder/PointFinder species setting; default species `Other`                                    | `PointFinder`                                                                                   |
| **ABRicate**                  | Nucleotide searches against configured AMR databases              | Identity `90%`; coverage `60%`                                                                             | `ABRicate-NCBI`, `ABRicate-CARD`, `ABRicate-RESFINDER`, `ABRicate-ARGANNOT`, `ABRicate-MEGARES` |
| **Custom BLAST** *(optional)* | Search against a user-supplied nucleotide reference FASTA         | Identity `90%`; reference coverage `60%`; E-value `1e-20`                                                  | `CustomBLAST-<label>`                                                                           |

## Notes on the tools

* AMRFinderPlus and PointFinder require appropriate organism/species settings for some **resistance-mutation analyses**. See [Inputs and species selection](inputs.md).
* RGI uses CARD model-specific criteria. Its **Perfect**, **Strict**, and **Loose** categories should not be interpreted as universal identity thresholds.
* ABRicate searches several databases separately. These database-specific results are retained as separate evidence sources in HarmonizeAMR.
* The optional custom BLAST search allows additional nucleotide reference sequences to be included as another evidence source.
* After normalization, identity and coverage values reported by HarmonizeAMR are expressed on a **0–100% scale**.

The generated `workflow_config/config.yaml` is retained with the results. It records the settings used for the analysis.
