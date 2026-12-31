# Similar tools

## Tools compared

* [hAMRonization](https://github.com/pha4ge/hAMRonization) - Standardizes heterogeneous AMR reports from multiple detection tools into a common PHA4GE-compatible data structure.

* [argNorm](https://github.com/BigDataBiology/argNorm) - Harmonizes ARG names and resistance categories by mapping annotations to the Antibiotic Resistance Ontology (ARO).

* [cAMRah](https://doi.org/10.1093/bioadv/vbag017) - A WDL/Docker-based AMR workflow that combines multiple AMR detection approaches and consolidates predictions at genomic loci using CARD-centered annotation rules.

* **HarmonizeAMR** - Integrates predictions from multiple AMR tools and databases into shared genomic loci or sequence variants while retaining source-specific annotations and summarizing their agreement.

These tools address different aspects of AMR harmonization and can be complementary. This is an architectural comparison. **External documentation was checked in September 2026.**

## Feature comparison

| Feature                                                   |                     **HarmonizeAMR**                     |                                **hAMRonization**                               |           **argNorm**          |                      **cAMRah**                      |
| --------------------------------------------------------- | :------------------------------------------------------: | :----------------------------------------------------------------------------: | :----------------------------: | :--------------------------------------------------: |
| Standardize outputs from multiple AMR tools               |                             ✓                            |                                        ✓                                       |                ◐               |                           ✓                          |
| Integrate predictions representing the same genomic locus |                             ✓                            |                                        —                                       |                —               |                           ✓                          |
| Locus grouping approach                                   | 70% Reciprocal overlap + complete linkage by default |                                        —                                       |                —               |            [±50 bp coordinate proximity](https://github.com/JCVenterInstitute/CAMRA/blob/51c21f898202e641a900a1f9c9dca771ea612547/Dockerfiles/HAMRONIZATION/AMR_Term_Consolidation/scripts/utilities.py#L203-L217)           |
| Dedicated cross-source variant reconciliation             |                             ✓                            |                                       —‡                                       |                —               |                          —‡                          |
| Preserve annotations from individual sources              |                             ✓                            |                                        ✓                                       |                ◐               |                           ✓                          |
| Explicitly assess annotation agreement/disagreement       |                             ✓                            |                                        —                                       |                —               |                           ◐                          |
| Family and antimicrobial-class information | Directly summarized | Source-dependent |  ARO-based drug categories |  CARD annotation |
| CARD/ARO terminology strategy | Retains source annotations; optional CARD priority | Retains source terminology in a common schema | Maps supported annotations to ARO | CARD-centered mapping; BLAST fallback; original term retained if needed |
| Support read/mapping-based AMR results                    |                            —†                            |                                        ✓                                       |                ✓               |                           —                          |
| Dataset-level AMR profiles and source comparisons         |                             ✓                            |                                        ◐                                       |                —               |                           —                          |
| Run AMR detection tools                                   |                  Via ``HarmonizeAMR-wf``                 | Via [``hAMRonization-workflow``](https://github.com/pha4ge/hAMRonization_workflow) |                —               |                           ✓                          |
| **Main focus**                                            |          **Cross-source biological integration**         |                           **Common reporting format**                          | **ARG ontology normalization** | **Multi-tool workflow and CARD-based consolidation** |

**✓** = main documented feature · **◐** = supported in a different, partial, or source-dependent form · **—** = not a main documented feature

‡ ``hAMRonization`` can include resistance mutations when they are reported by the original AMR detection tool, and ``cAMRah`` can include variant-related information from its tools and CARD. However, unlike ``HarmonizeAMR``, neither provides a separate step that compares and combines equivalent resistance-associated mutations reported by different sources.

† **Current limitation:** ``HarmonizeAMR`` primarily integrates predictions that can be linked to assembled-genome coordinates. Results available only from read-level or mapping-based analyses are not currently integrated into genomic loci.

## Supported databases

| Tool              | Main supported databases / sources                                                                                                                                            |
| ----------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **HarmonizeAMR**  | AMRFinderPlus/NCBI, CARD/RGI, ResFinder/PointFinder, supported ABRicate databases, and optional custom BLAST evidence                                                         |
| **hAMRonization** | Source-dependent; supports reports from numerous AMR detection tools, including AMRFinderPlus, ABRicate, RGI, ResFinder/PointFinder, ARIBA, starAMR and read-based approaches |
| **argNorm**       | ARG-ANNOT, CARD, DeepARG, GROOT, MEGARes, NCBI Reference Gene Database, ResFinder, ResFinderFG and SARG                                                                       |
| **cAMRah**        | AMRFinderPlus/NCBI, CARD/RGI, ResFinder, ABRicate-based database searches and BV-BRC                                                                                          |

## How HarmonizeAMR differs

**HarmonizeAMR focuses on cross-source integration rather than only format or nomenclature harmonization.** Its main features are reciprocal-overlap clustering of genomic intervals, preservation of source-specific annotations, explicit assessment of annotation agreement, separate reconciliation of resistance-associated variants, and dataset-level AMR reporting.

In comparison, **hAMRonization** focuses on representing heterogeneous AMR reports in a common data structure, while **argNorm** focuses on mapping ARG names and resistance categories to the ARO controlled vocabulary.

**cAMRah is the closest comparator to HarmonizeAMR because both consolidate AMR predictions at genomic loci, but they use different strategies.** HarmonizeAMR groups predictions using **70% reciprocal overlap** with complete-linkage clustering, whereas cAMRah uses a fixed **±50 bp coordinate-proximity rule**. cAMRah then applies CARD-centered terminology consolidation within a WDL/Docker workflow, while HarmonizeAMR retains the original source annotations and reports their support and agreement at determinant and antimicrobial-class levels. HarmonizeAMR also provides separate integration of resistance-associated variants and dataset-level profiles and source comparisons.
