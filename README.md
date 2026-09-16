# HarmonizeAMR

**HarmonizeAMR** integrates antimicrobial resistance (AMR) results from multiple detection tools into a unified and interpretable representation.

AMR tools often describe the same biological finding in different ways. Gene names, resistance classes, genomic coordinates, and mutation descriptions may differ between databases and prediction methods. This can make direct comparison difficult and may lead to repeated reporting of the same underlying resistance determinant.

HarmonizeAMR brings these results together while preserving the evidence from each source. It organizes overlapping calls into common loci, harmonizes determinant and variant descriptions, and summarizes agreement between tools. The resulting output is designed to remain traceable to the original predictions while being easier to interpret for microbiologists and downstream analyses.

HarmonizeAMR supports the integration of results from tools and databases such as AMRFinderPlus, CARD, ResFinder/PointFinder, and ABRicate-based databases.

## Documentation

Detailed documentation is available in the **[HarmonizeAMR Wiki](https://gitlab.com/FLI_Bioinfo/harmonize_amr/-/wikis/home)**.

The Wiki includes:

* installation and setup
* input requirements
* the concepts behind locus and variant integration
* determinant and resistance-class harmonization
* interpretation of integrated results
* output-file descriptions
* command-line options
* methodological details
