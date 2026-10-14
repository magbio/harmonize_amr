[<img src="logo/logo.png" width="1000"></p>](https://www.fli.de/en/institutes/institute-of-bacterial-infections-and-zoonoses-ibiz/labsworking-groups/working-group-clostridia/) 

**HarmonizeAMR** (we call it also AMRmony) integrates antimicrobial resistance (AMR) results from multiple detection tools into a unified and interpretable representation.

AMR tools often describe the same biological finding in different ways. Gene names, resistance classes, genomic coordinates, and mutation descriptions may differ between databases and prediction methods. This can make direct comparison difficult and may lead to repeated reporting of the same underlying resistance determinant.

HarmonizeAMR brings these results together while preserving the evidence from each source. It organizes overlapping calls into common loci, harmonizes determinant and variant descriptions, and summarizes agreement between tools. The resulting output is designed to remain traceable to the original predictions while being easier to interpret for microbiologists and downstream analyses.

HarmonizeAMR supports the integration of results from tools and databases such as AMRFinderPlus, CARD, ResFinder/PointFinder, and ABRicate-based databases.

## Documentation

Detailed documentation is available in the **[HarmonizeAMR Wiki](https://gitlab.com/FLI_Bioinfo/harmonize_amr/-/wikis/home)**.

<a href="https://gitlab.com/FLI_Bioinfo/harmonize_amr/-/wikis/home">
  <img src="docs/images/harmonizeamr_wiki_banner.png"
       alt="HarmonizeAMR Wiki"
       width="500">
</a>

The Wiki includes:

* installation and setup
* input requirements
* the concepts behind locus and variant integration
* determinant and resistance-class harmonization
* interpretation of integrated results
* output-file descriptions
* command-line options
* methodological details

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