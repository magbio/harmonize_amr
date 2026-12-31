# Changelog

All notable changes to HarmonizeAMR are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Version 1.0.0 was originally developed on [GitLab](https://gitlab.com/FLI_Bioinfo/harmonize_amr). The whole project has since moved to [GitHub](https://github.com/magbio/harmonize_amr).

## [Unreleased]

## [1.0.1] - 2026-12-31

Corrects the HTML report and adds the user manual. The integration method and the result tables are unchanged.

### Added

- User manual as a website and PDF, built from Markdown with `mkdocs`. It is based on the GitLab wiki and describes every column of the result tables.
- Workflow maps and Snakemake rule graphs of the analysis and the database update.
- Settings for the Snakemake workflow catalog and a guide to the configuration files.
- Changelog, testing guide and code of conduct.
- GitHub Actions workflow that checks the manual and publishes it on request.

### Changed

- The README links to the user manual and shows the workflow map.

### Fixed

- The variants table of the HTML report now shows the annotation status. The column was empty in 1.0.0.
- Three outdated tests that failed with the released scripts.
- The README logo and rule graph are readable on dark backgrounds.

## [1.0.0] - 2026-10-19

First release.

### Analysis

- `run_harmonize_amr` runs the complete Snakemake workflow from genome assemblies, given as files, a file pattern or a sample table.
- AMRFinderPlus, RGI with CARD, ResFinder with PointFinder, and ABRicate with five databases. Each tool can be switched off.
- Optional BLAST search against your own sequences, and import of results from other tools in the HarmonizeAMR record format.
- `--resume` continues an interrupted run with its saved settings.

### Integration

- `harmonize_amr` integrates existing results without running the AMR detection tools.
- Results that overlap by at least 70% in both directions are combined into one genomic locus. The threshold can be changed.
- Resistance-associated mutations are integrated separately from genes, and combinations of mutations are checked against the PointFinder rules.
- Each locus and variant records the agreement between its sources, and the original results remain traceable.

### Results

- Tables of integrated loci, integrated variants, AMR profiles, supporting evidence and database support.
- Excel workbook, figures and an HTML report.
- Versions of the workflow, tools and databases for every run.

### Databases

- `update_databases.sh` downloads and updates all databases and records their versions in a manifest.

[Unreleased]: https://github.com/magbio/harmonize_amr/compare/v1.0.1...HEAD
[1.0.1]: https://github.com/magbio/harmonize_amr/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/magbio/harmonize_amr/releases/tag/v1.0.0
