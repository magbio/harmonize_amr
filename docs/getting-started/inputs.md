# Inputs and species

## Supported assemblies

HarmonizeAMR takes **assembled genomes in FASTA format** as input. Supported extensions are `.fa`, `.fasta`, `.fna`, `.fas`, and their gzip-compressed versions.

Assemblies can be provided:

1. directly on the command line,
2. using a glob pattern, or
3. through a sample metadata table.

## Assemblies on the command line

### Named files

Sample names can be assigned directly to assembly files:

```bash
run_harmonize_amr \
  -i isolate_01=/data/a.fasta isolate_02=/data/b.fna.gz \
  -o /data/run01 \
  --database-dir /data/amr-databases
```

### Glob pattern

A quoted glob pattern can be used to analyze multiple assemblies:

```bash
run_harmonize_amr \
  -i '/data/assemblies/*.fasta' \
  -o /data/run02 \
  --database-dir /data/amr-databases
```

For datasets containing a single species, the species settings can be supplied once on the command line.

For **large datasets or datasets containing multiple species**, a sample metadata table is recommended because the appropriate species can be specified separately for each sample.

## Sample table

Example tab-separated file:

```tsv
sample	assembly	amrfinder_organism	resfinder_species
isolate_01	/data/assemblies/isolate_01.fasta	Escherichia	Escherichia coli
isolate_02	/data/assemblies/isolate_02.fasta	Staphylococcus_aureus	Staphylococcus aureus
```

| Column | Requirement | Meaning |
|--------|-------------|---------|
| `sample` | Required; unique | Stable sample ID. Allowed characters: letters, digits, `.`, `_`, `-`. |
| `assembly` | Required | Assembly FASTA path. The launcher accepts `.fa`, `.fasta`, `.fna`, `.fas` and gzip-compressed versions. |
| `amrfinder_organism` | Optional, but needed for supported organism-specific mutation screening | AMRFinderPlus taxonomic-group name. Overrides the global `--amrfinder-organism`. Supported species options can be found in the [AMRFinderPlus wiki](https://github.com/ncbi/amr/wiki/Curated-organisms). |
| `resfinder_species` | Optional, but biologically important | ResFinder/PointFinder species selection. Overrides `--resfinder-species`; otherwise the default is `Other`. To see if a species is supported in PointFinder, look for a corresponding folder in the PointFinder subdirectory of your ResFinder-database directory (e.g. `resfinder_db/pointfinder_db/enterococcus_faecalis`). |

Assembly paths can be absolute or relative to the location of the metadata table. Absolute paths are generally the clearest option.

## Species selection

Species information can be supplied either:

* **for the complete dataset on the command line** using `--amrfinder-organism` and `--resfinder-species`, or
* **for each sample individually** using the `amrfinder_organism` and `resfinder_species` columns in the metadata table.

AMRFinderPlus and PointFinder use different species naming systems, so the appropriate value must be provided for each tool.

Species selection is particularly important for **organism-specific resistance mutation detection**. Acquired resistance genes can still be detected without a species setting, but some resistance-associated mutations may not be screened.

For datasets containing multiple species, use the metadata table rather than applying one species setting to all samples.

The workflow does **not** determine the species automatically.

Use either a sample metadata table or direct assembly inputs in a single run; do not combine both input modes. All AMR detection tools for a given sample use the same assembly so that genomic coordinates remain comparable.
