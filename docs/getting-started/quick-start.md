# Quick start

## 1. Run the workflow

After installing HarmonizeAMR and preparing the AMR databases, run the workflow from the project directory.

```bash
run_harmonize_amr \
  -i /path/to/sample1.fasta \
  -o /path/to/results \
  --database-dir /path/to/amr-databases \
  -t 16
```

!!! note
    `--conda-prefix` specifies where HarmonizeAMR stores and reuses the Snakemake Conda environments. The default is `~/.harmonize-amr/conda`. Specify another directory if the environments should be stored elsewhere, and use the same path when running the workflow and updating databases.

This command:

1. prepares the genome assembly,
2. runs the configured AMR detection tools,
3. normalizes their outputs,
4. integrates the predictions with HarmonizeAMR, and
5. generates the final tables, figures, Excel workbook, and HTML report.

To disable figures and Excel, add `--no-figures --no-excel`. The workflow still writes all TSVs, AMR profiles and its HTML report.

## 2. Check the results

The main HarmonizeAMR results are collected in:

```text
harmonizeamr_results/
```

See [Outputs by processing step](../guide/outputs.md).

## 3. Resume a run

Resume a failed or interrupted run with its saved settings:

```bash
run_harmonize_amr --resume -o /path/to/results -t 16
```

`--resume` reads the configuration saved in `workflow_config/`, so analysis options cannot be changed at the same time. The original assemblies must still be at their recorded paths.

Prepared FASTA files live temporarily in `tmp/assemblies/` inside the output directory. They are removed after a successful run and kept after a failed one.

## 4. Analyze several assemblies

For multiple assemblies, `-i` can also accept several files, named samples, a glob pattern, or a sample metadata table. See [Inputs and species selection](inputs.md).
