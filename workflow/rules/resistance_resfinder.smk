"""ResFinder/PointFinder resistance rules."""


def resfinder_args(wildcards):
    """Return general ResFinder arguments for one sample."""
    cfg = tool_cfg("resfinder")
    args = [
        f"-t {float(cfg.get('min_identity', 0.90))}",
        f"-l {float(cfg.get('min_coverage', 0.60))}",
    ]
    if str(cfg.get("extra", "")).strip():
        args.append(str(cfg["extra"]).strip())
    return " ".join(args)


def resfinder_species_args(wildcards):
    """Return the per-sample ResFinder/PointFinder species selection."""
    default_species = str(tool_cfg("resfinder").get("species", "Other")).strip() or "Other"
    species = str(
        sample_field(wildcards.sample, "resfinder_species", default_species)
    ).strip() or default_species
    extra = " --ignore_missing_species" if species.casefold() == "other" else ""
    return f"-s {q(species)}{extra}"


def pointfinder_mode(wildcards):
    return "--point" if wildcards.sample in POINTFINDER_SAMPLES else ""


def resfinder_raw_specs(kind):
    filename = {
        "resfinder": "ResFinder_results_tab.txt",
        "pointfinder": "PointFinder_results.txt",
    }[kind]
    return [
        f"{sample}={RESULTS_DIR}/raw/resfinder/{sample}/{filename}"
        for sample in SAMPLES
    ]


rule run_resfinder:
    input:
        original=assembly_for,
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
        db=f"{RESFINDER_DB_ROOT}/.ready",
    output:
        raw=f"{RESULTS_DIR}/raw/resfinder/{{sample}}/ResFinder_results_tab.txt",
        point=f"{RESULTS_DIR}/raw/resfinder/{{sample}}/PointFinder_results.txt",
        phenotype=f"{RESULTS_DIR}/raw/resfinder/{{sample}}/pheno_table.txt",
        json=f"{RESULTS_DIR}/raw/resfinder/{{sample}}/{{sample}}.json",
    threads:
        int(tool_cfg("resfinder").get("threads", 1))
    conda:
        env_path("resfinder.yaml")
    log:
        f"{RESULTS_DIR}/logs/resfinder/{{sample}}.log"
    params:
        res=f"{RESFINDER_DB_ROOT}/resfinder_db",
        point=f"{RESFINDER_DB_ROOT}/pointfinder_db",
        disinf=f"{RESFINDER_DB_ROOT}/disinfinder_db",
        outdir=lambda wc: f"{RESULTS_DIR}/raw/resfinder/{wc.sample}",
        species=resfinder_species_args,
        point_mode=pointfinder_mode,
        args=resfinder_args,
    shell:
        r"""
        mkdir -p {params.outdir:q} "$(dirname {log:q})"
        python -m resfinder -ifa {input.assembly:q} --outputPath {params.outdir:q} -j {output.json:q} \
            -db_res {params.res:q} -db_disinf {params.disinf:q} -db_point {params.point:q} \
            {params.species} {params.args} {params.point_mode} --acquired > {log:q} 2>&1

        POINT_MODE={params.point_mode:q}
        if [[ -z "$POINT_MODE" ]]; then
            printf 'Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\n' > {output.point:q}
        fi
        """


rule raw_callset_resfinder:
    input:
        expand(
            f"{RESULTS_DIR}/raw/resfinder/{{sample}}/ResFinder_results_tab.txt",
            sample=SAMPLES,
        ),
    output:
        f"{RAW_CALLSET_DIR}/resfinder.tsv",
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=resfinder_raw_specs("resfinder"),
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --input {params.specs:q} --output {output:q}
        """


rule raw_callset_pointfinder:
    input:
        expand(
            f"{RESULTS_DIR}/raw/resfinder/{{sample}}/PointFinder_results.txt",
            sample=POINTFINDER_SAMPLES,
        )
    output:
        f"{RAW_CALLSET_DIR}/pointfinder.tsv"
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=[
            f"{sample}={RESULTS_DIR}/raw/resfinder/{sample}/PointFinder_results.txt"
            for sample in POINTFINDER_SAMPLES
        ],
        n_pointfinder=len(POINTFINDER_SAMPLES)
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        if [[ {params.n_pointfinder} -gt 0 ]]; then
            python {params.script:q} --input {params.specs:q} --output {output:q}
        else
            printf 'sample\tMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\n' > {output:q}
        fi
        """


rule normalize_resfinder:
    input:
        raw=f"{RESULTS_DIR}/raw/resfinder/{{sample}}/ResFinder_results_tab.txt",
        version=f"{RESFINDER_DB_ROOT}/version.txt",
    output:
        tsv=f"{RESULTS_DIR}/normalized/resfinder/{{sample}}.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/resfinder/{{sample}}.log"
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output.tsv:q})" "$(dirname {log:q})"
        python {params.script:q} --format resfinder --sample {wildcards.sample:q} \
            --input {input.raw:q} --output {output.tsv:q} \
            --database-version-file {input.version:q} > {log:q} 2>&1
        """


rule detail_summary_resfinder:
    input:
        expand(f"{RESULTS_DIR}/normalized/resfinder/{{sample}}.tsv", sample=SAMPLES),
    output:
        temp(f"{TMP_DIR}/callsets/normalized/resfinder.tsv"),
    conda:
        env_path("common.yaml")
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --merge {input:q} --output {output:q}
        """
