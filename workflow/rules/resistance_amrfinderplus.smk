"""AMRFinderPlus resistance rules."""


def amrfinder_organism_arg(wildcards):
    organism = sample_field(
        wildcards.sample,
        "amrfinder_organism",
        str(tool_cfg("amrfinderplus").get("organism_default", "")),
    )
    return f"-O {q(organism)}" if organism else ""


def amrfinder_args():
    cfg = tool_cfg("amrfinderplus")
    args = [
        f"--ident_min {float(cfg.get('ident_min', -1))}",
        f"--coverage_min {float(cfg.get('coverage_min', 0.5))}",
    ]
    if bool(cfg.get("plus", False)):
        args.append("--plus")
    if str(cfg.get("extra", "")).strip():
        args.append(str(cfg["extra"]).strip())
    return " ".join(args)


AMRFINDER_PROTEIN_SEARCH = bool(
    tool_cfg("amrfinderplus").get("enable_protein_search", True)
)


def amrfinder_protein_inputs(wc):
    if not AMRFINDER_PROTEIN_SEARCH:
        return []
    return [
        f"{TMP_DIR}/amrfinderplus/{wc.sample}/proteins.faa",
        f"{TMP_DIR}/amrfinderplus/{wc.sample}/genes.gff",
    ]


def amrfinder_raw_specs():
    return [
        f"{sample}={RESULTS_DIR}/raw/amrfinderplus/{sample}.tsv"
        for sample in SAMPLES
    ]


rule amrfinderplus_prodigal:
    input:
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
    output:
        proteins=temp(f"{TMP_DIR}/amrfinderplus/{{sample}}/proteins.faa"),
        gff=temp(f"{TMP_DIR}/amrfinderplus/{{sample}}/genes.gff"),
    conda:
        env_path("amrfinderplus.yaml")
    threads: 1
    log:
        f"{RESULTS_DIR}/logs/amrfinderplus/{{sample}}.pyrodigal.log"
    shell:
        r"""
        mkdir -p "$(dirname {output.proteins:q})" "$(dirname {log:q})"
        prodigal -i {input.assembly:q} -a {output.proteins:q} -o {output.gff:q} \
            -f gff -p single > {log:q} 2>&1
        """


rule run_amrfinderplus:
    input:
        original=assembly_for,
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
        db=f"{AMRFINDER_DB_ROOT}/.ready",
        proteins_inputs=amrfinder_protein_inputs,
    output:
        raw=f"{RESULTS_DIR}/raw/amrfinderplus/{{sample}}.tsv",
    threads:
        int(tool_cfg("amrfinderplus").get("threads", 8))
    conda:
        env_path("amrfinderplus.yaml")
    log:
        f"{RESULTS_DIR}/logs/amrfinderplus/{{sample}}.log"
    params:
        db=f"{AMRFINDER_DB_ROOT}/latest",
        organism=amrfinder_organism_arg,
        args=amrfinder_args(),
        protein_search="true" if AMRFINDER_PROTEIN_SEARCH else "false",
        proteins=f"{TMP_DIR}/amrfinderplus/{{sample}}/proteins.faa",
        gff=f"{TMP_DIR}/amrfinderplus/{{sample}}/genes.gff",
    shell:
        r"""
        mkdir -p "$(dirname {output.raw:q})" "$(dirname {log:q})"
        protein_args=()
        if [ "{params.protein_search}" = "true" ]; then
            protein_args=( -p {params.proteins:q} -g {params.gff:q} --annotation_format prodigal)
        fi
        amrfinder -n {input.assembly:q} -d {params.db:q} --threads {threads} \
            "${{protein_args[@]}}" \
            {params.organism} {params.args} -o {output.raw:q} 2> {log:q}
        """


rule raw_callset_amrfinderplus:
    input:
        expand(f"{RESULTS_DIR}/raw/amrfinderplus/{{sample}}.tsv", sample=SAMPLES),
    output:
        f"{RAW_CALLSET_DIR}/amrfinderplus.tsv",
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=amrfinder_raw_specs(),
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --input {params.specs:q} --output {output:q}
        """


rule normalize_amrfinderplus:
    input:
        raw=f"{RESULTS_DIR}/raw/amrfinderplus/{{sample}}.tsv",
        version=f"{AMRFINDER_DB_ROOT}/version.txt",
    output:
        tsv=f"{RESULTS_DIR}/normalized/amrfinderplus/{{sample}}.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/amrfinderplus/{{sample}}.log"
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output.tsv:q})" "$(dirname {log:q})"
        python {params.script:q} --format amrfinder --sample {wildcards.sample:q} \
            --input {input.raw:q} --output {output.tsv:q} \
            --database-version-file {input.version:q} > {log:q} 2>&1
        """


rule detail_summary_amrfinderplus:
    input:
        expand(f"{RESULTS_DIR}/normalized/amrfinderplus/{{sample}}.tsv", sample=SAMPLES),
    output:
        temp(f"{TMP_DIR}/callsets/normalized/amrfinderplus.tsv"),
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
