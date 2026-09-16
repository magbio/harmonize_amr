"""Optional custom BLAST resistance rules."""


def custom_source():
    label = str(tool_cfg("custom_blast").get("label", "CustomAMR")).strip() or "CustomAMR"
    return f"CustomBLAST-{label}"


def custom_blast_raw_specs():
    return [
        f"{sample}={RESULTS_DIR}/raw/custom_blast/{sample}.tsv"
        for sample in SAMPLES
    ]


CUSTOM_BLAST_NATIVE_FIELDS = [
    "qseqid", "sseqid", "qstart", "qend", "sstart", "send", "pident",
    "length", "slen", "evalue", "bitscore", "stitle",
]


rule run_custom_blast:
    input:
        original=assembly_for,
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
        db=f"{CUSTOM_BLAST_DB_ROOT}/.ready",
    output:
        raw=f"{RESULTS_DIR}/raw/custom_blast/{{sample}}.tsv",
    threads:
        int(tool_cfg("custom_blast").get("threads", 4))
    conda:
        env_path("blast.yaml")
    log:
        f"{RESULTS_DIR}/logs/custom_blast/{{sample}}.log"
    params:
        prefix=f"{CUSTOM_BLAST_DB_ROOT}/custom_amr",
        minid=float(tool_cfg("custom_blast").get("min_identity", 80)),
        mincov=float(tool_cfg("custom_blast").get("min_coverage", 80)),
        evalue=str(tool_cfg("custom_blast").get("evalue", "1e-20")),
        extra=str(tool_cfg("custom_blast").get("extra", "")),
    shell:
        r"""
        mkdir -p "$(dirname {output.raw:q})" "$(dirname {log:q})"
        blastn -query {input.assembly:q} -db {params.prefix:q} -num_threads {threads} \
            -perc_identity {params.minid} -evalue {params.evalue} -max_hsps 1 \
            -outfmt '6 qseqid sseqid qstart qend sstart send pident length slen evalue bitscore stitle' \
            {params.extra} 2> {log:q} \
          | awk -F '\t' -v OFS='\t' -v mincov={params.mincov} '($8/$9*100) >= mincov' \
          > {output.raw:q}
        """


rule raw_callset_custom_blast:
    input:
        expand(f"{RESULTS_DIR}/raw/custom_blast/{{sample}}.tsv", sample=SAMPLES),
    output:
        f"{RAW_CALLSET_DIR}/custom_blast.tsv",
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=custom_blast_raw_specs(),
        fields=CUSTOM_BLAST_NATIVE_FIELDS,
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --input {params.specs:q} \
            --fieldnames {params.fields:q} --output {output:q}
        """


rule normalize_custom_blast:
    input:
        raw=f"{RESULTS_DIR}/raw/custom_blast/{{sample}}.tsv",
    output:
        tsv=f"{RESULTS_DIR}/normalized/custom_blast/{{sample}}.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/custom_blast/{{sample}}.log"
    params:
        source=custom_source(),
        version=str(tool_cfg("custom_blast").get("database_version", "custom")),
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output.tsv:q})" "$(dirname {log:q})"
        python {params.script:q} --format blast --sample {wildcards.sample:q} \
            --source {params.source:q} --database-version {params.version:q} \
            --input {input.raw:q} --output {output.tsv:q} > {log:q} 2>&1
        """


rule detail_summary_custom_blast:
    input:
        expand(f"{RESULTS_DIR}/normalized/custom_blast/{{sample}}.tsv", sample=SAMPLES),
    output:
        temp(f"{TMP_DIR}/callsets/normalized/custom_blast.tsv"),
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
