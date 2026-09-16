"""ABRicate resistance rules for all configured databases."""


def abricate_raw_specs(db):
    return [
        f"{sample}={RESULTS_DIR}/raw/abricate/{db}/{sample}.tsv"
        for sample in SAMPLES
    ]


rule run_abricate:
    input:
        original=assembly_for,
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
        manifest=f"{DB_DIR}/abricate_manifest.tsv",
        db=f"{ABRICATE_DB_ROOT}/.ready",
    output:
        raw=f"{RESULTS_DIR}/raw/abricate/{{db}}/{{sample}}.tsv",
    threads:
        int(tool_cfg("abricate").get("threads", 4))
    conda:
        env_path("abricate.yaml")
    log:
        f"{RESULTS_DIR}/logs/abricate/{{db}}/{{sample}}.log"
    params:
        datadir=ABRICATE_DB_ROOT,
        minid=float(tool_cfg("abricate").get("min_identity", 80)),
        mincov=float(tool_cfg("abricate").get("min_coverage", 80)),
        extra=str(tool_cfg("abricate").get("extra", "")),
    wildcard_constraints:
        db="|".join(re.escape(db) for db in ABRICATE_DBS) if ABRICATE_DBS else r"a^",
    shell:
        r"""
        mkdir -p "$(dirname {output.raw:q})" "$(dirname {log:q})"
        export PERL5LIB=""
        abricate --nopath --db {wildcards.db:q} --datadir {params.datadir:q} \
            --threads {threads} --minid {params.minid} --mincov {params.mincov} \
            {params.extra} {input.assembly:q} > {output.raw:q} 2> {log:q}
        """


rule raw_callset_abricate:
    input:
        lambda wc: expand(
            f"{RESULTS_DIR}/raw/abricate/{{db}}/{{sample}}.tsv",
            db=[wc.db], sample=SAMPLES,
        ),
    output:
        f"{RAW_CALLSET_DIR}/abricate_{{db}}.tsv",
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=lambda wc: abricate_raw_specs(wc.db),
    wildcard_constraints:
        db="|".join(re.escape(db) for db in ABRICATE_DBS) if ABRICATE_DBS else r"a^",
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --input {params.specs:q} --output {output:q}
        """


rule normalize_abricate:
    input:
        raw=f"{RESULTS_DIR}/raw/abricate/{{db}}/{{sample}}.tsv",
        manifest=f"{DB_DIR}/abricate_manifest.tsv",
    output:
        tsv=f"{RESULTS_DIR}/normalized/abricate/{{db}}/{{sample}}.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/abricate/{{db}}/{{sample}}.log"
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    wildcard_constraints:
        db="|".join(re.escape(db) for db in ABRICATE_DBS) if ABRICATE_DBS else r"a^",
    shell:
        r"""
        mkdir -p "$(dirname {output.tsv:q})" "$(dirname {log:q})"
        python {params.script:q} --format abricate --sample {wildcards.sample:q} \
            --database-label {wildcards.db:q} \
            --database-version-manifest {input.manifest:q} \
            --database-version-key {wildcards.db:q} \
            --input {input.raw:q} --output {output.tsv:q} > {log:q} 2>&1
        """


rule detail_summary_abricate:
    input:
        lambda wc: expand(
            f"{RESULTS_DIR}/normalized/abricate/{{db}}/{{sample}}.tsv",
            db=[wc.db], sample=SAMPLES,
        ),
    output:
        temp(f"{TMP_DIR}/callsets/normalized/abricate_{{db}}.tsv"),
    conda:
        env_path("common.yaml")
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    wildcard_constraints:
        db="|".join(re.escape(db) for db in ABRICATE_DBS) if ABRICATE_DBS else r"a^",
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --merge {input:q} --output {output:q}
        """
