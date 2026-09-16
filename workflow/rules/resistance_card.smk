"""CARD/RGI resistance rules."""


def rgi_args():
    cfg = tool_cfg("card_rgi")
    args = [
        "-t contig",
        f"-a {str(cfg.get('aligner', 'BLAST')).upper()}",
        f"-d {cfg.get('data_type', 'wgs')}",
    ]
    for key, flag in (
        ("include_loose", "--include_loose"),
        ("include_nudge", "--include_nudge"),
        ("low_quality", "--low_quality"),
    ):
        if bool(cfg.get(key, False)):
            args.append(flag)
    if str(cfg.get("extra", "")).strip():
        args.append(str(cfg["extra"]).strip())
    return " ".join(args)


def card_raw_specs():
    return [
        f"{sample}={RESULTS_DIR}/raw/card_rgi/{sample}/{sample}.txt"
        for sample in SAMPLES
    ]


rule run_card_rgi:
    input:
        original=assembly_for,
        assembly=f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta",
        ready=f"{CARD_DB_ROOT}/.ready",
    output:
        raw=f"{RESULTS_DIR}/raw/card_rgi/{{sample}}/{{sample}}.txt",
        json=f"{RESULTS_DIR}/raw/card_rgi/{{sample}}/{{sample}}.json",
    threads:
        int(tool_cfg("card_rgi").get("threads", 8))
    conda:
        env_path("rgi.yaml")
    log:
        f"{RESULTS_DIR}/logs/card_rgi/{{sample}}.log"
    params:
        db=CARD_DB_ROOT,
        prefix=lambda wc: f"{RESULTS_DIR}/raw/card_rgi/{wc.sample}/{wc.sample}",
        args=rgi_args(),
    shell:
        r"""
        mkdir -p "$(dirname {output.raw:q})" "$(dirname {log:q})"
        (cd {params.db:q} && rgi main --debug -i {input.assembly:q} \
            -o {params.prefix:q} -n {threads} --local --clean {params.args}) > {log:q} 2>&1
        ! grep -q 'BLAST Database error' {log:q}
        """


rule raw_callset_card_rgi:
    input:
        expand(
            f"{RESULTS_DIR}/raw/card_rgi/{{sample}}/{{sample}}.txt",
            sample=SAMPLES,
        ),
    output:
        f"{RAW_CALLSET_DIR}/card_rgi.tsv",
    conda:
        env_path("common.yaml")
    params:
        script=script_path("concatenate_raw_callsets.py"),
        code_digest=script_digest("concatenate_raw_callsets.py"),
        specs=card_raw_specs(),
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} --input {params.specs:q} --output {output:q}
        """


rule normalize_card_rgi:
    input:
        raw=f"{RESULTS_DIR}/raw/card_rgi/{{sample}}/{{sample}}.txt",
        card_json=f"{CARD_DB_ROOT}/localDB/card.json",
        version=f"{CARD_DB_ROOT}/version.txt",
    output:
        tsv=f"{RESULTS_DIR}/normalized/card_rgi/{{sample}}.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/card_rgi/{{sample}}.log"
    params:
        script=script_path("normalize_hits.py"),
        code_digest=script_digest("normalize_hits.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output.tsv:q})" "$(dirname {log:q})"
        python {params.script:q} \
            --format rgi \
            --sample {wildcards.sample:q} \
            --input {input.raw:q} \
            --output {output.tsv:q} \
            --card-json {input.card_json:q} \
            --database-version-file {input.version:q} \
            > {log:q} 2>&1
        """
        
rule detail_summary_card_rgi:
    input:
        expand(f"{RESULTS_DIR}/normalized/card_rgi/{{sample}}.tsv", sample=SAMPLES),
    output:
        temp(f"{TMP_DIR}/callsets/normalized/card_rgi.tsv"),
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
