"""Common preparation rules."""


rule prepare_assembly:
    input:
        assembly=assembly_for,
    output:
        fasta=temp(f"{PREPARED_ASSEMBLY_DIR}/{{sample}}.fasta"),
        mapping=f"{HEADER_MAP_DIR}/{{sample}}.header_map.tsv",
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/prepare/{{sample}}.log"
    params:
        script=script_path("prepare_assembly.py"),
        code_digest=script_digest("prepare_assembly.py"),
    shell:
        r"""
        mkdir -p "$(dirname {output.fasta:q})" "$(dirname {output.mapping:q})" "$(dirname {log:q})"
        python {params.script:q} --input {input.assembly:q} \
            --output {output.fasta:q} --map {output.mapping:q} > {log:q} 2>&1
        """
