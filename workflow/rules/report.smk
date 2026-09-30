def version_inputs():
    paths = []
    if AMRFINDER_ENABLED:
        paths.append(f"{AMRFINDER_DB_ROOT}/version.txt")
    if RGI_ENABLED:
        paths.append(f"{CARD_DB_ROOT}/version.txt")
    if RESFINDER_ENABLED:
        paths.append(f"{RESFINDER_DB_ROOT}/version.txt")
    if ABRICATE_ENABLED:
        paths.extend([f"{DB_DIR}/abricate_version.txt", f"{DB_DIR}/abricate_manifest.tsv"])
    if CUSTOM_BLAST_ENABLED:
        paths.append(f"{CUSTOM_BLAST_DB_ROOT}/custom_blast_version.txt")
    paths.extend(EXTRA_PROVENANCE_FILES)
    return list(dict.fromkeys(paths))


rule collect_versions:
    input:
        provenance=version_inputs(),
        harmonize_script=script_path("harmonize_amr.py"),
        collector=script_path("collect_versions.py"),
        workflow_version_file=wf_path("VERSION"),
    output:
        VERSION_MANIFEST,
    conda:
        env_path("common.yaml")
    params:
        workflow_version=WORKFLOW_VERSION,
    shell:
        r"""
        python {input.collector:q} \
            --output {output:q} \
            --workflow-version {params.workflow_version:q} \
            --harmonize-script {input.harmonize_script:q} \
            {input.provenance:q}
        """


rule render_harmonize_report:
    input:
        generated=HARMONIZE_GENERATED,
        versions=VERSION_MANIFEST,
        samples=SAMPLES_FILE,
        raw_callsets=RAW_CALLSET_FILES,
    output:
        REPORT_HTML,
    conda:
        env_path("common.yaml")
    params:
        directory=HARM_DIR,
        title=str(config.get("report", {}).get("title", "HarmonizeAMR resistance report")),
        script=script_path("render_report.py"),
        code_digest=script_digest("render_report.py"),
    shell:
        r"""
        python {params.script:q} \
            --results-dir {params.directory:q} \
            --versions {input.versions:q} \
            --samples {input.samples:q} \
            --raw-callsets {input.raw_callsets:q} \
            --title {params.title:q} \
            --output {output:q}
        """
