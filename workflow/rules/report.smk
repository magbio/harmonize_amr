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
        paths.append(f"{DB_DIR}/custom_blast_version.txt")
    paths.extend(EXTRA_PROVENANCE_FILES)
    return list(dict.fromkeys(paths))


rule collect_versions:
    input:
        provenance=version_inputs(),
        code=[str(path) for path in sorted((WORKFLOW_DIR / "scripts").glob("*.py"))]
             + [str(path) for path in sorted((WORKFLOW_DIR / "rules").glob("*.smk"))]
             + [str(path) for path in sorted((WORKFLOW_DIR / "envs").glob("*.yaml"))]
             + [str(WORKFLOW_DIR / "Snakefile"), wf_path("VERSION"), wf_path("environment.yaml")],
    output:
        VERSION_MANIFEST,
    conda:
        env_path("common.yaml")
    params:
        workflow_version=WORKFLOW_VERSION,
        harmonize_script=script_path("harmonize_amr.py"),
        script=script_path("collect_versions.py"),
        code_digest=script_digest("collect_versions.py"),
        software=" ".join("--software " + q(spec) for spec in [
            f"launcher={script_path('run_harmonize_amr.py')}",
            f"workflow_definition={WORKFLOW_DIR / 'Snakefile'}",
            *[f"module_{name}={script_path(name + '.py')}" for name in (
                "harmonize_amr_common", "harmonize_loci", "harmonize_variants",
                "harmonize_amr_figure_data", "workflow_runtime", "validate_workflow")],
            f"normalizer={script_path('normalize_hits.py')}",
            f"variant_normalizer={script_path('normalize_variants.py')}",
            f"raw_callset_concatenator={script_path('concatenate_raw_callsets.py')}",
            f"assembly_preparation={script_path('prepare_assembly.py')}",
            f"callset_validator={script_path('validate_callsets.py')}",
            f"variant_callset_validator={script_path('validate_variant_callsets.py')}",
            f"excel_export={script_path('harmonize_amr_excel.py')}",
            f"figure_export={script_path('harmonize_amr_figures.py')}",
            f"report_renderer={script_path('render_report.py')}",
            f"provenance_collector={script_path('collect_versions.py')}",
            *[
                f"rule_{path.stem}={path}"
                for path in sorted((WORKFLOW_DIR / "rules").glob("*.smk"))
            ],
            f"launcher_environment={wf_path('environment.yaml')}",
            *[
                f"environment_{path.stem}={path}"
                for path in sorted((WORKFLOW_DIR / "envs").glob("*.yaml"))
            ],
        ]),
    shell:
        r"""
        mkdir -p "$(dirname {output:q})"
        python {params.script:q} \
            --output {output:q} \
            --workflow-version {params.workflow_version:q} \
            --harmonize-script {params.harmonize_script:q} \
            {params.software} \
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
