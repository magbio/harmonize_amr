rule harmonize_amr:
    input:
        tables=LOCUS_CALLSET_FILES,
        variants=NORMALIZED_VARIANTS,
        variant_rules=NORMALIZED_VARIANT_RULES,
    output:
        HARMONIZE_GENERATED
    params:
        code_digest=script_digest("harmonize_amr.py", "harmonize_amr_common.py", "harmonize_loci.py",
                                  "harmonize_variants.py", "harmonize_amr_excel.py",
                                  "harmonize_amr_figure_data.py", "harmonize_amr_figures.py"),
        output_dir=HARM_DIR,
        overlap_cutoff=float(HARM_CFG.get("overlap_cutoff", 0.70)),
        ignore_strand=bool(HARM_CFG.get("ignore_strand", False)),
        source_priority=list(HARM_CFG.get("source_priority", [])),
        variant_source_priority=list(HARM_CFG.get("variant_source_priority", ["AMRFinderPlus", "PointFinder", "CARD-RGI"])),
        expected_samples=SAMPLES,
        fix_card_contig_suffix=bool(HARM_CFG.get("fix_card_contig_suffix", False)),
        figures=bool(HARM_CFG.get("figures", True)),
        figure_format=str(HARM_CFG.get("figure_format", "webp-pdf")),
        excel=bool(HARM_CFG.get("excel", True)),
        excel_name=str(HARM_CFG.get("excel_name", "harmonize_amr_results.xlsx")),
        force=True,
        verbose=False,
    conda:
        env_path("harmonize.yaml")
    log:
        integration=f"{RESULTS_DIR}/logs/harmonizeamr/harmonize_amr.log",
    script:
        script_path("harmonize_amr.py")
