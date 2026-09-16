"""Variant-callset and PointFinder rule normalization.

AMRFinderPlus and CARD-RGI variant rows are extracted from the combined
normalized caller intermediates, while PointFinder is normalized from the
structured per-sample ResFinder JSON output.  Persistent source-level variant
callsets are written under ``normalized/callsets/variants``.  The combined
variant file used by HarmonizeAMR is temporary; PointFinder phenotype rules are
persistent normalized database knowledge under ``normalized/variant_rules``.
"""


def pointfinder_json_inputs():
    if not RESFINDER_ENABLED:
        return []
    return expand(
        f"{RESULTS_DIR}/raw/resfinder/{{sample}}/{{sample}}.json",
        sample=SAMPLES,
    )


def pointfinder_json_specs():
    if not RESFINDER_ENABLED:
        return []
    return [
        f"{sample}={RESULTS_DIR}/raw/resfinder/{sample}/{sample}.json"
        for sample in SAMPLES
    ]


def pointfinder_sample_species_specs():
    if not RESFINDER_ENABLED:
        return []
    default_species = str(tool_cfg("resfinder").get("species", "Other")).strip() or "Other"
    return [
        f"{sample}={sample_field(sample, 'resfinder_species', default_species)}"
        for sample in SAMPLES
    ]


def amrfinder_sample_species_specs():
    if not AMRFINDER_ENABLED:
        return []
    default_species = str(
        tool_cfg("amrfinderplus").get("organism_default", "")
    ).strip()
    specs = []
    for sample in SAMPLES:
        species = sample_field(
            sample,
            "amrfinder_organism",
            default_species,
        )
        if str(species).strip():
            specs.append(f"{sample}={species}")
    return specs


def variant_expected_sources():
    sources = []
    if AMRFINDER_ENABLED:
        sources.append("AMRFinderPlus")
    if RGI_ENABLED:
        sources.append("CARD-RGI")
    if RESFINDER_ENABLED:
        sources.append("PointFinder")
    return sources


rule normalize_variant_callsets:
    input:
        callsets=NORMALIZED_COHORT_INPUTS,
        pointfinder_json=pointfinder_json_inputs(),
        pointfinder_db=(f"{RESFINDER_DB_ROOT}/.ready" if RESFINDER_ENABLED else []),
        card_json=(f"{CARD_DB_ROOT}/localDB/card.json" if RGI_ENABLED else []),
    output:
        source_callsets=VARIANT_CALLSET_FILES,
        pointfinder_per_sample=POINTFINDER_NORMALIZED_FILES,
        variants=temp(NORMALIZED_VARIANTS),
        rules=(NORMALIZED_VARIANT_RULES if RESFINDER_ENABLED else temp(NORMALIZED_VARIANT_RULES)),
    conda:
        env_path("common.yaml")
    log:
        f"{RESULTS_DIR}/logs/normalize/variants.log"
    params:
        script=script_path("normalize_variants.py"),
        code_digest=script_digest("normalize_variants.py"),
        pointfinder_specs=pointfinder_json_specs(),
        sample_species=pointfinder_sample_species_specs(),
        amrfinder_species=amrfinder_sample_species_specs(),
        expected_sources=variant_expected_sources(),
        expected_samples=(SAMPLES if RESFINDER_ENABLED else []),
        pointfinder_db_arg=(
            "--pointfinder-db-root " + q(f"{RESFINDER_DB_ROOT}/pointfinder_db")
            if RESFINDER_ENABLED else ""
        ),
        card_json_arg=(
            "--card-json " + q(f"{CARD_DB_ROOT}/localDB/card.json")
            if RGI_ENABLED else ""
        ),
        output_source_dir=VARIANT_CALLSET_DIR,
        output_pointfinder_dir=POINTFINDER_NORMALIZED_DIR,
        pointfinder_output_arg=(
            "--output-pointfinder-dir " + q(POINTFINDER_NORMALIZED_DIR)
            if RESFINDER_ENABLED else ""
        ),
    shell:
        r"""
        mkdir -p {params.output_source_dir:q} {params.output_pointfinder_dir:q} \
            "$(dirname {output.variants:q})" "$(dirname {output.rules:q})" "$(dirname {log:q})"
        python {params.script:q} \
            --callset {input.callsets:q} \
            --pointfinder-json {params.pointfinder_specs:q} \
            --sample-species {params.sample_species:q} \
            --amrfinder-species {params.amrfinder_species:q} \
            --expected-source {params.expected_sources:q} \
            --expected-sample {params.expected_samples:q} \
            {params.pointfinder_db_arg} \
            {params.card_json_arg} \
            --output-source-dir {params.output_source_dir:q} \
            {params.pointfinder_output_arg} \
            --output-variants {output.variants:q} \
            --output-rules {output.rules:q} > {log:q} 2>&1
        """
