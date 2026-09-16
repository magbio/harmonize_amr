"""Resistance-callset orchestration.

Persistent cohort callsets are organized by data state and biological type:

* ``raw/callsets`` contains cohort concatenations of native caller tables;
* ``normalized/callsets/loci`` contains interval/gene evidence; and
* ``normalized/callsets/variants`` is created by the variant-normalization
  stage for atomic sequence-variant evidence.

The combined normalized caller tables used to split loci from variants are
implementation intermediates and therefore live under ``tmp``.
"""


def normalized_cohort_inputs():
    callsets = []
    if AMRFINDER_ENABLED:
        callsets.append(f"{TMP_DIR}/callsets/normalized/amrfinderplus.tsv")
    if RGI_ENABLED:
        callsets.append(f"{TMP_DIR}/callsets/normalized/card_rgi.tsv")
    if RESFINDER_ENABLED:
        callsets.append(f"{TMP_DIR}/callsets/normalized/resfinder.tsv")
    if ABRICATE_ENABLED:
        callsets.extend(
            f"{TMP_DIR}/callsets/normalized/abricate_{db}.tsv"
            for db in ABRICATE_DBS
        )
    if CUSTOM_BLAST_ENABLED:
        callsets.append(f"{TMP_DIR}/callsets/normalized/custom_blast.tsv")
    return list(dict.fromkeys([*callsets, *EXTRA_NORMALIZED_CALLSETS]))


NORMALIZED_COHORT_INPUTS = normalized_cohort_inputs()
LOCUS_CALLSET_DIR = f"{RESULTS_DIR}/normalized/callsets/loci"
LOCUS_CALLSET_FILES = [
    f"{LOCUS_CALLSET_DIR}/{Path(path).name}"
    for path in NORMALIZED_COHORT_INPUTS
]

if len(LOCUS_CALLSET_FILES) != len(set(LOCUS_CALLSET_FILES)):
    raise WorkflowError(
        "Two normalized inputs have the same basename and cannot both be exposed "
        "under normalized/callsets/loci. Rename one external callset."
    )


RAW_CALLSET_DIR = f"{RESULTS_DIR}/raw/callsets"
RAW_CALLSET_FILES = []
if AMRFINDER_ENABLED:
    RAW_CALLSET_FILES.append(f"{RAW_CALLSET_DIR}/amrfinderplus.tsv")
if RGI_ENABLED:
    RAW_CALLSET_FILES.append(f"{RAW_CALLSET_DIR}/card_rgi.tsv")
if RESFINDER_ENABLED:
    RAW_CALLSET_FILES.extend([
        f"{RAW_CALLSET_DIR}/resfinder.tsv",
        f"{RAW_CALLSET_DIR}/pointfinder.tsv",
    ])
if ABRICATE_ENABLED:
    RAW_CALLSET_FILES.extend(
        f"{RAW_CALLSET_DIR}/abricate_{db}.tsv"
        for db in ABRICATE_DBS
    )
if CUSTOM_BLAST_ENABLED:
    RAW_CALLSET_FILES.append(f"{RAW_CALLSET_DIR}/custom_blast.tsv")


LOCUS_EXCLUDED_FEATURE_TYPES = {"point_mutation", "mutation_set", "variant"}


rule organize_locus_callsets:
    input:
        NORMALIZED_COHORT_INPUTS
    output:
        LOCUS_CALLSET_FILES
    run:
        """Write interval-only normalized cohort callsets."""

        for source, destination in zip(input, output):
            source_path = Path(str(source))
            destination_path = Path(str(destination))
            destination_path.parent.mkdir(parents=True, exist_ok=True)

            with source_path.open("r", encoding="utf-8-sig", newline="") as in_handle:
                reader = csv.DictReader(in_handle, delimiter="\t")
                if not reader.fieldnames:
                    raise WorkflowError(f"Normalized callset has no header: {source_path}")
                if "feature_type" not in reader.fieldnames:
                    raise WorkflowError(
                        f"Normalized callset is missing feature_type: {source_path}"
                    )

                with destination_path.open("w", encoding="utf-8", newline="") as out_handle:
                    writer = csv.DictWriter(
                        out_handle,
                        fieldnames=reader.fieldnames,
                        delimiter="\t",
                        lineterminator="\n",
                        extrasaction="ignore",
                    )
                    writer.writeheader()
                    for row in reader:
                        feature_type = str(row.get("feature_type", "")).strip().casefold()
                        if feature_type in LOCUS_EXCLUDED_FEATURE_TYPES:
                            continue
                        writer.writerow(row)
