AMRFINDER_DB_ROOT = f"{DB_DIR}/amrfinderplus"
CARD_DB_ROOT = f"{DB_DIR}/card_rgi"
RESFINDER_DB_ROOT = f"{DB_DIR}/resfinder_db"
CUSTOM_BLAST_DB_ROOT = f"{DB_DIR}/custom_blast"
ABRICATE_DB_ROOT = f"{DB_DIR}/abricate"
ABRICATE_STATUS_DIR = f"{DB_DIR}/.abricate_status"

RESFINDER_DATABASES = {
    "resfinder_db": {
        "url": str(config.get("databases", {}).get("resfinder", {}).get(
            "url", "https://bitbucket.org/genomicepidemiology/resfinder_db.git"
        )),
        "revision": str(config.get("databases", {}).get("resfinder", {}).get("revision", "2.6.0")),
    },
    "pointfinder_db": {
        "url": str(config.get("databases", {}).get("resfinder", {}).get(
            "pointfinder_url", "https://bitbucket.org/genomicepidemiology/pointfinder_db.git"
        )),
        "revision": str(config.get("databases", {}).get("resfinder", {}).get("pointfinder_revision", "master")),
    },
    "disinfinder_db": {
        "url": str(config.get("databases", {}).get("resfinder", {}).get(
            "disinfinder_url", "https://bitbucket.org/genomicepidemiology/disinfinder_db.git"
        )),
        "revision": str(config.get("databases", {}).get("resfinder", {}).get("disinfinder_revision", "master")),
    },
}
RESFINDER_COMPONENTS = list(RESFINDER_DATABASES)


rule setup_amrfinderplus_db:
    output:
        ready=f"{AMRFINDER_DB_ROOT}/.ready",
        version=f"{AMRFINDER_DB_ROOT}/version.txt",
    conda:
        env_path("amrfinderplus.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/amrfinderplus.log"
    params:
        root=AMRFINDER_DB_ROOT,
        do_update="true" if bool(config.get("databases", {}).get("amrfinderplus", {}).get("update", False)) else "false",
    shell:
        r"""
        mkdir -p {params.root:q} "$(dirname {log:q})"

        if {params.do_update}; then
            amrfinder_update  --force_update -d {params.root:q} > {log:q} 2>&1
        fi

        amrfinder -d {params.root:q}/latest -V > {log:q} 2>&1
        grep 'Software version:' {log:q} | sed 's/Software version:/amrfinderplus version:/' > {output.version:q}
        grep 'Database version:' {log:q} | sed 's/Database version:/amrfinderplus DB version:/' >> {output.version:q}

        touch {output.ready:q}
        """

rule setup_card_db:
    output:
        db=directory(f"{CARD_DB_ROOT}/localDB"),
        json=f"{CARD_DB_ROOT}/localDB/card.json",
        loaded=f"{CARD_DB_ROOT}/.loaded",
        version=f"{CARD_DB_ROOT}/version.txt",
    conda:
        env_path("rgi.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/card_rgi.log"
    params:
        root=CARD_DB_ROOT,
    shell:
        r"""
        mkdir -p {params.root:q} "$(dirname {log:q})"
        (cd {params.root:q} && rgi auto_load --local --debug --clean) > {log:q} 2>&1

        printf 'RGI %s\nCARD %s\n' \
            "$(rgi main -v 2>&1 | tail -n 1)" \
            "$(cd {params.root:q} && rgi database --version --local 2>&1 | tail -n 1)" \
            > {output.version:q}
        touch {output.loaded:q}
        """


rule init_card_rgi:
    input:
        db=f"{CARD_DB_ROOT}/localDB",
        loaded=f"{CARD_DB_ROOT}/.loaded",
    output:
        ready=f"{CARD_DB_ROOT}/.ready",
    conda:
        env_path("rgi.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/card_rgi_init.log"
    params:
        root=CARD_DB_ROOT,
        tmp=f"{TMP_DIR}/card_rgi_init",
    shell:
        r"""
        mkdir -p {params.tmp:q} "$(dirname {log:q})"
        printf '>rgi_init\nATG' > {params.tmp:q}/init.fasta
        printf 'GCT%.0s' $(seq 1 300) >> {params.tmp:q}/init.fasta
        printf 'TAA\n' >> {params.tmp:q}/init.fasta
        (cd {params.root:q} && rgi main -i {params.tmp:q}/init.fasta \
            -o {params.tmp:q}/init -n 1 --local --clean --low_quality) > {log:q} 2>&1
        test -s {params.root:q}/localDB/protein.db.pin
        touch {output.ready:q}
        """


rule setup_resfinder_component:
    output:
        db=directory(f"{RESFINDER_DB_ROOT}/{{component}}"),
        version=f"{RESFINDER_DB_ROOT}/versions/{{component}}.txt",
    conda:
        env_path("resfinder.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/resfinder_{{component}}.log"
    params:
        url=lambda wc: RESFINDER_DATABASES[wc.component]["url"],
        revision=lambda wc: RESFINDER_DATABASES[wc.component]["revision"],
    wildcard_constraints:
        component="|".join(RESFINDER_COMPONENTS),
    shell:
        r"""
        mkdir -p "$(dirname {output.db:q})" "$(dirname {output.version:q})" "$(dirname {log:q})"
        if [ -d {output.db:q}/.git ]; then
            git -C {output.db:q} fetch --tags --prune > {log:q} 2>&1
        else
            git clone {params.url:q} {output.db:q} > {log:q} 2>&1
        fi
        git -C {output.db:q} checkout --force {params.revision:q} >> {log:q} 2>&1
        git -C {output.db:q} reset --hard origin/{params.revision:q} >> {log:q} 2>&1 || true
        (cd {output.db:q} && python INSTALL.py) >> {log:q} 2>&1
        printf '%s\t%s\n' {wildcards.component:q} "$(git -C {output.db:q} rev-parse HEAD)" > {output.version:q}
        """


rule setup_resfinder_db:
    input:
        versions=expand(
            f"{RESFINDER_DB_ROOT}/versions/{{component}}.txt",
            component=RESFINDER_COMPONENTS,
        ),
    output:
        ready=f"{RESFINDER_DB_ROOT}/.ready",
        version=f"{RESFINDER_DB_ROOT}/version.txt",
    conda:
        env_path("resfinder.yaml")
    shell:
        r"""
        printf 'ResFinder %s\n' "$(python -m resfinder -v 2>&1 | tail -n 1)" > {output.version:q}
        cat {input.versions:q} >> {output.version:q}
        touch {output.ready:q}
        """


rule setup_abricate_db:
    output:
        db=directory(f"{ABRICATE_DB_ROOT}/{{db}}"),
        status=f"{ABRICATE_STATUS_DIR}/{{db}}.tsv",
    conda:
        env_path("abricate.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/abricate_{{db}}.log"
    params:
        root=ABRICATE_DB_ROOT,
    wildcard_constraints:
        db="|".join(re.escape(db) for db in ABRICATE_DBS) if ABRICATE_DBS else r"a^",
    shell:
        r"""
        mkdir -p {params.root:q} "$(dirname {output.status:q})" "$(dirname {log:q})"
        if abricate-get_db --db {wildcards.db:q} --dbdir {params.root:q} --force > {log:q} 2>&1; then
            state=updated
        elif builtin="$(dirname "$(command -v abricate)")/../db/{wildcards.db}"; [ -d "$builtin" ]; then
            mkdir -p {output.db:q}
            cp -a "$builtin"/. {output.db:q}/
            state=fallback
        else
            mkdir -p {output.db:q}
            state=failed
        fi
        printf '%s\t%s\n' {wildcards.db:q} "$state" > {output.status:q}
        """


rule abricate_manifest:
    input:
        dbs=expand(f"{ABRICATE_DB_ROOT}/{{db}}", db=ABRICATE_DBS),
        statuses=expand(f"{ABRICATE_STATUS_DIR}/{{db}}.tsv", db=ABRICATE_DBS),
    output:
        ready=f"{ABRICATE_DB_ROOT}/.ready",
        manifest=f"{DB_DIR}/abricate_manifest.tsv",
        version=f"{DB_DIR}/abricate_version.txt",
        status=f"{DB_DIR}/abricate_update_status.tsv",
    conda:
        env_path("abricate.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/abricate.log"
    params:
        root=ABRICATE_DB_ROOT,
    shell:
        r"""
        mkdir -p "$(dirname {log:q})"
        printf 'database\tstatus\n' > {output.status:q}
        cat {input.statuses:q} >> {output.status:q}
        abricate --version > {output.version:q}
        abricate --datadir {params.root:q} --list > {output.manifest:q} 2> {log:q}
        if grep -q $'\tfailed$' {output.status:q}; then exit 1; fi
        abricate --datadir {params.root:q} --check >> {log:q} 2>&1
        touch {output.ready:q}
        """


rule custom_blast_db:
    input:
        fasta=lambda wc: configured_file(tool_cfg("custom_blast").get("fasta", "")),
    output:
        ready=f"{CUSTOM_BLAST_DB_ROOT}/.ready",
        version=f"{DB_DIR}/custom_blast_version.txt",
    conda:
        env_path("blast.yaml")
    log:
        f"{RESULTS_DIR}/logs/database/custom_blast.log"
    params:
        root=CUSTOM_BLAST_DB_ROOT,
        label=str(tool_cfg("custom_blast").get("label", "CustomAMR")),
        dbver=str(tool_cfg("custom_blast").get("database_version", "custom")),
    shell:
        r"""
        mkdir -p {params.root:q} "$(dirname {log:q})"
        makeblastdb -in {input.fasta:q} -dbtype nucl -parse_seqids \
            -out {params.root:q}/custom_amr > {log:q} 2>&1
        makeblastdb -version | head -n 1 | awk -v label={params.label:q} -v dbver={params.dbver:q} \
            '{{print label " (DB version " dbver "; " $0 ")"}}' > {output.version:q}
        touch {output.ready:q}
        """
