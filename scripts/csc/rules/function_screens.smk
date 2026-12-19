"""Function annotation of the CSC route (second paper; Anbu 2026-12-04): the first manuscript's function steps, in its
order and with its settings, on every sample's set B contigs of at least 500 bp (Kraken2 bacteria + unclassified)
and on its refined bins. No new analysis; scripts/csc/function_screens.py only calls the first manuscript's functions.

Contigs, per sample (target `csc_function_screens`, job scripts/csc/run_function.sh <sample>):
  csc_function_contig_select  the proteins the plant screens called (pyrodigal meta mode on set B, long >= 1,500 bp +
                              short 500-1,499 bp; plant_association_markers.public_genes), all >= 500 bp as one set
                              (public_bat_function_set_b.select; the first manuscript reused the plant marker runs'
                              proteins in the same way), with the set B denominators.
  csc_function_contig_eggnog  eggNOG-mapper, DIAMOND mode, eggNOG 5.0.2, --sensmode / --block_size / --index_chunks of
                              config funcgen (public_bat_function_set_b_annotation, contig_function_annotation).
  csc_function_contig_tables  public_bat_function_set_b genetable + tables: S5e marker-family counts per sample (genes,
                              genes per Mb, depth-weighted by the contig's samtools mean depth, genes in analysis-set
                              bins), plant-association KEGG / CAZy functions per Mb, totals; and the 60 animals' per-sample
                              CAZy family / KEGG KO tables (contig_function_annotation.tables). Pfam domains stay in
                              eggnog.annotations.tsv.gz (column PFAMs), as in the first manuscript.
  csc_function_bin_genes      funcgen_genes: pyrodigal single-genome mode per refined bin (table 4 / 11 rule of funcgen).
Bins, once per job set after its GTDB-Tk job (target `csc_function_set`, run_function.sh --set <batch|ALL>), as funcgen
ran them over all bins together:
  csc_function_set_eggnog     funcgen_eggnog: one eggNOG-mapper job over all bins' proteins.
  csc_function_set_kegg       funcgen_kegg_modules: KEGG module completeness (kegg-pathways-completeness 1.4.4).
  csc_function_set_tables     funcgen_tables (per bin, KO, module, COG, CAZy, Pfam gene counts, GTDB-Tk names) and
                              bin_function_table (the host-related function catalogue config/function_catalogue.tsv,
                              the three specialist calls of config bin_function_table.specialist). Its columns that need
                              bin_omes / bin_roles / bin_domain_check (per-set resistance, PHI-base lens, geNomad joins,
                              not in the CSC route yet) are NA, listed in csc_not_computed.tsv.
Outputs: results/public_bats_csc/function/runs/<sample>/{contigs,bins}/ and function/sets/<set>/.
"""
CSCF = CSC_FUNCTION
FNW = f"{RESULTS}/function"
FN_SCRIPT = "scripts/csc/function_screens.py"
FN_SETTINGS = json.dumps(
    {
        "sample_sheet": "config/csc/samples.tsv",
        "public_dir": PBR,
        "script_dir": f"{workflow.basedir}/scripts",
        "function_dir": FNW,
        "min_contig_bp": CSC_CONTIG_SCREENS["min_contig_bp"],
        "short_contig_bp": config["plant_association_markers"]["short_contig_bp"],
        "domains": config["contig_rules"]["contig_set"]["domains"],
        "set_label": config["contig_rules"]["contig_set"]["label"],
        "cohort": CSCF["cohort"],
        "host_group": CSCF["host_group"],
        "host_group_key": CSCF["host_group_key"],
        "family_definitions": config["public_bat_function_set_b"]["family_definitions"],
        "expected_families": config["public_bat_function_set_b"]["expected_families"],
        "plant_definitions": config["public_bat_function_set_b"]["plant_definitions"],
        "catalogue": config["bin_function_table"]["catalogue"],
        "quality": config["binning"]["quality"],
        "analysis_qualities": config["binning"]["analysis_qualities"],
        "set_samples": (CSC_FUNCTION_SET or {}).get("samples", []),
    },
    separators=(",", ":"),
)
FN_EMAPPER = (
    "emapper.py -i {input.faa} --itype proteins -m diamond --sensmode {params.sensmode} "
    "--block_size {params.block_size} --index_chunks {params.index_chunks} --data_dir {params.data} "
    "--output {params.prefix} --output_dir {params.work} --temp_dir {params.work} --cpu {threads} --override"
)


rule csc_function_contig_select:
    input:
        long=f"{PLS}/runs/{{run}}/genes/long/{{run}}.faa",
        short=f"{PLS}/runs/{{run}}/genes/short/{{run}}.faa",
        labels=f"{PBR}/{{run}}/contig_labels.tsv.gz",
        report=f"{PBR}/{{run}}/kraken2/report.txt",
        kraken=f"{PBR}/{{run}}/kraken2/contigs.tsv.gz",
        script=FN_SCRIPT,
    output:
        faa=temp(f"{FNW}/runs/{{run}}/contigs/primary.faa"),
        selected=temp(f"{FNW}/runs/{{run}}/contigs/primary.selected.tsv"),
        selected_cfa=temp(f"{FNW}/runs/{{run}}/contigs/primary.selected_cfa.tsv"),
        denom=f"{FNW}/runs/{{run}}/contigs/denominators.tsv",
        sources=f"{FNW}/runs/{{run}}/contigs/protein_sources.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        settings=FN_SETTINGS,
        out=f"{FNW}/runs/{{run}}/contigs",
    log:
        f"{LOGS}/function/{{run}}.contig_select.log",
    benchmark:
        f"{BENCH}/function/{{run}}.contig_select.tsv"
    shell:
        "python -I {input.script} select '{params.settings}' {wildcards.run} {input.long} {input.short} {params.out} "
        "> {log} 2>&1"


rule csc_function_contig_eggnog:
    input:
        faa=f"{FNW}/runs/{{run}}/contigs/primary.faa",
    output:
        temp(f"{FNW}/runs/{{run}}/contigs/eggnog.annotations.tsv"),
    wildcard_constraints:
        run=PB_RUN,
    params:
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        prefix="contigs",
        work=f"{FNW}/runs/{{run}}/contigs/emapper",
    log:
        f"{LOGS}/function/{{run}}.contig_eggnog.log",
    benchmark:
        f"{BENCH}/function/{{run}}.contig_eggnog.tsv"
    threads: CSCF["threads"]
    resources:
        mem_mb=FG["eggnog_mem_mb"],
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; " + FN_EMAPPER + "; "
        "mv {params.work}/contigs.emapper.annotations {output}; rm -rf {params.work}) > {log} 2>&1"


rule csc_function_contig_tables:
    input:
        selected=f"{FNW}/runs/{{run}}/contigs/primary.selected.tsv",
        selected_cfa=f"{FNW}/runs/{{run}}/contigs/primary.selected_cfa.tsv",
        denom=f"{FNW}/runs/{{run}}/contigs/denominators.tsv",
        annotations=f"{FNW}/runs/{{run}}/contigs/eggnog.annotations.tsv",
        coverage=f"{PBR}/{{run}}/coverage.tsv.gz",
        checkm2=f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv",
        families=config["public_bat_function_set_b"]["family_definitions"],
        plant=config["public_bat_function_set_b"]["plant_definitions"],
        script=FN_SCRIPT,
    output:
        genes=f"{FNW}/runs/{{run}}/contigs/contig_genes.tsv.gz",
        annotations=f"{FNW}/runs/{{run}}/contigs/eggnog.annotations.tsv.gz",
        s5e=f"{FNW}/runs/{{run}}/contigs/s5e_marker_counts_by_animal.tsv",
        plant=f"{FNW}/runs/{{run}}/contigs/plant_functions_by_animal.tsv",
        totals=f"{FNW}/runs/{{run}}/contigs/totals_by_animal.tsv",
        cazy=f"{FNW}/runs/{{run}}/contigs/cazy_families_by_sample.tsv",
        kos=f"{FNW}/runs/{{run}}/contigs/kegg_ko_by_sample.tsv",
        summary=f"{FNW}/runs/{{run}}/contigs/summary_by_sample.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        settings=FN_SETTINGS,
        out=f"{FNW}/runs/{{run}}/contigs",
    log:
        f"{LOGS}/function/{{run}}.contig_tables.log",
    benchmark:
        f"{BENCH}/function/{{run}}.contig_tables.tsv"
    shell:
        "(set -e; python -I {input.script} contigs '{params.settings}' {wildcards.run} {params.out} {input.annotations}; "
        "gzip -c {input.annotations} > {output.annotations}) > {log} 2>&1"


rule csc_function_bin_genes:
    input:
        bins=f"{PBR}/{{run}}/bins/refined_bins",
        checkm2=f"{PBR}/{{run}}/bins/refined_bins.checkm2.tsv",
        script=f"{workflow.basedir}/scripts/funcgen_genes.py",
        helper=FN_SCRIPT,
    output:
        table=f"{FNW}/runs/{{run}}/bins/bins.tsv",
        faa=f"{FNW}/runs/{{run}}/bins/proteins.faa",
        genes=f"{FNW}/runs/{{run}}/bins/genes.tsv",
        gff=f"{FNW}/runs/{{run}}/bins/genes.gff",
    wildcard_constraints:
        run=PB_RUN,
    params:
        settings=FN_SETTINGS,
        min_gain=FG["table4_min_density_gain"],
        max_density=FG["table4_max_table11_density"],
    log:
        f"{LOGS}/function/{{run}}.bin_genes.log",
    benchmark:
        f"{BENCH}/function/{{run}}.bin_genes.tsv"
    threads: 4
    shell:
        "(set -e; python -I {input.helper} bintable '{params.settings}' {wildcards.run} {output.table}; "
        "python -I {input.script} {wildcards.run} {input.bins} {output.table} {params.min_gain} {params.max_density} "
        "{output.faa} {output.genes} {output.gff} {threads}) > {log} 2>&1"


FN_SAMPLE_OUT = ["contigs/s5e_marker_counts_by_animal.tsv", "contigs/plant_functions_by_animal.tsv",
                 "contigs/totals_by_animal.tsv", "contigs/cazy_families_by_sample.tsv",
                 "contigs/kegg_ko_by_sample.tsv", "contigs/summary_by_sample.tsv", "bins/genes.tsv"]


rule csc_function_screens:
    """Per-sample function steps of the samples of the run (public_bats.run_samples, or all)."""
    input:
        [f"{FNW}/runs/{s}/{f}" for s in (PB["run_samples"] or [r["sample"] for r in PB["samples"]])
         for f in FN_SAMPLE_OUT],


if CSC_FUNCTION_SET:
    FNS = f"{FNW}/sets/{CSC_FUNCTION_SET['name']}{CSC_FUNCTION_SET.get('tag', '')}"
    FNS_SAMPLES = CSC_FUNCTION_SET["samples"]

    rule csc_function_set_inputs:
        input:
            genes=[f"{FNW}/runs/{s}/bins/genes.tsv" for s in FNS_SAMPLES],
            faa=[f"{FNW}/runs/{s}/bins/proteins.faa" for s in FNS_SAMPLES],
            gtdbtk=[f"{PBR}/{s}/gtdbtk/gtdbtk.summary.tsv" for s in FNS_SAMPLES],
            script=FN_SCRIPT,
        output:
            faa=temp(f"{FNS}/bins.faa"),
            bins=f"{FNS}/bins.tsv",
            gtdbtk=f"{FNS}/gtdbtk.summary.tsv",
            omes=f"{FNS}/bin_omes_not_available.tsv",
            roles=f"{FNS}/bin_roles_not_available.tsv",
            domain=f"{FNS}/bin_domain_gtdb_only.tsv",
            genes=[f"{FNS}/runs/{s}/genes.tsv" for s in FNS_SAMPLES],
        params:
            settings=FN_SETTINGS,
        log:
            f"{LOGS}/function/set_{CSC_FUNCTION_SET['name']}.inputs.log",
        shell:
            "python -I {input.script} setinputs '{params.settings}' {FNS} > {log} 2>&1"

    rule csc_function_set_eggnog:
        input:
            faa=f"{FNS}/bins.faa",
        output:
            f"{FNS}/eggnog/eggnog.annotations.tsv",
        params:
            data=FG["eggnog_data_dir"],
            sensmode=FG["eggnog_sensmode"],
            block_size=FG["eggnog_block_size"],
            index_chunks=FG["eggnog_index_chunks"],
            prefix="bins",
            work=f"{FNS}/eggnog/work",
        log:
            f"{LOGS}/function/set_{CSC_FUNCTION_SET['name']}.eggnog.log",
        benchmark:
            f"{BENCH}/function/set_{CSC_FUNCTION_SET['name']}.eggnog.tsv"
        threads: CSCF["threads"]
        resources:
            mem_mb=FG["eggnog_mem_mb"],
        shell:
            "(set -e; rm -rf {params.work}; mkdir -p {params.work}; " + FN_EMAPPER + "; "
            "mv {params.work}/bins.emapper.annotations {output}; rm -rf {params.work}) > {log} 2>&1"

    rule csc_function_set_kegg:
        input:
            annotations=f"{FNS}/eggnog/eggnog.annotations.tsv",
            script=f"{workflow.basedir}/scripts/funcgen_kegg_modules.py",
        output:
            kos=f"{FNS}/kegg/bin_kos.tsv",
            modules=f"{FNS}/kegg/module_completeness.tsv",
        params:
            work=f"{FNS}/kegg/work",
        log:
            f"{LOGS}/function/set_{CSC_FUNCTION_SET['name']}.kegg_modules.log",
        benchmark:
            f"{BENCH}/function/set_{CSC_FUNCTION_SET['name']}.kegg_modules.tsv"
        threads: min(FG["kegg_threads"], CSCF["threads"])
        shell:
            "python -I {input.script} {output.kos} {output.modules} {params.work} {threads} {input.annotations} "
            "> {log} 2>&1"

    rule csc_function_set_tables:
        input:
            bins=f"{FNS}/bins.tsv",
            gtdbtk=f"{FNS}/gtdbtk.summary.tsv",
            modules=f"{FNS}/kegg/module_completeness.tsv",
            annotations=f"{FNS}/eggnog/eggnog.annotations.tsv",
            genes=[f"{FNS}/runs/{s}/genes.tsv" for s in FNS_SAMPLES],
            omes=f"{FNS}/bin_omes_not_available.tsv",
            roles=f"{FNS}/bin_roles_not_available.tsv",
            domain=f"{FNS}/bin_domain_gtdb_only.tsv",
            catalogue=config["bin_function_table"]["catalogue"],
            tables=f"{workflow.basedir}/scripts/funcgen_tables.py",
            bft=f"{workflow.basedir}/scripts/bin_function_table.py",
            script=FN_SCRIPT,
        output:
            bins=f"{FNS}/funcgen_bins.tsv",
            kos=f"{FNS}/ko_counts.tsv",
            modules=f"{FNS}/kegg_modules.tsv",
            matrix=f"{FNS}/kegg_modules_matrix.tsv",
            cog=f"{FNS}/cog_categories.tsv",
            cazy=f"{FNS}/cazy_families.tsv",
            groups=f"{FNS}/kegg_modules_by_host_group.tsv",
            bft=f"{FNS}/bin_function_table.tsv",
            excluded=f"{FNS}/bin_function_table_excluded.tsv",
            na=f"{FNS}/csc_not_computed.tsv",
            catalogue=f"{FNS}/function_catalogue.tsv",
        params:
            fg=json.dumps({"module_complete_min": FG["module_complete_min"],
                           "group_qualities": FG["group_qualities"]}, separators=(",", ":")),
            bft=json.dumps({**config["bin_function_table"]}, separators=(",", ":")),
            settings=FN_SETTINGS,
            work=f"{FNS}/work",
        log:
            f"{LOGS}/function/set_{CSC_FUNCTION_SET['name']}.tables.log",
        shell:
            "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
            "python -I {input.tables} {input.bins} {input.gtdbtk} {input.modules} '{params.fg}' {FNS} "
            "{output.bins} {output.kos} {output.modules} {output.matrix} {output.cog} {output.cazy} {output.groups}; "
            "python -I {input.bft} {input.catalogue} {output.bins} {output.kos} {output.modules} {output.cazy} "
            "{input.omes} {input.roles} {input.domain} '{params.bft}' {output.bft} {output.excluded} "
            "{params.work}/by_host_group.tsv {params.work}/shortlist.tsv; "
            "python -I {input.script} bintables '{params.settings}' {FNS}; "
            "cp {input.catalogue} {output.catalogue}; rm -rf {params.work}) > {log} 2>&1"

    rule csc_function_set:
        input:
            rules.csc_function_set_tables.output,
