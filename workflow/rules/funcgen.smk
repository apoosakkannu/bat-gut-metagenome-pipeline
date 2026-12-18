"""Functional genomics of the Stage 3m bins: genes, eggNOG annotation, KEGG module completeness and GTDB taxonomy.

Per run: pyrodigal single-genome gene calling per refined bin (trained on the bin; translation table 4 when it codes
clearly better than table 11, the GTDB-Tk rule, for Mycoplasmatota), then eggNOG-mapper in DIAMOND mode on the
proteins of all bins together. Over all bins: GTDB-Tk classify_wf, KEGG module completeness from each bin's KO list, and the combined
tables (per bin, KO, module, COG and CAZy, and per host group). README: docs/funcgen/README.md. Target: `funcgen`.
"""

FG = config["funcgen"]
FGW = f"{RESULTS}/funcgen"
FG_README = f"{workflow.basedir}/../docs/funcgen/README.md"


rule funcgen_genes:
    """Gene calls of every refined bin of one run: proteins (`<run>__<bin>__<contig>_<n>`), GFF and a gene table."""
    input:
        bins=rules.binning_refinement.output.bins,
        table=rules.binning_run_table.output[0],
        script=f"{workflow.basedir}/scripts/funcgen_genes.py",
    output:
        faa=f"{FGW}/runs/{{run}}/proteins.faa",
        genes=f"{FGW}/runs/{{run}}/genes.tsv",
        gff=f"{FGW}/runs/{{run}}/genes.gff",
    params:
        min_gain=FG["table4_min_density_gain"],
        max_density=FG["table4_max_table11_density"],
    log:
        f"{LOGS}/funcgen/{{run}}.genes.log",
    benchmark:
        f"{BENCH}/funcgen/{{run}}.genes.tsv"
    threads: 4
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "python -I {input.script} {wildcards.run} {input.bins} {input.table} {params.min_gain} {params.max_density} "
        "{output.faa} {output.genes} {output.gff} {threads} > {log} 2>&1"


rule funcgen_eggnog:
    """eggNOG-mapper (DIAMOND, eggNOG 5.0.2) on the proteins of every bin in one job: DIAMOND's database-side cost
    is paid per job, so per-run jobs are far slower than one combined query."""
    input:
        expand(f"{FGW}/runs/{{run}}/proteins.faa", run=BIN_RUNS),
    output:
        f"{FGW}/eggnog/eggnog.annotations.tsv",
    params:
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{FGW}/eggnog/work",
    log:
        f"{LOGS}/funcgen/eggnog.log",
    benchmark:
        f"{BENCH}/funcgen/eggnog.tsv"
    threads: FG["eggnog_threads"]
    resources:
        mem_mb=FG["eggnog_mem_mb"],
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; cat {input} > {params.work}/bins.faa; "
        "emapper.py -i {params.work}/bins.faa --itype proteins -m diamond --sensmode {params.sensmode} "
        "--block_size {params.block_size} --index_chunks {params.index_chunks} --data_dir {params.data} "
        "--output bins --output_dir {params.work} --temp_dir {params.work} --cpu {threads} --override; "
        "mv {params.work}/bins.emapper.annotations {output}; rm -rf {params.work}) > {log} 2>&1"


rule funcgen_gtdbtk:
    """GTDB-Tk classify_wf (release 220) on every refined bin of `binning.batches`, named `<run>__<bin>`."""
    input:
        bins=expand(f"{BINW}/runs/{{run}}/refined_bins", run=BIN_RUNS),
        table=rules.binning_tables.output.bins,
    output:
        f"{FGW}/gtdbtk/gtdbtk.summary.tsv",
    params:
        data=FG["gtdbtk_data_dir"],
        genomes=f"{FGW}/gtdbtk/genomes",
        out=f"{FGW}/gtdbtk/out",
        binw=BINW,
        pplacer_cpus=FG["gtdbtk_pplacer_cpus"],
        options=FG.get("gtdbtk_classify_options", "--skip_ani_screen"),
    log:
        f"{LOGS}/funcgen/gtdbtk.log",
    benchmark:
        f"{BENCH}/funcgen/gtdbtk.tsv"
    threads: FG["gtdbtk_threads"]
    resources:
        mem_mb=FG["gtdbtk_mem_mb"],
    conda:
        "../../envs/gtdbtk.yaml"
    shell:
        "(set -e; rm -rf {params.genomes} {params.out}; mkdir -p {params.genomes}; "
        "tail -n +2 {input.table} | cut -f1,5 | while IFS=$'\\t' read run bin; do "
        "ln -s $(realpath {params.binw}/runs/$run/refined_bins/$bin.fa) {params.genomes}/${{run}}__$bin.fa; done; "
        "export GTDBTK_DATA_PATH={params.data}; "
        "gtdbtk classify_wf --genome_dir {params.genomes} --extension fa --out_dir {params.out} --cpus {threads} "
        "--pplacer_cpus {params.pplacer_cpus} {params.options}; "
        "cat {params.out}/gtdbtk.bac120.summary.tsv > {output}; "
        "if [ -s {params.out}/gtdbtk.ar53.summary.tsv ]; then tail -n +2 {params.out}/gtdbtk.ar53.summary.tsv >> {output}; fi; "
        "rm -rf {params.genomes}) > {log} 2>&1"


rule funcgen_kegg_modules:
    """KEGG module completeness of every bin from its eggNOG KO list (kegg-pathways-completeness)."""
    input:
        annotations=rules.funcgen_eggnog.output[0],
        script=f"{workflow.basedir}/scripts/funcgen_kegg_modules.py",
    output:
        kos=f"{FGW}/kegg/bin_kos.tsv",
        modules=f"{FGW}/kegg/module_completeness.tsv",
    params:
        work=f"{FGW}/kegg/work",
    log:
        f"{LOGS}/funcgen/kegg_modules.log",
    benchmark:
        f"{BENCH}/funcgen/kegg_modules.tsv"
    threads: FG["kegg_threads"]
    conda:
        "../../envs/kegg_completeness.yaml"
    shell:
        "python -I {input.script} {output.kos} {output.modules} {params.work} {threads} {input.annotations} > {log} 2>&1"


rule funcgen_tables:
    """Per-bin functional summary joined to the Stage 3m bin table, long KO / module / COG / CAZy tables, a bin x
    module matrix and a per-host-group module summary."""
    input:
        bins=rules.binning_analysis_tables.output.bins,
        genes=expand(f"{FGW}/runs/{{run}}/genes.tsv", run=BIN_RUNS),
        annotations=rules.funcgen_eggnog.output[0],
        modules=rules.funcgen_kegg_modules.output.modules,
        gtdbtk=rules.funcgen_gtdbtk.output[0],
        script=f"{workflow.basedir}/scripts/funcgen_tables.py",
        readme=FG_README,
    output:
        bins=f"{FGW}/funcgen_bins.tsv",
        kos=f"{FGW}/ko_counts.tsv",
        modules=f"{FGW}/kegg_modules.tsv",
        matrix=f"{FGW}/kegg_modules_matrix.tsv",
        cog=f"{FGW}/cog_categories.tsv",
        cazy=f"{FGW}/cazy_families.tsv",
        groups=f"{FGW}/kegg_modules_by_host_group.tsv",
        readme=f"{FGW}/README.md",
    params:
        settings=json.dumps({"module_complete_min": FG["module_complete_min"],
                             "group_qualities": FG["group_qualities"]}, separators=(",", ":")),
    log:
        f"{LOGS}/funcgen/tables.log",
    benchmark:
        f"{BENCH}/funcgen/tables.tsv"
    shell:
        "(set -e; python -I {input.script} {input.bins} {input.gtdbtk} {input.modules} '{params.settings}' {FGW} "
        "{output.bins} {output.kos} {output.modules} {output.matrix} {output.cog} {output.cazy} {output.groups}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule funcgen:
    input:
        rules.funcgen_tables.output,
