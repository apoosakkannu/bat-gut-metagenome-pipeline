"""Pantoea ananatis contigs (target `pananatis_contigs`): the contigs of the plant taxa contig screen whose best
ANIb match is a Pantoea ananatis reference, one row each in docs/pananatis_contigs.tsv.

No new identity call is made: the selection, the ANIb values and the bin columns come from the plant taxa contig
screen (`plant_taxa_contigs`) and Stage 3m. Added here are the ANIb and aligned fraction of each contig against
every Pantoea reference of the screen (blank where minimap2 found no candidate pair, so ANIb was never run), the
relation to the Stage 3m Pantoea bins of the same assembly (`in_pantoea_bin`, `next_to_pantoea_bin` when the
contig itself is unbinned or in another bin while the assembly has a Pantoea bin, else `no_pantoea_bin_in_run`),
the Stage 3c geNomad plasmid and virus scores of each contig (blank where geNomad scored no row), and the genes on each contig: pyrodigal in metagenomic mode (the contigs are unbinned fragments, too little
sequence to train a single-genome model) annotated by eggNOG-mapper against the Stage funcgen eggNOG database.
Identity and annotation only, no pathogen-level call.
"""

PAN = config["pananatis_contigs"]
PANW = f"{RESULTS}/pananatis_contigs"
PAN_SCRIPT = f"{workflow.basedir}/scripts/pananatis_contigs.py"
PAN_SETTINGS = json.dumps({"genus": PAN["genus"], "species": PAN["species"]}, separators=(",", ":"))
PAN_DOCS = f"{workflow.basedir}/../docs/pananatis_contigs.tsv"


rule pananatis_contigs_seqs:
    """The selected contigs in one FASTA, named `<run>__<contig>`, with the hit rows they came from."""
    input:
        hits=rules.plant_taxa_contigs_table.output,
        contigs=[f"{ASM}/{r}/megahit/asm/{r}.contigs.fa" for r in PTC_RUNS],
        script=PAN_SCRIPT,
    output:
        fa=f"{PANW}/contigs.fa",
        selected=f"{PANW}/selected.tsv",
    params:
        settings=PAN_SETTINGS,
    log:
        f"{LOGS}/pananatis_contigs/seqs.log",
    shell:
        "python -I {input.script} seqs {input.hits} {ASM} '{params.settings}' {output.fa} {output.selected} "
        "> {log} 2>&1"


rule pananatis_contigs_genes:
    """pyrodigal metagenomic gene calling on those contigs: proteins (`<run>__<contig>_<n>`), GFF, gene table."""
    input:
        fa=rules.pananatis_contigs_seqs.output.fa,
        script=PAN_SCRIPT,
    output:
        faa=f"{PANW}/proteins.faa",
        genes=f"{PANW}/genes.tsv",
        gff=f"{PANW}/genes.gff",
    log:
        f"{LOGS}/pananatis_contigs/genes.log",
    conda:
        "../../envs/pyrodigal.yaml"
    shell:
        "python -I {input.script} genes {input.fa} {output.faa} {output.genes} {output.gff} > {log} 2>&1"


rule pananatis_contigs_eggnog:
    """eggNOG-mapper (DIAMOND, eggNOG 5.0.2) on those proteins, the funcgen database and settings."""
    input:
        rules.pananatis_contigs_genes.output.faa,
    output:
        f"{PANW}/eggnog.annotations.tsv",
    params:
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{PANW}/eggnog_work",
    threads: FG["eggnog_threads"]
    resources:
        mem_mb=FG["eggnog_mem_mb"],
    log:
        f"{LOGS}/pananatis_contigs/eggnog.log",
    benchmark:
        f"{BENCH}/pananatis_contigs/eggnog.tsv"
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "emapper.py -i {input} --itype proteins -m diamond --sensmode {params.sensmode} "
        "--block_size {params.block_size} --index_chunks {params.index_chunks} --data_dir {params.data} "
        "--output pananatis --output_dir {params.work} --temp_dir {params.work} --cpu {threads} --override; "
        "mv {params.work}/pananatis.emapper.annotations {output}; rm -rf {params.work}) > {log} 2>&1"


rule pananatis_contigs_table:
    """One row per selected contig, copied to docs/pananatis_contigs.tsv."""
    input:
        hits=rules.plant_taxa_contigs_table.output,
        meta=rules.plant_taxa_screen_refs.output.meta,
        gtdbtk=rules.funcgen_gtdbtk.output,
        anib=expand(f"{RESULTS}/plant_taxa_contigs/runs/{{run}}/anib.tsv", run=PTC_RUNS),
        genes=rules.pananatis_contigs_genes.output.genes,
        eggnog=rules.pananatis_contigs_eggnog.output,
        genomad=[f"{ASM}/{r}/genomad/gn/{r}.contigs_aggregated_classification/{r}.contigs_aggregated_classification.tsv"
                 for r in PTC_RUNS],
        script=PAN_SCRIPT,
    output:
        table=f"{PANW}/pananatis_contigs.tsv",
        docs=PAN_DOCS,
    params:
        settings=PAN_SETTINGS,
        anib_dir=f"{RESULTS}/plant_taxa_contigs/runs",
    log:
        f"{LOGS}/pananatis_contigs/table.log",
    shell:
        "(set -e; python -I {input.script} table {input.hits} {input.meta} {input.gtdbtk} {BINW} {BINA} "
        "{input.genes} {input.eggnog} {params.anib_dir} {ASM} '{params.settings}' {output.table}; "
        "cp {output.table} {output.docs}) > {log} 2>&1"


rule pananatis_contigs:
    input:
        rules.pananatis_contigs_table.output,
