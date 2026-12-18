"""CAZyme family and KEGG KO annotation of the contigs >= 1.5 kb of the extraction blanks, target
`contig_function_blanks`.

`contig_function_annotation` covers the 60 binned animals only (`BIN_RUNS` leaves the controls out), so the marker
counts of the blanks need their own annotation. The same selection (`min_contig_bp`, `domains` of
`contig_function_annotation`), the same Stage 3c pyrodigal proteins and the same eggNOG-mapper database and settings
(`funcgen`), in one job over the blank runs listed in `contig_function_blanks.runs`. Outputs have the layout of the
animal tables, so supplement_s10f.py counts the marker families of the blanks exactly as contig_function_counts does.
Run: `--allowed-rules contig_function_blanks --nolock`.
"""

CFB = config["contig_function_blanks"]
CFBW = f"{RESULTS}/contig_function_blanks"


rule contig_function_blanks:
    """Gene table with KO / CAZy calls and per-blank summary (contig_function_annotation.py select -> emapper.py ->
    contig_function_annotation.py tables)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        labels=f"{RESULTS}/contig_domain/contig_domain_labels.tsv.gz",
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=CFB["runs"]),
        faa=expand(f"{ASM}/{{run}}/genes/{{run}}.faa", run=CFB["runs"]),
        script=f"{workflow.basedir}/scripts/contig_function_annotation.py",
    output:
        genes=f"{CFBW}/contig_genes.tsv.gz",
        annotations=f"{CFBW}/eggnog.annotations.tsv.gz",
        cazy=f"{CFBW}/cazy_families_by_sample.tsv",
        kos=f"{CFBW}/kegg_ko_by_sample.tsv",
        summary=f"{CFBW}/summary_by_sample.tsv",
    params:
        settings=json.dumps(
            {"min_contig_bp": CFA["min_contig_bp"], "domains": CFA["domains"], "runs": CFB["runs"]},
            separators=(",", ":"),
        ),
        asm=ASM,
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{CFBW}/work",
    log:
        f"{LOGS}/contig_function_blanks/annotation.log",
    benchmark:
        f"{BENCH}/contig_function_blanks/annotation.tsv"
    threads: CFB["eggnog_threads"]
    resources:
        mem_mb=CFA["eggnog_mem_mb"],
    conda:
        "../../envs/eggnog_mapper.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "python -I {input.script} select '{params.settings}' {input.labels} {params.asm} "
        "{params.work}/contigs.faa {params.work}/selected.tsv; "
        "emapper.py -i {params.work}/contigs.faa --itype proteins -m diamond --sensmode {params.sensmode} "
        "--block_size {params.block_size} --index_chunks {params.index_chunks} --data_dir {params.data} "
        "--output contigs --output_dir {params.work} --temp_dir {params.work} --cpu {threads} --override; "
        "python -I {input.script} tables '{params.settings}' {input.s1} {params.work}/selected.tsv "
        "{params.work}/contigs.emapper.annotations {output.genes} {output.cazy} {output.kos} {output.summary}; "
        "gzip -c {params.work}/contigs.emapper.annotations > {output.annotations}; "
        "rm -rf {params.work}) > {log} 2>&1"
