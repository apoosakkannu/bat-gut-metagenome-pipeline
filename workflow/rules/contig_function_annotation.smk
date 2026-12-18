"""CAZyme family and KEGG KO annotation of the predicted proteins on bacterial contigs >= 1.5 kb, target
`contig_function_annotation`. Skeleton: written 2026-11-22, not run yet.

Contigs: the MEGAHIT contigs of the 60 binned animals (`BIN_RUNS`) of at least `min_contig_bp`, kept by the
bacteria-only filter (results/contig_domain labels `bacteria` and `unclassified`, `domains`); every output row
carries the domain, so the strict Kraken2-Bacteria view is a filter on it. Proteins: the Stage 3c pyrodigal
meta-mode calls (`<assembly_dir>/<run>/genes/<run>.faa`), not recomputed. Annotation: eggNOG-mapper 2.1.13 in
DIAMOND mode against eggNOG 5.0.2 in ONE combined job (database cost is paid per job), the same database and
settings as the bin annotation (`funcgen`), so contig and bin KO / CAZy calls are comparable. CAZy families
are eggNOG's `CAZy` column; KEGG markers are its `KEGG_ko` column (KOs per gene).

Expected size (measured on the inputs 2026-11-22): 505,190 contigs / 2.54 Gb kept (236,087 bacteria +
269,103 unclassified), 2,535,881 proteins (1,750,227 + 785,654), 2.3x the 1.12 M bin proteins.
Estimate from the bin job (1.12 M proteins, 23 min wall, 40 GB RSS, 20 threads): ~50-60 min wall at 20
threads, ~40 GB RAM at block size 4. Disk: ~3 GB peak scratch (combined FASTA ~0.9 GB, DIAMOND hits and
emapper intermediates ~1.5 GB, raw annotations ~1.05 GB), ~0.4 GB kept after gzip; work dir removed at the end.
Run: `--allowed-rules contig_function_annotation --nolock`.
"""

CFA = config["contig_function_annotation"]
CFAW = f"{RESULTS}/contig_function"


rule contig_function_annotation:
    """Gene table with KO / CAZy calls, per-sample CAZy family and KO counts, and a per-sample summary
    (contig_function_annotation.py select -> emapper.py -> contig_function_annotation.py tables)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules contig_function_annotation` builds from what exists.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        labels=f"{RESULTS}/contig_domain/contig_domain_labels.tsv.gz",
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=BIN_RUNS),
        faa=expand(f"{ASM}/{{run}}/genes/{{run}}.faa", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/contig_function_annotation.py",
    output:
        genes=f"{CFAW}/contig_genes.tsv.gz",
        annotations=f"{CFAW}/eggnog.annotations.tsv.gz",
        cazy=f"{CFAW}/cazy_families_by_sample.tsv",
        kos=f"{CFAW}/kegg_ko_by_sample.tsv",
        summary=f"{CFAW}/summary_by_sample.tsv",
    params:
        settings=json.dumps(
            {"min_contig_bp": CFA["min_contig_bp"], "domains": CFA["domains"], "runs": BIN_RUNS},
            separators=(",", ":"),
        ),
        asm=ASM,
        data=FG["eggnog_data_dir"],
        sensmode=FG["eggnog_sensmode"],
        block_size=FG["eggnog_block_size"],
        index_chunks=FG["eggnog_index_chunks"],
        work=f"{CFAW}/work",
    log:
        f"{LOGS}/contig_function/annotation.log",
    benchmark:
        f"{BENCH}/contig_function/annotation.tsv"
    threads: CFA["eggnog_threads"]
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
