"""CARD acquired-gene table, target `card_acquired`.

Acquired resistance genes per animal (the 60 animals) with CARD as the main source: Stage 3c RGI `main` (Perfect and
Strict hits of protein homolog models on the predicted proteins) on bacteria-only contigs and the 509 bacterial
analysis bins, each CARD name assigned acquired / intrinsic / species-intrinsic / biocide-metal by
config/megares_curation.tsv and config/card_aliases.tsv. Per animal, per host group and per gene, with the animals and
genes that differ from the current acquired table (results/resistome_curated, ResFinder + MEGARes). Definitions in
card_acquired.py. No new tool runs; written next to the Table 1 outputs.
"""


rule card_acquired_tables:
    """card_acquired_{by_animal,by_host_group,genes,differences}.tsv (card_acquired.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules card_acquired_tables` builds from the existing tables.
        curation="config/megares_curation.tsv",
        aliases="config/card_aliases.tsv",
        card=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/card_acquired.py",
        helpers=[f"{workflow.basedir}/scripts/resistome_curation_common.py",
                 f"{workflow.basedir}/scripts/contig_domain_common.py"],
    output:
        by_animal=f"{T1F1_DIR}/card_acquired_by_animal.tsv",
        by_host_group=f"{T1F1_DIR}/card_acquired_by_host_group.tsv",
        genes=f"{T1F1_DIR}/card_acquired_genes.tsv",
        differences=f"{T1F1_DIR}/card_acquired_differences.tsv",
    log:
        f"{LOGS}/manuscript/card_acquired.log",
    benchmark:
        f"{LOGS}/manuscript/card_acquired.benchmark.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.bin_function} {T1F1_DIR} "
        "> {log} 2>&1"


rule card_acquired:
    input:
        rules.card_acquired_tables.output,
