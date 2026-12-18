"""Acquired resistance genes version 3, per animal (60 animals), target `acquired_genes_v3`.

Rule (details in acquired_genes_v3.py): a CARD call (RGI Perfect or Strict, protein homolog models, bacteria-only
contigs) counts as acquired at >= 80% protein identity to its CARD reference; a gene CARD does not find counts as
acquired when at least two of ResFinder, AMRFinderPlus, MEGARes and SARG find it at the `main` thresholds of the
current table. Names come from config/megares_curation.tsv and config/card_aliases.tsv, so one gene has one name in
every database; only genes the curation calls acquired are counted. Bins: the 509 bacterial analysis bins.
Compared with Table 4 version 2 (curated headline contig calls, level_comparison bins). No new tool runs.
"""


rule acquired_genes_v3_tables:
    """acquired_v3_{by_animal,animal_genes,by_host_group,genes,differences}.tsv (acquired_genes_v3.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules acquired_genes_v3_tables` builds from the existing tables.
        curation="config/megares_curation.tsv",
        aliases="config/card_aliases.tsv",
        stage3c=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        table4_v2=f"{T1F1_DIR}/table4_v2.tsv",
        script=f"{workflow.basedir}/scripts/acquired_genes_v3.py",
        helpers=[f"{workflow.basedir}/scripts/resistome_curation_common.py",
                 f"{workflow.basedir}/scripts/contig_domain_common.py"],
    output:
        by_animal=f"{T1F1_DIR}/acquired_v3_by_animal.tsv",
        animal_genes=f"{T1F1_DIR}/acquired_v3_animal_genes.tsv",
        by_host_group=f"{T1F1_DIR}/acquired_v3_by_host_group.tsv",
        genes=f"{T1F1_DIR}/acquired_v3_genes.tsv",
        differences=f"{T1F1_DIR}/acquired_v3_differences.tsv",
    log:
        f"{LOGS}/manuscript/acquired_genes_v3.log",
    benchmark:
        f"{LOGS}/manuscript/acquired_genes_v3.benchmark.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.bin_function} {input.table4_v2} "
        "{T1F1_DIR} > {log} 2>&1"


rule acquired_genes_v3:
    input:
        rules.acquired_genes_v3_tables.output,
