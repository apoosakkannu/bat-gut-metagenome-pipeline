"""Acquired resistance genes version 4, per animal (60 animals), target `acquired_genes_v4`.

The version 3 rule and the version 3 script, run against the curation after decision 19 of
megares_curation_apply.py: CGB-1 is the native Chryseobacterium metallo-beta-lactamase, so the CGB group is
species-intrinsic and no longer counts as an acquired gene. Everything else is unchanged.

What moves between version 3 and version 4 (acquired_v4_differences.tsv is against Table 4 v2, as version 3 was):
bat 96 loses `cgb` and keeps its carrier status through `oqxb`, so carriers stay 6/18 for the bats and 17/60 over all
animals; the distinct acquired genes fall from 5 to 4 on bat contigs (2 to 1 in bins) and from 18 to 17 over all
animals (8 to 7 in bins), and the animal moves from the CARD rule to the two-database rule. Table 4 v2 itself does not
move: the MEGARes CGB hit on that contig is 84.6% identical and never reaches the `main` threshold, so
results/resistome_curated and results/level_comparison are byte-identical after the curation change.

The carrier comparison between mallards and Nathusius' bats is acquired_v4_by_host_group.tsv (carriers of n, by rule,
and the distinct acquired genes at contig and bin level per host group).
"""


rule acquired_genes_v4_tables:
    """acquired_v4_{by_animal,animal_genes,by_host_group,genes,differences}.tsv (acquired_genes_v3.py --version v4)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules acquired_genes_v4_tables` builds from the existing tables.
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
        by_animal=f"{T1F1_DIR}/acquired_v4_by_animal.tsv",
        animal_genes=f"{T1F1_DIR}/acquired_v4_animal_genes.tsv",
        by_host_group=f"{T1F1_DIR}/acquired_v4_by_host_group.tsv",
        genes=f"{T1F1_DIR}/acquired_v4_genes.tsv",
        differences=f"{T1F1_DIR}/acquired_v4_differences.tsv",
    log:
        f"{LOGS}/manuscript/acquired_genes_v4.log",
    benchmark:
        f"{LOGS}/manuscript/acquired_genes_v4.benchmark.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.bin_function} {input.table4_v2} "
        "{T1F1_DIR} --version v4 > {log} 2>&1"


rule acquired_genes_v4:
    input:
        rules.acquired_genes_v4_tables.output,
