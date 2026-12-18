"""Acquired resistance genes version 5, per animal (60 animals), target `acquired_genes_v5`.

Version 4 with mphB taken out of the acquired set (`acquired_genes_v5.exclude` in config/config.yaml). The two
version 4 mphB calls are MEGARes 4 MPHB + SARG mph(B) through the two-database rule (CARD absent), and those calls
have no blastp alignment to the CARD mphB reference (acquired_v3_selected_calls.tsv): the MEGARes / SARG MPHB entry
is not the CARD macrolide phosphotransferase. Same script as versions 3 and 4 (acquired_genes_v3.py --version v5
--exclude mphb); the excluded calls stay visible in acquired_v5_animal_genes.tsv (rule `excluded from the acquired
set`) and in the `excluded_not_counted` column of acquired_v5_by_animal.tsv. acquired_v5_differences.tsv is against
Table 4 v2, as in versions 3 and 4.

The mallard-vs-bat statistics on version 5 are Supplementary Table S10d (rule supplement_s10d).
"""

ACQ5 = config["acquired_genes_v5"]


rule acquired_genes_v5_tables:
    """acquired_v5_{by_animal,animal_genes,by_host_group,genes,differences}.tsv (acquired_genes_v3.py --version v5)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules acquired_genes_v5_tables` builds from the existing tables.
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
        by_animal=f"{T1F1_DIR}/acquired_v5_by_animal.tsv",
        animal_genes=f"{T1F1_DIR}/acquired_v5_animal_genes.tsv",
        by_host_group=f"{T1F1_DIR}/acquired_v5_by_host_group.tsv",
        genes=f"{T1F1_DIR}/acquired_v5_genes.tsv",
        differences=f"{T1F1_DIR}/acquired_v5_differences.tsv",
    params:
        exclude=",".join(ACQ5["exclude"]),
    log:
        f"{LOGS}/manuscript/acquired_genes_v5.log",
    benchmark:
        f"{LOGS}/manuscript/acquired_genes_v5.benchmark.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.bin_function} {input.table4_v2} "
        "{T1F1_DIR} --version v5 --exclude {params.exclude} > {log} 2>&1"


rule acquired_genes_v5:
    input:
        rules.acquired_genes_v5_tables.output,
