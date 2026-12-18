"""Table 4 of the manuscript, target `table4`.

Resistance genes by host group, the 60 animals only: animals with at least one acquired gene, distinct acquired genes
at read, contig and bin level, and distinct intrinsic, species-intrinsic and biocide / metal genes at contig and bin
level. Built from results/level_comparison/genes.tsv, results/read_supported_acquired/genes.tsv,
results/resistome_curated/hits.tsv and the analysis-set bins (no other input). Written next to the Table 1 outputs.
"""


rule table4:
    """table4_resistance_genes.tsv (make_table4.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table4` builds from the existing tables.
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        read_supported=f"{RESULTS}/read_supported_acquired/genes.tsv",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/make_table4.py",
    output:
        table=f"{T1F1_DIR}/table4_resistance_genes.tsv",
    log:
        f"{LOGS}/manuscript/table4.log",
    benchmark:
        f"{LOGS}/manuscript/table4.benchmark.tsv"
    shell:
        "python -I {input.script} {input.level_comparison} {input.read_supported} {input.hits} {BINA} "
        "{output.table} > {log} 2>&1"
