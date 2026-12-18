"""Table 8 of the manuscript, target `table8`.

Selected analysis-set bins: every high- or medium-quality bin whose GTDB classification is one of the named taxa
(E. coli only with LEE genes), plus every bin with a headline acquired resistance gene. Built from
supplement/S4_bins.tsv and results/bin_omes/bin_omes.tsv (no other input). Written next to the Table 1 outputs.
"""


rule table8:
    """table8_selected_bins.tsv (make_table8.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table8` builds from the existing tables.
        s4=f"{SUPBW}/S4_bins.tsv",
        bin_omes=f"{RESULTS}/bin_omes/bin_omes.tsv",
        script=f"{workflow.basedir}/scripts/make_table8.py",
    output:
        table=f"{T1F1_DIR}/table8_selected_bins.tsv",
    log:
        f"{LOGS}/manuscript/table8.log",
    benchmark:
        f"{LOGS}/manuscript/table8.benchmark.tsv"
    shell:
        "python -I {input.script} {input.s4} {input.bin_omes} {output.table} > {log} 2>&1"
