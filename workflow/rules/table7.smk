"""Table 7 of the manuscript, target `table7`.

One row per Erwiniaceae bin of the analysis set (high- and medium-quality bins): sample, host, CheckM2
quality, the GTDB species call and its ANI, the closest plant-pathogen panel reference with its ANI and the
plant-screen flag, the amylovoran (ams) genes the bin carries with amsD and amsE called separately, and the
plant cell wall degradation and secretion system gene counts of the per-bin function table.

Built from four existing tables - supplement/S4_bins.tsv (target `supplement_bins`), the plant taxa bin
screen (`plant_taxa_screen`), the per-bin function table (`bin_function_table`) and the Erwiniaceae ANIb/ams
table (`frugivore_bins`). Nothing is re-called here; the script only joins them and checks that the three
quality columns and the two bin selections agree. Written next to the Table 1 outputs.
"""


rule table7:
    """table7_erwiniaceae_bins.tsv (make_table7.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table7` builds from the existing tables.
        s4=f"{SUPBW}/S4_bins.tsv",
        screen=f"{RESULTS}/plant_taxa_screen/plant_taxa_bin_screen.tsv",
        function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        erwani=f"{RESULTS}/frugivore_bins/bat_erwiniaceae_bins_ani.tsv",
        script=f"{workflow.basedir}/scripts/make_table7.py",
    output:
        table=f"{T1F1_DIR}/table7_erwiniaceae_bins.tsv",
    log:
        f"{LOGS}/manuscript/table7.log",
    benchmark:
        f"{LOGS}/manuscript/table7.benchmark.tsv"
    shell:
        "python -I {input.script} {input.s4} {input.screen} {input.function} {input.erwani} {output.table} "
        "> {log} 2>&1"
