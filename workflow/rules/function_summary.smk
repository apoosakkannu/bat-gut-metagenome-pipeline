"""Function summary table of the manuscript, target `function_summary`.

The 509 bacterial analysis bins by host group: bins per function group and per specialist class (chitinase, plant
polymer, mucin, fermenter, vitamin synthesiser), and chitinase, plant cell wall and mucin CAZyme genes per megabase,
median and range per bin. Built from results/bin_function_table/bin_function_table.tsv only (target
`bin_function_table`); definitions in make_function_summary.py. Written next to the Table 1 outputs.
"""


rule function_summary:
    """function_summary_by_host_group.tsv (make_function_summary.py)."""
    input:
        # Path, not rules.<rule>.output, so `--allowed-rules function_summary` builds from the existing table.
        function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        script=f"{workflow.basedir}/scripts/make_function_summary.py",
    output:
        table=f"{T1F1_DIR}/function_summary_by_host_group.tsv",
    log:
        f"{LOGS}/manuscript/function_summary.log",
    benchmark:
        f"{LOGS}/manuscript/function_summary.benchmark.tsv"
    shell:
        "python -I {input.script} {input.function} {output.table} > {log} 2>&1"
