"""Function groups and genera table, target `function_genera`.

The 509 bacterial analysis bins by host group: bins with each function group and specialist class (as in the
function summary table, rule function_summary) and, for each, the ten commonest GTDB genera carrying it with their
bin counts. Built from results/bin_function_table/bin_function_table.tsv only; definitions in
make_function_genera.py. Written next to the Table 1 outputs.
"""


rule function_genera:
    """function_genera_by_host_group.tsv (make_function_genera.py)."""
    input:
        # Path, not rules.<rule>.output, so `--allowed-rules function_genera` builds from the existing table.
        function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        script=f"{workflow.basedir}/scripts/make_function_genera.py",
    output:
        table=f"{T1F1_DIR}/function_genera_by_host_group.tsv",
    log:
        f"{LOGS}/manuscript/function_genera.log",
    benchmark:
        f"{LOGS}/manuscript/function_genera.benchmark.tsv"
    shell:
        "python -I {input.script} {input.function} {output.table} > {log} 2>&1"
