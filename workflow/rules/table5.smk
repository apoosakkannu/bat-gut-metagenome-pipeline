"""Table 5 of the manuscript, target `table5`.

Every culture-panel resistance-gene call of the Nathusius bat batch with its origin: gene, sample, evidence
level, closest reference allele and species, identity, contig species, plasmid score and the native / acquired
call. Unfiltered — one row per call of `results/bat_panel_origin/bat_panel_origin.tsv` (target
`bat_panel_origin`, copied to docs/bat_panel_origin.tsv), sorted by gene then sample. Written next to the
Table 1 outputs.

The origin table is taken as `ancient()`, the way `bat_panel_origin` itself takes the culture-panel hits: it is
the published call set, and building Table 5 must not pull the Stage 3c assembly and the network species fetch
back into the DAG. Rebuild it with the `bat_panel_origin` target when the calls themselves change.
"""


rule table5:
    """table5_bat_panel_origin.tsv from the bat panel origin table."""
    input:
        origin=ancient(rules.bat_panel_origin_table.output.table),
        script=f"{workflow.basedir}/scripts/make_table5.py",
    output:
        table=f"{T1F1_DIR}/table5_bat_panel_origin.tsv",
    log:
        f"{LOGS}/manuscript/table5.log",
    benchmark:
        f"{LOGS}/manuscript/table5.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} {input.origin} {output.table} > {log} 2>&1"
