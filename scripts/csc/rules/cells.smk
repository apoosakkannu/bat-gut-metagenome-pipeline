"""CSC route: cell number per public bat sample (copies per cell), part of the screens job (target public_bat_screens).

The first manuscript's per-set tables divide gene depth by Stage 2b cells.tsv (rp_cells, reads_profile.stage2_runs_dirs).
The public bats have no Stage 2b; ARGs-OAP 3.2.4 stage one of their read screens already counts cells with the same
ko30 method (nCell), so this rule only reads it: results/public_bats_csc/stage2_cells/<sample>/cells.tsv
(scripts/csc/cells_from_args_oap.py; seconds, no extra CPU time). csc.yaml lists that folder in
reads_profile.stage2_runs_dirs, so rp_cells finds it as it finds the Stage 2b files.
"""


rule csc_cell_count:
    input:
        done=f"{RRW}/runs/{{run}}/args_oap/.done",
        script=f"{workflow.basedir}/cells_from_args_oap.py",
    output:
        cells=f"{RESULTS}/stage2_cells/{{run}}/cells.tsv",
    wildcard_constraints:
        run=PB_RUN,
    params:
        rundir=lambda wc: f"{RRW}/runs/{wc.run}",
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.cell_count.log",
    shell:
        "python -I {input.script} {params.rundir} {wildcards.run} {output.cells} > {log} 2>&1"
