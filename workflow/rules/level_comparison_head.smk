"""results/level_comparison rebuilt at HEAD and compared cell by cell, target `level_comparison_head`.

config/megares_curation.tsv gained its `carb` and `sfo` rows after results/level_comparison was last built, so
the committed tables still count those units as acquired. This rule reruns level_comparison.py into a directory
of its own and writes every cell that moves, with the manuscript quantity it feeds. The committed
results/level_comparison is read, never written.

Settings: `level_comparison_head:` in config/pipeline_1126.yaml. The rerun itself reuses every input and every
argument of `level_comparison_tables`, so the two differ only in their output directory.
"""

LCH = P1126["level_comparison_head"]
LCH_OUT = f"{RESULTS}/level_comparison_head"
LCH_TABLES = f"{LCH_OUT}/tables"
LCH_LAYERS = f"{LCH_OUT}/.layers"


rule level_comparison_head_tables:
    """level_comparison.py at HEAD, both contig passes, merged as the published rule merges them."""
    input:
        **{k: v for k, v in rules.level_comparison_tables.input.items() if k != "readme"},
    output:
        genes=f"{LCH_TABLES}/genes.tsv",
        samples=f"{LCH_TABLES}/by_sample.tsv",
        groups=f"{LCH_TABLES}/by_host_group.tsv",
        summary=f"{LCH_TABLES}/summary.tsv",
        changes=f"{LCH_TABLES}/bacteria_only_changes.tsv",
    params:
        runs_file=f"{LCH_OUT}/level_comparison.runs",
        runs=" ".join(VL_RUNS),
        settings=LC_SETTINGS,
        layers=LCH_LAYERS,
    log:
        f"{LOGS}/pipeline_1126/level_comparison_head_tables.log",
    benchmark:
        f"{BENCH}/pipeline_1126/level_comparison_head_tables.tsv"
    shell:
        "(set -e; mkdir -p {LCH_TABLES} {params.layers}/all {params.layers}/bacteria_only; "
        "printf '%s\\n' {params.runs} > {params.runs_file}; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd_labels=none; else cd_labels={input.labels}; fi; "
        "  python -I {input.script} {RESULTS} {input.curation} {VRW} {BINA} {ASM} {input.meta} {input.faa} "
        "    {input.gutrel} '{params.settings}' {params.runs_file} {params.layers}/$layer $cd_labels; "
        "done; "
        "for spec in {LC_MERGE_SPECS}; do "
        "  name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} {params.layers}/all/$name {params.layers}/bacteria_only/$name $keys "
        "    {LCH_TABLES}/$name {params.layers}/changes.$name; "
        "done; "
        "head -1 {params.layers}/changes.by_sample.tsv > {output.changes}; "
        "tail -q -n +2 {params.layers}/changes.*.tsv >> {output.changes}) > {log} 2>&1"


rule level_comparison_head:
    """The rebuilt tables against the committed ones (level_comparison_head_changes.py)."""
    input:
        rebuilt=rules.level_comparison_head_tables.output,
        committed=[f"{LCH['committed']}/{name}" for name, _keys in LCH["tables"]],
        script=f"{workflow.basedir}/scripts/level_comparison_head_changes.py",
    output:
        changes=f"{LCH_OUT}/level_comparison_head_changes.tsv",
        summary=f"{LCH_OUT}/level_comparison_head_summary.tsv",
        quantities=f"{LCH_OUT}/level_comparison_head_manuscript_quantities.tsv",
    params:
        settings=lambda w: p1126_settings("level_comparison_head"),
        settings_json=f"{LOGS}/pipeline_1126/level_comparison_head.settings.json",
    log:
        f"{LOGS}/pipeline_1126/level_comparison_head.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + LCH_OUT + " > {log} 2>&1")
