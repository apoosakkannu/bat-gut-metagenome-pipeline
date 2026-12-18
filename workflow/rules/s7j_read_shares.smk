"""S7j read columns with one share definition, target `s7j_read_shares`.

`reads_share_of_bacterial_reads` means two different things in the published pair of S7j files: Kraken2 clade
reads over Kraken2 Bacteria clade reads in the unfiltered one, and a Bracken rank share in the cleaned one. That
is why their Kraken2 read counts are identical in all 3,791 rows while 1,112 share cells differ, some by a factor
of several hundred. This rule rebuilds both files with the original Kraken2 definition on both sides - the
Stage 3d report for the unfiltered version, the blank-removed report of the same animal for the cleaned one - and
writes the change table behind them.

New files only: the published tables are left in place and the rebuilt ones carry `_v2`. The two blank extraction
controls are never cleaned, so both versions of their rows use the unfiltered report.

Settings: `s7j_read_shares:` in config/pipeline_1126.yaml.
"""

S7JR = P1126["s7j_read_shares"]
S7JR_OUT = f"{RESULTS}/s7j_read_shares"


rule s7j_read_shares:
    """S7j_*_v2 and the share definitions behind them (s7j_read_shares.py)."""
    input:
        tables=[t[0] for t in S7JR["tables"]],
        script=f"{workflow.basedir}/scripts/s7j_read_shares.py",
    output:
        v2=[f"{P1126_SUP}/{suffix.format(version=v)}"
            for _src, suffix in S7JR["tables"] for v in ("unfiltered", "cleaned")],
        changes=f"{S7JR_OUT}/s7j_read_share_changes.tsv",
        definitions=f"{S7JR_OUT}/s7j_share_definitions.tsv",
    params:
        settings=lambda w: p1126_settings("s7j_read_shares"),
        settings_json=f"{LOGS}/pipeline_1126/s7j_read_shares.settings.json",
    log:
        f"{LOGS}/pipeline_1126/s7j_read_shares.log",
    benchmark:
        f"{BENCH}/pipeline_1126/s7j_read_shares.tsv"
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + P1126_SUP + " " + S7JR_OUT + " > {log} 2>&1")
