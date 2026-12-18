"""Share of the assembled bases in analysis-set bins, per sample and per host group, target `binned_share`.

Denominators: all MEGAHIT contigs of the run, and the contigs >= `binning.min_contig` (1,500 bp, the binning input
length). Numerator: the contigs of the run's analysis-set bins (high + medium quality, `binning.analysis_qualities`).
The 60 binned animals only; the extraction blanks are not binned. Host-group rows pool the bases of their samples and
also give the median and range of the per-sample shares. Written next to the Table 1 outputs.
"""

BSH_SETTINGS = json.dumps(
    {
        "min_contig": BIN["min_contig"],
        "runs": BIN_RUNS,
        "host_order": ["Mallard", "Nathusius bat", "Black bird", "Wood pigeon"],
    },
    separators=(",", ":"),
)


rule binned_share:
    """binned_share_by_sample.tsv and binned_share_by_host_group.tsv (binned_share.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules binned_share` builds from the existing bins.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        bins=f"{BINA}/{BIN['tag']}/bins.tsv",
        run_tables=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/binned_share.py",
    output:
        samples=f"{T1F1_DIR}/binned_share_by_sample.tsv",
        groups=f"{T1F1_DIR}/binned_share_by_host_group.tsv",
    params:
        settings=BSH_SETTINGS,
        asm=ASM,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/manuscript/binned_share.log",
    benchmark:
        f"{LOGS}/manuscript/binned_share.benchmark.tsv"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.bins} {params.asm} {params.bina_runs} "
        "{output.samples} {output.groups} > {log} 2>&1"
