"""What the bacteria-only contig filter drops, per host group.

Read back off the merged tables that the filter rebuilt, so the report cannot disagree with them: contigs and
bases per host group from results/contig_domain, then every per-host-group column whose `_bacteria_only` twin
is lower, and every gene list that lost entries. Included last, because it reads the output of every rebuilt
table. README: docs/bacteria_only/README.md, copied beside the report. Target: `bacteria_only_report`.
"""

BOR = f"{RESULTS}/contig_domain"
BOR_README = f"{workflow.basedir}/../docs/bacteria_only/README.md"
# Tables that already have one row per host group, and (`sum:`) row-level tables summed within each group.
BOR_ARGS = (
    [f"host_group:{p}" for p in (
        rules.resistome_curated.output.hosts_tsv,
        f"{VLW}/virulence_lens_by_host_group.tsv",
        f"{BO}/bin_omes_by_host_group.tsv",
        f"{LC}/by_host_group.tsv",
    )]
    + [f"host:{RESULTS}/culture_panel_{s}/host_summary.tsv" for s in CP_SETS]
    + [f"sum:host_group:{p}" for p in (
        f"{VLW}/virulence_lens_by_sample.tsv",
        f"{BO}/bin_omes.tsv",
        f"{LC}/by_sample.tsv",
        f"{BFT}/bin_function_table.tsv",
    )]
    + [f"sum:host:{RESULTS}/culture_panel_{s}/hits.tsv" for s in CP_SETS]
)


rule bacteria_only_report_table:
    """Per host group: contigs, hits and distinct genes the filter drops (bacteria_only_report.py)."""
    input:
        summary=rules.contig_domain_table.output.summary,
        tables=[a.split(":")[-1] for a in BOR_ARGS],
        script=f"{workflow.basedir}/scripts/bacteria_only_report.py",
        readme=BOR_README,
    output:
        report=f"{BOR}/bacteria_only_by_host_group.tsv",
        readme=f"{BOR}/BACTERIA_ONLY.md",
    params:
        args=" ".join(BOR_ARGS),
    log:
        f"{LOGS}/contig_domain/report.log",
    benchmark:
        f"{BENCH}/contig_domain/report.tsv",
    shell:
        "(set -e; python -I {input.script} {input.summary} {output.report} {params.args}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bacteria_only_report:
    input:
        rules.bacteria_only_report_table.output,
