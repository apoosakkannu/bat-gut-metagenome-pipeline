"""Bacteria-only contig filter: the Kraken2 domain of every contig of every assembly.

One row per contig labelled eukaryotic, archaeal or viral (the contigs the filter drops), a per-run and
per-host-group summary of all five labels, and a compressed run/contig/domain label file the rebuilt
contig-level tables read so they all drop exactly the same contigs. Unclassified contigs are kept and
flagged. Nothing is recomputed: the labels are the Stage 3c Kraken2 contig output
(`binning.assembly_dir`), resolved to a domain through each run's own report tree.
README: docs/contig_domain/README.md, copied beside the tables. Target: `contig_domain`.
"""

CD = f"{RESULTS}/contig_domain"
CD_README = f"{workflow.basedir}/../docs/contig_domain/README.md"
# Every assembled run, controls included: the four host batches plus the blanks, which is the set the Stage 3c
# assembly, Stage 3f virulence and Stage 3m binning tables are built on.
CD_RUNS = sorted({r for runs in AS_SETS.values() for r in runs})


rule contig_domain_table:
    """Per-contig domain labels, the dropped-contig table and the summary (contig_domain.py)."""
    input:
        sheet=SAMPLE_SHEET,
        kraken=[f"{ASM}/{r}/kraken2/contigs.tsv.gz" for r in CD_RUNS],
        report=[f"{ASM}/{r}/kraken2/report.txt" for r in CD_RUNS],
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/contig_domain.py",
        helper=f"{workflow.basedir}/scripts/contig_domain_common.py",
        readme=CD_README,
    output:
        contigs=f"{CD}/contig_domain.tsv",
        summary=f"{CD}/contig_domain_summary.tsv",
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        readme=f"{CD}/README.md",
    params:
        runs_file=f"{CD}/contig_domain.runs",
        runs=" ".join(CD_RUNS),
    log:
        f"{LOGS}/contig_domain/table.log",
    benchmark:
        f"{BENCH}/contig_domain/table.tsv"
    shell:
        "(set -e; mkdir -p {CD}; printf '%s\\n' {params.runs} > {params.runs_file}; "
        "python -I {input.script} {input.sheet} {ASM} {BINA} {params.runs_file} {CD}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule contig_domain:
    input:
        rules.contig_domain_table.output,
