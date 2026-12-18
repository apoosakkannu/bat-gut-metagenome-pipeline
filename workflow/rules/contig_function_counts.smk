"""Marker-family gene counts on the assembled contigs, per sample, target `contig_function_counts`.

One row per sample and marker family (plant polymer, chitin, mucin and starch CAZymes, butyrate and propionate
terminal enzymes, bile salt hydrolase, urease, uric acid degradation, dissimilatory sulfate reduction) with the
gene count, genes per megabase of contig sequence, the depth-weighted abundance (gene count weighted by the mean
read depth of its contig, also per cell equivalent) and the share of those genes on analysis-set bin contigs.
Every metric is given over all kept contigs (Kraken2 bacteria + unclassified, the bacteria-only filter) and over
the Kraken2-Bacteria contigs only, side by side in `_bacteria` columns.

Tables only, nothing is recomputed: gene calls from `contig_function_annotation`, depth from the Stage 3c
samtools coverage tables, bin membership from the Stage 3m analysis-set bin FASTAs (high + medium quality).
Run: `contig_function_counts --allowed-rules contig_function_counts --nolock`.
"""

CFC = config["contig_function_counts"]
CFCW = f"{RESULTS}/contig_function_counts"


rule contig_function_counts:
    """counts_by_sample.tsv and totals_by_sample.tsv (contig_function_counts.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules contig_function_counts` builds from what exists.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        genes=CFC["genes"],
        summary=CFC["summary"],
        coverage=[f"{ASM}/{r}/map/coverage.tsv.gz" for r in BIN_RUNS],
        run_tables=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/contig_function_counts.py",
    output:
        counts=f"{CFCW}/counts_by_sample.tsv",
        totals=f"{CFCW}/totals_by_sample.tsv",
    params:
        settings=json.dumps(
            {
                "runs": BIN_RUNS,
                "domains": CFC["domains"],
                "bacteria_domain": CFC["bacteria_domain"],
                "families": CFC["families"],
            },
            separators=(",", ":"),
        ),
        asm=ASM,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/contig_function/counts.log",
    benchmark:
        f"{BENCH}/contig_function/counts.tsv"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.genes} {input.summary} {params.asm} {params.bina_runs} "
        "{output.counts} {output.totals} > {log} 2>&1"
