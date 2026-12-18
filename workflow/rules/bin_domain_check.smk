"""Bin domain check: one row per Stage 3m refined bin saying whether it is clearly bacterial, from existing outputs
only (GTDB-Tk domain and marker coverage, CheckM2 quality, the Stage 3c Kraken2 contig labels, eggNOG organelle
marker genes and eukaryotic-level annotations). Nothing is recomputed. Settings `bin_domain_check:` in
config/config.yaml. README: docs/bin_domain_check/README.md, copied beside the table. Target: `bin_domain_check`.
"""

BDC = f"{RESULTS}/bin_domain_check"
BDC_README = f"{workflow.basedir}/../docs/bin_domain_check/README.md"
BDC_SETTINGS = json.dumps({**config["bin_domain_check"]}, separators=(",", ":"))


rule bin_domain_check_table:
    """Per-bin domain evidence and call (bin_domain_check.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules bin_domain_check_table` reads the existing tables
        # without pulling their producers into the DAG.
        bins=f"{FGW}/funcgen_bins.tsv",
        gtdbtk=f"{FGW}/gtdbtk/gtdbtk.summary.tsv",
        eggnog=f"{FGW}/eggnog/eggnog.annotations.tsv",
        kraken=[f"{ASM}/{r}/kraken2/contigs.tsv.gz" for r in BIN_RUNS],
        report=[f"{ASM}/{r}/kraken2/report.txt" for r in BIN_RUNS],
        script=f"{workflow.basedir}/scripts/bin_domain_check.py",
        readme=BDC_README,
    output:
        table=f"{BDC}/bin_domain_check.tsv",
        readme=f"{BDC}/README.md",
    params:
        settings=BDC_SETTINGS,
        gtdbtk_out=f"{FGW}/gtdbtk/out",
    log:
        f"{LOGS}/bin_domain_check/table.log",
    benchmark:
        f"{BENCH}/bin_domain_check/table.tsv"
    shell:
        "(set -e; mkdir -p {BDC}; python -I {input.script} {input.bins} {BINA} {ASM} {params.gtdbtk_out} "
        "{input.eggnog} '{params.settings}' {output.table}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_domain_check:
    input:
        rules.bin_domain_check_table.output,
