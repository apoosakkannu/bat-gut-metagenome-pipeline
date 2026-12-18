"""Supplementary Table S10f, S10c over all kept contigs plus the marker families in the extraction blanks, target
`supplement_s10f`.

S10f_contig_marker_comparisons_all_kept.tsv: the S10c comparison (mallards against Nathusius' bats, the animal as the
unit, 13 marker families x genes per megabase and depth-weighted genes per cell equivalent x all animals / >= load_low
/ >= load_high cell equivalents; Mann-Whitney U, Holm over every S10f comparison row, Cliff's delta with a 95%
interval, share of genes in analysis-set bins) on every kept contig >= 1.5 kb (Kraken2 Bacteria + unclassified)
instead of the Kraken2-Bacteria contigs. Rows come from supplement_s10c.build_rows with scope `all`, so the columns
and their sources are those of S10c with the unsuffixed counts_by_sample.tsv columns (genes, genes_per_mb,
depth_weighted_per_cell, genes_in_bins).

S10f_blank_marker_density.tsv: per extraction blank and family, the family genes and genes per megabase on the kept
and on the Kraken2-Bacteria contigs (results/contig_function_blanks, counted with the contig_function_counts.py
matcher), beside the median per-animal genes/Mb of mallards and bats. Descriptive.

S10f_columns.tsv: column dictionary of both tables. Settings `supplement_s10f:` in config/config.yaml.
"""

SUP10F = config["supplement_s10f"]
SUP10FW = f"{workflow.basedir}/../supplement"
SUP10F_SETTINGS = json.dumps(
    {
        **SUP10F,
        "families": config["contig_function_counts"]["families"],
        "domains": config["contig_function_counts"]["domains"],
        "bacteria_domain": config["contig_function_counts"]["bacteria_domain"],
        "blank_runs": config["contig_function_blanks"]["runs"],
    },
    separators=(",", ":"),
)


rule supplement_s10f:
    """S10f comparison table, blank table and column dictionary (supplement_s10f.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10f` builds from the existing tables.
        samples=SUP10F["samples"],
        counts=SUP10F["counts"],
        blank_genes=SUP10F["blank_genes"],
        blank_summary=SUP10F["blank_summary"],
        script=f"{workflow.basedir}/scripts/supplement_s10f.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
        s10c=f"{workflow.basedir}/scripts/supplement_s10c.py",
        counter=f"{workflow.basedir}/scripts/contig_function_counts.py",
    output:
        table=f"{SUP10FW}/S10f_contig_marker_comparisons_all_kept.tsv",
        blanks=f"{SUP10FW}/S10f_blank_marker_density.tsv",
        columns=f"{SUP10FW}/S10f_columns.tsv",
    params:
        settings=SUP10F_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10f_settings.json",
    log:
        f"{LOGS}/supplement/s10f_all_kept_and_blanks.log",
    benchmark:
        f"{LOGS}/supplement/s10f_all_kept_and_blanks.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell(
            "python -I {input.script} @{params.settings_json} {input.statistics} {input.s10c} {input.counter} "
            + SUP10FW
            + " > {log} 2>&1"
        )
