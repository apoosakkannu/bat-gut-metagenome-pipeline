"""Supplementary Table S10c, contig-level marker comparisons between mallards and Nathusius' bats, target `supplement_s10c`.

The animal is the unit. For each of the 13 marker families of `contig_function_counts`, over the Kraken2-Bacteria
contigs (>= 1.5 kb) of each animal: genes per megabase and the depth-weighted count per cell equivalent. Mallards
against bats with Mann-Whitney U, Holm correction over every row of S10c, Cliff's delta with a 95% interval, on all
animals and on animals with at least `load_low` and `load_high` cell equivalents. Each row also gives the share of
the family's genes on analysis-set bin contigs, pooled per host and as the per-animal median. The test, effect-size
and Holm functions are imported from supplement_s10.py. Joins existing tables only; nothing is recomputed.
Settings `supplement_s10c:` in config/config.yaml.

Where each column of S10c_contig_marker_comparisons.tsv comes from:
  family_id, family, evidence,
  identifiers                       results/contig_function_counts/counts_by_sample.tsv
  comparison_id, comparison, unit   fixed by supplement_s10c.py (13 families x 2 measures)
  subset                            supplement/S1_samples.tsv `cell_equivalents` against load_low / load_high (the
                                    S10 / S10b floors)
  mallard_n, bat_n                  animals in S1_samples.tsv (`group` sample, host Mallard / Nathusius bat)
  mallard_genes, bat_genes          sum of counts_by_sample.tsv `genes_bacteria` over the animals of the subset
  mallard_summary, bat_summary,
  mallard_value, bat_value          per-animal `genes_per_mb_bacteria` or `depth_weighted_per_cell_bacteria`,
                                    median (min-max) / median
  test, statistic, p_value          supplement_s10.mann_whitney
  p_holm                            supplement_s10.holm over every S10c row (S10c is corrected on its own)
  effect_measure, effect,
  ci_low, ci_high                   supplement_s10.cliffs_delta_ci (Cliff's consistent-variance 95% interval)
  mallard_pct_genes_in_bins,
  bat_pct_genes_in_bins             sum `genes_in_bins_bacteria` / sum `genes_bacteria` over the subset's animals
  mallard_animal_pct_genes_in_bins,
  bat_animal_pct_genes_in_bins      median (min-max) of `pct_genes_in_bins_bacteria` over animals with >= 1 gene
  note                              supplement_s10c.py
"""

SUP10C = config["supplement_s10c"]
SUP10CW = f"{workflow.basedir}/../supplement"
SUP10C_SETTINGS = json.dumps(SUP10C, separators=(",", ":"))


rule supplement_s10c:
    """S10c_contig_marker_comparisons.tsv and S10c_columns.tsv (supplement_s10c.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10c` builds from the existing tables.
        samples=SUP10C["samples"],
        counts=SUP10C["counts"],
        script=f"{workflow.basedir}/scripts/supplement_s10c.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10CW}/S10c_contig_marker_comparisons.tsv",
        columns=f"{SUP10CW}/S10c_columns.tsv",
    params:
        settings=SUP10C_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10c_settings.json",
    log:
        f"{LOGS}/supplement/s10c_contig_marker_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10c_contig_marker_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} " + SUP10CW + " > {log} 2>&1")
