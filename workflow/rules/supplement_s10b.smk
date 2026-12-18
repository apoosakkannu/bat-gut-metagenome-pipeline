"""Supplementary Table S10b, animal-level comparisons between mallards and Nathusius' bats, target `supplement_s10b`.

The animal, not the bin, is the unit: per animal, the share of its bacterial analysis bins
with a chitinase, plant cell wall and mucin-foraging gene, and the genes of each per megabase pooled over its bins
(sum of genes / sum of bin bp). Mallards against bats with Mann-Whitney U, Holm correction over every row of S10b,
Cliff's delta with a 95% interval, on all animals and on animals with at least `load_low` and `load_high` cell
equivalents. The test, effect-size and Holm functions are imported from supplement_s10.py, so S10 and S10b share one
implementation. Joins existing tables only; nothing is recomputed. Settings `supplement_s10b:` in config/config.yaml.

Where each column of S10b_animal_level_comparisons.tsv comes from:
  comparison_id, comparison, unit   fixed by supplement_s10b.py (3 functions x 2 measures)
  subset                            supplement/S1_samples.tsv `cell_equivalents` against load_low / load_high (the
                                    S1 load tiers, the same floors as S10)
  mallard_n, bat_n                  animals in S1_samples.tsv (`group` sample, `host` Mallard / Nathusius bat) with
                                    at least one bin below; animals without a bin are counted in `note`
  mallard_animals_no_bins,
  bat_animals_no_bins               the same animals with no bacterial analysis bin
  mallard_bins, bat_bins            bins pooled per group: results/stage3m_binning/analysis/all/bins.tsv (analysis
                                    set, high + medium) joined on bin_id to the function table rows
  mallard_summary, bat_summary,
  mallard_value, bat_value          per-animal values, median (min-max) / median, from
                                    results/bin_function_table/bin_function_table.tsv `chitinase_genes`,
                                    `plant_polymer_genes`, `mucin_genes` (share: genes > 0, the S10 bin-row rule)
                                    and bins.tsv `size_bp` (genes per Mb: sum genes / sum size_bp over the animal)
  test, statistic, p_value          supplement_s10.mann_whitney
  p_holm                            supplement_s10.holm over every S10b row (S10b is corrected on its own)
  effect_measure, effect,
  ci_low, ci_high                   supplement_s10.cliffs_delta_ci (Cliff's consistent-variance 95% interval)
  note                              supplement_s10b.py
"""

SUP10B = config["supplement_s10b"]
SUP10BW = f"{workflow.basedir}/../supplement"
SUP10B_SETTINGS = json.dumps(SUP10B, separators=(",", ":"))


rule supplement_s10b:
    """S10b_animal_level_comparisons.tsv and S10b_columns.tsv (supplement_s10b.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10b` builds from the existing tables.
        samples=SUP10B["samples"],
        bin_function_table=SUP10B["bin_function_table"],
        bin_metadata=SUP10B["bin_metadata"],
        script=f"{workflow.basedir}/scripts/supplement_s10b.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10BW}/S10b_animal_level_comparisons.tsv",
        columns=f"{SUP10BW}/S10b_columns.tsv",
    params:
        settings=SUP10B_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10b_settings.json",
    log:
        f"{LOGS}/supplement/s10b_animal_level_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10b_animal_level_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} " + SUP10BW + " > {log} 2>&1")
