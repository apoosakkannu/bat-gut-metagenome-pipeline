"""Supplementary Table S10d, acquired genes version 5 compared between mallards and Nathusius' bats, target `supplement_s10d`.

The animal is the unit. From acquired_v5_by_animal.tsv (acquired genes version 5: version 4 without mphB, on
bacteria-only contigs): animals carrying at least one acquired gene (Fisher's exact test, odds ratio with a 95% Wald
interval) and the distinct acquired genes per animal (Mann-Whitney U, Cliff's delta with a 95% interval), on all
animals and on animals with at least `load_low` and `load_high` cell equivalents. Holm correction over every row of
S10d. The test, effect-size and Holm functions are imported from supplement_s10.py. Joins existing tables only.
Settings `supplement_s10d:` in config/config.yaml.

Where each column of S10d_acquired_v5_comparisons.tsv comes from:
  comparison_id, comparison, unit   fixed by supplement_s10d.py (2 comparisons x 3 subsets)
  subset                            supplement/S1_samples.tsv `cell_equivalents` against load_low / load_high (the
                                    S10 / S10b / S10c floors)
  mallard_n, bat_n                  animals in S1_samples.tsv (`group` sample, host Mallard / Nathusius bat)
  mallard_*, bat_* summaries        acquired_v5_by_animal.tsv `carrier_v3` and `acquired_genes_contig_n`
  test, statistic, p_value          supplement_s10.fisher_exact / supplement_s10.mann_whitney
  p_holm                            supplement_s10.holm over every S10d row (S10d is corrected on its own)
  effect_measure, effect,
  ci_low, ci_high                   supplement_s10.odds_ratio_ci / supplement_s10.cliffs_delta_ci
  mallard_genes, bat_genes          union of `acquired_genes_contig` over the subset's animals
  note                              supplement_s10d.py
"""

SUP10D = config["supplement_s10d"]
SUP10DW = f"{workflow.basedir}/../supplement"
SUP10D_SETTINGS = json.dumps(SUP10D, separators=(",", ":"))


rule supplement_s10d:
    """S10d_acquired_v5_comparisons.tsv and S10d_columns.tsv (supplement_s10d.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10d` builds from the existing tables.
        samples=SUP10D["samples"],
        by_animal=SUP10D["by_animal"],
        script=f"{workflow.basedir}/scripts/supplement_s10d.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10DW}/S10d_acquired_v5_comparisons.tsv",
        columns=f"{SUP10DW}/S10d_columns.tsv",
    params:
        settings=SUP10D_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10d_settings.json",
    log:
        f"{LOGS}/supplement/s10d_acquired_v5_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10d_acquired_v5_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} " + SUP10DW + " > {log} 2>&1")
