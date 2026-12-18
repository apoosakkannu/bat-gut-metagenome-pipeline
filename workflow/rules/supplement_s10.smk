"""Supplementary Table S10, group comparisons between mallards and Nathusius' bats, target `supplement_s10`.

Fisher's exact test for proportions, Mann-Whitney U for counts and shares, Holm correction over every row of the
table, and an effect size with a 95% confidence interval on each row (odds ratio, or Cliff's delta). Each
comparison is run three ways: all animals, animals with at least `load_low` and at least `load_high` bacterial
cell equivalents. Joins existing tables only; nothing is recomputed. Settings `supplement_s10:` in
config/config.yaml, definitions in supplement_s10.py and in the S10_columns.tsv dictionary.
"""

SUP10 = config["supplement_s10"]
SUP10W = f"{workflow.basedir}/../supplement"
SUP10_SETTINGS = json.dumps(SUP10, separators=(",", ":"))


rule supplement_s10:
    """S10_group_comparisons.tsv and S10_columns.tsv (supplement_s10.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10` builds from the existing tables.
        samples=SUP10["samples"],
        hits=SUP10["hits"],
        bin_function_table=SUP10["bin_function_table"],
        lens_by_sample=SUP10["lens_by_sample"],
        script=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10W}/S10_group_comparisons.tsv",
        columns=f"{SUP10W}/S10_columns.tsv",
    params:
        settings=SUP10_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10_settings.json",
    log:
        f"{LOGS}/supplement/s10_group_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10_group_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} " + SUP10W + " > {log} 2>&1")
