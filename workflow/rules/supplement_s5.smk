"""Supplementary Table S5, bin function, target `supplement_s5`.

The 509 bacterial analysis bins: per-bin function groups, specialist calls, chitinase / plant cell wall / mucin /
starch CAZyme genes per megabase, complete KEGG modules, KO-annotated and unknown-function genes (S5a); the function
catalogue with its sources (S5b); genes per KEGG ortholog (S5c) and per CAZy family (S5d) per bin; one column
dictionary. Joins existing tables only (bin_function_table, funcgen and the eggNOG-mapper annotations); nothing is
rerun. Settings `supplement_s5:` in config/config.yaml, starch families from `bin_roles.starch_families`.
"""

SUP5 = config["supplement_s5"]
SUP5W = f"{workflow.basedir}/../supplement"
SUP5_SETTINGS = json.dumps({**SUP5, "starch_families": config["bin_roles"]["starch_families"],
                            "catalogue": config["bin_function_table"]["catalogue"]}, separators=(",", ":"))


rule supplement_s5:
    """S5a-d and S5_columns.tsv (supplement_s5.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s5` builds from the existing tables.
        function_table=SUP5["function_table"],
        catalogue=config["bin_function_table"]["catalogue"],
        ko_counts=SUP5["ko_counts"],
        cazy_families=SUP5["cazy_families"],
        eggnog=SUP5["eggnog"],
        script=f"{workflow.basedir}/scripts/supplement_s5.py",
    output:
        s5a=f"{SUP5W}/S5a_bin_function.tsv",
        s5b=f"{SUP5W}/S5b_function_catalogue.tsv",
        s5c=f"{SUP5W}/S5c_ko_matrix.tsv.gz",
        s5d=f"{SUP5W}/S5d_cazy_matrix.tsv",
        columns=f"{SUP5W}/S5_columns.tsv",
    params:
        # Through a file, never the shell: the source texts carry apostrophes.
        settings=SUP5_SETTINGS,
        settings_json=f"{LOGS}/supplement/s5_settings.json",
    log:
        f"{LOGS}/supplement/s5_bin_function.log",
    benchmark:
        f"{LOGS}/supplement/s5_bin_function.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell(
            "python -I {input.script} @{params.settings_json} {output.s5a} {output.s5b} {output.s5c} {output.s5d} "
            "{output.columns} > {log} 2>&1"
        )
