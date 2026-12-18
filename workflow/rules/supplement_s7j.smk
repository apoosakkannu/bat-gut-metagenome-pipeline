"""Supplementary Table S7j, the complete vertebrate-disease bacteria table, target `supplement_s7j`.

Every row of docs/host_disease_bacteria_existing.tsv (S7d holds only the rows backed by a bin), all columns, plus
`analysis_bins_n` (the high- or medium-quality Stage 3m analysis bins behind the row, recomputed from the binning
analysis set and checked against bins_n) and `sample_analysis_bins_n` (all analysis bins of the run). The column
dictionary reuses the S7d descriptions of S7_columns.tsv. Joins existing tables only; nothing is rerun. Settings
`supplement_s7j:` in config/config.yaml.
"""

SUP7J = config["supplement_s7j"]
SUP7JW = f"{workflow.basedir}/../supplement"
SUP7J_SETTINGS = json.dumps({**SUP7J, "analysis_qualities": config["binning"]["analysis_qualities"]},
                            separators=(",", ":"))


rule supplement_s7j:
    """S7j_host_disease_all.tsv and S7j_columns.tsv (supplement_s7j.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s7j` builds from the existing tables.
        host_disease=SUP7J["host_disease"],
        bins=SUP7J["bins"],
        s7_columns=SUP7J["s7_columns"],
        script=f"{workflow.basedir}/scripts/supplement_s7j.py",
    output:
        s7j=f"{SUP7JW}/S7j_host_disease_all.tsv",
        columns=f"{SUP7JW}/S7j_columns.tsv",
    params:
        settings=lambda w: SUP7J_SETTINGS,
        settings_json=f"{LOGS}/supplement/s7j_settings.json",
    log:
        f"{LOGS}/supplement/s7j_host_disease_all.log",
    benchmark:
        f"{LOGS}/supplement/s7j_host_disease_all.benchmark.tsv"
    run:
        # The settings carry no apostrophes, but they go to a file as in the other supplement rules.
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} " + SUP7JW + " > {log} 2>&1")
