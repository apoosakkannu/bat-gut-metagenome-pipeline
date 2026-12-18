"""Supplementary Table S6, resistance genes, target `supplement_s6`.

Curated gene calls by sample at read, contig and bin level for acquired, intrinsic, species-intrinsic and biocide /
metal genes (S6a), the read-supported acquired layer (S6b), the CARD intrinsic gene table (S6c) and its aliases
(S6d), the Nathusius bat culture-panel calls with their origin (S6e), the database comparison (S6f), the curation
table (S6g), the thresholds of every step (S6h) and one column dictionary. Joins existing tables; the only new
computation is the biocide / metal rows of S6a, made with the level_comparison rules and checked against
level_comparison for the other three categories. Settings `supplement_s6:` in config/config.yaml; read rule from
`level_comparison.reads`.
"""

SUP6 = config["supplement_s6"]
SUP6W = f"{workflow.basedir}/../supplement"


def _sup6_threshold(t):
    """A threshold row; a `config` entry is read from the loaded config, so the table shows the value in force."""
    t = dict(t)
    if "config" in t:
        v = config
        for k in t["config"].split("."):
            v = v[k]
        t["value"] = ",".join(map(str, v)) if isinstance(v, list) else str(v)
        t["source"] = "config/config.yaml: " + t.pop("config")
    return t


SUP6_SETTINGS = json.dumps({
    **{k: v for k, v in SUP6.items() if k != "thresholds"},
    "thresholds": [_sup6_threshold(t) for t in SUP6["thresholds"]],
    "reads": config["level_comparison"]["reads"],
    "stage3b_hits": [[h, f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv"] for h, s in MC_SETS.items()],
    "binning_dir": BINA,
    "assembly_dir": ASM,
    "repo_root": f"{workflow.basedir}/..",
}, separators=(",", ":"))


rule supplement_s6:
    """S6a-h and S6_columns.tsv (supplement_s6.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s6` builds from the existing tables.
        level_comparison=SUP6["level_comparison"],
        resistome_hits=SUP6["resistome_hits"],
        resistome_samples=SUP6["resistome_samples"],
        curation=SUP6["curation"],
        read_supported=SUP6["read_supported"],
        intrinsic_genes=SUP6["intrinsic_genes"],
        card_aliases=SUP6["card_aliases"],
        bat_panel_origin=SUP6["bat_panel_origin"],
        database_comparison=SUP6["database_comparison"],
        bin_function_table=SUP6["bin_function_table"],
        stage3b=[f"{RESULTS}/stage3b_reads{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        script=f"{workflow.basedir}/scripts/supplement_s6.py",
        helper=f"{workflow.basedir}/scripts/resistome_curation_common.py",
    output:
        s6a=f"{SUP6W}/S6a_gene_calls_by_sample.tsv",
        s6b=f"{SUP6W}/S6b_read_supported_acquired.tsv",
        s6c=f"{SUP6W}/S6c_intrinsic_genes_card.tsv",
        s6d=f"{SUP6W}/S6d_card_aliases.tsv",
        s6e=f"{SUP6W}/S6e_bat_panel_origin.tsv",
        s6f=f"{SUP6W}/S6f_database_comparison.tsv",
        s6g=f"{SUP6W}/S6g_megares_curation.tsv",
        s6h=f"{SUP6W}/S6h_thresholds.tsv",
        columns=f"{SUP6W}/S6_columns.tsv",
    params:
        settings=SUP6_SETTINGS,
        settings_json=f"{LOGS}/supplement/s6_settings.json",
    log:
        f"{LOGS}/supplement/s6_resistance_genes.log",
    benchmark:
        f"{LOGS}/supplement/s6_resistance_genes.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} " + SUP6W + " > {log} 2>&1")
