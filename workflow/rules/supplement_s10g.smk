"""Supplementary Table S10g, nitrogen recycling genes compared between mallards and Nathusius' bats with the
reductive uric acid route from the cluster call of rule uric_acid_cluster, target `supplement_s10g`.

The animal is the unit. Over the Kraken2-Bacteria contigs (>= 1.5 kb) of each animal: reductive uric acid clusters
per megabase and cluster genes per megabase (results/uric_acid_cluster/clusters_per_mb_by_animal.tsv), and, as in
S10e, genes per megabase and depth-weighted genes per cell equivalent of the oxidative uric acid route and urease
(supplement_s10e.animal_values with the S10e settings, both S10e cross-checks included). Mallards against bats with
Mann-Whitney U, Holm correction over every row of S10g, Cliff's delta with a 95% interval, on all animals and on
animals with at least `load_low` and `load_high` cell equivalents. Statistics imported from supplement_s10.py.
Settings `supplement_s10g:` in config/config.yaml (with `supplement_s10e:` for the S10e inputs).
Run: `supplement_s10g --allowed-rules supplement_s10g --nolock`.

Where each column of S10g_nitrogen_recycling_cluster_comparisons.tsv comes from:
  route_id, route, definition      config uric_acid_cluster (cluster), nitrogen_recycling.routes and
                                   supplement_s10e.route_labels (oxidative route, urease)
  comparison_id, comparison, unit  supplement_s10g.py (2 cluster measures + 2 routes x 2 S10e measures)
  subset                           supplement/S1_samples.tsv `cell_equivalents` against load_low / load_high
  mallard_n ... bat_value          per-animal values (S10g_per_animal.tsv): cluster table `*_bacteria` columns over
                                   summary_by_sample `contig_bp_bacteria`; S10e per-animal route values
  test, statistic, p_value         supplement_s10.mann_whitney
  p_holm                           supplement_s10.holm over every S10g row
  effect_measure, effect, ci_*     supplement_s10.cliffs_delta_ci
  note                             supplement_s10g.py
"""

SUP10G = config["supplement_s10g"]
SUP10GW = f"{workflow.basedir}/../supplement"
SUP10G_SETTINGS = json.dumps(
    {
        **SUP10E,
        **SUP10G,
        "assembly_dir": ASM,
        "routes": config["nitrogen_recycling"]["routes"],
        "bacteria_domain": config["nitrogen_recycling"]["bacteria_domain"],
        "cluster": {
            "reference_proteins": sum(len(f["accessions"]) for f in config["uric_acid_cluster"]["families"]),
            "families": len(config["uric_acid_cluster"]["families"]),
            "min_genes": config["uric_acid_cluster"]["min_genes"],
            "window_bp": config["uric_acid_cluster"]["window_bp"],
        },
    },
    separators=(",", ":"),
)


rule supplement_s10g:
    """S10g_nitrogen_recycling_cluster_comparisons.tsv, S10g_per_animal.tsv and S10g_columns.tsv."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10g` builds from the existing tables.
        samples=SUP10G["samples"],
        cluster_table=SUP10G["cluster_table"],
        genes=SUP10E["genes"],
        summary=SUP10E["summary"],
        counts=SUP10E["counts"],
        route_table=SUP10E["route_table"],
        script=f"{workflow.basedir}/scripts/supplement_s10g.py",
        s10e=f"{workflow.basedir}/scripts/supplement_s10e.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10GW}/S10g_nitrogen_recycling_cluster_comparisons.tsv",
        per_animal=f"{SUP10GW}/S10g_per_animal.tsv",
        columns=f"{SUP10GW}/S10g_columns.tsv",
    params:
        settings=SUP10G_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10g_settings.json",
    log:
        f"{LOGS}/supplement/s10g_nitrogen_recycling_cluster_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10g_nitrogen_recycling_cluster_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} {input.s10e} " + SUP10GW
              + " > {log} 2>&1")
