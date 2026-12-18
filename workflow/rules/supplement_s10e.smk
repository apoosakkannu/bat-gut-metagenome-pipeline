"""Supplementary Table S10e, nitrogen recycling genes compared between mallards and Nathusius' bats, target
`supplement_s10e`.

The animal is the unit. For each of the three routes of rule `nitrogen_recycling` (oxidative uric acid route,
reductive uric acid cluster = the anaerobic purinolytic route, urease), over the Kraken2-Bacteria contigs (>= 1.5 kb)
of each animal: genes per megabase and the depth-weighted count per cell equivalent. Mallards against bats with
Mann-Whitney U, Holm correction over every row of S10e, Cliff's delta with a 95% interval, on all animals and on
animals with at least `load_low` and `load_high` cell equivalents. The route KOs are the `nitrogen_recycling.routes`
settings themselves. The script recomputes depth per cell from the gene table and the Stage 3c coverage tables and
stops unless its genes and genes/Mb equal results/nitrogen_recycling/genes_per_mb_by_animal.tsv and its urease and
uric_acid figures equal results/contig_function_counts/counts_by_sample.tsv. Statistics imported from
supplement_s10.py. Settings `supplement_s10e:` in config/config.yaml.
Run: `supplement_s10e --allowed-rules supplement_s10e --nolock`.

Where each column of S10e_nitrogen_recycling_comparisons.tsv comes from:
  route_id, route_definition, kos   config nitrogen_recycling.routes
  route                             config supplement_s10e.route_labels
  comparison_id, comparison, unit   supplement_s10e.py (3 routes x 2 measures)
  subset                            supplement/S1_samples.tsv `cell_equivalents` against load_low / load_high
  mallard_n, bat_n, *_with_genes,
  *_genes, *_summary, *_value       per-animal values (S10e_per_animal.tsv): results/contig_function/contig_genes.tsv.gz
                                    (Kraken2-Bacteria genes of the route), summary_by_sample.tsv
                                    (`contig_bp_bacteria`), Stage 3c map/coverage.tsv.gz `meandepth`, S1 cell_equivalents
  test, statistic, p_value          supplement_s10.mann_whitney
  p_holm                            supplement_s10.holm over every S10e row
  effect_measure, effect, ci_*      supplement_s10.cliffs_delta_ci
  note                              supplement_s10e.py
"""

SUP10E = config["supplement_s10e"]
SUP10EW = f"{workflow.basedir}/../supplement"
SUP10E_SETTINGS = json.dumps(
    {
        **SUP10E,
        "assembly_dir": ASM,
        "routes": config["nitrogen_recycling"]["routes"],
        "bacteria_domain": config["nitrogen_recycling"]["bacteria_domain"],
    },
    separators=(",", ":"),
)


rule supplement_s10e:
    """S10e_nitrogen_recycling_comparisons.tsv, S10e_per_animal.tsv and S10e_columns.tsv (supplement_s10e.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s10e` builds from the existing tables.
        samples=SUP10E["samples"],
        genes=SUP10E["genes"],
        summary=SUP10E["summary"],
        counts=SUP10E["counts"],
        route_table=SUP10E["route_table"],
        script=f"{workflow.basedir}/scripts/supplement_s10e.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        table=f"{SUP10EW}/S10e_nitrogen_recycling_comparisons.tsv",
        per_animal=f"{SUP10EW}/S10e_per_animal.tsv",
        columns=f"{SUP10EW}/S10e_columns.tsv",
    params:
        settings=SUP10E_SETTINGS,
        settings_json=f"{LOGS}/supplement/s10e_settings.json",
    log:
        f"{LOGS}/supplement/s10e_nitrogen_recycling_comparisons.log",
    benchmark:
        f"{LOGS}/supplement/s10e_nitrogen_recycling_comparisons.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} " + SUP10EW + " > {log} 2>&1")
