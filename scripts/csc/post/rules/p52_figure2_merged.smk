"""Patch 52: one Figure 2 of three panels (Anbu, 2026-12-18; journal limit of six figures and tables).

  post_figure2_52  figure2_52.py: A = the human-pathogen species by diet of patch 33's Figure 2, drawn again from its
                   figure table (S12bk); B and C = panels A and B of patch 16's Figure 3 (plant-pathogen markers by
                   diet, the amsH tree), drawn by figure3_16.py's functions from rule post_figure3_16's inputs and
                   settings. Nothing is recomputed; B and C are checked against figures_16/figure_3.tsv and A against
                   S12bk. Writes post/<set>/figure2_52/figure_2.{png,pdf,tsv} and figure_2_check.tsv. One small
                   job through submit_post.sh (config/csc/post/resources_52_figure2.tsv: 1 core, 4 GB, 1 h).

The manuscript folder is then renumbered by scripts/csc/post/renumber_52.py (plan, then apply), not by
make_manuscript_folder.sh. Sorts after p10i_, p16b_ and p33_ (PT_TREES, PT_SETTINGS, P16B_FIG3, p16b_versions,
P33_FIG, p33_figure_settings are used). Inputs are read only. New files only.
"""
P52_FIG = f"{O}/figure2_52"

localrules: post_figure2_52


rule post_figure2_52:
    """Figure 2: A = old Figure 2 (S12bk), B and C = old Figure 3 A and B."""
    input:
        s12bk=f"{P33_FIG}/figure_2_data.tsv",
        old3=f"{P16B_FIG}/figure_3.tsv",
        s16a=rules.post_figure3_16.input.s16a,
        s16b=rules.post_figure3_16.input.s16b,
        plant_bins_by_diet=rules.post_figure3_16.input.plant_bins_by_diet,
        plant_bins_diet_test=rules.post_figure3_16.input.plant_bins_diet_test,
        trees=rules.post_figure3_16.input.trees,
        markers=rules.post_figure3_16.input.markers,
        hits=rules.post_figure3_16.input.hits,
        copies=rules.post_figure3_16.input.copies,
        script=f"{POST}/figure2_52.py",
        f3=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
        f21=f"{POST}/figures_21.py",
    output:
        [f"{P52_FIG}/figure_2{s}" for s in (".png", ".pdf", ".tsv", "_check.tsv")],
    params:
        settings_a=p33_figure_settings,
        # rule post_figure3_16's settings, built the same way
        settings_3=lambda w, input: json.dumps(
            {**P16B_FIG3, "s16a": input.s16a, "s16b": input.s16b, "plant_bins_by_diet": input.plant_bins_by_diet,
             "plant_bins_diet_test": input.plant_bins_diet_test, "markers": input.markers, "bat_hits": input.hits,
             "reference_copies": input.copies, "outgroup_genera": PT_SETTINGS["outgroup_genera"],
             "bootstrap": PT_SETTINGS["bootstrap"],
             "software": {k: p16b_versions().get(k, "NA") for k in ("mafft", "iqtree3")}}, separators=(",", ":")),
    log:
        f"{PLOGS}/figure2_52.log",
    shell:
        "({POST_TOOLS}; mkdir -p {P52_FIG}; treeplot_python -I {input.script} {input.s12bk} {params.settings_a:q} "
        "{params.settings_3:q} {PT_TREES} {input.old3} {P52_FIG}) > {log} 2>&1"
