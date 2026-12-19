"""Patch 55 (Anbu, 2026-12-19): patch 53's Figure 2 split into Figure 2 (panels a and b) and Figure 3 (the amsH tree),
panel letters in lower case, Liberation Sans (patch 55a, patch_fonts_55.py). Same inputs and checks as post_figure2_53.

  post_figure2_55  figure2_55.py -> post/<set>/figure2_55/figure_2.* and figure_3.* (png, pdf, tsv, _check.tsv, _legend.txt)

S12bk is read through a plain path in params, as in rule post_figure2_53. Inputs are read only. New files only.
"""
P55_FIG = f"{O}/figure2_55"

localrules: post_figure2_55


rule post_figure2_55:
    """Figure 2 (a = S12bk, b = old Figure 3 A) and Figure 3 (the amsH tree = old Figure 3 B)."""
    input:
        old3=rules.post_figure2_52.input.old3,
        s16a=rules.post_figure3_16.input.s16a,
        s16b=rules.post_figure3_16.input.s16b,
        plant_bins_by_diet=rules.post_figure3_16.input.plant_bins_by_diet,
        plant_bins_diet_test=rules.post_figure3_16.input.plant_bins_diet_test,
        trees=rules.post_figure3_16.input.trees,
        markers=rules.post_figure3_16.input.markers,
        hits=rules.post_figure3_16.input.hits,
        copies=rules.post_figure3_16.input.copies,
        script=f"{POST}/figure2_55.py",
        f53=f"{POST}/figure2_53.py",
        f52=f"{POST}/figure2_52.py",
        f3=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
        f21=f"{POST}/figures_21.py",
    output:
        [f"{P55_FIG}/figure_{n}{s}" for n in (2, 3) for s in (".png", ".pdf", ".tsv", "_check.tsv", "_legend.txt")],
    params:
        s12bk=f"{P33_FIG}/figure_2_data.tsv",  # a plain path: no edge to post_human_combined_33_figure
        settings_a=p33_figure_settings,
        settings_3=rules.post_figure2_52.params.settings_3,
    log:
        f"{PLOGS}/figure2_55.log",
    shell:
        "({POST_TOOLS}; test -s {params.s12bk} || {{ echo 'figure2_55: {params.s12bk} is missing or empty'; exit 1; }}; "
        "mkdir -p {P55_FIG}; "
        "treeplot_python -I {input.script} {params.s12bk} {params.settings_a:q} {params.settings_3:q} {PT_TREES} "
        "{input.old3} {P55_FIG}) > {log} 2>&1"
