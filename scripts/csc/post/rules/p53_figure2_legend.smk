"""Patch 53: patch 52's Figure 2 from the S12bk that is already there, with its legend (Anbu, 2026-12-18).

  post_figure2_53  figure2_53.py: the figure of rule post_figure2_52 (figure2_52.py, same inputs and checks) and
                   figure_2_legend.txt, the caption renumber_53.py puts into the manuscript folder. Writes
                   post/<set>/figure2_53/. One small job through submit_post.sh (config/csc/post/resources_53_figure2.tsv:
                   1 core, 4 GB, 1 h).

S12bk (human_combined_33/figure/figure_2_data.tsv) is read through a plain path in params, not as an input, so the
DAG has no edge to rule post_human_combined_33_figure and that job is never pulled in, whatever its code or input
dates (ancient() does not do this: with ancient() Snakemake 8.30 still schedules an out-of-date producer). The step
stops when the file is missing or empty. Patch 43's change of figure2_32.py (drawing, legend draft and two check labels) leaves
figure_2_data.tsv byte for byte the same - test_patch_53.sh runs both versions - so the S12bk of 17 December stands. The other side of
the plain path: a later rerun of post_human_combined_33_figure does not make this rule out of date; rerun it by hand.
Sorts after p10i_, p16b_, p33_ and p52_. Inputs are read only. New files only.
"""
P53_FIG = f"{O}/figure2_53"

localrules: post_figure2_53


rule post_figure2_53:
    """Figure 2 (A = S12bk, B and C = old Figure 3 A and B) and its legend; S12bk by plain path."""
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
        script=f"{POST}/figure2_53.py",
        f52=f"{POST}/figure2_52.py",
        f3=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
        f21=f"{POST}/figures_21.py",
    output:
        [f"{P53_FIG}/figure_2{s}" for s in (".png", ".pdf", ".tsv", "_check.tsv", "_legend.txt")],
    params:
        s12bk=f"{P33_FIG}/figure_2_data.tsv",  # a plain path: no edge to post_human_combined_33_figure
        settings_a=p33_figure_settings,
        settings_3=rules.post_figure2_52.params.settings_3,
    log:
        f"{PLOGS}/figure2_53.log",
    shell:
        "({POST_TOOLS}; test -s {params.s12bk} || {{ echo 'figure2_53: {params.s12bk} is missing or empty; "
        "S12bk must exist (rule post_human_combined_33_figure)'; exit 1; }}; mkdir -p {P53_FIG}; "
        "treeplot_python -I {input.script} {params.s12bk} {params.settings_a:q} {params.settings_3:q} {PT_TREES} "
        "{input.old3} {P53_FIG}) > {log} 2>&1"
