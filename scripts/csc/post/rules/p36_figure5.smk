"""Patch 36: Figure 5 of the second paper (diet-related function) with the 13 substrate-family panels grouped by four
categories, one heading each, in the Methods order (Anbu, 2026-12-17; docs/csc/post/p36_figure5.md).
scripts/csc/post/figure5_36.py draws it with figures_21.py's helpers, unchanged.

  post_figure5_36   Figure 5 from S5e and S5g (the tables patch 21's Figure 5 reads), legend text with the category
                    headings, check table (every family drawn once, same animals, an S5g row for every family)

No new analysis and no table is rebuilt: the diets, colours, points, median bars, q and per-Mb values are patch 21's.
Everything is written under post/<set>/figures_36/. Patch 21's Figure 5 (figures_21/figure_5.*) is left where it is;
make_manuscript_folder.sh now takes Figure 5 from figures_36/. Sorts after p21_ (P21_DIETS, p21_settings, P21_TG).
"""
P36 = f"{O}/figures_36"
# Categories in drawing order; panel names as in the Methods. config key figure5_36_categories overrides the list.
P36_CATEGORIES = config.get("figure5_36_categories") or [
    ["Plant polymers", [["starch", "Starch"], ["cellulose", "Cellulose"], ["hemicellulose", "Hemicellulose"],
                        ["pectin", "Pectin"]]],
    ["Insect substrates", [["chitin", "Chitin"], ["uric_acid", "Uric acid"]]],
    ["Substrates from the host", [["urease", "Urease"], ["bile_salt_hydrolase", "Bile salt hydrolase"],
                                  ["host_glycan_mucin", "Degradation of host glycans and mucin"]]],
    ["Fermentation products", [["butyrate_terminal", "Butyrate formation"],
                               ["propionate_propanediol", "Propionate formation (propanediol route)"],
                               ["propionate_succinate", "Propionate formation (succinate route)"],
                               ["sulfate_reduction", "Sulfate reduction"]]],
]


localrules: post_figure5_36


rule post_figure5_36:
    """Figure 5 grouped by category (S5e, S5g; the same inputs as post_figure5_21)."""
    input:
        s5e=f"{P21_TG}/substrate_by_animal.tsv",
        s5g=f"{P21_TG}/substrate_diet_test.tsv",
        script=f"{POST}/figure5_36.py",
        f21=f"{POST}/figures_21.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P36}/figure_5{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv")],
    params:
        settings=lambda wc: p21_settings("S5e", "S5g", categories=P36_CATEGORIES),
    log:
        f"{PLOGS}/figure5_36.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.s5e} {input.s5g} {params.settings:q} {P36}) "
        "> {log} 2>&1"
