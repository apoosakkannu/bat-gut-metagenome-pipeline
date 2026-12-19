"""Patch 18: Figure 1 (the circular bin tree) and Additional file 2: Tables S2b and S2c as Anbu asked on 14 Dec
(docs/csc/post/p18_figure1.md).

  post_figure1_18_annotation  figure1_18.py annotation: patch 10d's pruned-tree annotation, fruit and nectar as plant
  post_figure1_18_settings    figure1_18.py callouts: patch 10d's circular settings with the four call-outs only, all
                              off the rim with leader lines, and the diet colours (FIGURE1_18["hosts"])
  post_figure1_18_collapse    the first manuscript's bin_phylogeny_collapse.py, unchanged, on the two files above
  post_figure1_18_recount     figure1_18.py recount: n_bins = the selected bins each clade and call-out stands for
                              (total = the selected bins, checked); the rim threshold N for 12-15 named genera;
                              patch 54: then figure1_54.py notes (config/csc/post/figure1_54_notes.tsv) on S2c
  post_figure1_18             target: figure1_18.R -> Figure_1.pdf/png, genus_key.tsv (S2b), and README.md

Everything is written under post/<set>/excluded_bins/figure1_18/; patch 10d's folder is read, never written. Sorts
after p10d_ and before p1_ to p9_, so patch 10d's rules are named through `rules.` and the rest by path. New files
only, apart from the S2b / S2c rows of paper_numbering_patch9.tsv and the Figure 1 line of make_manuscript_folder.sh.
"""
X18 = f"{XB}/figure1_18"
# Diet colours in the key's order (plant, insect, meat, fish, blood), disjoint from the phylum palette of the R script.
# label_min_bins: null = choose N from label_genera (the smallest N naming at most `max` genus clades).
FIGURE1_18 = {
    "diet_merge": {"fruit": "plant", "nectar": "plant"},
    "hosts": [
        {"host": "plant", "label": "Plant-eating", "colour": "#18A878"},
        {"host": "insect", "label": "Insect-eating", "colour": "#2878D0"},
        {"host": "meat", "label": "Meat-eating", "colour": "#885800"},
        {"host": "fish", "label": "Fish-eating", "colour": "#B03060"},
        {"host": "blood", "label": "Blood-feeding", "colour": "#E86830"},
    ],
    "callouts": ["Lonsdalea populi", "Erwinia aphidicola", "Pantoea agglomerans", "Vibrio cholerae"],
    "label_genera": {"min": 12, "max": 15},
    "label_min_bins": None,
    # Circular-figure settings over patch 10d's: rim labels (genera and call-outs) on one ring, at least
    # rim_spacing_deg degrees of arc apart, rim_gap_frac of the tree width outside the outermost ring.
    "circular": {"rim_spacing_deg": 5, "rim_gap_frac": 0.05, "host_legend_title": "diet", "callout_italic": True},
}
FIGURE1_18.update(config.get("figure1_18", {}))  # --config figure1_18=... (simulation only)


def figure1_18_settings():
    return json.dumps(FIGURE1_18, separators=(",", ":"))


localrules: post_figure1_18_annotation, post_figure1_18_settings, post_figure1_18_recount, post_figure1_18


rule post_figure1_18_annotation:
    input:
        annotation=rules.post_bin_tree_pruned_annotation.output[0],
        script=f"{POST}/figure1_18.py",
    output:
        f"{X18}/bin_phylogeny_annotation.tsv",
    params:
        settings=lambda wc: figure1_18_settings(),
    log:
        f"{PLOGS}/figure1_18_annotation.log",
    shell:
        "python -I {input.script} annotation {input.annotation} '{params.settings}' {output} > {log} 2>&1"


rule post_figure1_18_settings:
    input:
        settings=rules.post_bin_tree_pruned_callouts.output.settings,
        script=f"{POST}/figure1_18.py",
    output:
        f"{X18}/work/circular_settings_callouts.json",
    params:
        settings=lambda wc: figure1_18_settings(),
    log:
        f"{PLOGS}/figure1_18_settings.log",
    shell:
        "python -I {input.script} callouts {input.settings} '{params.settings}' {output} > {log} 2>&1"


rule post_figure1_18_collapse:
    input:
        tree=rules.post_bin_tree_prune_tables.output.tree,
        annotation=rules.post_figure1_18_annotation.output[0],
        settings=rules.post_figure1_18_settings.output[0],
        script=f"{FMS}/bin_phylogeny_collapse.py",
    output:
        tree=f"{X18}/bin_phylogeny.collapsed.nwk",
        clades=f"{X18}/work/clades_cluster_sum.tsv",
        rings=f"{X18}/work/circular_rings.tsv",
        callouts=f"{X18}/work/callouts_cluster_sum.tsv",
    log:
        f"{PLOGS}/figure1_18_collapse.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.tree} {input.annotation} \"$(cat {input.settings})\" "
        "{output.tree} {output.clades} {output.rings} {output.callouts}) > {log} 2>&1"


rule post_figure1_18_recount:
    input:
        clades=rules.post_figure1_18_collapse.output.clades,
        callouts=rules.post_figure1_18_collapse.output.callouts,
        tips=rules.post_bin_tree_prune_tables.output.tips,
        clusters=rules.post_bin_tree_prune_tables.output.clusters,
        selected=rules.post_bin_tree_prune_tables.output.selected,
        settings=rules.post_figure1_18_settings.output[0],
        script=f"{POST}/figure1_18.py",
        notes="config/csc/post/figure1_54_notes.tsv",   # patch 54: paper wording of the call-out notes (S2c)
        notes_script=f"{POST}/figure1_54.py",
    output:
        clades=f"{X18}/bin_phylogeny_clades.tsv",
        callouts=f"{X18}/bin_phylogeny_callouts.tsv",
        settings=f"{X18}/work/circular_settings.json",
        threshold=f"{X18}/rim_threshold.tsv",
    params:
        settings=lambda wc: figure1_18_settings(),
    log:
        f"{PLOGS}/figure1_18_recount.log",
    shell:
        "python -I {input.script} recount {input.clades} {input.callouts} {input.tips} {input.clusters} "
        "{input.selected} {input.settings} '{params.settings}' {output.clades} {output.callouts} {output.settings} "
        "{output.threshold} > {log} 2>&1 && python -I {input.notes_script} notes {input.notes} {output.callouts} >> {log} 2>&1"


rule post_figure1_18:
    """Patch 18 target: Figure 1, S2b (genus_key.tsv), S2c (bin_phylogeny_callouts.tsv) and the README."""
    input:
        tree=rules.post_figure1_18_collapse.output.tree,
        clades=rules.post_figure1_18_recount.output.clades,
        rings=rules.post_figure1_18_collapse.output.rings,
        callouts=rules.post_figure1_18_recount.output.callouts,
        settings=rules.post_figure1_18_recount.output.settings,
        script=f"{POST}/figure1_18.R",
        readme="docs/csc/post/p18_figure1_README.md",
    output:
        pdf=f"{X18}/Figure_1.pdf",
        png=f"{X18}/Figure_1.png",
        key=f"{X18}/genus_key.tsv",
        readme=f"{X18}/README.md",
    threads: 2
    log:
        f"{PLOGS}/figure1_18.log",
    shell:
        "({POST_TOOLS}; set -e; Rscript_ggtree --vanilla {input.script} {input.tree} {input.clades} {input.rings} "
        "{input.callouts} \"$(cat {input.settings})\" {output.pdf} {output.png} {output.key}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"
