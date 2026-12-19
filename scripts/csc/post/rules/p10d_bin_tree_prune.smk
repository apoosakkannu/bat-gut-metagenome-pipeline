"""Patch 10d: the bins patch 10 leaves out (Additional file 13: Table S13a) removed from patch 3's existing bin tree
and its tip and cluster tables, by pruning, not by building the tree again (docs/csc/post/p10d_bin_tree_prune.md).

  post_bin_tree_prune           bin_tree_prune.py: selected bins, clusters, bin tips, tip sources and the rooted
                                tree(s) without the left-out bins; tip_changes.tsv, tip_counts.tsv (before / after)
  post_bin_tree_pruned_annotation, _figure, _collapse, _circular
                                the first manuscript's annotation, figure, collapsed tree, clade table, call-outs,
                                circular figure and genus key, unchanged, on the pruned tree and tables
  post_bin_tree_pruned_callouts the circular figure's settings without the call-outs that have no bin tip left
                                (bin_phylogeny_collapse.py stops on such a call-out); callouts_dropped.tsv lists them

No skani, MSA, FastTree or IQ-TREE job is run: the pruned tree is the existing one with tips removed. The IQ-TREE
tree is pruned too when patch 3's bin_phylogeny.iqtree.rooted.nwk exists when the workflow starts; nothing starts it.
Everything is written under results/public_bats_csc/post/<set>/excluded_bins/bin_tree_pruned/; patch 3's folder is
read, never written.

Same contract as patches 7 to 10c: new files only. Like the other p10*.smk files this one sorts before p1_*.smk and
p3_phylogeny.smk, so it names patch 3's outputs by path and reads patch 3's settings (bph_settings, POST_TOOLS,
BPH_NICE) only inside lambdas and shell commands.

Targets: post_bin_tree_prune (the tables and the tree), post_bin_tree_pruned_figures (also the figures).
"""
XT = f"{XB}/bin_tree_pruned"
XT_BPH = f"{O}/bin_phylogeny"
# keep_cluster_tip: a left-out representative's tip stays, renamed to its cluster's next representative, when the
# cluster keeps a bin that is not a tip already. drop_orphan_references: a GTDB reference tip leaves with the last bin
# tip of its lineage. Both as bin_phylogeny_cluster.py / bin_phylogeny_msa.py would choose from the remaining bins.
BIN_TREE_PRUNE_SETTINGS = {"keep_cluster_tip": True, "drop_orphan_references": True}
XT_TREES = [f"{XT_BPH}/bin_phylogeny.rooted.nwk"] + (
    [f"{XT_BPH}/bin_phylogeny.iqtree.rooted.nwk"] if os.path.exists(f"{XT_BPH}/bin_phylogeny.iqtree.rooted.nwk") else [])


def xt_settings():
    s = {**BIN_TREE_PRUNE_SETTINGS, "skani": f"{XT_BPH}/work/skani.tsv"}
    s.update({k: config["bin_phylogeny"][k] for k in ("reference_rank", "cluster_ani", "cluster_min_af")})
    return json.dumps(s, separators=(",", ":"))


localrules: post_bin_tree_prune, post_bin_tree_pruned_figures


rule post_bin_tree_prune_tables:
    input:
        excluded=f"{XB}/excluded_bins.tsv",
        sheet=SHEET,
        selected=f"{XT_BPH}/selected_bins.tsv",
        clusters=f"{XT_BPH}/clusters.tsv",
        tips=f"{XT_BPH}/bin_tips.tsv",
        sources=f"{XT_BPH}/tip_sources.tsv",
        skani=f"{XT_BPH}/work/skani.tsv",
        trees=XT_TREES,
        script=f"{POST}/bin_tree_prune.py",
    output:
        selected=f"{XT}/selected_bins.tsv",
        clusters=f"{XT}/clusters.tsv",
        tips=f"{XT}/bin_tips.tsv",
        sources=f"{XT}/tip_sources.tsv",
        tree=f"{XT}/bin_phylogeny.rooted.nwk",
        changes=f"{XT}/tip_changes.tsv",
        counts=f"{XT}/tip_counts.tsv",
        **({"iqtree": f"{XT}/bin_phylogeny.iqtree.rooted.nwk"} if len(XT_TREES) > 1 else {}),
    params:
        settings=lambda wc: xt_settings(),
        trees=" ".join(XT_TREES),
    log:
        f"{PLOGS}/bin_tree_prune.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {XB} {input.sheet} {XT_BPH} '{params.settings}' {XT} "
        "{params.trees}) > {log} 2>&1"


rule post_bin_tree_pruned_annotation:
    input:
        tips=rules.post_bin_tree_prune_tables.output.tips,
        sources=rules.post_bin_tree_prune_tables.output.sources,
        tree=rules.post_bin_tree_prune_tables.output.tree,
        functions=f"{O}/bin_function_table/bin_function_table.tsv",
        plant=lambda wc: [f"{O}/plant_taxa_screen/plant_taxa_bin_screen.tsv"] if globals().get("POST_PLANT_TAXA_READY") else [],
        script=f"{FMS}/bin_phylogeny_annotation.py",
    output:
        f"{XT}/bin_phylogeny_annotation.tsv",
    params:
        settings=lambda wc: bph_settings(),
    log:
        f"{PLOGS}/bin_tree_pruned_annotation.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.tips} {input.sources} {input.tree} "
        "{input.functions} '{params.settings}' {output}) > {log} 2>&1"


rule post_bin_tree_pruned_callouts:
    """The circular figure's call-outs that still have a bin tip (bin_phylogeny_collapse.py stops on one without)."""
    input:
        annotation=rules.post_bin_tree_pruned_annotation.output[0],
        script=f"{POST}/bin_tree_prune.py",
    output:
        settings=f"{XT}/work/circular_settings.json",
        dropped=f"{XT}/callouts_dropped.tsv",
    params:
        settings=lambda wc: bph_settings("circular"),
    log:
        f"{PLOGS}/bin_tree_pruned_callouts.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} callouts {input.annotation} '{params.settings}' "
        "{output.settings} {output.dropped}) > {log} 2>&1"


rule post_bin_tree_pruned_figure:
    input:
        tree=rules.post_bin_tree_prune_tables.output.tree,
        annotation=rules.post_bin_tree_pruned_annotation.output[0],
        script=f"{FMS}/bin_phylogeny_figure.py",
        readme="docs/bin_phylogeny/README.md",
    output:
        pdf=f"{XT}/bin_phylogeny.pdf",
        png=f"{XT}/bin_phylogeny.png",
        readme=f"{XT}/README.md",
    params:
        settings=lambda wc: bph_settings("figure"),
    log:
        f"{PLOGS}/bin_tree_pruned_figure.log",
    shell:
        "({POST_TOOLS}; set -e; treeplot_python -I {input.script} {input.tree} {input.annotation} "
        "'{params.settings}' {output.pdf} {output.png}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule post_bin_tree_pruned_collapse:
    input:
        tree=rules.post_bin_tree_prune_tables.output.tree,
        annotation=rules.post_bin_tree_pruned_annotation.output[0],
        settings=rules.post_bin_tree_pruned_callouts.output.settings,
        script=f"{FMS}/bin_phylogeny_collapse.py",
    output:
        tree=f"{XT}/bin_phylogeny.collapsed.nwk",
        clades=f"{XT}/bin_phylogeny_clades.tsv",
        rings=f"{XT}/work/circular_rings.tsv",
        callouts=f"{XT}/bin_phylogeny_callouts.tsv",
    log:
        f"{PLOGS}/bin_tree_pruned_collapse.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.tree} {input.annotation} \"$(cat {input.settings})\" "
        "{output.tree} {output.clades} {output.rings} {output.callouts}) > {log} 2>&1"


rule post_bin_tree_pruned_circular:
    input:
        tree=rules.post_bin_tree_pruned_collapse.output.tree,
        clades=rules.post_bin_tree_pruned_collapse.output.clades,
        rings=rules.post_bin_tree_pruned_collapse.output.rings,
        callouts=rules.post_bin_tree_pruned_collapse.output.callouts,
        settings=rules.post_bin_tree_pruned_callouts.output.settings,
        script=f"{FMS}/bin_phylogeny_circular.R",
    output:
        pdf=f"{XT}/bin_phylogeny_circular.pdf",
        png=f"{XT}/bin_phylogeny_circular.png",
        key=f"{XT}/genus_key.tsv",
    threads: 2
    log:
        f"{PLOGS}/bin_tree_pruned_circular.log",
    shell:
        "({POST_TOOLS}; Rscript_ggtree --vanilla {input.script} {input.tree} {input.clades} {input.rings} "
        "{input.callouts} \"$(cat {input.settings})\" {output.pdf} {output.png} {output.key}) > {log} 2>&1"


rule post_bin_tree_prune:
    """Patch 10d target: the pruned tables and tree(s), with the before / after counts."""
    input:
        rules.post_bin_tree_prune_tables.output,


rule post_bin_tree_pruned_figures:
    """Patch 10d target with the annotation and the figures of the pruned tree."""
    input:
        rules.post_bin_tree_prune_tables.output,
        rules.post_bin_tree_pruned_figure.output,
        rules.post_bin_tree_pruned_circular.output,
