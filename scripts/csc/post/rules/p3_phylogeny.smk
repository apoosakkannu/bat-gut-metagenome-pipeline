"""Patch 3: bin phylogeny after GTDB-Tk on a CSC set (the first manuscript's bin_phylogeny rules).
docs/csc/post/p3_phylogeny.md. Needs patch 1 (bin_domain_check, funcgen tables, bin_function_table).

  post_bin_phylogeny_join   the GTDB-Tk bac120 alignments and summaries of the set's GTDB-Tk job sets (ALL and
                            ALL_deep_last) joined into one (scripts/csc/post/join_msa.py)
  then, unchanged: bin_phylogeny_select (bacterial by GTDB-Tk and bin_domain_check, no eukaryotic-contig flag,
  analysis set = high + medium quality, CheckM2 completeness >= bin_phylogeny.min_completeness), skani 95 % ANI
  dereplication, MSA extraction with the nearest GTDB references and the Thermotogota outgroup, FastTree, rooting,
  annotation, figure, collapsed circular figure; IQ-TREE as its own target (post_bin_phylogeny_iqtree).
Not ported: bin_phylogeny_host_structure (first-manuscript sample metadata: hunted status, sex, age of the mallards).
Tools: Tykky environments from the first manuscript's locks (envs/csc/{skani,fasttree,iqtree,treeplot,ggtree}.yaml,
scripts/csc/post/bin/ wrappers through hostexec). Targets: post_bin_phylogeny, post_bin_phylogeny_iqtree.
"""
BPH = config["bin_phylogeny"]
BPHW_POST = f"{O}/bin_phylogeny"
BPH_NICE = f"nice -n {BPH['nice']}"
POST_TOOLS = f'export PATH="$PATH:$PWD/{POST}/bin"'  # tools on PATH win, else the Tykky wrappers


def bph_settings(*keys):
    """bin_phylogeny settings of config.yaml; the plant tag reads patch 4's bin screen when present (else blank)."""
    s = {k: v for k, v in BPH.items() if k not in ("figure", "host_structure")} if not keys else {k: BPH[k] for k in keys}
    if not keys:
        s["plant_screen_table"] = (f"{O}/plant_taxa_screen/plant_taxa_bin_screen.tsv"
                                   if globals().get("POST_PLANT_TAXA_READY") else "")
    return json.dumps(s, separators=(",", ":"))


rule post_bin_phylogeny_join:
    """One bac120 alignment + summary from the set's GTDB-Tk job sets."""
    input:
        msa=lambda wc: [f"{d}/align/gtdbtk.bac120.msa.fasta.gz" for d in GTDB_OUTS if os.path.isdir(d)],
        script=f"{POST}/join_msa.py",
    output:
        msa=f"{BPHW_POST}/work/gtdbtk.bac120.msa.fasta.gz",
        summary=f"{BPHW_POST}/work/gtdbtk.summary.tsv",
        report=f"{BPHW_POST}/gtdbtk_sets_joined.tsv",
    params:
        dirs=lambda wc: " ".join(d for d in GTDB_OUTS if os.path.isdir(d)),
    log:
        f"{PLOGS}/bin_phylogeny_join.log",
    shell:
        "python -I {input.script} {output.msa} {output.summary} {output.report} {params.dirs} > {log} 2>&1"


rule post_bin_phylogeny_select:
    input:
        domain=rules.post_bin_domain_check.output[0],
        bins=rules.post_funcgen_tables.output.bins,
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        script=f"{FMS}/bin_phylogeny_select.py",
    output:
        selected=f"{BPHW_POST}/selected_bins.tsv",
        listing=f"{BPHW_POST}/work/bins.list",
        excluded=f"{BPHW_POST}/excluded_bins.tsv",
    params:
        settings=lambda wc: bph_settings(),
    log:
        f"{PLOGS}/bin_phylogeny_select.log",
    shell:
        "{BPH_NICE} python -I {input.script} {input.domain} {input.bins} {O}/stage3m_binning/analysis '{params.settings}' "
        "{output.selected} {output.listing} {output.excluded} > {log} 2>&1"


rule post_bin_phylogeny_skani:
    input:
        listing=rules.post_bin_phylogeny_select.output.listing,
    output:
        f"{BPHW_POST}/work/skani.tsv",
    params:
        args=BPH["skani_args"],
    threads: BPH["threads"]
    log:
        f"{PLOGS}/bin_phylogeny_skani.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} skani triangle -l {input.listing} -t {threads} {params.args} -o {output}; "
        "skani --version) > {log} 2>&1"


rule post_bin_phylogeny_cluster:
    input:
        selected=rules.post_bin_phylogeny_select.output.selected,
        skani=rules.post_bin_phylogeny_skani.output[0],
        script=f"{FMS}/bin_phylogeny_cluster.py",
    output:
        clusters=f"{BPHW_POST}/clusters.tsv",
        tips=f"{BPHW_POST}/bin_tips.tsv",
    params:
        settings=lambda wc: bph_settings(),
    log:
        f"{PLOGS}/bin_phylogeny_cluster.log",
    shell:
        "{BPH_NICE} python -I {input.script} {input.selected} {input.skani} '{params.settings}' {output.clusters} "
        "{output.tips} > {log} 2>&1"


rule post_bin_phylogeny_msa:
    input:
        tips=rules.post_bin_phylogeny_cluster.output.tips,
        summary=rules.post_bin_phylogeny_join.output.summary,
        msa=rules.post_bin_phylogeny_join.output.msa,
        script=f"{FMS}/bin_phylogeny_msa.py",
    output:
        msa=f"{BPHW_POST}/work/tree_msa.fasta",
        sources=f"{BPHW_POST}/tip_sources.tsv",
    params:
        settings=lambda wc: bph_settings(),
    log:
        f"{PLOGS}/bin_phylogeny_msa.log",
    shell:
        "{BPH_NICE} python -I {input.script} {input.tips} {input.summary} {input.msa} '{params.settings}' {output.msa} "
        "{output.sources} > {log} 2>&1"


rule post_bin_phylogeny_fasttree:
    input:
        msa=rules.post_bin_phylogeny_msa.output.msa,
    output:
        f"{BPHW_POST}/work/fasttree.nwk",
    params:
        args=BPH["fasttree_args"],
    threads: BPH["threads"]
    log:
        f"{PLOGS}/bin_phylogeny_fasttree.log",
    shell:
        "({POST_TOOLS}; FastTree -expert 2>&1 | head -1; "
        "OMP_NUM_THREADS={threads} {BPH_NICE} FastTree {params.args} {input.msa} > {output}) 2> {log}"


rule post_bin_phylogeny_root:
    input:
        tree=rules.post_bin_phylogeny_fasttree.output[0],
        sources=rules.post_bin_phylogeny_msa.output.sources,
        script=f"{FMS}/bin_phylogeny_root.py",
    output:
        f"{BPHW_POST}/bin_phylogeny.rooted.nwk",
    log:
        f"{PLOGS}/bin_phylogeny_root.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} treeplot_python -I {input.script} {input.tree} {input.sources} {output}) > {log} 2>&1"


rule post_bin_phylogeny_annotation:
    input:
        tips=rules.post_bin_phylogeny_cluster.output.tips,
        sources=rules.post_bin_phylogeny_msa.output.sources,
        tree=rules.post_bin_phylogeny_root.output[0],
        functions=rules.post_bins_na.output.bft,
        plant=lambda wc: [f"{O}/plant_taxa_screen/plant_taxa_bin_screen.tsv"] if globals().get("POST_PLANT_TAXA_READY") else [],
        script=f"{FMS}/bin_phylogeny_annotation.py",
    output:
        f"{BPHW_POST}/bin_phylogeny_annotation.tsv",
    params:
        settings=lambda wc: bph_settings(),
    log:
        f"{PLOGS}/bin_phylogeny_annotation.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} treeplot_python -I {input.script} {input.tips} {input.sources} {input.tree} "
        "{input.functions} '{params.settings}' {output}) > {log} 2>&1"


rule post_bin_phylogeny_figure:
    input:
        tree=rules.post_bin_phylogeny_root.output[0],
        annotation=rules.post_bin_phylogeny_annotation.output[0],
        script=f"{FMS}/bin_phylogeny_figure.py",
        readme="docs/bin_phylogeny/README.md",
    output:
        pdf=f"{BPHW_POST}/bin_phylogeny.pdf",
        png=f"{BPHW_POST}/bin_phylogeny.png",
        readme=f"{BPHW_POST}/README.md",
    params:
        settings=lambda wc: bph_settings("figure"),
    log:
        f"{PLOGS}/bin_phylogeny_figure.log",
    shell:
        "({POST_TOOLS}; set -e; {BPH_NICE} treeplot_python -I {input.script} {input.tree} {input.annotation} "
        "'{params.settings}' {output.pdf} {output.png}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule post_bin_phylogeny_collapse:
    input:
        tree=rules.post_bin_phylogeny_root.output[0],
        annotation=rules.post_bin_phylogeny_annotation.output[0],
        script=f"{FMS}/bin_phylogeny_collapse.py",
    output:
        tree=f"{BPHW_POST}/bin_phylogeny.collapsed.nwk",
        clades=f"{BPHW_POST}/bin_phylogeny_clades.tsv",
        rings=f"{BPHW_POST}/work/circular_rings.tsv",
        callouts=f"{BPHW_POST}/bin_phylogeny_callouts.tsv",
    params:
        settings=lambda wc: bph_settings("circular"),
    log:
        f"{PLOGS}/bin_phylogeny_collapse.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} treeplot_python -I {input.script} {input.tree} {input.annotation} '{params.settings}' "
        "{output.tree} {output.clades} {output.rings} {output.callouts}) > {log} 2>&1"


rule post_bin_phylogeny_circular:
    input:
        tree=rules.post_bin_phylogeny_collapse.output.tree,
        clades=rules.post_bin_phylogeny_collapse.output.clades,
        rings=rules.post_bin_phylogeny_collapse.output.rings,
        callouts=rules.post_bin_phylogeny_collapse.output.callouts,
        script=f"{FMS}/bin_phylogeny_circular.R",
    output:
        pdf=f"{BPHW_POST}/bin_phylogeny_circular.pdf",
        png=f"{BPHW_POST}/bin_phylogeny_circular.png",
        key=f"{BPHW_POST}/genus_key.tsv",
    params:
        settings=lambda wc: bph_settings("circular"),
    threads: BPH["threads"]
    log:
        f"{PLOGS}/bin_phylogeny_circular.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} Rscript_ggtree --vanilla {input.script} {input.tree} {input.clades} {input.rings} "
        "{input.callouts} '{params.settings}' {output.pdf} {output.png} {output.key}) > {log} 2>&1"


rule post_bin_phylogeny_iqtree_run:
    input:
        msa=rules.post_bin_phylogeny_msa.output.msa,
    output:
        treefile=f"{BPHW_POST}/iqtree/bin_phylogeny.treefile",
        contree=f"{BPHW_POST}/iqtree/bin_phylogeny.contree",
        report=f"{BPHW_POST}/iqtree/bin_phylogeny.iqtree",
    params:
        prefix=lambda w, output: output.treefile[: -len(".treefile")],
        model=BPH["iqtree_model"],
        boot=BPH["iqtree_ultrafast_bootstrap"],
        seed=BPH["iqtree_seed"],
    threads: BPH["threads"]
    log:
        f"{PLOGS}/bin_phylogeny_iqtree.log",
    shell:
        "({POST_TOOLS}; set -e; mkdir -p $(dirname {params.prefix}); {BPH_NICE} iqtree2 -s {input.msa} -m {params.model} "
        "-B {params.boot} -T {threads} -seed {params.seed} -pre {params.prefix} -redo) > {log} 2>&1"


rule post_bin_phylogeny_iqtree_rooted:
    input:
        tree=rules.post_bin_phylogeny_iqtree_run.output.contree,
        sources=rules.post_bin_phylogeny_msa.output.sources,
        script=f"{FMS}/bin_phylogeny_root.py",
    output:
        f"{BPHW_POST}/bin_phylogeny.iqtree.rooted.nwk",
    log:
        f"{PLOGS}/bin_phylogeny_iqtree_root.log",
    shell:
        "({POST_TOOLS}; {BPH_NICE} treeplot_python -I {input.script} {input.tree} {input.sources} {output}) > {log} 2>&1"


rule post_bin_phylogeny:
    """Patch 3 target (FastTree tree, annotation, figures)."""
    input:
        rules.post_bin_phylogeny_figure.output,
        rules.post_bin_phylogeny_circular.output,
        rules.post_bin_phylogeny_collapse.output,
        rules.post_bin_phylogeny_join.output.report,


rule post_bin_phylogeny_iqtree:
    input:
        rules.post_bin_phylogeny_iqtree_rooted.output,
