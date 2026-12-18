"""Bin phylogeny: a tree of the Stage 3m bins built from the GTDB-Tk bac120 marker alignment that already exists.

Nothing is re-aligned and nothing is re-classified. The bins are filtered to the clearly bacterial ones at
`min_completeness` CheckM2 completeness, dereplicated at 95 % ANI with skani, and the surviving tips are pulled out
of `results/funcgen/gtdbtk/out/align/gtdbtk.bac120.msa.fasta.gz` together with the nearest GTDB reference genome
GTDB-Tk named for each lineage and a few genomes of an outgroup phylum to root on. FastTree builds the tree the
pipeline ships; `bin_phylogeny_iqtree` is a separate target for when there is time for a bootstrapped tree.

Every job runs under `nice` with at most `bin_phylogeny.threads` cores, so the tree can be built beside a running
Stage 3 job without competing with it.

Settings `bin_phylogeny:` in config/config.yaml. README: docs/bin_phylogeny/README.md, copied beside the tables.
Targets: `bin_phylogeny` (selection, clustering, FastTree, annotation, figure) and `bin_phylogeny_iqtree`.
"""

BPH = config["bin_phylogeny"]
BPHW = f"{RESULTS}/bin_phylogeny"
BPH_README = f"{workflow.basedir}/../docs/bin_phylogeny/README.md"
BPH_SETTINGS = json.dumps({k: v for k, v in BPH.items() if k not in ("figure", "host_structure")},
                          separators=(",", ":"))
BPH_FIGURE_SETTINGS = json.dumps({"figure": BPH["figure"]}, separators=(",", ":"))
BPH_CIRCULAR_SETTINGS = json.dumps({"circular": BPH["circular"]}, separators=(",", ":"))
BPH_HOST_SETTINGS = json.dumps({"host_structure": BPH["host_structure"]}, separators=(",", ":"))
BPH_HOST_README = f"{workflow.basedir}/../docs/bin_phylogeny/host_structure/README.md"
BPH_NICE = f"nice -n {BPH['nice']}"
BPH_MSA = f"{FGW}/gtdbtk/out/align/gtdbtk.bac120.msa.fasta.gz"


def bph_plant_screen(_wildcards=None):
    """The plant-taxa screen table as an input when it is configured and present, so a change to it reruns the
    annotation. It stays optional: an unset or not-yet-written table leaves the tag blank."""
    path = BPH["plant_screen_table"]
    return [path] if path and os.path.exists(path) else []


rule bin_phylogeny_select:
    """The bins that enter the tree, and their FASTAs for skani.

    Paths, not rules.<rule>.output, so `--allowed-rules bin_phylogeny_*` reads the existing tables without pulling
    their producers into the DAG.
    """
    input:
        domain=f"{RESULTS}/bin_domain_check/bin_domain_check.tsv",
        bins=f"{FGW}/funcgen_bins.tsv",
        script=f"{workflow.basedir}/scripts/bin_phylogeny_select.py",
    output:
        selected=f"{BPHW}/selected_bins.tsv",
        listing=f"{BPHW}/work/bins.list",
        excluded=f"{BPHW}/excluded_bins.tsv",
    params:
        settings=BPH_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/select.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/select.tsv"
    shell:
        "{BPH_NICE} python -I {input.script} {input.domain} {input.bins} {BINA} '{params.settings}' "
        "{output.selected} {output.listing} {output.excluded} > {log} 2>&1"


rule bin_phylogeny_skani:
    """skani over every selected bin against every other, sparse output."""
    input:
        listing=rules.bin_phylogeny_select.output.listing,
    output:
        f"{BPHW}/work/skani.tsv",
    params:
        args=BPH["skani_args"],
    log:
        f"{LOGS}/bin_phylogeny/skani.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/skani.tsv"
    threads: BPH["threads"]
    conda:
        "../../envs/skani.yaml"
    shell:
        "({BPH_NICE} skani triangle -l {input.listing} -t {threads} {params.args} -o {output}; "
        "skani --version) > {log} 2>&1"


rule bin_phylogeny_cluster:
    """95 % ANI clusters and the tips: the most complete bin of each cluster, plus every bin without a species."""
    input:
        selected=rules.bin_phylogeny_select.output.selected,
        skani=rules.bin_phylogeny_skani.output[0],
        script=f"{workflow.basedir}/scripts/bin_phylogeny_cluster.py",
    output:
        clusters=f"{BPHW}/clusters.tsv",
        tips=f"{BPHW}/bin_tips.tsv",
    params:
        settings=BPH_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/cluster.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/cluster.tsv"
    shell:
        "{BPH_NICE} python -I {input.script} {input.selected} {input.skani} '{params.settings}' "
        "{output.clusters} {output.tips} > {log} 2>&1"


rule bin_phylogeny_msa:
    """Pull the tip rows, the per-lineage nearest references and the outgroup out of the bac120 MSA."""
    input:
        tips=rules.bin_phylogeny_cluster.output.tips,
        summary=f"{FGW}/gtdbtk/gtdbtk.summary.tsv",
        msa=BPH_MSA,
        script=f"{workflow.basedir}/scripts/bin_phylogeny_msa.py",
    output:
        msa=f"{BPHW}/work/tree_msa.fasta",
        sources=f"{BPHW}/tip_sources.tsv",
    params:
        settings=BPH_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/msa.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/msa.tsv"
    shell:
        "{BPH_NICE} python -I {input.script} {input.tips} {input.summary} {input.msa} '{params.settings}' "
        "{output.msa} {output.sources} > {log} 2>&1"


rule bin_phylogeny_fasttree:
    """FastTree on the marker alignment; the Newick file carries FastTree's local support values."""
    input:
        msa=rules.bin_phylogeny_msa.output.msa,
    output:
        f"{BPHW}/work/fasttree.nwk",
    params:
        args=BPH["fasttree_args"],
    log:
        f"{LOGS}/bin_phylogeny/fasttree.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/fasttree.tsv"
    threads: BPH["threads"]
    conda:
        "../../envs/fasttree.yaml"
    shell:
        "(set -e; FastTree -expert 2>&1 | head -1; "
        "OMP_NUM_THREADS={threads} {BPH_NICE} FastTree {params.args} {input.msa} > {output}) 2> {log}"


rule bin_phylogeny_root:
    """Root on the outgroup phylum and ladderise; support values are carried over."""
    input:
        tree=rules.bin_phylogeny_fasttree.output[0],
        sources=rules.bin_phylogeny_msa.output.sources,
        script=f"{workflow.basedir}/scripts/bin_phylogeny_root.py",
    output:
        f"{BPHW}/bin_phylogeny.rooted.nwk",
    log:
        f"{LOGS}/bin_phylogeny/root.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/root.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{BPH_NICE} python -I {input.script} {input.tree} {input.sources} {output} > {log} 2>&1"


rule bin_phylogeny_annotation:
    """One annotation row per tip, in the tree's own tip order."""
    input:
        tips=rules.bin_phylogeny_cluster.output.tips,
        sources=rules.bin_phylogeny_msa.output.sources,
        tree=rules.bin_phylogeny_root.output[0],
        functions=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        plant=bph_plant_screen,
        script=f"{workflow.basedir}/scripts/bin_phylogeny_annotation.py",
    output:
        f"{BPHW}/bin_phylogeny_annotation.tsv",
    params:
        settings=BPH_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/annotation.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/annotation.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{BPH_NICE} python -I {input.script} {input.tips} {input.sources} {input.tree} {input.functions} "
        "'{params.settings}' {output} > {log} 2>&1"


rule bin_phylogeny_figure:
    """The rooted tree with its colour strips, as PDF and PNG."""
    input:
        tree=rules.bin_phylogeny_root.output[0],
        annotation=rules.bin_phylogeny_annotation.output[0],
        script=f"{workflow.basedir}/scripts/bin_phylogeny_figure.py",
        readme=BPH_README,
    output:
        pdf=f"{BPHW}/bin_phylogeny.pdf",
        png=f"{BPHW}/bin_phylogeny.png",
        readme=f"{BPHW}/README.md",
    params:
        settings=BPH_FIGURE_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/figure.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/figure.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; {BPH_NICE} python -I {input.script} {input.tree} {input.annotation} '{params.settings}' "
        "{output.pdf} {output.png}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_phylogeny_collapse:
    """Collapse the rooted tree to one tip per pure genus (family where a genus is mixed) and aggregate the
    annotation per clade, so the circular figure fits in 180 x 180 mm."""
    input:
        tree=rules.bin_phylogeny_root.output[0],
        annotation=rules.bin_phylogeny_annotation.output[0],
        script=f"{workflow.basedir}/scripts/bin_phylogeny_collapse.py",
    output:
        tree=f"{BPHW}/bin_phylogeny.collapsed.nwk",
        clades=f"{BPHW}/bin_phylogeny_clades.tsv",
        rings=f"{BPHW}/work/circular_rings.tsv",
        callouts=f"{BPHW}/bin_phylogeny_callouts.tsv",
    params:
        settings=BPH_CIRCULAR_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/collapse.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/collapse.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{BPH_NICE} python -I {input.script} {input.tree} {input.annotation} '{params.settings}' "
        "{output.tree} {output.clades} {output.rings} {output.callouts} > {log} 2>&1"


rule bin_phylogeny_circular:
    """The compact circular figure (ggtree / ggtreeExtra). The rectangular tree stays as the supplement."""
    input:
        tree=rules.bin_phylogeny_collapse.output.tree,
        clades=rules.bin_phylogeny_collapse.output.clades,
        rings=rules.bin_phylogeny_collapse.output.rings,
        callouts=rules.bin_phylogeny_collapse.output.callouts,
        script=f"{workflow.basedir}/scripts/bin_phylogeny_circular.R",
    output:
        pdf=f"{BPHW}/bin_phylogeny_circular.pdf",
        png=f"{BPHW}/bin_phylogeny_circular.png",
        # Supplementary Table S9: the number -> genus key for the numbered rim.
        key=f"{workflow.basedir}/../supplement/S9_phylogeny/genus_key.tsv",
    params:
        settings=BPH_CIRCULAR_SETTINGS,
    log:
        f"{LOGS}/bin_phylogeny/circular.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/circular.tsv"
    threads: BPH["threads"]
    conda:
        "../../envs/ggtree.yaml"
    shell:
        "{BPH_NICE} Rscript --vanilla {input.script} {input.tree} {input.clades} {input.rings} "
        "{input.callouts} '{params.settings}' {output.pdf} {output.png} {output.key} > {log} 2>&1"


rule bin_phylogeny_host_structure:
    """EXPLORATORY. Host composition of the species clusters, host signal on the tree (mallard against bat),
    weighted UniFrac between samples from bin depths and PERMANOVA by host, country, sample type and, within
    mallards, by country (= hunted status), sex and age."""
    input:
        selected=rules.bin_phylogeny_select.output.selected,
        clusters=rules.bin_phylogeny_cluster.output.clusters,
        tree=rules.bin_phylogeny_root.output[0],
        bins=f"{BINA}/all/bins.tsv",
        samples=SAMPLE_SHEET,
        biosample=BPH["host_structure"]["biosample_metadata"],
        script=f"{workflow.basedir}/scripts/bin_phylogeny_host_structure.py",
        readme=BPH_HOST_README,
    output:
        composition=f"{BPHW}/host_structure/cluster_host_composition.tsv",
        shared=f"{BPHW}/host_structure/shared_lineages.tsv",
        summary=f"{BPHW}/host_structure/cluster_host_summary.tsv",
        genera=f"{BPHW}/host_structure/genus_host_composition.tsv",
        signal=f"{BPHW}/host_structure/host_signal.tsv",
        samples=f"{BPHW}/host_structure/sample_bins.tsv",
        unifrac=f"{BPHW}/host_structure/weighted_unifrac.tsv",
        permanova=f"{BPHW}/host_structure/permanova.tsv",
        tree=f"{BPHW}/host_structure/work/bins_expanded.nwk",
        readme=f"{BPHW}/host_structure/README.md",
    params:
        settings=BPH_HOST_SETTINGS,
        outdir=f"{BPHW}/host_structure",
    log:
        f"{LOGS}/bin_phylogeny/host_structure.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/host_structure.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(set -e; {BPH_NICE} python -I {input.script} {input.selected} {input.clusters} {input.tree} {input.bins} "
        "{input.samples} {input.biosample} '{params.settings}' {params.outdir}; "
        "cp {input.readme} {output.readme}) > {log} 2>&1"


rule bin_phylogeny_iqtree_run:
    """IQ-TREE on the same alignment: fixed LG model, ultrafast bootstrap. Hours, not minutes; run on request."""
    input:
        msa=rules.bin_phylogeny_msa.output.msa,
    output:
        treefile=f"{BPHW}/iqtree/bin_phylogeny.treefile",
        contree=f"{BPHW}/iqtree/bin_phylogeny.contree",
        report=f"{BPHW}/iqtree/bin_phylogeny.iqtree",
    params:
        prefix=lambda w, output: output.treefile[: -len(".treefile")],
        model=BPH["iqtree_model"],
        boot=BPH["iqtree_ultrafast_bootstrap"],
        seed=BPH["iqtree_seed"],
    log:
        f"{LOGS}/bin_phylogeny/iqtree.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/iqtree.tsv"
    threads: BPH["threads"]
    conda:
        "../../envs/iqtree.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {params.prefix}); "
        "{BPH_NICE} iqtree2 -s {input.msa} -m {params.model} -B {params.boot} -T {threads} "
        "-seed {params.seed} -pre {params.prefix} -redo) > {log} 2>&1"


rule bin_phylogeny_iqtree_rooted:
    """The IQ-TREE consensus tree rooted on the same outgroup, beside the FastTree one."""
    input:
        tree=rules.bin_phylogeny_iqtree_run.output.contree,
        sources=rules.bin_phylogeny_msa.output.sources,
        script=f"{workflow.basedir}/scripts/bin_phylogeny_root.py",
    output:
        f"{BPHW}/bin_phylogeny.iqtree.rooted.nwk",
    log:
        f"{LOGS}/bin_phylogeny/iqtree_root.log",
    benchmark:
        f"{BENCH}/bin_phylogeny/iqtree_root.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "{BPH_NICE} python -I {input.script} {input.tree} {input.sources} {output} > {log} 2>&1"


rule bin_phylogeny:
    input:
        rules.bin_phylogeny_figure.output,
        rules.bin_phylogeny_circular.output,
        rules.bin_phylogeny_annotation.output,
        rules.bin_phylogeny_collapse.output,
        rules.bin_phylogeny_cluster.output,
        rules.bin_phylogeny_host_structure.output,


rule bin_phylogeny_iqtree:
    input:
        rules.bin_phylogeny_iqtree_rooted.output,
