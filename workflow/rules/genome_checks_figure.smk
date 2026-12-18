"""Multi-panel figure of the genome-level checks, target `genome_checks_figure`.

Four panels, all drawn from result tables the checks already wrote; nothing is recomputed and the inputs are paths,
not rules.<rule>.output, so `--allowed-rules genome_checks_figure` reads the checks as they stand.

A  the six Escherichia bins against the 62 pinned panel genomes of `escherichia_pathotype`, ANI as a heat map with
   the references grouped by pathotype, and a strip of LEE / toxin / invasion / ColV marker presence per bin.
B  the Campylobacter core-gene tree, 55 tips, host group of every reference as the tip colour, the 12 bins drawn in
   their Figure 1 host colour, and the ST of the C. jejuni bin's sample (bin + reads, version 2).
C  the Vibrio cholerae bin's best ANI per panel group, with the 95 % species boundary and the pandemic expectation
   (the pandemic-defining markers and the serogroup call) marked.
D  the Bartonella core-gene tree, rooted on the Rhizobiaceae outgroup, with the two bat bins and LJL80 highlighted.

180 mm wide, every font at least 6 pt, host colours of Figure 1. Settings live in this file because they define the
manuscript layout, not an analysis, and because the shared clone's config files carry other sessions' uncommitted
work. README docs/genome_checks_figure/README.md.
"""

import json

GCF_DIR = f"{RESULTS}/manuscript"
GCF_FILES = {
    "ecoli_ani": f"{RESULTS}/escherichia_pathotype/ani.tsv",
    "ecoli_genomes": f"{RESULTS}/escherichia_pathotype/genomes.tsv",
    "ecoli_markers": f"{RESULTS}/escherichia_pathotype/escherichia_pathotype_markers_long.tsv",
    "ecoli_bins": f"{RESULTS}/escherichia_check/bins_selected.tsv",
    "campy_tree": f"{RESULTS}/campylobacter_check/core_gene_tree.nwk",
    "campy_tips": f"{RESULTS}/campylobacter_check/tree_tips.tsv",
    "campy_mlst": f"{RESULTS}/campylobacter_check/mlst.tsv",
    "vibrio_ani": f"{RESULTS}/vibrio_check/ani_long.tsv",
    "vibrio_typing": f"{RESULTS}/vibrio_typing/typing_summary.tsv",
    "vibrio_markers": f"{RESULTS}/vibrio_markers/marker_summary.tsv",
    "bart_tree": f"{RESULTS}/bartonella_check/core_gene_tree.nwk",
    "bart_tips": f"{RESULTS}/bartonella_check/tree_tips.tsv",
    "bart_summary": f"{RESULTS}/bartonella_check/tree_summary.tsv",
}

GCF_SETTINGS = {
    "files": GCF_FILES,
    # Figure 1 host colours, keyed by the host string of the check tables (`host` in tree_tips,
    # `host_group` in bins_selected).
    "host_colours": {
        "Mallard": "#D55E00", "mallard": "#D55E00",
        "Nathusius bat": "#009E73", "nathusius_bat": "#009E73",
        "Black bird": "#0072B2", "blackbird": "#0072B2",
        "Wood pigeon": "#AA4499", "wood_pigeon": "#AA4499",
    },
    "host_labels": {"Mallard": "Mallard", "Nathusius bat": "Nathusius’ bat",
                    "Black bird": "Blackbird", "Wood pigeon": "Wood pigeon"},
    # Panel A. Reference column order and the printed name of every panel group; `expected_panel` and
    # `expected_bins` stop a silently changed panel from being drawn as if it were the pinned one.
    "panel_a": {
        "group_order": ["epec", "ehec", "etec", "eaec", "eiec", "shigella", "upec", "apec", "nmec",
                        "commensal", "lab", "ecor", "marmotae", "marmotae_invasive", "species"],
        "group_labels": {"epec": "EPEC", "ehec": "EHEC/STEC", "etec": "ETEC", "eaec": "EAEC", "eiec": "EIEC",
                         "shigella": "Shigella", "upec": "UPEC", "apec": "APEC", "nmec": "NMEC",
                         "commensal": "commensal", "lab": "lab", "ecor": "ECOR", "marmotae": "E. marmotae",
                         "marmotae_invasive": "E. marmotae\ninvasive", "species": "other species"},
        "marker_groups": [["LEE", "LEE"], ["toxin", "toxins"], ["invasion", "invasion"], ["colv", "ColV"]],
        "expected_panel": 62,
        "expected_bins": 6,
        "ani_vmin": 90.0,
        "ani_vmax": 100.0,
        "species_boundary": 95.0,
    },
    # Panel B. The tree has no outgroup, so it is midpoint-rooted for display; the placement statements of the
    # check come from campylobacter_check, not from this rooting.
    "panel_b": {
        "expected_tips": 55,
        "expected_bins": 12,
        "origin_order": ["human", "poultry", "cattle", "swine", "sheep", "wild_bird", "reference"],
        "origin_labels": {"human": "human", "poultry": "poultry", "cattle": "cattle", "swine": "swine",
                          "sheep": "sheep", "wild_bird": "wild bird", "reference": "type/reference strain"},
        # Paul Tol bright, in this fixed order; distinct from the Figure 1 host colours used for the bins.
        "origin_colours": ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB"],
        "jejuni_bin": "SRR31861030__bin.3",
        # Version 2: the bin lacks glyA, so its label carries the ST of this bin + reads row of mlst.tsv.
        "jejuni_combined": "A810982__combined",
        "support_min": 0.9,
    },
    # Panel C. `pandemic_markers` are the seventh-pandemic defining loci of vibrio_markers; the expectation is
    # that a pandemic genome carries all of them and is O1 or O139.
    "panel_c": {
        "bin_id": "SRR31861038__bin.21",
        "group_order": ["pandemic_clinical", "nonpandemic_clinical", "waterbird", "environmental",
                        "paracholerae", "mimicus_outgroup"],
        "group_labels": {"pandemic_clinical": "pandemic clinical", "nonpandemic_clinical": "non-pandemic clinical",
                         "waterbird": "waterbird", "environmental": "environmental",
                         "paracholerae": "V. paracholerae", "mimicus_outgroup": "V. mimicus (outgroup)"},
        "pandemic_group": "pandemic_clinical",
        "pandemic_markers": ["ctxA", "ctxB", "tcpA", "VPI-1", "VSP-I", "VSP-II"],
        "species_boundary": 95.0,
    },
    # Panel D. Rooted on the group the check roots on, so the drawn tree is the tree the placement was read from.
    "panel_d": {
        "expected_tips": 32,
        "outgroup_group": "outgroup_rhizobiaceae",
        "highlight_tip": "GCF_054871565.1",
        "group_labels": {"bat_bartonella_a": "bin", "bat_bartonella_b": "bin",
                         "bat_associated": "bat-associated", "other_host": "other host",
                         "outgroup_bartonellaceae": "Bartonellaceae outgroup",
                         "outgroup": "Bartonellaceae outgroup",
                         "outgroup_rhizobiaceae": "Rhizobiaceae outgroup"},
        "group_colours": {"bat-associated": "#4477AA", "other host": "#EE6677",
                          "Bartonellaceae outgroup": "#CCBB44", "Rhizobiaceae outgroup": "#BBBBBB"},
        "support_min": 0.9,
    },
    "figure": {"width_mm": 170.0, "height_mm": 215.0, "base_pt": 6.5, "small_pt": 6.0, "letter_pt": 8.0},
}


rule genome_checks_figure:
    """genome_checks_figure.png/.pdf and the plotted values (genome_checks_figure.py)."""
    input:
        tables=sorted(GCF_FILES.values()),
        script=f"{workflow.basedir}/scripts/genome_checks_figure.py",
    output:
        png=f"{GCF_DIR}/genome_checks_figure.png",
        pdf=f"{GCF_DIR}/genome_checks_figure.pdf",
        values=f"{GCF_DIR}/genome_checks_figure.tsv",
        caption=f"{GCF_DIR}/genome_checks_figure_caption.txt",
    params:
        # ensure_ascii so the typographic apostrophe of the host labels never reaches the shell quoting.
        settings=json.dumps(GCF_SETTINGS, separators=(",", ":"), ensure_ascii=True),
    log:
        f"{LOGS}/manuscript/genome_checks_figure.log",
    benchmark:
        f"{LOGS}/manuscript/genome_checks_figure.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {output.png} {output.pdf} {output.values} "
        "{output.caption} > {log} 2>&1"
