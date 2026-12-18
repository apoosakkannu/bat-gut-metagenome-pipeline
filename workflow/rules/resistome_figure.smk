"""Resistome figure, target `resistome_figure`.

Panel a: animals x acquired gene units, the cell colour being the highest level at which the unit is seen (reads only,
contigs, bins). Panel b: acquired gene units per host group at the three levels. Panel c: identity to the reference
gene against the contig genus for the native resistance genes of the bats. Built from the final acquired-gene rule
(acquired_genes_v5.smk: by host group, by animal and per gene), the three-level table (Supplementary Table S8a),
S1, the blank-like animals, the bat culture-panel origin table and the CARD selected-gene calls; nothing is rerun.
Settings live in this file because they define the figure layout, not an analysis; the gene sets and levels come from
the tables themselves. Marks and checks are described in resistome_figure.py.
Run: `resistome_figure --allowed-rules resistome_figure --nolock`.
"""

RSF_SETTINGS = json.dumps(
    {
        # S1 load tier: adequate_low >= 80 cell equivalents.
        "load_low": 80,
        "expected_animals": 60,
        # Rows of acquired_v5_animal_genes.tsv that are not acquired calls (mphB, acquired_genes_v5.exclude).
        "excluded_rule": "excluded from the acquired set",
        # Antibiotic class of the units that reach the figure through the read level only (the contig-level units
        # bring their own class from the acquired table). MEGARes class of the unit's curation rows
        # (config/megares_curation.tsv), in the vocabulary of the acquired table.
        "read_only_classes": {
            "ant6": "aminoglycoside",
            "aph3prime": "aminoglycoside",
            "cat": "phenicol",
            "ermb": "macrolide-lincosamide-streptogramin",
            "ermf": "macrolide-lincosamide-streptogramin",
            "lnub": "macrolide-lincosamide-streptogramin",
            "lnup": "macrolide-lincosamide-streptogramin",
            "mpha": "macrolide-lincosamide-streptogramin",
            "oxa": "beta-lactam",
            "tet40": "tetracycline",
            "tet44": "tetracycline",
        },
        # Column groups; a unit with more than one class is grouped as multidrug.
        "class_groups": [
            {"key": "beta-lactam", "label": "Beta-lactam"},
            {"key": "macrolide-lincosamide-streptogramin", "label": "MLS"},
            {"key": "tetracycline", "label": "Tetracycline"},
            {"key": "phenicol", "label": "Phenicol"},
            {"key": "aminoglycoside", "label": "Aminoglycoside"},
            {"key": "multidrug", "label": "Multidrug"},
        ],
        # Display names of the gene units; anything not listed keeps its unit key.
        "gene_labels": {
            "ant6": "ant(6)", "aph3prime": "aph(3′)", "blaoxa85": "blaOXA-85", "cat": "cat", "cats": "catS",
            "cfx": "cfxA", "ermb": "erm(B)", "ermf": "erm(F)", "fosa5": "fosA5", "lnua": "lnu(A)", "lnub": "lnu(B)",
            "lnuc": "lnu(C)", "lnup": "lnu(P)", "mefa": "mef(A)", "mefe": "mef(E)", "mpha": "mph(A)", "mrma": "MrmA",
            "mrx": "mrx", "oqxb": "oqxB", "oxa": "blaOXA (group)", "tet40": "tet(40)", "tet44": "tet(44)",
            "tetm": "tet(M)", "teto": "tet(O)", "tetq": "tet(Q)", "tett": "tet(T)", "tetw": "tet(W)",
        },
        # One-hue sequential, light to dark with the level, so a cell colour never reads as a host colour.
        "level_colours": {"reads": "#CFE1F2", "contigs": "#6BAED6", "bins": "#08519C"},
        # Native resistance genes of the bats. `panel` rows come from the culture-panel origin table (its
        # `panel_gene`), `card` rows from the CARD selected-gene calls (its `card_model_name`), bats only.
        "native_genes": [
            {"source": "panel", "key": "blaACC", "label": "AmpC (blaACC)"},
            {"source": "panel", "key": "blaDHA", "label": "AmpC (blaDHA)"},
            {"source": "panel", "key": "blaOXA-48-like", "label": "OXA-54"},
            {"source": "panel", "key": "qnrB", "label": "qnrB"},
            {"source": "card", "key": "CGB-1", "label": "CGB-1"},
            {"source": "card", "key": "poxtA", "label": "poxtA"},
        ],
        "bat_prefix": "Nathusius",
        "native_colours": ["#CC6677", "#88CCEE", "#DDCC77", "#117733", "#882255", "#44AA99"],
        "category_unclassified": "Unclassified contig",
        "category_no_contig": "No contig call",
        "category_above_genus": " (phylum)",
        "width_mm": 170,
        "row_mm": 2.2,
        "col_mm": 3.9,
        "gene_label_mm": 20.0,
        "bc_height_mm": 34.0,
        "bottom_mm": 18.0,
        # Host order and colours exactly as Figure 1 (table1_fig1.smk).
        "hosts": [
            {"host": "Mallard", "label": "Mallard", "colour": "#D55E00"},
            {"host": "Nathusius bat", "label": "Nathusius’ bat", "colour": "#009E73"},
            {"host": "Black bird", "label": "Blackbird", "colour": "#0072B2"},
            {"host": "Wood pigeon", "label": "Wood pigeon", "colour": "#AA4499"},
        ],
    },
    separators=(",", ":"),
    ensure_ascii=False,
)


rule resistome_figure:
    """resistome_figure.png/.pdf and the three plotted-value tables (resistome_figure.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules resistome_figure` builds from what exists.
        animal_genes=f"{T1F1_DIR}/acquired_v5_animal_genes.tsv",
        by_animal=f"{T1F1_DIR}/acquired_v5_by_animal.tsv",
        by_host_group=f"{T1F1_DIR}/acquired_v5_by_host_group.tsv",
        s8a=f"{workflow.basedir}/../supplement/S8a_acquired_three_levels.tsv",
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        blank_like=f"{T1F1_DIR}/blank_audit_part2_blank_like_animals.tsv",
        panel_origin=f"{RESULTS}/bat_panel_origin/bat_panel_origin.tsv",
        card_selected=f"{T1F1_DIR}/card_acquired_v2_selected_genes.tsv",
        script=f"{workflow.basedir}/scripts/resistome_figure.py",
    output:
        panel_a=f"{T1F1_DIR}/resistome_figure_a_levels.tsv",
        panel_b=f"{T1F1_DIR}/resistome_figure_b_counts.tsv",
        panel_c=f"{T1F1_DIR}/resistome_figure_c_native_identity.tsv",
        png=f"{T1F1_DIR}/resistome_figure.png",
        pdf=f"{T1F1_DIR}/resistome_figure.pdf",
    params:
        settings=RSF_SETTINGS,
    log:
        f"{LOGS}/manuscript/resistome_figure.log",
    benchmark:
        f"{LOGS}/manuscript/resistome_figure.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.animal_genes} {input.by_animal} "
        "{input.by_host_group} {input.s8a} {input.s1} {input.blank_like} {input.panel_origin} "
        "{input.card_selected} {output.panel_a} {output.panel_b} {output.panel_c} {output.png} {output.pdf} "
        "> {log} 2>&1"


# Figure 5 on contig set B with the 1.5 kb floor (resistome_figure_set_b.py): the contig and bin layer comes from the
# resistome results of 02a2e88 (docs/resistome_b_clean_density), version B_clean_density, primary tier; the old rule
# and its outputs are left as they are.
RSF_SETB_DOCS = f"{workflow.basedir}/../docs/resistome_b_clean_density"
RSF_SETB_SETTINGS = json.dumps(
    {
        **json.loads(RSF_SETTINGS),
        "version": "B_clean_density",
        "primary_tier": "primary",
        "short_tier": "short",
        "short_label": "Short contig only (0.5–1.5 kb)",
        # reads, contigs, bins per host group (S1 host names)
        "expected_counts": {
            "Mallard": [12, 12, 5],
            "Nathusius bat": [3, 3, 1],
            "Black bird": [7, 1, 0],
            "Wood pigeon": [0, 0, 0],
        },
        # sample_id:unit of the acquired calls that exist only on contigs of 500-1,499 bp
        "expected_short_only": [
            "11A_Sauvo_Mallard_shotgun:tetw",
            "3A_Kuopio_Mallard_shotgun:tetw",
            "E5_Luhanka_Mallard_shotgun:tetw",
            "3A_Kuopio_Mallard_shotgun:lnuc",
            "3A_Kuopio_Mallard_shotgun:tetq",
            "91_shotgun:mrx",
            "14_denmark_shotgun:tetm",
        ],
    },
    separators=(",", ":"),
    ensure_ascii=False,
)


rule resistome_figure_set_b:
    """resistome_figure_set_b.png/.pdf, the three plotted-value tables and the caption (resistome_figure_set_b.py)."""
    input:
        animal_genes=f"{RSF_SETB_DOCS}/animal_genes.tsv",
        by_animal=f"{RSF_SETB_DOCS}/by_animal.tsv",
        s8a=f"{workflow.basedir}/../supplement/S8a_acquired_three_levels.tsv",
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        blank_like=f"{T1F1_DIR}/blank_audit_part2_blank_like_animals.tsv",
        panel_origin=f"{RESULTS}/bat_panel_origin/bat_panel_origin.tsv",
        card_selected=f"{T1F1_DIR}/card_acquired_v2_selected_genes.tsv",
        script=f"{workflow.basedir}/scripts/resistome_figure_set_b.py",
    output:
        panel_a=f"{T1F1_DIR}/resistome_figure_set_b_a_levels.tsv",
        panel_b=f"{T1F1_DIR}/resistome_figure_set_b_b_counts.tsv",
        panel_c=f"{T1F1_DIR}/resistome_figure_set_b_c_native_identity.tsv",
        png=f"{T1F1_DIR}/resistome_figure_set_b.png",
        pdf=f"{T1F1_DIR}/resistome_figure_set_b.pdf",
        caption=f"{T1F1_DIR}/resistome_figure_set_b_caption.txt",
    params:
        settings=RSF_SETB_SETTINGS,
    log:
        f"{LOGS}/manuscript/resistome_figure_set_b.log",
    benchmark:
        f"{LOGS}/manuscript/resistome_figure_set_b.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.animal_genes} {input.by_animal} {input.s8a} {input.s1} "
        "{input.blank_like} {input.panel_origin} {input.card_selected} {output.panel_a} {output.panel_b} "
        "{output.panel_c} {output.png} {output.pdf} {output.caption} > {log} 2>&1"
