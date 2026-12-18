"""Overview figure of the listed human and animal pathogen taxa, target `pathogen_overview_figure`.

v2: bin rows and their categories come from Supplementary Table S14 (supplement/S14_pathogen_species_bins_draft.tsv,
final species call and category per checked bin), not from the GTDB names. Read shares come from the pathogen
profile (pathogen_profile.smk outputs) of the master list config/pathogen_taxa.tsv; the read-only rows keep their
categories from config/pathogen_categories.tsv. Rows: the S14 species calls plus the list groups with no bin and at
least one animal at `min_read_share`; columns: the four host groups. Marks and checks are described in pathogen_overview_figure.py. Settings live in this file because they define
the figure layout, not an analysis; the threshold is the profile's own.
Run: `pathogen_overview_figure --allowed-rules pathogen_overview_figure --nolock`.
"""

POF_SETTINGS = json.dumps(
    {
        "min_read_share": PGP["min_read_share"],
        "categories": [
            {"key": "established_human", "label": "Established, human-related", "s14": "established, human-related"},
            {"key": "established_animal", "label": "Established, animal-related", "s14": "established, animal-related"},
            {"key": "emerging_human", "label": "Emerging, human-related", "s14": "emerging, human-related"},
            {"key": "emerging_animal", "label": "Emerging, animal-related", "s14": "emerging, animal-related"},
        ],
        # One-hue sequential (light to dark grey) so the share colour never reads as a host colour.
        "share_colours": ["#d9d9d9", "#969696", "#525252", "#111111"],
        "size_one_bin": 12,
        "size_open": 22,
        "legend_bins": [1, 5, 10],
        "row_mm": 4.3,
        "width_mm": 170,
        # Species calls are long, so labels take more of each half than in v1 and the columns less.
        "label_w": 0.31,
        "col_w": 0.03,
        "right_margin": 0.07,
        "label_pt": 6.0,
        # Printed row labels only: the qualifiers are shortened so every label fits at 6 pt in 170 mm.
        # The full species call stays in S14, in pathogen_overview_figure.tsv and in the legend.
        "short_labels": {
            "Enterococcus (distinct species of the E. columbae lineage)": "Enterococcus (E. columbae lineage)",
            "Vibrio cholerae (non-toxigenic, novel ST, not O1/O139)": "Vibrio cholerae (non-toxigenic)",
            "Campylobacter_E (unnamed lineage 4, most divergent)": "Campylobacter_E (lineage 4)",
            "Campylobacter_E (unnamed lineage 3)": "Campylobacter_E (lineage 3)",
            "Campylobacter_E sp022369455 (unnamed lineage 1)": "Campylobacter_E sp022369455 (lin. 1)",
            "Campylobacter_E sp018501205 (unnamed lineage 2)": "Campylobacter_E sp018501205 (lin. 2)",
            "Streptococcus alactolyticus (S. faecavium in GTDB)": "Streptococcus alactolyticus",
            "Rickettsia sp. (ancestral group, unnamed lineage)": "Rickettsia sp. (ancestral group)",
            "Escherichia coli (LEE-positive B2-like lineage)": "Escherichia coli (LEE-positive)",
            "Campylobacter jejuni (ST-1959, wild-bird lineage)": "Campylobacter jejuni (ST-1959)",
            "Serratia quinivorans (GTDB; not in the panel)": "Serratia quinivorans",
            "Enterococcus_A (divergent, no panel match)": "Enterococcus_A (divergent)",
            "Serratia_A sp000496755 (no panel genome)": "Serratia_A sp000496755",
            "Providencia sp. (no panel match)": "Providencia sp.",
            "Bartonella sp. (bat lineage near LJL80)": "Bartonella sp. (near LJL80)",
        },
        # Host order and colours exactly as Figure 1 (table1_fig1.smk).
        "hosts": [
            {"host": "Mallard", "label": "Mallard", "s14": "mallard", "colour": "#D55E00"},
            {"host": "Nathusius bat", "label": "Nathusius’ bat", "s14": "nathusius_bat", "colour": "#009E73"},
            {"host": "Black bird", "label": "Blackbird", "s14": "blackbird", "colour": "#0072B2"},
            {"host": "Wood pigeon", "label": "Wood pigeon", "s14": "wood_pigeon", "colour": "#AA4499"},
        ],
    },
    separators=(",", ":"),
    ensure_ascii=True,
)


rule pathogen_overview_figure:
    """pathogen_overview_figure.tsv/.png/.pdf (pathogen_overview_figure.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules pathogen_overview_figure` builds from what exists.
        taxa=PGP["taxa"],
        categories=f"{workflow.basedir}/../config/pathogen_categories.tsv",
        s14=f"{workflow.basedir}/../supplement/S14_pathogen_species_bins_draft.tsv",
        profile=f"{PGPW}/pathogen_profile.tsv",
        bins=f"{PGPW}/pathogen_profile_bins.tsv",
        reads=f"{PGPW}/pathogen_profile_reads.tsv",
        script=f"{workflow.basedir}/scripts/pathogen_overview_figure.py",
    output:
        tsv=f"{RESULTS}/manuscript/pathogen_overview_figure.tsv",
        png=f"{RESULTS}/manuscript/pathogen_overview_figure.png",
        pdf=f"{RESULTS}/manuscript/pathogen_overview_figure.pdf",
    params:
        settings=POF_SETTINGS,
    log:
        f"{LOGS}/manuscript/pathogen_overview_figure.log",
    benchmark:
        f"{LOGS}/manuscript/pathogen_overview_figure.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.taxa} {input.categories} {input.s14} {input.profile} {input.bins} "
        "{input.reads} {output.tsv} {output.png} {output.pdf} > {log} 2>&1"
