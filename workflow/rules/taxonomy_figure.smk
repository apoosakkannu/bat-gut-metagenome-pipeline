"""Figure of the bacterial composition of each sample, target `taxonomy_figure`.

Top panel: bacterial cell equivalents per animal (log axis, lines at the two load thresholds). Main panel: one stacked
bar per animal with the share of bacterial reads by genus (Bracken genus level, S3a), the `top_genera` commonest
genera (highest mean share over the 60 animals) in colour and the rest in grey; animals grouped by host and ordered by
cell equivalents within a group, the two extraction blanks as separate bars at the right. Under the bars: a host strip
(colours of Figure 1), a symbol for each blank-like animal (definition and settings of `blank_like_animals`, checked
against its table) and for each animal below `load_low` cell equivalents. Built from S1 and S3a; settings live in this
file because they define the figure layout, not an analysis.
Run: `taxonomy_figure --allowed-rules taxonomy_figure --nolock`.
"""

TXF_SETTINGS = json.dumps(
    {
        # S1 load tiers: adequate_low >= 80, adequate_high >= 350 cell equivalents.
        "load_low": 80,
        "load_high": 350,
        # Blank-like profile exactly as blank_like_animals (blank_audit_parts.smk).
        "blank_genera": BAP_SETTINGS["blank_genera"],
        "blank_like_share": BAP_SETTINGS["blank_like_share"],
        "expected_animals": 60,
        "expected_blanks": ["Blank2", "Blank3"],
        "top_genera": 12,
        # Paul Tol muted/light colours, none of them a host colour; order chosen so that every pair of neighbouring
        # segments (and the grey of the other genera) stays apart under protan/deutan/tritan simulation
        # (OKLab delta E >= 14).
        "genus_colours": ["#CC6677", "#88CCEE", "#999933", "#994455", "#44AA99", "#332288", "#EE8866", "#117733",
                          "#BBCC33", "#6699CC", "#DDCC77", "#882255"],
        "other_colour": "#BBBBBB",
        "blank_colour": "#6B6B6B",
        "width_mm": 170,
        "height_mm": 150,
        # Host order and colours exactly as Figure 1 (table1_fig1.smk).
        "hosts": [
            {"host": "Mallard", "label": "Mallard", "colour": "#D55E00"},
            {"host": "Nathusius bat", "label": "Nathusius’ bat", "colour": "#009E73"},
            {"host": "Black bird", "label": "Blackbird", "colour": "#0072B2"},
            {"host": "Wood pigeon", "label": "Wood pigeon", "colour": "#AA4499"},
        ],
    },
    separators=(",", ":"),
    ensure_ascii=True,
)


rule taxonomy_figure:
    """taxonomy_figure.tsv/.png/.pdf (taxonomy_figure.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules taxonomy_figure` builds from what exists.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        s3a=f"{workflow.basedir}/../supplement/S3a_read_profiles.tsv",
        blank_like=f"{RESULTS}/manuscript/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/taxonomy_figure.py",
    output:
        tsv=f"{RESULTS}/manuscript/taxonomy_figure.tsv",
        png=f"{RESULTS}/manuscript/taxonomy_figure.png",
        pdf=f"{RESULTS}/manuscript/taxonomy_figure.pdf",
    params:
        settings=TXF_SETTINGS,
    log:
        f"{LOGS}/manuscript/taxonomy_figure.log",
    benchmark:
        f"{LOGS}/manuscript/taxonomy_figure.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.s3a} {input.blank_like} {output.tsv} "
        "{output.png} {output.pdf} > {log} 2>&1"
