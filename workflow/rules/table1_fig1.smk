"""Table 1 and Figure 1 of the manuscript, target `table1_fig1`.

Built from supplement/S1_samples.tsv only (no other input). Table 1 covers the 60 animal samples per host group plus
all animals; the two extraction blanks get their own small table and the dashed lines of Figure 1C. Settings live in
this file because they define the manuscript layout, not an analysis.
"""

T1F1_DIR = f"{RESULTS}/manuscript"
T1F1_SETTINGS = json.dumps(
    {
        # Bacterial load thresholds of S1 `load_tier` (adequate_low >= 80, adequate_high >= 350).
        "load_low": 80,
        "load_high": 350,
        "expected_animals": 60,
        # Flag counts (version 2; `both` version 3): a changed blank audit or load threshold must stop the
        # figure, not redraw it.
        "expected_flags": {"blank_like": 10, "low_load": 27, "both": 9},
        "expected_blanks": ["Blank2", "Blank3"],
        "jitter_seed": 1,
        # Column order; `host` as written in S1. Colours: mallard orange, bat green, blackbird blue,
        # wood pigeon purple.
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


rule table1_fig1:
    """table1_display.tsv, table1_blanks.tsv and fig1_sequencing_load_bins.png/.pdf/_caption.txt."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        blank_like=f"{T1F1_DIR}/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/table1_fig1.py",
    output:
        table=f"{T1F1_DIR}/table1_display.tsv",
        blanks=f"{T1F1_DIR}/table1_blanks.tsv",
        png=f"{T1F1_DIR}/fig1_sequencing_load_bins.png",
        pdf=f"{T1F1_DIR}/fig1_sequencing_load_bins.pdf",
        caption=f"{T1F1_DIR}/fig1_sequencing_load_bins_caption.txt",
    params:
        settings=T1F1_SETTINGS,
    log:
        f"{LOGS}/manuscript/table1_fig1.log",
    benchmark:
        f"{LOGS}/manuscript/table1_fig1.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.blank_like} {output.table} "
        "{output.blanks} {output.png} {output.pdf} {output.caption} > {log} 2>&1"
