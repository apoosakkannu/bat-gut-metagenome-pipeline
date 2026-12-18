"""Figure of the contig-level marker families, target `contig_marker_figure`.

Genes per megabase of the Kraken2-Bacteria contigs (>= 1.5 kb), one panel per marker family, panels ordered and
headed by function group, one dot per animal grouped by host (host colours of Figure 1, animal numbers in the x
labels), animals below the low load threshold drawn open, the blank-like animals of `blank_like_animals` as
triangles, the two extraction blanks as dashed lines. Above each panel the Holm-adjusted mallard-versus-bat result
of S10c (`supplement_s10c`, genes/Mb, all animals) as stars or ns. Family definitions are those of
`contig_function_counts`; propionate joins its two routes, which S10c tests separately, so that panel shows both.
Animal genes come from `contig_function_annotation`, blank genes from `contig_function_blanks`; the script checks
every single-family animal value against counts_by_sample.tsv. Settings live in this file because they define the
figure layout, not an analysis.
Run: `contig_marker_figure --allowed-rules contig_marker_figure --nolock`.
"""

CMF_DIR = f"{RESULTS}/manuscript"
CMF_BLANKS = f"{RESULTS}/contig_function_blanks"
CMF_SETTINGS = json.dumps(
    {
        "families": config["contig_function_counts"]["families"],
        "bacteria_domain": config["contig_function_counts"]["bacteria_domain"],
        # Panel order and function groups; `short` names a route in a panel that joins several S10c families.
        "groups": [
            {"label": "Plant polymers", "panels": [
                {"label": "Starch", "families": ["starch"]},
                {"label": "Cellulose", "families": ["cellulose"]},
                {"label": "Hemicellulose", "families": ["hemicellulose"]},
                {"label": "Pectin", "families": ["pectin"]},
                {"label": "Chitin", "families": ["chitin"]},
            ]},
            {"label": "Host-derived", "panels": [
                {"label": "Mucin", "families": ["host_glycan_mucin"]},
                {"label": "Bile salt hydrolase", "families": ["bile_salt_hydrolase"]},
            ]},
            {"label": "Nitrogen", "panels": [
                {"label": "Urease", "families": ["urease"]},
                {"label": "Uric acid", "families": ["uric_acid"]},
            ]},
            {"label": "Fatty acids", "panels": [
                {"label": "Butyrate", "families": ["butyrate_terminal"]},
                {"label": "Propionate", "families": ["propionate_propanediol", "propionate_succinate"],
                 "short": {"propionate_propanediol": "pdu", "propionate_succinate": "succ."}},
            ]},
            {"label": "Sulfur", "panels": [
                {"label": "Sulfate reduction", "families": ["sulfate_reduction"]},
            ]},
        ],
        # Grid cells (row, column) of the groups' panels in a 3 x 5 grid; column 2 of rows 2-3 separates groups.
        "cells": [[0, 0], [0, 1], [0, 2], [0, 3], [0, 4], [1, 0], [1, 1], [1, 3], [1, 4], [2, 0], [2, 1], [2, 3]],
        # S10c rows used for the stars, and the Holm thresholds (strictly below) for *, **, ***.
        "test_rule": "supplement_s10c",
        "test_unit": "genes/Mb",
        "test_subset": "all animals",
        "star_levels": [[0.001, "***"], [0.01, "**"], [0.05, "*"]],
        # blank_like_animals host_group -> S1 host, and the expected blank-like animals per S1 host.
        "blank_like_hosts": {"blackbird": "Black bird", "wood_pigeon": "Wood pigeon"},
        "expected_blank_like": {"Black bird": 8, "Wood pigeon": 2},
        # S1 load tier adequate_low starts at 80 cell equivalents; animals below it are drawn open.
        "load_low": 80,
        "expected_animals": 60,
        "expected_blanks": ["Blank2", "Blank3"],
        "jitter_seed": 1,
        "height_mm": 200,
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


rule contig_marker_figure:
    """contig_marker_figure.tsv/.png/.pdf, its tests table and caption (contig_marker_figure.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules contig_marker_figure` builds from what exists.
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        counts_script=f"{workflow.basedir}/scripts/contig_function_counts.py",
        genes=config["contig_function_counts"]["genes"],
        summary=config["contig_function_counts"]["summary"],
        counts=f"{RESULTS}/contig_function_counts/counts_by_sample.tsv",
        blank_genes=f"{CMF_BLANKS}/contig_genes.tsv.gz",
        blank_summary=f"{CMF_BLANKS}/summary_by_sample.tsv",
        s10c=f"{workflow.basedir}/../supplement/S10c_contig_marker_comparisons.tsv",
        blank_like=f"{CMF_DIR}/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/contig_marker_figure.py",
    output:
        tsv=f"{CMF_DIR}/contig_marker_figure.tsv",
        png=f"{CMF_DIR}/contig_marker_figure.png",
        pdf=f"{CMF_DIR}/contig_marker_figure.pdf",
        tests=f"{CMF_DIR}/contig_marker_figure_tests.tsv",
        caption=f"{CMF_DIR}/contig_marker_figure_caption.txt",
    params:
        settings=CMF_SETTINGS,
    log:
        f"{LOGS}/manuscript/contig_marker_figure.log",
    benchmark:
        f"{LOGS}/manuscript/contig_marker_figure.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.counts_script} {input.genes} "
        "{input.summary} {input.counts} {input.blank_genes} {input.blank_summary} {input.s10c} {input.blank_like} "
        "{output.tsv} {output.png} {output.pdf} {output.tests} {output.caption} > {log} 2>&1"


# ---------- the same figure on contig set B (function_b_clean_density, 06ec7e0)
# Same panels, groups, hosts and symbols as contig_marker_figure, but the values and the S10c results are read
# from docs/function_b_clean_density (set B = Kraken2 bacteria + unclassified, contigs >= 1.5 kb, contig rules v5):
# `version` is plotted, `versions` go into the medians table, `compare_scope` is the bacteria-only S10c named in
# the caption. Nothing is re-searched; the public bat run is not read.
CMF_SETB_DOCS = f"{workflow.basedir}/../docs/function_b_clean_density"
CMF_SETB_SETTINGS = json.dumps(
    dict(
        json.loads(CMF_SETTINGS),
        version="B_clean_density",
        version_label="B-clean-density",
        versions=[["B", "B"], ["B_clean_density", "B-clean-density"]],
        source_commit="06ec7e0",
        test_rule="function_b_clean_density (S10c on set B)",
        # Holm p of the bacteria-only S10c quoted in the caption when a mark differs from set B.
        compare_scope="bacterial contigs only",
        # Hosts with a median bar; the other hosts are shown without one.
        median_hosts=["Mallard", "Nathusius bat"],
        median_table_hosts=["Mallard", "Nathusius bat", "Black bird", "Wood pigeon"],
        blank="Blank2",
    ),
    separators=(",", ":"),
    ensure_ascii=True,
)


rule contig_marker_figure_set_b:
    """contig_marker_figure_set_b.tsv/.png/.pdf, its tests, caption and group medians (contig_marker_figure_set_b.py)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        genes=config["contig_function_counts"]["genes"],
        by_animal=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_animal.tsv",
        by_group=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_host_group.tsv",
        blank=f"{CMF_SETB_DOCS}/blank2_marker_counts.tsv",
        s10c=f"{CMF_SETB_DOCS}/s10c_set_b.tsv",
        compare=f"{CMF_SETB_DOCS}/set_b_vs_bacteria_only_s10c.tsv",
        blank_like=f"{CMF_DIR}/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/contig_marker_figure_set_b.py",
    output:
        tsv=f"{CMF_DIR}/contig_marker_figure_set_b.tsv",
        png=f"{CMF_DIR}/contig_marker_figure_set_b.png",
        pdf=f"{CMF_DIR}/contig_marker_figure_set_b.pdf",
        tests=f"{CMF_DIR}/contig_marker_figure_set_b_tests.tsv",
        caption=f"{CMF_DIR}/contig_marker_figure_set_b_caption.txt",
        medians=f"{CMF_DIR}/contig_marker_figure_set_b_medians.tsv",
    params:
        settings=CMF_SETB_SETTINGS,
    log:
        f"{LOGS}/manuscript/contig_marker_figure_set_b.log",
    benchmark:
        f"{LOGS}/manuscript/contig_marker_figure_set_b.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.genes} {input.by_animal} {input.by_group} "
        "{input.blank} {input.s10c} {input.compare} {input.blank_like} {output.tsv} {output.png} {output.pdf} "
        "{output.tests} {output.caption} {output.medians} > {log} 2>&1"
