"""Species-level blank-like flag, target `blank_like_species_all`.

Replaces the seven-genus definition of a blank-like animal (blank_like_animals, blank_audit_parts.smk) with a
species-level one, as new files beside the old ones; nothing is searched, mapped or binned again and the public bat
run is not read. A species is flagged when its share in Blank2 or Blank3 exceeds 10% of its share in the animal
(Bracken species level of the Kraken2 read profile, supplement/S3a_read_profiles.tsv); an animal is blank-like when
flagged species hold at least 50% of its bacterial reads. Definitions in workflow/scripts/blank_like_species.py.

Outputs:
  supplement/S1_samples_508_species_flag.tsv (+ .columns.tsv)    S1_samples_508 + flag, share, read-level evidence
  results/blank_like_species/                                    blank-like animals, flagged species, changes
                                                                 against the genus rule, counts by host and load
  Figures 1, 2, 4 and 5 rebuilt with the species flag by their own scripts (taxonomy_figure_species.py is a copy of
  taxonomy_figure.py, which computes the genus flag itself), `_species_flag` beside the committed files
  the plant-association, plant-marker, taxonomy and part-2 bin tables that report the flag (blank_like_species_tables.py)
  results/blank_like_species/changed_cells.tsv, caption_changes.tsv (blank_like_species_changes.py)
Settings live in this file (no config block). This file is included by workflow/Snakefile_blank_like_species only, so
the main Snakefile is unchanged. Run: `snakemake -s workflow/Snakefile_blank_like_species blank_like_species_all`.
"""

BLS_DIR = f"{RESULTS}/blank_like_species"
BLS_SUPP = f"{workflow.basedir}/../supplement"
BLS_SETTINGS = {
    "flag_fraction": 0.10,
    "blank_like_share": 0.50,
    "blanks": ["Blank2", "Blank3"],
    "load_low": 80,
    "expected_animals": 60,
    "expected_bins": 508,
    "expected_blank_like": 12,
    # Only to reproduce the old genus-rule table and list the animals that change.
    "genus_rule_genera": BAP_SETTINGS["blank_genera"],
}
BLS_TABLE = f"{BLS_DIR}/blank_like_animals_species_flag.tsv"


rule blank_like_species:
    """S1_samples_508_species_flag.tsv and the flag tables (blank_like_species.py)."""
    input:
        s1=f"{BLS_SUPP}/S1_samples_508.tsv",
        s1_columns=f"{BLS_SUPP}/S1_samples_508.columns.tsv",
        s3a=f"{BLS_SUPP}/S3a_read_profiles.tsv",
        s4=f"{BLS_SUPP}/S4_bins_508.tsv",
        bin_reads=f"{workflow.basedir}/../docs/blank_similar_bins_check/drop_rules_all_bins.tsv",
        mallard_mapping=f"{RESULTS}/stage3c_assembly/blank2_mapping.tsv",
        blackbird_mapping=f"{workflow.basedir}/../docs/blank_like_species/inputs/blackbird_blank_mapping.tsv",
        genus_table=f"{RESULTS}/manuscript/blank_audit_part2_blank_like_animals.tsv",
        script=f"{workflow.basedir}/scripts/blank_like_species.py",
    output:
        s1=f"{BLS_SUPP}/S1_samples_508_species_flag.tsv",
        s1_columns=f"{BLS_SUPP}/S1_samples_508_species_flag.columns.tsv",
        blank_like=BLS_TABLE,
        species=f"{BLS_DIR}/flagged_species_by_animal.tsv",
        changes=f"{BLS_DIR}/changes_vs_genus_rule.tsv",
        counts=f"{BLS_DIR}/counts_by_host_and_load.tsv",
    params:
        settings=lambda wc, input: json.dumps({**BLS_SETTINGS, **{k: v for k, v in input.items() if k != "script"}},
                                              separators=(",", ":")),
    log:
        f"{LOGS}/blank_like_species/blank_like_species.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.s1} {output.s1_columns} {output.blank_like} "
        "{output.species} {output.changes} {output.counts} > {log} 2>&1"


# ---------------- Figure 1 (508-bin version), species flag: 12 blank-like, 11 of them below 80 cell equivalents.
FIG1_SPECIES_SETTINGS = json.dumps(
    {
        **json.loads(FIG1_508_SETTINGS),
        "expected_flags": {"blank_like": 12, "low_load": 27, "both": 11},
        "caption_source": "Built from supplement/S1_samples_508.tsv and "
        "results/blank_like_species/blank_like_animals_species_flag.tsv (species-level blank-like flag) by the rule "
        "fig1_508_species_flag. Panel D counts the 508 bacterial analysis bins (supplement/S4_bins_508.tsv); panels "
        "A-C are those of rule table1_fig1.",
    },
    separators=(",", ":"),
    ensure_ascii=True,
)


rule fig1_508_species_flag:
    """fig1_sequencing_load_bins_508_species_flag.png/.pdf/_caption.txt (table1_fig1.py)."""
    input:
        s1=f"{BLS_SUPP}/S1_samples_508.tsv",
        blank_like=BLS_TABLE,
        script=f"{workflow.basedir}/scripts/table1_fig1.py",
    output:
        png=f"{T1F1_DIR}/fig1_sequencing_load_bins_508_species_flag.png",
        pdf=f"{T1F1_DIR}/fig1_sequencing_load_bins_508_species_flag.pdf",
        caption=f"{T1F1_DIR}/fig1_sequencing_load_bins_508_species_flag_caption.txt",
    params:
        settings=lambda wildcards: FIG1_SPECIES_SETTINGS,
    log:
        f"{LOGS}/blank_like_species/fig1_508_species_flag.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.blank_like} - - "
        "{output.png} {output.pdf} {output.caption} > {log} 2>&1"


# ---------------- Figure 2 (taxonomy), species flag.
TXF_SPECIES_SETTINGS = json.dumps(
    {**json.loads(TXF_SETTINGS), "flag_fraction": BLS_SETTINGS["flag_fraction"],
     "blank_like_share": BLS_SETTINGS["blank_like_share"]},
    separators=(",", ":"),
    ensure_ascii=True,
)


rule taxonomy_figure_species_flag:
    """taxonomy_figure_species_flag.tsv/.png/.pdf (taxonomy_figure_species.py)."""
    input:
        s1=f"{BLS_SUPP}/S1_samples.tsv",
        s3a=f"{BLS_SUPP}/S3a_read_profiles.tsv",
        blank_like=BLS_TABLE,
        script=f"{workflow.basedir}/scripts/taxonomy_figure_species.py",
    output:
        tsv=f"{RESULTS}/manuscript/taxonomy_figure_species_flag.tsv",
        png=f"{RESULTS}/manuscript/taxonomy_figure_species_flag.png",
        pdf=f"{RESULTS}/manuscript/taxonomy_figure_species_flag.pdf",
    params:
        settings=TXF_SPECIES_SETTINGS,
    log:
        f"{LOGS}/blank_like_species/taxonomy_figure_species_flag.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.s3a} {input.blank_like} {output.tsv} "
        "{output.png} {output.pdf} > {log} 2>&1"


# ---------------- Figure 4 (contig markers on set B), species flag: blank-like animals now include one mallard.
CMF_SPECIES_SETTINGS = json.dumps(
    {
        **json.loads(CMF_SETB_SETTINGS),
        "blank_like_hosts": {"mallard": "Mallard", "blackbird": "Black bird", "wood_pigeon": "Wood pigeon"},
        "expected_blank_like": {"Mallard": 1, "Black bird": 8, "Wood pigeon": 3},
    },
    separators=(",", ":"),
    ensure_ascii=True,
)


rule contig_marker_figure_set_b_species_flag:
    """contig_marker_figure_set_b_species_flag.* (contig_marker_figure_set_b.py). The script pluralises every host
    label in the caption, so `1 mallards` is corrected to `1 mallard` afterwards."""
    input:
        s1=f"{BLS_SUPP}/S1_samples.tsv",
        genes=config["contig_function_counts"]["genes"],
        by_animal=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_animal.tsv",
        by_group=f"{CMF_SETB_DOCS}/s5e_marker_counts_by_host_group.tsv",
        blank=f"{CMF_SETB_DOCS}/blank2_marker_counts.tsv",
        s10c=f"{CMF_SETB_DOCS}/s10c_set_b.tsv",
        compare=f"{CMF_SETB_DOCS}/set_b_vs_bacteria_only_s10c.tsv",
        blank_like=BLS_TABLE,
        script=f"{workflow.basedir}/scripts/contig_marker_figure_set_b.py",
    output:
        tsv=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag.tsv",
        png=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag.png",
        pdf=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag.pdf",
        tests=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_tests.tsv",
        caption=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_caption.txt",
        medians=f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_medians.tsv",
    params:
        settings=CMF_SPECIES_SETTINGS,
    log:
        f"{LOGS}/blank_like_species/contig_marker_figure_set_b_species_flag.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.s1} {input.genes} {input.by_animal} {input.by_group} "
        "{input.blank} {input.s10c} {input.compare} {input.blank_like} {output.tsv} {output.png} {output.pdf} "
        "{output.tests} {output.caption} {output.medians} > {log} 2>&1 && "
        "sed -i 's/(1 mallards and /(1 mallard and /' {output.caption}"


# ---------------- Figure 5 (resistome on set B), species flag.
rule resistome_figure_set_b_species_flag:
    """resistome_figure_set_b_species_flag.* (resistome_figure_set_b.py)."""
    input:
        animal_genes=f"{RSF_SETB_DOCS}/animal_genes.tsv",
        by_animal=f"{RSF_SETB_DOCS}/by_animal.tsv",
        s8a=f"{BLS_SUPP}/S8a_acquired_three_levels.tsv",
        s1=f"{BLS_SUPP}/S1_samples.tsv",
        blank_like=BLS_TABLE,
        panel_origin=f"{RESULTS}/bat_panel_origin/bat_panel_origin.tsv",
        card_selected=f"{T1F1_DIR}/card_acquired_v2_selected_genes.tsv",
        script=f"{workflow.basedir}/scripts/resistome_figure_set_b.py",
    output:
        panel_a=f"{T1F1_DIR}/resistome_figure_set_b_species_flag_a_levels.tsv",
        panel_b=f"{T1F1_DIR}/resistome_figure_set_b_species_flag_b_counts.tsv",
        panel_c=f"{T1F1_DIR}/resistome_figure_set_b_species_flag_c_native_identity.tsv",
        png=f"{T1F1_DIR}/resistome_figure_set_b_species_flag.png",
        pdf=f"{T1F1_DIR}/resistome_figure_set_b_species_flag.pdf",
        caption=f"{T1F1_DIR}/resistome_figure_set_b_species_flag_caption.txt",
    params:
        settings=RSF_SETB_SETTINGS,
    log:
        f"{LOGS}/blank_like_species/resistome_figure_set_b_species_flag.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {input.animal_genes} {input.by_animal} {input.s8a} {input.s1} "
        "{input.blank_like} {input.panel_origin} {input.card_selected} {output.panel_a} {output.panel_b} "
        "{output.panel_c} {output.png} {output.pdf} {output.caption} > {log} 2>&1"


# ---------------- lens and function tables that report the flag
BLS_PA = "results/plant_association"
BLS_TABLE_PAIRS = [
    ["per_animal", f"{BLS_PA}/plant_association_per_animal.tsv", f"{BLS_PA}/plant_association_per_animal_species_flag.tsv"],
    ["per_animal", f"{BLS_PA}/plant_association_unclassified_per_animal.tsv",
     f"{BLS_PA}/plant_association_unclassified_per_animal_species_flag.tsv"],
    ["by_host", f"{BLS_PA}/plant_association_by_host.tsv", f"{BLS_PA}/plant_association_by_host_species_flag.tsv",
     f"{BLS_PA}/plant_association_per_animal_species_flag.tsv"],
    ["by_host", f"{BLS_PA}/plant_association_unclassified_by_host.tsv",
     f"{BLS_PA}/plant_association_unclassified_by_host_species_flag.tsv",
     f"{BLS_PA}/plant_association_unclassified_per_animal_species_flag.tsv"],
    ["markers", "results/plant_association_markers/markers_by_animal.tsv",
     "results/plant_association_markers/markers_by_animal_species_flag.tsv"],
    ["markers", "results/blank_filtered_plant_markers/markers_by_animal.tsv",
     "results/blank_filtered_plant_markers/markers_by_animal_species_flag.tsv"],
    ["taxonomy", "docs/taxonomy_b_clean_density/blank_like_by_animal.tsv",
     "docs/taxonomy_b_clean_density/blank_like_by_animal_species_flag.tsv"],
    ["part2_bins", "results/manuscript/blank_audit_part2_bins_508.tsv",
     "results/manuscript/blank_audit_part2_bins_508_species_flag.tsv"],
]


rule blank_like_species_tables:
    """The `_species_flag` versions of the tables that report the flag (blank_like_species_tables.py)."""
    input:
        [p[1] for p in BLS_TABLE_PAIRS],
        s1=f"{BLS_SUPP}/S1_samples_508.tsv",
        s1_species=rules.blank_like_species.output.s1,
        blank_like=BLS_TABLE,
        script=f"{workflow.basedir}/scripts/blank_like_species_tables.py",
    output:
        [p[2] for p in BLS_TABLE_PAIRS],
        manifest=f"{BLS_DIR}/tables_manifest.tsv",
    params:
        settings=lambda wc, input: json.dumps({"s1": input.s1, "s1_species": input.s1_species,
                                               "blank_like": input.blank_like, "load_low": BLS_SETTINGS["load_low"],
                                               "pairs": BLS_TABLE_PAIRS}, separators=(",", ":")),
    log:
        f"{LOGS}/blank_like_species/blank_like_species_tables.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.manifest} > {log} 2>&1"


# ---------------- which cells change, and why
BLS_KEYS = {
    "per_animal": ["run_accession", "function_id"],
    "by_host": ["function_id", "host"],
    "markers": ["tier", "unit"],
    "taxonomy": ["run_accession"],
    "part2_bins": ["bin_id"],
}
BLS_DIFF = {
    "tables": [[p[1], p[1], p[2],
                BLS_KEYS[p[0]] + (["search", "hits"] if "blank_filtered" in p[1] else [])] for p in BLS_TABLE_PAIRS]
    + [
        ["taxonomy_figure (Figure 2)", f"{RESULTS}/manuscript/taxonomy_figure.tsv",
         f"{RESULTS}/manuscript/taxonomy_figure_species_flag.tsv", ["run_accession"]],
        ["contig_marker_figure_set_b (Figure 4)", f"{CMF_DIR}/contig_marker_figure_set_b.tsv",
         f"{CMF_DIR}/contig_marker_figure_set_b_species_flag.tsv", ["run_accession", "unit"]],
        ["contig_marker_figure_set_b_tests (Figure 4)", f"{CMF_DIR}/contig_marker_figure_set_b_tests.tsv",
         f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_tests.tsv", []],
        ["contig_marker_figure_set_b_medians (Figure 4)", f"{CMF_DIR}/contig_marker_figure_set_b_medians.tsv",
         f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_medians.tsv", []],
        ["resistome_figure_set_b_a_levels (Figure 5)", f"{T1F1_DIR}/resistome_figure_set_b_a_levels.tsv",
         f"{T1F1_DIR}/resistome_figure_set_b_species_flag_a_levels.tsv", []],
        ["resistome_figure_set_b_b_counts (Figure 5)", f"{T1F1_DIR}/resistome_figure_set_b_b_counts.tsv",
         f"{T1F1_DIR}/resistome_figure_set_b_species_flag_b_counts.tsv", []],
        ["resistome_figure_set_b_c_native_identity (Figure 5)", f"{T1F1_DIR}/resistome_figure_set_b_c_native_identity.tsv",
         f"{T1F1_DIR}/resistome_figure_set_b_species_flag_c_native_identity.tsv", []],
    ],
    "captions": [
        ["Figure 1", f"{T1F1_DIR}/fig1_sequencing_load_bins_508_caption.txt",
         f"{T1F1_DIR}/fig1_sequencing_load_bins_508_species_flag_caption.txt"],
        ["Figure 4", f"{CMF_DIR}/contig_marker_figure_set_b_caption.txt",
         f"{CMF_DIR}/contig_marker_figure_set_b_species_flag_caption.txt"],
        ["Figure 5", f"{T1F1_DIR}/resistome_figure_set_b_caption.txt",
         f"{T1F1_DIR}/resistome_figure_set_b_species_flag_caption.txt"],
    ],
    "flag_columns": ["blank_like", "blank_like_profile"],
    "count_columns": ["blank_like_animals"],
}


rule blank_like_species_changes:
    """changed_cells.tsv and caption_changes.tsv (blank_like_species_changes.py)."""
    input:
        [t[1] for t in BLS_DIFF["tables"]] + [t[2] for t in BLS_DIFF["tables"]],
        [t[1] for t in BLS_DIFF["captions"]] + [t[2] for t in BLS_DIFF["captions"]],
        changes=rules.blank_like_species.output.changes,
        script=f"{workflow.basedir}/scripts/blank_like_species_changes.py",
    output:
        cells=f"{BLS_DIR}/changed_cells.tsv",
        captions=f"{BLS_DIR}/caption_changes.tsv",
    params:
        settings=lambda wc, input: json.dumps({**BLS_DIFF, "changes": input.changes}, separators=(",", ":")),
    log:
        f"{LOGS}/blank_like_species/blank_like_species_changes.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.cells} {output.captions} > {log} 2>&1"


rule blank_like_species_all:
    input:
        rules.blank_like_species.output,
        rules.fig1_508_species_flag.output,
        rules.taxonomy_figure_species_flag.output,
        rules.contig_marker_figure_set_b_species_flag.output,
        rules.resistome_figure_set_b_species_flag.output,
        rules.blank_like_species_tables.output,
        rules.blank_like_species_changes.output,
