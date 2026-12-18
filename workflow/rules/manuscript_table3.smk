"""Table 3 of the Results: the pathogen-species bins of S14 grouped into the printed rows.

config/table3_pathogen_groups.tsv says which S14 species calls each row holds and carries the printed prose; the
script counts the bins and the ANI range from S14 and checks them against the printed cells
(results/manuscript/table3_pathogen_groups_check.tsv). S14 bins that no row claims are listed there too.
"""


rule manuscript_table3_pathogen_groups:
    input:
        s14=f"{workflow.basedir}/../supplement/S14_pathogen_species_bins_ani.tsv",
        groups="config/table3_pathogen_groups.tsv",
        script=f"{workflow.basedir}/scripts/table3_pathogen_groups.py",
    output:
        table=f"{RESULTS}/manuscript/table3_pathogen_groups.tsv",
        check=f"{RESULTS}/manuscript/table3_pathogen_groups_check.tsv",
    log:
        f"{MS_LOGS}/manuscript_table3_pathogen_groups.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.s14} {input.groups} {output.table} {output.check} > {log} 2>&1"


rule s14_fill_streptococcus_ani:
    """S14 with the S. alactolyticus best-panel ANI filled from the Streptococcus check (group bovis_complex)."""
    input:
        s14="supplement/S14_pathogen_species_bins_final.tsv",
        ani=f"{RESULTS}/streptococcus_check/ani_summary.tsv",
        script=f"{workflow.basedir}/scripts/s14_fill_streptococcus_ani.py",
    output:
        f"{workflow.basedir}/../supplement/S14_pathogen_species_bins_ani.tsv",
    params:
        call="Streptococcus alactolyticus (S. faecavium in GTDB)",
        group="bovis_complex",
    log:
        f"{MS_LOGS}/s14_fill_streptococcus_ani.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.s14} {input.ani} '{params.call}' {params.group} {output} > {log} 2>&1"


rule s7p_plant_pathogen_markers_by_bin:
    """S7p: plant-pathogen markers per bin, all hits and after the final blank cleaning (B_clean_density)."""
    input:
        hits=f"{RESULTS}/blank_filtered_plant_markers/hit_flags.tsv",
        grade="docs/contig_rules/density_grade_contigs.tsv",
        script=f"{workflow.basedir}/scripts/plant_pathogen_markers_by_bin.py",
    output:
        f"{workflow.basedir}/../supplement/S7p_plant_pathogen_markers_by_bin.tsv",
    log:
        f"{MS_LOGS}/s7p_plant_pathogen_markers_by_bin.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} {input.hits} {input.grade} {output} > {log} 2>&1"


rule plant_bacteria_figure:
    """Figure 7, plant-associated bacteria in bats (settings: config/plant_bacteria_figure.json)."""
    input:
        settings="config/plant_bacteria_figure.json",
        t1a="docs/erwiniaceae_cross_check/T1a_T2_bins_gtdb_silva_ani.tsv",
        s7p=rules.s7p_plant_pathogen_markers_by_bin.output,
        s11a="supplement/S11a_public_bat_samples.tsv",
        s11b="supplement/S11b_public_bat_bins.tsv",
        s1="supplement/S1_samples_508.tsv",
        s4="supplement/S4_bins_508.tsv",
        script=f"{workflow.basedir}/scripts/plant_bacteria_figure.py",
    output:
        png=f"{RESULTS}/manuscript/plant_bacteria_figure.png",
        pdf=f"{RESULTS}/manuscript/plant_bacteria_figure.pdf",
        tsv=f"{RESULTS}/manuscript/plant_bacteria_figure.tsv",
    log:
        f"{MS_LOGS}/plant_bacteria_figure.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} @{input.settings} {output.png} {output.pdf} {output.tsv} > {log} 2>&1"
