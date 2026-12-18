"""Cross-cohort function comparison, target `cross_cohort_function`: the 23 public bats (public_bat_function_set_b,
b7af0c2, set B unfiltered) against the 60 animals (function_b_clean_density, 06ec7e0, set B B_clean_density), genes
per megabase of set B contig for the 13 S5e marker families and the counted plant-association functions, one row per
animal, Mann-Whitney U + Cliff's delta with the animal as the unit and Holm per comparison and animal set.

Reads only the committed docs tables of the two runs, S11a and supplement_s10.py's statistics; nothing is annotated
again and the public bat run is not touched. Self-contained (no config block, not included by the main Snakefile, so
no other file changes); run from the repository root:

  nice -n 19 ionice -c3 snakemake -s workflow/rules/cross_cohort_function.smk cross_cohort_function --cores 1

Details: docs/cross_cohort_function/README.md.
"""

XCF_PUB = "docs/public_bat_function_set_b"
XCF_OWN = "docs/function_b_clean_density"
XCF_OUT = "results/cross_cohort_function"
XCF_DOCS = f"{workflow.basedir}/../docs/cross_cohort_function"
XCF_TABLES = ["animals_genes_per_mb", "tests", "group_medians", "diet_vs_study_direction"]


rule cross_cohort_function_tables:
    """The four tables from the two committed runs."""
    input:
        s10="workflow/scripts/supplement_s10.py",
        script="workflow/scripts/cross_cohort_function.py",
        pub_s5e=f"{XCF_PUB}/s5e_marker_counts_by_animal.tsv",
        pub_plant=f"{XCF_PUB}/plant_functions_by_animal.tsv",
        pub_totals=f"{XCF_PUB}/totals_by_animal.tsv",
        own_s5e=f"{XCF_OWN}/s5e_marker_counts_by_animal.tsv",
        own_plant=f"{XCF_OWN}/plant_functions_by_animal.tsv",
        own_plant_groups=f"{XCF_OWN}/plant_functions_by_host_group.tsv",
        own_blank2=f"{XCF_OWN}/blank2_marker_counts.tsv",
        own_s10c=f"{XCF_OWN}/s10c_set_b.tsv",
        s11a="supplement/S11a_public_bat_samples.tsv",
    output:
        expand(f"{XCF_OUT}/{{t}}.tsv", t=XCF_TABLES),
    threads: 1
    log:
        "logs/cross_cohort_function/tables.log",
    shell:
        "(nice -n 19 python3 -I {input.script} {input.s10} {XCF_OUT} {input.pub_s5e} {input.pub_plant} "
        "{input.pub_totals} {input.own_s5e} {input.own_plant} {input.own_plant_groups} {input.own_blank2} "
        "{input.own_s10c} {input.s11a}) > {log} 2>&1"


rule cross_cohort_function:
    """Target: the tables, copied into the docs folder."""
    input:
        expand(f"{XCF_OUT}/{{t}}.tsv", t=XCF_TABLES),
    output:
        expand(f"{XCF_DOCS}/{{t}}.tsv", t=XCF_TABLES),
    shell:
        "mkdir -p {XCF_DOCS} && cp {input} {XCF_DOCS}/"
