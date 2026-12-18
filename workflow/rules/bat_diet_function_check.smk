"""Bat diet function check, target `bat_diet_function_check`: insect-eating against fruit- or plant-eating bats on
the 41 bats (18 Nathusius' bats + 23 public bat samples), genes per megabase of set B contig for the 13 S5e / S10c
marker families, chitinase thresholds and chitinase-specialist bins, Mann-Whitney U + Holm + Cliff's delta with a
bootstrap interval, and a confounding table. Exploratory.

Self-contained: not included by the main Snakefile and no block in config/config.yaml (it reads the existing
`contig_rules` and `binning.assembly_dir` entries only), so no shared file changes. Nothing is annotated, binned or
called again; the public bat run is read, never written. Run from the repository root:

  nice -n 19 ionice -c3 snakemake -s workflow/rules/bat_diet_function_check.smk bat_diet_function_check \
    --cores 1 --use-conda

Details: docs/bat_diet_function_check/README.md.
"""
import json

configfile: "config/config.yaml"

BDF_OUT = "results/bat_diet_function_check"
BDF_DOCS = "docs/bat_diet_function_check"
BDF_FILES = ["diet_table.tsv", "function_per_animal.tsv", "tests.tsv", "chitinase_thresholds_by_group.tsv",
             "chitinase_bins_by_animal.tsv", "chitinase_bins_by_group.tsv", "chitinase_bin_recount_check.tsv",
             "confounding.tsv", "genes_per_mb.png", "genes_per_mb.pdf", "run_summary.json"]
BDF_INPUTS = dict(
    s10="workflow/scripts/supplement_s10.py",
    fbcd="workflow/scripts/function_b_clean_density.py",
    s1="supplement/S1_samples_508_cleaned_v2.tsv",
    s4="supplement/S4_bins_508.tsv",
    s11a="supplement/S11a_public_bat_samples.tsv",
    s11b="supplement/S11b_public_bat_bins.tsv",
    diet_table="docs/bat_diet_selection.tsv",
    own_s5e="docs/function_b_clean_density_cleaned/s5e_marker_counts_by_animal.tsv",
    pub_s5e="docs/public_bat_function_set_b/s5e_marker_counts_by_animal.tsv",
    xcf_animals="docs/cross_cohort_function/animals_genes_per_mb.tsv",
    bin_function="results/bin_function_table/bin_function_table.tsv",
    own_genes="results/contig_function/contig_genes.tsv.gz",
    pub_genes="results/public_bat_function_set_b/primary/contig_genes.tsv.gz",
)


rule bat_diet_function_check_settings:
    """Input paths plus the existing contig_rules block, as one JSON for the script."""
    input:
        **BDF_INPUTS,
    output:
        f"{BDF_OUT}/settings.json",
    run:
        settings = {k: str(v) for k, v in input.items()}
        settings.update(contig_rules=config["contig_rules"], assembly_dir=config["binning"]["assembly_dir"],
                        own_bins_dir="results/stage3m_binning/runs", pub_bins_dir="results/public_bats",
                        expected_families=13)
        with open(output[0], "w") as fh:
            json.dump(settings, fh, indent=1)


rule bat_diet_function_check_tables:
    """The tables and the figure."""
    input:
        settings=f"{BDF_OUT}/settings.json",
        script="workflow/scripts/bat_diet_function_check.py",
        **BDF_INPUTS,
    output:
        [f"{BDF_OUT}/{f}" for f in BDF_FILES],
    threads: 1
    log:
        "logs/bat_diet_function_check/tables.log",
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "(nice -n 19 python -I {input.script} {input.settings} {BDF_OUT}) > {log} 2>&1"


rule bat_diet_function_check:
    """Target: the outputs, copied into the docs folder."""
    input:
        [f"{BDF_OUT}/{f}" for f in BDF_FILES],
    output:
        [f"{BDF_DOCS}/{f}" for f in BDF_FILES],
    shell:
        "mkdir -p {BDF_DOCS} && cp {input} {BDF_DOCS}/"
