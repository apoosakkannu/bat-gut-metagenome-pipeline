"""The two set-B rebuilds as rules, target `set_b_clean_density`.

workflow/scripts/function_b_clean_density.py (06ec7e0) and workflow/scripts/resistome_b_clean_density.py
(02a2e88) were committed with their result tables but never wired into Snakemake: the README of each says "not
wired into Snakemake (no config, schema or Snakefile change)", and the settings file each was run with was not
kept. This file supplies both rules and `config/pipeline_1126.yaml` supplies the settings, reconstructed and
verified: run with those settings, both scripts reproduce every one of their committed tables byte for byte
(14 tables under docs/function_b_clean_density, 11 under docs/resistome_b_clean_density), and both pass their own
`--check` regression. The unfiltered rules below therefore write into directories of their own and the committed
docs/ tables stay as they are.

The cleaned rules rerun the same two scripts on the cleaned cell equivalents (S1_samples_cleaned.tsv in place of
S1_samples.tsv); everything else is identical, so any difference is the blank removal and nothing else. Only the
per-cell measures can move: the resistome side is counted over gene units and contigs and does not divide by
cells at all.

Settings: `function_b_clean_density:` and `resistome_b_clean_density:` in config/pipeline_1126.yaml, with the
single `contig_rules:` block of config/config.yaml merged in, so the contig rules have one definition.
"""

FBCD = P1126["function_b_clean_density"]
RBCD = P1126["resistome_b_clean_density"]
SBCD_S10 = f"{workflow.basedir}/scripts/supplement_s10.py"

FBCD_TABLES = ["s5e_marker_counts_by_animal.tsv", "s5e_marker_counts_by_host_group.tsv", "totals_by_animal.tsv",
               "short_tier.tsv", "blank2_marker_counts.tsv", "s10c_set_b.tsv", "s10c_set_b_columns.tsv",
               "plant_functions_by_animal.tsv", "plant_functions_by_host_group.tsv",
               "bin_function_dropped_bins.tsv", "comparison.tsv", "change_summary.tsv",
               "set_b_vs_bacteria_only_s10c.tsv", "versions.tsv"]
RBCD_TABLES = ["by_animal.tsv", "animal_genes.tsv", "table4_b_clean_density.tsv",
               "level_comparison_b_clean_density.tsv", "S10d_b_clean_density.tsv",
               "S10d_b_clean_density_columns.tsv", "comparison.tsv", "change_summary.tsv",
               "flagged_acquired_contigs.tsv", "short_tier_only_genes.tsv", "versions.tsv"]


def _sbcd(block, cleaned):
    """The block plus the shared contig rules; `cleaned` swaps S1 for its blank-removed version."""
    extra = {"contig_rules": P1126_CONTIG_RULES}
    if cleaned:
        extra["samples"] = P1126["set_b_cleaned_samples"]
    return p1126_settings(block, **extra)


rule function_b_clean_density:
    """S5e, S10c and the plant functions on contig set B, unfiltered (function_b_clean_density.py --check)."""
    input:
        counts=FBCD["original_counts"],
        genes=FBCD["genes"],
        s1=FBCD["samples"],
        s10c=FBCD["original_s10c"],
        script=f"{workflow.basedir}/scripts/function_b_clean_density.py",
        s10=SBCD_S10,
        helpers=[f"{workflow.basedir}/scripts/{s}.py" for s in ("contig_rules_common", "contig_domain_common")],
    output:
        results=[f"{RESULTS}/function_b_clean_density/{t}" for t in FBCD_TABLES],
        docs=[f"{P1126_DOCS}/function_b_clean_density/{t}" for t in FBCD_TABLES],
    params:
        settings=lambda w: _sbcd("function_b_clean_density", False),
        settings_json=f"{LOGS}/pipeline_1126/function_b_clean_density.settings.json",
        out=f"{RESULTS}/function_b_clean_density",
        docs=f"{P1126_DOCS}/function_b_clean_density",
    log:
        f"{LOGS}/pipeline_1126/function_b_clean_density.log",
    benchmark:
        f"{BENCH}/pipeline_1126/function_b_clean_density.tsv"
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.s10} {params.out} {params.docs} --check "
              "> {log} 2>&1")


rule function_b_clean_density_cleaned:
    """The same, on the cleaned cell equivalents; only the per-cell measures can move."""
    input:
        counts=FBCD["original_counts"],
        genes=FBCD["genes"],
        s1=lambda w: P1126["set_b_cleaned_samples"],
        script=f"{workflow.basedir}/scripts/function_b_clean_density.py",
        s10=SBCD_S10,
    output:
        results=[f"{RESULTS}/function_b_clean_density_cleaned/{t}" for t in FBCD_TABLES],
        docs=[f"{P1126_DOCS}/function_b_clean_density_cleaned/{t}" for t in FBCD_TABLES],
    params:
        settings=lambda w: _sbcd("function_b_clean_density", True),
        settings_json=f"{LOGS}/pipeline_1126/function_b_clean_density_cleaned.settings.json",
        out=f"{RESULTS}/function_b_clean_density_cleaned",
        docs=f"{P1126_DOCS}/function_b_clean_density_cleaned",
    log:
        f"{LOGS}/pipeline_1126/function_b_clean_density_cleaned.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.s10} {params.out} {params.docs} --check "
              "> {log} 2>&1")


rule resistome_b_clean_density:
    """Table 4, the level comparison and S10d on contig set B, unfiltered (resistome_b_clean_density.py)."""
    input:
        curation=RBCD["curation"],
        aliases=RBCD["aliases"],
        by_animal=RBCD["original_by_animal"],
        table4=RBCD["original_table4_v2"],
        s10d=RBCD["original_s10d"],
        read_supported=RBCD["read_supported"],
        s1=RBCD["samples"],
        script=f"{workflow.basedir}/scripts/resistome_b_clean_density.py",
        s10=SBCD_S10,
        helpers=[f"{workflow.basedir}/scripts/{s}.py" for s in
                 ("contig_rules_common", "contig_domain_common", "resistome_curation_common")],
    output:
        results=[f"{RESULTS}/resistome_b_clean_density/{t}" for t in RBCD_TABLES],
        docs=[f"{P1126_DOCS}/resistome_b_clean_density/{t}" for t in RBCD_TABLES],
    params:
        settings=lambda w: _sbcd("resistome_b_clean_density", False),
        settings_json=f"{LOGS}/pipeline_1126/resistome_b_clean_density.settings.json",
        out=f"{RESULTS}/resistome_b_clean_density",
        docs=f"{P1126_DOCS}/resistome_b_clean_density",
    log:
        f"{LOGS}/pipeline_1126/resistome_b_clean_density.log",
    benchmark:
        f"{BENCH}/pipeline_1126/resistome_b_clean_density.tsv"
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.s10} {params.out} " + P1126_SUP
              + " {params.docs} --check > {log} 2>&1")


rule resistome_b_clean_density_cleaned:
    """The same, on the cleaned cell equivalents."""
    input:
        curation=RBCD["curation"],
        s1=lambda w: P1126["set_b_cleaned_samples"],
        script=f"{workflow.basedir}/scripts/resistome_b_clean_density.py",
        s10=SBCD_S10,
    output:
        results=[f"{RESULTS}/resistome_b_clean_density_cleaned/{t}" for t in RBCD_TABLES],
        docs=[f"{P1126_DOCS}/resistome_b_clean_density_cleaned/{t}" for t in RBCD_TABLES],
    params:
        settings=lambda w: _sbcd("resistome_b_clean_density", True),
        settings_json=f"{LOGS}/pipeline_1126/resistome_b_clean_density_cleaned.settings.json",
        out=f"{RESULTS}/resistome_b_clean_density_cleaned",
        docs=f"{P1126_DOCS}/resistome_b_clean_density_cleaned",
    log:
        f"{LOGS}/pipeline_1126/resistome_b_clean_density_cleaned.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.s10} {params.out} " + P1126_SUP
              + "/set_b_cleaned {params.docs} --check > {log} 2>&1")


rule set_b_clean_density:
    input:
        rules.function_b_clean_density.output,
        rules.function_b_clean_density_cleaned.output,
        rules.resistome_b_clean_density.output,
        rules.resistome_b_clean_density_cleaned.output,
