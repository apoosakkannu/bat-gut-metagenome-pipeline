"""The two plant marker panels in versions B and B-clean-density, target `plant_markers_b_clean_density`.

`workflow/scripts/plant_markers_b_clean_density.py` has been committed and its tables are in
`docs/plant_markers_b_clean_density/`, but it was never wired into Snakemake, so six of the tables the
manuscript text reads are written by no rule. This file wires it. Neither the script nor its tables are
changed.

The script was run from a settings file that was never committed. It is rebuilt here from what IS committed,
and nothing is typed in that the repository does not already hold:

  the panels and their thresholds   `config/config.yaml plant_pathogen_markers` and `plant_association_markers`
  the contig rules                  `config/config.yaml contig_rules`
  the 60 animal runs                `resources/samples.tsv`, the batches of `config binning`, as everywhere else
  the named bins                    `docs/plant_markers_b_clean_density/named_bins.tsv`, its own committed table
  the published counts it pins to   `docs/plant_markers_b_clean_density/regression_checks.tsv`, likewise

The last two are read from the script's own committed output. That is deliberate and it is a regression
check, not a circular input: the rebuild has to reproduce those counts, and it fails if it does not.

Nothing is re-searched: every hit comes from the DIAMOND hit tables of `plant_pathogen_markers`,
`plant_pathogen_markers_public` and `plant_association_markers`. Public bats are read only.
"""

import csv
import json
import os

PMBC_OUT = f"{RESULTS}/plant_markers_b_clean_density"
PMBC_DOCS = f"{workflow.basedir}/../docs/plant_markers_b_clean_density"
PMBC_SCRIPT = f"{workflow.basedir}/scripts/plant_markers_b_clean_density.py"
PMBC_SETTINGS_JSON = f"{PMBC_OUT}/settings.json"
PMBC_NAMED = f"{PMBC_DOCS}/named_bins.tsv"
PMBC_CHECKS = f"{PMBC_DOCS}/regression_checks.tsv"
PMBC_TABLES = ["versions.tsv", "tier_summary.tsv", "family_summary.tsv", "marker_summary.tsv",
               "by_animal.tsv", "named_bins.tsv", "amylovoran_by_bin.tsv", "comparisons.tsv",
               "blank2.tsv", "comparison.tsv", "change_summary.tsv", "regression_checks.tsv"]

_PMBC_PPM = config["plant_pathogen_markers"]
_PMBC_PAM = config["plant_association_markers"]


def pmbc_named_bins():
    """The bin labels of the script's own committed table, one row per bin."""
    seen, out = set(), []
    with open(PMBC_NAMED, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            key = (r["run_accession"], r["bin"])
            if key not in seen:
                seen.add(key)
                out.append({"run_accession": r["run_accession"], "bin": r["bin"], "label": r["label"]})
    return out


def pmbc_published():
    """The published counts of the committed regression checks: the pins the rebuild has to reproduce."""
    pam, ppm = [], {}
    with open(PMBC_CHECKS, newline="") as fh:
        checks = {r["check"]: r["expected"] for r in csv.DictReader(fh, delimiter="\t")}
    for tier in ("primary", "sens60"):
        pam.append([tier,
                    int(checks[f"plant_association B/primary/{tier}: Kraken2-Bacteria marker genes"]),
                    int(checks[f"plant_association B/primary/{tier}: markers found"])])
    ppm = {"min_identity": _PMBC_PPM["min_identity"],
           "min_query_cover": _PMBC_PPM["min_query_cover"],
           "min_subject_cover": _PMBC_PPM["min_subject_cover"],
           "genes": int(checks["plant_pathogen B/primary at the published 40/50/50: marker genes"]),
           "markers": int(checks["plant_pathogen B/primary at the published 40/50/50: markers found"])}
    dropped = [b for b in checks["bins dropped by the v5 bin rule"].split(";") if b]
    return pam, ppm, dropped


def pmbc_settings():
    pam_published, ppm_published, dropped = pmbc_published()
    public = list(config["plant_pathogen_markers_public"]["samples"])
    return {
        "contig_rules": config["contig_rules"],
        "stats_module": f"{workflow.basedir}/scripts/supplement_s10.py",
        "max_evalue": _PMBC_PPM["max_evalue"],
        "ppm": {"families": _PMBC_PPM["families"], "references": _PMBC_PPM["references"]},
        "families": _PMBC_PPM["families"],
        "references": _PMBC_PPM["references"],
        "ppm_hits": f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        "ppm_genes": f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        "ppm_public_hits": f"{RESULTS}/plant_pathogen_markers_public/hits.tsv.gz",
        "ppm_public_genes_dir": _PMBC_PAM["public_genes_dir"],
        "ppm_public_samples": public,
        "ppm_published": ppm_published,
        "pam_hits": f"{RESULTS}/plant_association_markers/hits.tsv.gz",
        "pam_panel_tsv": _PMBC_PAM["panel_tsv"],
        "pam_gene_tables": [f"{RESULTS}/plant_association_markers/work/animals.genes.tsv.gz",
                            f"{RESULTS}/plant_association_markers/work/public_bats.genes.tsv.gz"],
        "pam_animal_denom": f"{RESULTS}/plant_association_markers/work/animals.denom.tsv",
        "pam_public_denom": f"{RESULTS}/plant_association_markers/work/public_bats.denom.tsv",
        "public_dir": _PMBC_PAM["public_dir"],
        "pam_public_samples": public + list(_PMBC_PAM["public_extra_samples"]),
        "pam_published_primary": pam_published,
        "bacteria_domain": _PMBC_PAM["bacteria_domain"],
        "labels": f"{CD}/contig_domain_labels.tsv.gz",
        "assembly_dir": _PMBC_PAM["assembly_dir"],
        "samples": _PMBC_PAM["samples"],
        "animal_runs": PMBC_RUNS,
        "blank_run": _PMBC_PAM["blank_run"],
        "blank_like": _PMBC_PAM["blank_like"],
        "load_low": _PMBC_PAM["load_low"],
        "expected_flags": _PMBC_PAM["expected_flags"],
        "all_bins": _PMBC_PAM["all_bins"],
        "all_bin_dir": _PMBC_PAM["all_bin_dir"],
        "analysis_bins": _PMBC_PAM["analysis_bins"],
        "expected_all_bins": _PMBC_PAM["expected_all_bins"],
        "expected_analysis_bins": _PMBC_PAM["expected_analysis_bins"],
        "expected_dropped_bins": dropped,
        "named_bins": pmbc_named_bins(),
        "public_diet_table": _PMBC_PAM["public_diet_table"],
        "plant_diets": _PMBC_PAM["plant_diets"],
        "insect_diets": _PMBC_PAM["insect_diets"],
    }


# The 60 animals: the same selection every binning-backed rule makes.
PMBC_RUNS = [r["run_accession"] for r in SAMPLES
             if r["batch"] in config["binning"]["batches"]
             and (r["group"] != "control" or config["binning"]["include_controls"])]


rule plant_markers_b_clean_density_settings:
    """The settings, rebuilt from the config blocks and the script's own committed tables."""
    input:
        config="config/config.yaml",
        sheet=SAMPLE_SHEET,
    output:
        settings=PMBC_SETTINGS_JSON,
    run:
        os.makedirs(os.path.dirname(output.settings), exist_ok=True)
        with open(output.settings, "w") as fh:
            json.dump(pmbc_settings(), fh, separators=(",", ":"))


rule plant_markers_b_clean_density_tables:
    """The two panels in both versions, one core at the lowest priority, with its regression checks."""
    input:
        settings=PMBC_SETTINGS_JSON,
        script=PMBC_SCRIPT,
        rules_module=f"{workflow.basedir}/scripts/contig_rules_common.py",
        stats_module=f"{workflow.basedir}/scripts/supplement_s10.py",
        ppm_hits=f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        ppm_genes=f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        ppm_public=f"{RESULTS}/plant_pathogen_markers_public/hits.tsv.gz",
        pam_hits=f"{RESULTS}/plant_association_markers/hits.tsv.gz",
        labels=f"{CD}/contig_domain_labels.tsv.gz",
    output:
        tables=expand(f"{PMBC_OUT}/{{table}}", table=PMBC_TABLES),
        docs=expand(f"{PMBC_DOCS}/{{table}}", table=PMBC_TABLES),
    params:
        out=PMBC_OUT,
        docs=PMBC_DOCS,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/plant_markers_b_clean_density/tables.log",
    benchmark:
        f"{BENCH}/plant_markers_b_clean_density/tables.tsv"
    threads: 1
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; mkdir -p {params.out} {params.docs}; {params.nice} python -I {input.script} "
        "@{input.settings} {params.out} {params.docs} --check) > {log} 2>&1"


rule plant_markers_b_clean_density:
    """Target: the two plant marker panels in versions B and B-clean-density."""
    input:
        rules.plant_markers_b_clean_density_tables.output,
