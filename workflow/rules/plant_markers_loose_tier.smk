"""The plant-pathogen marker panel at the published loose-cover 40 % tier, target `plant_markers_loose_tier`.

The committed tier table carries three acceptance tiers, all at the contig-rules covers (80 %). The text
quotes a fourth, looser one: 713 marker genes of 52 markers on 486 contigs of 37 animals. Its cover
threshold IS recoverable - it is the acceptance of the published plant-pathogen run itself, which
`config/config.yaml plant_pathogen_markers` still carries: `min_identity` 40, `min_query_cover` 50,
`min_subject_cover` 50. Nothing is typed in here; the three thresholds are read from that block, and
`docs/plant_markers_b_clean_density/regression_checks.tsv` already replays them and gets 713 genes of 52
markers. This rule writes the whole tier out, including the contigs, animals and bins the regression check
never counted, and adds the per-bin, per-marker identities that no committed table holds at any tier.

Nothing is re-searched: every hit comes from the DIAMOND hit table the a429c2e run already wrote. The
acceptance rule, the decoy rule and the panel come from `plant_markers_b_clean_density.py` and the existing
config blocks, so no threshold and no marker list is restated. Public-bat genes are read only.

  loose_tier_summary.tsv        the tier row for versions B and B_clean_density
  loose_tier_genes.tsv          every accepted marker gene with its contig, bin, identity and covers
  loose_tier_by_bin_marker.tsv  per bin and marker: genes, contigs and the identity range
  loose_tier_by_marker.tsv      per marker and version: genes, contigs, animals, bins, identity range
  loose_tier_decoy_losses.tsv   the genes the decoy rule removes, per decoy marker, with the candidate total
  loose_tier_panel.tsv          the panel: 111 markers with 125 reference proteins, and 36 decoys
  loose_tier_checks.tsv         the two published counts, reproduced
"""

import json

PMLT_OUT = f"{RESULTS}/plant_markers_loose_tier"
PMLT_DOCS = f"{workflow.basedir}/../docs/plant_markers_loose_tier"
PMLT_SCRIPT = f"{workflow.basedir}/scripts/plant_markers_loose_tier.py"
PMLT_SETTINGS_JSON = f"{PMLT_OUT}/settings.json"
PMLT_TABLES = ["loose_tier_summary.tsv", "loose_tier_genes.tsv", "loose_tier_by_bin_marker.tsv",
               "loose_tier_by_marker.tsv", "loose_tier_decoy_losses.tsv", "loose_tier_panel.tsv",
               "loose_tier_checks.tsv"]

_PMLT_PPM = config["plant_pathogen_markers"]
_PMLT_PAM = config["plant_association_markers"]
PMLT_SETTINGS = {
    # The panel and the acceptance of the published run, read from its own config block.
    "ppm_panel": {"families": _PMLT_PPM["families"], "references": _PMLT_PPM["references"]},
    "ppm_published": {"min_identity": _PMLT_PPM["min_identity"],
                      "min_query_cover": _PMLT_PPM["min_query_cover"],
                      "min_subject_cover": _PMLT_PPM["min_subject_cover"],
                      # The two counts the committed regression check pins the tier to.
                      "genes": 713, "markers": 52},
    "max_evalue": _PMLT_PPM["max_evalue"],
    "primary_min_bp": _PMLT_PPM["min_contig_bp"],
    "ppm_hits": f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
    "ppm_genes": f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
    "ppm_public_genes_dir": _PMLT_PAM["public_genes_dir"],
    "contig_rules": config["contig_rules"],
    "all_bins": _PMLT_PAM["all_bins"],
    "expected_all_bins": _PMLT_PAM["expected_all_bins"],
    "analysis_bins": _PMLT_PAM["analysis_bins"],
    "expected_analysis_bins": _PMLT_PAM["expected_analysis_bins"],
    "all_bin_dir": _PMLT_PAM["all_bin_dir"],
    "samples": "supplement/S1_samples_508.tsv",
}


rule plant_markers_loose_tier_settings:
    """The settings of the replay, written out so the tier is reproducible from one file."""
    input:
        config="config/config.yaml",
    output:
        settings=PMLT_SETTINGS_JSON,
    params:
        settings=lambda w: json.dumps(PMLT_SETTINGS, separators=(",", ":")),
    log:
        f"{LOGS}/plant_markers_loose_tier/settings.log",
    shell:
        "(set -e; mkdir -p $(dirname {output.settings}); "
        "printf '%s' {params.settings:q} > {output.settings}) > {log} 2>&1"


rule plant_markers_loose_tier_tables:
    """The tier and its detail, replayed on the unchanged hit table at one core and the lowest priority."""
    input:
        settings=PMLT_SETTINGS_JSON,
        script=PMLT_SCRIPT,
        rebuild=f"{workflow.basedir}/scripts/plant_markers_b_clean_density.py",
        rules_module=f"{workflow.basedir}/scripts/contig_rules_common.py",
        hits=PMLT_SETTINGS["ppm_hits"],
        genes=PMLT_SETTINGS["ppm_genes"],
        all_bins=PMLT_SETTINGS["all_bins"],
        analysis_bins=PMLT_SETTINGS["analysis_bins"],
        samples=PMLT_SETTINGS["samples"],
    output:
        tables=expand(f"{PMLT_OUT}/{{table}}", table=PMLT_TABLES),
        docs=expand(f"{PMLT_DOCS}/{{table}}", table=PMLT_TABLES),
    params:
        out=PMLT_OUT,
        docs=PMLT_DOCS,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/plant_markers_loose_tier/tables.log",
    benchmark:
        f"{BENCH}/plant_markers_loose_tier/tables.tsv"
    threads: 1
    conda:
        "../../envs/refpy.yaml"
    shell:
        "(set -e; mkdir -p {params.out} {params.docs}; {params.nice} python -I {input.script} "
        "@{input.settings} {params.out} {params.docs}) > {log} 2>&1"


rule plant_markers_loose_tier:
    """Target: the loose-cover tier and its per-bin detail."""
    input:
        rules.plant_markers_loose_tier_tables.output,
