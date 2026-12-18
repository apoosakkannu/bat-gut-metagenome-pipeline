"""The third text-number rerun: the new tables and the 90% plant-marker tier, target `text_numbers_rerun_3`.

Two things no committed rule writes:

1. `workflow/scripts/text_numbers_rerun_3.py` builds the tables the changed manuscript text needs - the five
   databases call by call, the carriers at each step of the acquired rule, the bin-quality tiers, the quoted
   oqxB / mcr-like / adeF identities, the blank numbers, the plant-marker identities by genus group, the share
   of marker hits on no bin, and the per-host-group animal summary.

2. The gene-panel acceptance tiers of `config/config.yaml contig_rules.panel_tiers` stop at 80% identity, so
   the "32 genes at 90%" of the text has no tier to come from. `plant_markers_b_clean_density.py` takes its
   tiers from the settings file, so this rule writes a second settings file with a fourth tier (90/80/80) and
   runs the same script into its OWN output directory. The committed tables under
   `docs/plant_markers_b_clean_density/` and `results/plant_markers_b_clean_density/` are never written, and
   the script's own regression checks still have to reproduce the published 80 / 60 / 40 counts.
   `docs/text_numbers_rerun_3/proposals/config_panel_tier_90.yaml` holds the line config/config.yaml would
   take if the tier is adopted.

    snakemake -s workflow/Snakefile_text_numbers_rerun_3 text_numbers_rerun_3 --nolock --use-conda --cores 8
"""

import json
import os

TNR3_OUT = f"{RESULTS}/text_numbers_rerun_3"
TNR3_SCRIPT = f"{workflow.basedir}/scripts/text_numbers_rerun_3.py"
TNR3_TABLES = ["database_calls.tsv", "database_carriers.tsv", "carriers_by_rule_step.tsv",
               "cluster_host_specificity.tsv",
               "bin_quality_tiers.tsv", "acquired_identity_details.tsv", "blank_contamination.tsv",
               "plant_marker_genus_identity.tsv", "marker_hits_outside_bins.tsv", "animal_summary.tsv",
               "load_vs_depth.tsv"]

TNR3_PMBC_OUT = f"{TNR3_OUT}/plant_markers_90pct"
TNR3_PMBC_SETTINGS = f"{TNR3_PMBC_OUT}/settings.json"
# The fourth acceptance tier. Identity only: both covers stay at the contig-rules 80%.
TNR3_TIER_90 = {"tier_id": "sens90", "min_identity": 90.0, "min_query_cover": 80.0,
                "min_subject_cover": 80.0, "sensitivity_tier": True}


rule text_numbers_rerun_3_tables:
    """Every new table of the rerun, from committed tables and the Stage 3b / Stage 3c hit tables."""
    input:
        script=TNR3_SCRIPT,
        reads=f"{RESULTS}/read_supported_acquired/genes.tsv",
        v5=f"{RESULTS}/manuscript/acquired_v5_animal_genes_508.tsv",
        v5_groups=f"{RESULTS}/manuscript/acquired_v5_by_host_group_508.tsv",
        card=f"{RESULTS}/manuscript/card_acquired_by_host_group_508.tsv",
        card_v2=f"{RESULTS}/manuscript/card_acquired_v2_by_host_group_508.tsv",
        table4="supplement/Table4_resistance_genes_final.tsv",
        s4="supplement/S4_bins_508.tsv",
        s1="supplement/S1_samples_508_cleaned_v2.tsv",
        bat_hits=f"{RESULTS}/stage3c_assembly_nathusius_bat/hits.tsv",
        blank_genes=f"{RESULTS}/stage3b_reads/blank_genes.tsv",
        level=f"{RESULTS}/level_comparison/by_host_group.tsv",
        origin=f"{RESULTS}/manuscript/blank_read_origin.tsv",
        flags=f"{RESULTS}/blank_filtered_plant_markers/hit_flags.tsv",
        ppm=f"{RESULTS}/plant_pathogen_markers/markers_by_contig.tsv.gz",
        loose="docs/plant_markers_loose_tier/loose_tier_genes.tsv",
        binned=f"{RESULTS}/manuscript/binned_share_by_host_group_508.tsv",
        clusters=f"{RESULTS}/bin_phylogeny/clusters_508.tsv",
    output:
        expand(f"{TNR3_OUT}/{{table}}", table=TNR3_TABLES),
    log:
        f"{LOGS}/text_numbers_rerun_3/tables.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} . {TNR3_OUT} > {log} 2>&1"


rule text_numbers_rerun_3_panel_tier_90_settings:
    """The plant-marker settings of `plant_markers_b_clean_density`, plus the 90/80/80 acceptance tier."""
    input:
        config="config/config.yaml",
        named=PMBC_NAMED,
        checks=PMBC_CHECKS,
        sheet=SAMPLE_SHEET,
    output:
        settings=TNR3_PMBC_SETTINGS,
    run:
        settings = pmbc_settings()
        tiers = list(settings["contig_rules"]["panel_tiers"])
        if not any(t["tier_id"] == TNR3_TIER_90["tier_id"] for t in tiers):
            tiers.append(dict(TNR3_TIER_90))
        settings["contig_rules"] = dict(settings["contig_rules"], panel_tiers=tiers)
        # `plant_markers_b_clean_density.smk` names the public-bat denominator
        # `results/plant_association_markers/work/public.denom.tsv`; the plant-association run wrote it as
        # `public_bats.denom.tsv`, so the committed rule cannot run as it stands. That file is not changed
        # here: the settings this rule writes point at the file that exists.
        # The same file never ran: `public_dir` is read by `public_bins()` and the committed settings
        # builder does not set it. It is `plant_association_markers.public_dir` of config/config.yaml, and
        # the public-bat run is read only (contig rules definition 7), so only its bin FASTA names are read.
        settings.setdefault("public_dir", config["plant_association_markers"]["public_dir"])
        # And a third: `pam_gene_tables` lists only the animal gene table, so the public-bat genes are
        # missing and the script's own plant-association regression checks fail (44 against the published
        # 89). With the public-bat table added all eight checks pass.
        pam_public_genes = f"{RESULTS}/plant_association_markers/work/public_bats.genes.tsv.gz"
        if os.path.exists(pam_public_genes) and pam_public_genes not in settings["pam_gene_tables"]:
            settings["pam_gene_tables"] = list(settings["pam_gene_tables"]) + [pam_public_genes]
        denom = settings.get("pam_public_denom", "")
        if denom and not os.path.exists(denom):
            alt = denom.replace("public.denom.tsv", "public_bats.denom.tsv")
            if os.path.exists(alt):
                settings["pam_public_denom"] = alt
        os.makedirs(os.path.dirname(output.settings), exist_ok=True)
        with open(output.settings, "w") as fh:
            json.dump(settings, fh, separators=(",", ":"))


rule text_numbers_rerun_3_panel_tier_90:
    """The two plant panels with the fourth tier, into this analysis's own directory only."""
    input:
        settings=TNR3_PMBC_SETTINGS,
        script=PMBC_SCRIPT,
        rules_module=f"{workflow.basedir}/scripts/contig_rules_common.py",
        stats_module=f"{workflow.basedir}/scripts/supplement_s10.py",
        ppm_hits=f"{RESULTS}/plant_pathogen_markers/hits.tsv.gz",
        ppm_genes=f"{RESULTS}/plant_pathogen_markers/contig_genes.tsv.gz",
        ppm_public=f"{RESULTS}/plant_pathogen_markers_public/hits.tsv.gz",
        pam_hits=f"{RESULTS}/plant_association_markers/hits.tsv.gz",
        labels=f"{CD}/contig_domain_labels.tsv.gz",
    output:
        expand(f"{TNR3_PMBC_OUT}/{{table}}", table=PMBC_TABLES),
    params:
        out=TNR3_PMBC_OUT,
    log:
        f"{LOGS}/text_numbers_rerun_3/panel_tier_90.log",
    conda:
        "../../envs/refpy.yaml"
    shell:
        "nice -n 19 ionice -c 3 python -I {input.script} @{input.settings} {params.out} --check > {log} 2>&1"


rule text_numbers_rerun_3_supplement_s17:
    """The Bracken / Kraken2 genus agreement released under the supplement name the text cites, S17.

    `manuscript_text_numbers_v2_tables` (bced178) computes it into results/manuscript_text_numbers_v2/;
    the text now cites it as S17, which no file carried. The two tables are copied unchanged.
    """
    input:
        group=f"{RESULTS}/manuscript_text_numbers_v2/bracken_kraken2_genus_spearman.tsv",
        animal=f"{RESULTS}/manuscript_text_numbers_v2/bracken_kraken2_genus_spearman_by_animal.tsv",
    output:
        group="supplement/S17_bracken_kraken2_genus_agreement.tsv",
        animal="supplement/S17a_bracken_kraken2_genus_agreement_by_animal.tsv",
    shell:
        "cp {input.group} {output.group} && cp {input.animal} {output.animal}"


rule text_numbers_rerun_3:
    """Everything the rerun adds."""
    input:
        rules.text_numbers_rerun_3_tables.output,
        rules.text_numbers_rerun_3_panel_tier_90.output,
        rules.text_numbers_rerun_3_supplement_s17.output,
