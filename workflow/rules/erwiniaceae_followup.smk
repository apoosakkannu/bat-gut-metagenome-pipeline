"""S20a-S20k: the Erwiniaceae follow-up (99c2595), resistance on the bins and the 16S sample bookkeeping.

Settings: `erwiniaceae_followup:` in config/pipeline_1126.yaml; the resistance rule reuses that file's
`resistome_b_clean_density` block and the single `contig_rules` block of config/config.yaml.
Inputs are paths, not rules.<rule>.output, as in pathogen_taxa_master.smk.
"""

EF = P1126["erwiniaceae_followup"]
EF_DOCS = f"{P1126_DOCS}/erwiniaceae_followup"
EF_OUT = f"{RESULTS}/erwiniaceae_followup"
EF_T6 = ["T6a_resistance_calls_on_erwiniaceae_bins.tsv", "T6b_resistance_per_bin.tsv",
         "T6c_resistance_per_genus.tsv", "T6d_acquired_units_with_hosts.tsv",
         "T6e_other_enterobacterales_bat_bins.tsv", "T6f_bins_with_and_without_acquired.tsv",
         "T6g_bat_acquired_units_binned_and_unbinned.tsv"]
EF_T7 = ["T7a_prjna977964_runs.tsv", "T7b_oittila_wood_pigeon_candidates.tsv",
         "T7c_sample_bookkeeping.tsv", "T7d_blank_identity_check.tsv"]
EF_T8 = ["T8a_supplement_number_proposal.tsv", "T8b_existing_supplement_numbers.tsv"]


rule erwiniaceae_resistance_on_bins:
    """S20a-S20g (T6a-T6g); --check is the fatal regression against animal_genes.tsv."""
    input:
        curation=P1126["resistome_b_clean_density"]["curation"],
        aliases=P1126["resistome_b_clean_density"]["aliases"],
        bins=EF["resistance"]["bins_508"],
        t1a=EF["resistance"]["t1a"],
        origin=EF["resistance"]["panel_origin"],
        published=EF["resistance"]["published_animal_genes"],
        script=f"{workflow.basedir}/scripts/erwiniaceae_resistance_on_bins.py",
        helpers=[f"{workflow.basedir}/scripts/{s}.py" for s in
                 ("contig_rules_common", "contig_domain_common", "resistome_curation_common")],
    output:
        [f"{EF_DOCS}/{t}" for t in EF_T6],
    params:
        settings=lambda w: json.dumps({**P1126["resistome_b_clean_density"], **EF["resistance"],
                                       "contig_rules": P1126_CONTIG_RULES}, separators=(",", ":")),
        settings_json=f"{LOGS}/erwiniaceae_followup/resistance.settings.json",
    log:
        f"{LOGS}/erwiniaceae_followup/resistance.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + EF_OUT + " " + EF_DOCS
              + " --check > {log} 2>&1")


rule erwiniaceae_16s_sample_bookkeeping:
    """S20h-S20k (T7a-T7d): the 16S paper's census against PRJNA977964, and the two blanks."""
    input:
        runinfo=EF["bookkeeping"]["runinfo"],
        t3=EF["bookkeeping"]["t3"],
        script=f"{workflow.basedir}/scripts/erwiniaceae_16s_sample_bookkeeping.py",
    output:
        [f"{EF_DOCS}/{t}" for t in EF_T7],
    params:
        settings=lambda w: json.dumps(EF["bookkeeping"], separators=(",", ":")),
        settings_json=f"{LOGS}/erwiniaceae_followup/bookkeeping.settings.json",
    log:
        f"{LOGS}/erwiniaceae_followup/bookkeeping.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + EF_OUT + " " + EF_DOCS + " > {log} 2>&1")


rule erwiniaceae_followup_columns:
    """The S20 column dictionary; fails on an undocumented or a stale column."""
    input:
        tables=[f"{EF_DOCS}/{t}" for t in EF_T6 + EF_T7 + EF_T8],
        script=f"{workflow.basedir}/scripts/erwiniaceae_followup_columns.py",
    output:
        f"{EF_DOCS}/columns.tsv",
    log:
        f"{LOGS}/erwiniaceae_followup/columns.log",
    shell:
        "python -I {input.script} " + EF_DOCS + " {output} > {log} 2>&1"
