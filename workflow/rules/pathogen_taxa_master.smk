"""The pathogen master list and its three-way split, target `pathogen_taxa_master`.

One rule, one master list and one threshold, so the counts "N taxa, N with a bin, N read-only, N absent" have a
single definition in the repository. The master list is the distinct taxon x rank pairs of
supplement/S7j_host_disease_all.tsv (138 taxa: 65 species, 73 genera). A taxon counts as

  with a bin  when at least one of the 508 analysis bins is assigned to it in S7j;
  read-only   when it has no such bin and its Kraken2 clade reads reach `min_read_share` (0.1 %) of the animal's
              Kraken2 Bacteria clade reads in at least one of the 60 animals, both counts from the same cleaned
              report, so numerator and denominator are always the same kind of count;
  absent      otherwise.

The same counts are also written for the 54 groups of config/pathogen_taxa.tsv and for the union of the two
lists, and every name of workflow/scripts/host_disease_taxa.py that never reaches S7j is listed with its reason.

Settings: `pathogen_taxa_master:` in config/pipeline_1126.yaml. Joins existing tables and the existing Kraken2
reports; nothing is re-classified.
"""

PTM = P1126["pathogen_taxa_master"]
PTM_OUT = f"{RESULTS}/pathogen_taxa_master"


rule pathogen_taxa_master:
    """S15 and the counts behind it (pathogen_taxa_master.py)."""
    input:
        # Paths, not rules.<rule>.output, so the rule builds from the tables that already exist.
        s7j=PTM["s7j"],
        bins=PTM["bin_set_508"],
        samples=PTM["samples"],
        taxa=PTM["pathogen_taxa"],
        script=f"{workflow.basedir}/scripts/pathogen_taxa_master.py",
        taxa_module=f"{workflow.basedir}/scripts/host_disease_taxa.py",
    output:
        table=f"{P1126_SUP}/{PTM['table_name']}",
        columns=f"{P1126_SUP}/{PTM['columns_name']}",
        groups=f"{PTM_OUT}/pathogen_taxa_54_groups.tsv",
        missing=f"{PTM_OUT}/host_disease_names_missing_from_s7j.tsv",
        counts=f"{PTM_OUT}/pathogen_taxa_master_counts.tsv",
    params:
        settings=lambda w: p1126_settings("pathogen_taxa_master"),
        settings_json=f"{LOGS}/pipeline_1126/pathogen_taxa_master.settings.json",
    log:
        f"{LOGS}/pipeline_1126/pathogen_taxa_master.log",
    benchmark:
        f"{BENCH}/pipeline_1126/pathogen_taxa_master.tsv"
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + P1126_SUP + " " + PTM_OUT + " > {log} 2>&1")


rule pathogen_taxa_master_unfiltered:
    """The same split on the unfiltered Stage 3d profiles, for the cleaned-against-unfiltered comparison."""
    input:
        s7j=PTM["s7j"],
        bins=PTM["bin_set_508"],
        script=f"{workflow.basedir}/scripts/pathogen_taxa_master.py",
    output:
        table=f"{P1126_SUP}/{PTM['table_name'][:-4]}_unfiltered.tsv",
        counts=f"{PTM_OUT}/unfiltered/pathogen_taxa_master_counts.tsv",
    params:
        settings=lambda w: p1126_settings(
            "pathogen_taxa_master", version="unfiltered",
            table_name=f"{PTM['table_name'][:-4]}_unfiltered.tsv",
            columns_name=f"{PTM['columns_name'][:-4]}_unfiltered.tsv"),
        settings_json=f"{LOGS}/pipeline_1126/pathogen_taxa_master_unfiltered.settings.json",
    log:
        f"{LOGS}/pipeline_1126/pathogen_taxa_master_unfiltered.log",
    run:
        p1126_settings_file(params.settings_json, params.settings)
        shell("python -I {input.script} @{params.settings_json} " + P1126_SUP + " " + PTM_OUT
              + "/unfiltered > {log} 2>&1")
