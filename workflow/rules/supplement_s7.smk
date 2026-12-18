"""Supplementary Table S7, virulence genes by host lens and the plant-taxa screen, target `supplement_s7`.

The Stage 3f host-lens tables by sample, by bin and by host group restricted to bacterial source organisms (S7a-c),
the host-disease rows backed by a bin (S7d), the plant-taxa bin screen (S7e), the contig-level plant-taxa search
(S7f), the Pantoea ananatis contigs (S7g), the 13_1 read mapping against P. ananatis PA13 (S7h genome, S7i
clusters) and one column dictionary. Joins existing tables only; nothing is rerun. Settings `supplement_s7:` in
config/config.yaml; MAPQ floor and identity cut-off from `pananatis_mapping:`.
"""

SUP7 = config["supplement_s7"]
SUP7W = f"{workflow.basedir}/../supplement"
SUP7_SETTINGS = json.dumps({**SUP7, "mapq": config["pananatis_mapping"]["mapq"],
                            "min_identity": config["pananatis_mapping"]["identity_coverage"]["min_identity"]},
                           separators=(",", ":"))


rule supplement_s7:
    """S7a-i and S7_columns.tsv (supplement_s7.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules supplement_s7` builds from the existing tables.
        lens=[f"{SUP7['lens_dir']}/virulence_lens_by_{t}.tsv" for t in ("sample", "bin", "host_group")],
        bin_function_table=SUP7["bin_function_table"],
        host_disease=SUP7["host_disease"],
        plant_taxa_bin_screen=SUP7["plant_taxa_bin_screen"],
        plant_taxa_contigs=SUP7["plant_taxa_contigs"],
        pananatis_contigs=SUP7["pananatis_contigs"],
        pananatis_genome=SUP7["pananatis_genome"],
        pananatis_identity=SUP7["pananatis_identity"],
        pananatis_clusters=SUP7["pananatis_clusters"],
        script=f"{workflow.basedir}/scripts/supplement_s7.py",
    output:
        s7a=f"{SUP7W}/S7a_lens_by_sample.tsv",
        s7b=f"{SUP7W}/S7b_lens_by_bin.tsv",
        s7c=f"{SUP7W}/S7c_lens_by_host_group.tsv",
        s7d=f"{SUP7W}/S7d_host_disease_bins.tsv",
        s7e=f"{SUP7W}/S7e_plant_taxa_bin_screen.tsv",
        s7f=f"{SUP7W}/S7f_plant_taxa_contigs.tsv",
        s7g=f"{SUP7W}/S7g_pananatis_contigs.tsv",
        s7h=f"{SUP7W}/S7h_pananatis_13_1_mapping.tsv",
        s7i=f"{SUP7W}/S7i_pananatis_13_1_clusters.tsv",
        columns=f"{SUP7W}/S7_columns.tsv",
    params:
        settings=SUP7_SETTINGS,
        settings_json=f"{LOGS}/supplement/s7_settings.json",
    log:
        f"{LOGS}/supplement/s7_lens_plant_taxa.log",
    benchmark:
        f"{LOGS}/supplement/s7_lens_plant_taxa.benchmark.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} " + SUP7W + " > {log} 2>&1")
