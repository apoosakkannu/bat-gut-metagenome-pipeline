"""Plant-association functions, target `plant_association`.

KEGG KO and CAZy gene counts for a defined list of plant-association functions (nitrogen fixation, ACC deaminase,
IAA synthesis, phosphate solubilisation, siderophores, phytase, tannase, phenolic acid decarboxylase and esterase,
oxalate degradation, pectin, cellulose, hemicellulose and xylan), from the existing eggNOG annotations only:
per animal over the Kraken2-Bacteria contigs >= 1.5 kb (genes/Mb and carrying contigs, blank-like and
< 80 cell-equivalent flags), medians by host, mallards against Nathusius' bats with the animal as the unit
(Mann-Whitney, Holm, the S10c subsets), Blank2 alongside, and the genera of the 509 bacterial bins carrying each
function. The unclassified contigs go in separate sensitivity tables. Definitions and outputs in
plant_association.py; function list and settings `plant_association:` in config/config.yaml.
"""

PA = config["plant_association"]
PAW = f"{RESULTS}/plant_association"
PA_SETTINGS = json.dumps(PA, separators=(",", ":"))


rule plant_association:
    """Definitions, per-animal, by-host, comparison, Blank2 and bin genera tables (plant_association.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules plant_association` builds from the existing tables.
        samples=PA["samples"],
        blank_like=PA["blank_like"],
        genes=PA["genes"],
        summary=PA["summary"],
        blank_genes=PA["blank_genes"],
        blank_summary=PA["blank_summary"],
        bin_annotations=PA["bin_annotations"],
        bin_table=PA["bin_table"],
        script=f"{workflow.basedir}/scripts/plant_association.py",
        statistics=f"{workflow.basedir}/scripts/supplement_s10.py",
    output:
        definitions=f"{PAW}/plant_association_definitions.tsv",
        per_animal=f"{PAW}/plant_association_per_animal.tsv",
        by_host=f"{PAW}/plant_association_by_host.tsv",
        comparisons=f"{PAW}/plant_association_comparisons.tsv",
        unclassified_per_animal=f"{PAW}/plant_association_unclassified_per_animal.tsv",
        unclassified_by_host=f"{PAW}/plant_association_unclassified_by_host.tsv",
        unclassified_comparisons=f"{PAW}/plant_association_unclassified_comparisons.tsv",
        bins=f"{PAW}/plant_association_bins.tsv",
        bin_genera=f"{PAW}/plant_association_bin_genera.tsv",
        columns=f"{PAW}/plant_association_columns.tsv",
    params:
        settings=PA_SETTINGS,
        settings_json=f"{LOGS}/plant_association/settings.json",
    log:
        f"{LOGS}/plant_association/plant_association.log",
    benchmark:
        f"{BENCH}/plant_association/plant_association.tsv"
    run:
        os.makedirs(os.path.dirname(params.settings_json), exist_ok=True)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} @{params.settings_json} {input.statistics} " + PAW + " > {log} 2>&1")
