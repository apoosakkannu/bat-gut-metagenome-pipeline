"""Supplementary Table S4 (all 538 bins), docs/bin_counts.tsv and the S9 phylogeny deposit, target `supplement_bins`.

Both rules only join and copy tables that already exist (the binning tables, GTDB-Tk, the bin domain check and the
bin phylogeny outputs); nothing is rerun. Each output carries a column dictionary. Settings `supplement_bins:` in
config/config.yaml.
"""

SUPB = config["supplement_bins"]
SUPBW = f"{workflow.basedir}/../supplement"
SUPB_DOCS = f"{workflow.basedir}/../docs"
SUPB_SETTINGS = json.dumps({k: v for k, v in SUPB.items() if k != "phylogeny_files"}, separators=(",", ":"))
SUPB_PHYLO_SETTINGS = json.dumps({"files": SUPB["phylogeny_files"]}, separators=(",", ":"))


rule supplement_s4:
    """S4_bins.tsv (one row per bin) and docs/bin_counts.tsv (bins per host group at each step)."""
    input:
        # Paths, not rules.<rule>.output: the rule only reads the tables as they are.
        bins=SUPB["bins"],
        analysis_bins=SUPB["analysis_bins"],
        gtdbtk=SUPB["gtdbtk"],
        bin_domain_check=SUPB["bin_domain_check"],
        selected_bins=SUPB["selected_bins"],
        bin_tips=SUPB["bin_tips"],
        script=f"{workflow.basedir}/scripts/supplement_bins.py",
    output:
        s4=f"{SUPBW}/S4_bins.tsv",
        s4_columns=f"{SUPBW}/S4_bins.columns.tsv",
        counts=f"{SUPB_DOCS}/bin_counts.tsv",
    params:
        settings=SUPB_SETTINGS,
    log:
        f"{LOGS}/supplement/s4_bins.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.s4} {output.s4_columns} {output.counts} > {log} 2>&1"


rule supplement_s9:
    """S9_phylogeny/: the tree files and host-structure tables, with one column dictionary and a README."""
    input:
        files=[f["source"] for f in SUPB["phylogeny_files"]],
        script=f"{workflow.basedir}/scripts/supplement_phylogeny.py",
    output:
        copies=[f"{SUPBW}/S9_phylogeny/{f['name']}" for f in SUPB["phylogeny_files"]],
        columns=f"{SUPBW}/S9_phylogeny/columns.tsv",
        readme=f"{SUPBW}/S9_phylogeny/README.md",
    params:
        settings=SUPB_PHYLO_SETTINGS,
        out_dir=f"{SUPBW}/S9_phylogeny",
    log:
        f"{LOGS}/supplement/s9_phylogeny.log",
    shell:
        "python -I {input.script} '{params.settings}' {params.out_dir} {output.columns} {output.readme} "
        "> {log} 2>&1"


rule supplement_bins:
    input:
        rules.supplement_s4.output,
        rules.supplement_s9.output,
