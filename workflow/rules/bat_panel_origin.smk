"""Origin of the Nathusius bat culture-panel calls (target `bat_panel_origin`): for every non-absent call of the
panel genes in `bat_panel_origin.genes`, the closest database reference and the species that reference comes from,
the Stage 3c contig of the call with its Kraken2 label and geNomad scores, the geNomad mobile-element genes in the
flank, and a native / acquired / uncertain call. No new sequence call is made; the table is copied to
docs/bat_panel_origin.tsv and described in docs/bat_panel_origin.README.md. Settings `bat_panel_origin:` in
config/config.yaml.
"""

BPO = config["bat_panel_origin"]
BPOW = f"{RESULTS}/bat_panel_origin"
BPO_SCRIPT = f"{workflow.basedir}/scripts/bat_panel_origin.py"
BPO_SETTINGS = json.dumps({**BPO}, separators=(",", ":"))
BPO_SET = BPO["culture_panel_set"]
BPO_DOCS = f"{workflow.basedir}/../docs/bat_panel_origin.tsv"


rule bat_panel_origin_reference_species:
    """Source organism of every reference accession of those calls, from the NCBI nuccore summary (network)."""
    input:
        hits=ancient(f"{RESULTS}/culture_panel_{BPO_SET}/hits.tsv"),
        script=BPO_SCRIPT,
    output:
        f"{BPOW}/reference_species.tsv",
    params:
        settings=BPO_SETTINGS,
    resources:
        fetch_slots=1,
    log:
        f"{LOGS}/bat_panel_origin/reference_species.log",
    shell:
        "python -I {input.script} species {input.hits} '{params.settings}' {output} > {log} 2>&1"


rule bat_panel_origin_table:
    """One row per call, copied to docs/bat_panel_origin.tsv."""
    input:
        hits=ancient(f"{RESULTS}/culture_panel_{BPO_SET}/hits.tsv"),
        hits_all=ancient(f"{RESULTS}/culture_panel_{BPO_SET}/hits_all.tsv"),
        species=rules.bat_panel_origin_reference_species.output,
        script=BPO_SCRIPT,
        helper=f"{workflow.basedir}/scripts/culture_panel.py",
    output:
        table=f"{BPOW}/bat_panel_origin.tsv",
        docs=BPO_DOCS,
    params:
        settings=BPO_SETTINGS,
        runs=f"{ASW}/runs",
    log:
        f"{LOGS}/bat_panel_origin/table.log",
    shell:
        "(set -e; python -I {input.script} table {input.hits} {input.hits_all} {params.runs} {input.species} "
        "'{params.settings}' {output.table}; cp {output.table} {output.docs}) > {log} 2>&1"


rule bat_panel_origin:
    input:
        rules.bat_panel_origin_table.output,
