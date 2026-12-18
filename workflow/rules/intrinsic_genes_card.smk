"""Intrinsic CARD genes: docs/intrinsic_genes_card.tsv, the intrinsic / species-intrinsic CARD genes (RGI `main`) on
analysis-set bins per host group, and docs/card_plain_genes.tsv, the evidence (closest CARD reference, hits, bins,
geNomad calls, native or acquired) for the CARD names that have no curation row at all. CARD names the ResFinder lookup
cannot join to config/megares_curation.tsv take their gene key and category from config/card_aliases.tsv. No new tool
runs: everything is read from the committed Stage 3c, contig-domain, binning and funcgen tables and CARD's card.json.
Target: `intrinsic_genes_card`.
"""


rule intrinsic_genes_card_tables:
    """The intrinsic CARD gene table and the plain-gene alias evidence (intrinsic_genes_card.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules intrinsic_genes_card_tables` builds from the existing
        # tables without pulling their producers into the DAG.
        curation="config/megares_curation.tsv",
        aliases="config/card_aliases.tsv",
        card_json=as_db("card/card.json"),
        contigs=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        bins=f"{BINA}/all/bins.tsv",
        funcgen=f"{FGW}/funcgen_bins.tsv",
        script=f"{workflow.basedir}/scripts/intrinsic_genes_card.py",
        helper=f"{workflow.basedir}/scripts/resistome_curation_common.py",
    output:
        table="docs/intrinsic_genes_card.tsv",
        plain="docs/card_plain_genes.tsv",
    log:
        f"{LOGS}/intrinsic_genes_card/tables.log",
    benchmark:
        f"{BENCH}/intrinsic_genes_card/tables.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.card_json} "
        "{output.table} {output.plain} {input.contigs} > {log} 2>&1"


rule intrinsic_genes_card:
    input:
        rules.intrinsic_genes_card_tables.output,
