"""CARD acquired-gene table version 2, target `card_acquired_v2`.

The card_acquired tables with a floor of 80% protein identity to the CARD reference applied to every CARD acquired
call before it is counted, in every column (card_acquired.py --identity-floor). Adds one row per call of poxtA, fosA5,
CGB-1, MrmA and catS: animal, contig, closest CARD reference allele and its species (card.json), identity, Kraken2
contig taxon, geNomad plasmid score, and a native / acquired call (rule in card_call_common.call_of, shared with acquired_v3_calls.py). Same inputs
as card_acquired plus card.json; no new tool runs. The v1 tables are unchanged.
"""

CARD_V2_FLOOR = 80
CARD_V2_GENES = ["poxtA", "fosA5", "CGB-1", "MrmA", "catS"]


rule card_acquired_v2_tables:
    """card_acquired_v2_{by_animal,by_host_group,genes,differences,selected_genes}.tsv (card_acquired.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules card_acquired_v2_tables` builds from the existing tables.
        curation="config/megares_curation.tsv",
        aliases="config/card_aliases.tsv",
        card=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        level_comparison=f"{RESULTS}/level_comparison/genes.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        card_json=as_db("card/card.json"),
        script=f"{workflow.basedir}/scripts/card_acquired.py",
        helpers=[f"{workflow.basedir}/scripts/resistome_curation_common.py",
                 f"{workflow.basedir}/scripts/contig_domain_common.py",
                 f"{workflow.basedir}/scripts/card_call_common.py"],
    output:
        by_animal=f"{T1F1_DIR}/card_acquired_v2_by_animal.tsv",
        by_host_group=f"{T1F1_DIR}/card_acquired_v2_by_host_group.tsv",
        genes=f"{T1F1_DIR}/card_acquired_v2_genes.tsv",
        differences=f"{T1F1_DIR}/card_acquired_v2_differences.tsv",
        selected_genes=f"{T1F1_DIR}/card_acquired_v2_selected_genes.tsv",
    params:
        floor=CARD_V2_FLOOR,
        genes=",".join(CARD_V2_GENES),
    log:
        f"{LOGS}/manuscript/card_acquired_v2.log",
    benchmark:
        f"{LOGS}/manuscript/card_acquired_v2.benchmark.tsv"
    shell:
        "python -I {input.script} {RESULTS} {input.curation} {input.aliases} {input.bin_function} {T1F1_DIR} "
        "--identity-floor {params.floor} --suffix _v2 --detail-genes {params.genes} --card-json {input.card_json} "
        "> {log} 2>&1"


rule card_acquired_v2:
    input:
        rules.card_acquired_v2_tables.output,
