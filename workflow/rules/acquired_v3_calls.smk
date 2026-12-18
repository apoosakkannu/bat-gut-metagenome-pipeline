"""Native / acquired call per animal and contig for the genes acquired genes version 3 adds to Table 4 version 2,
target `acquired_v3_calls`.

The seven gene units version 3 adds (oqxB, mphB, cfxA, fosA5, tet(M), catS, MrmA), one row per animal and contig,
with the five-step rule of the CARD acquired table version 2 (card_call_common.call_of): identity to the closest CARD
reference allele, geNomad plasmid call, Kraken2 contig genus against the reference allele's genus. Where version 3
used rule 2 (CARD makes no main call) the identity comes from blastp of the contig's predicted proteins against the
CARD protein homolog models of that gene unit, so every row carries the same quantity. Details in
acquired_v3_calls.py. The version 3 tables are not changed.
"""

ACQ_V3_CALL_UNITS = ["oqxb", "mphb", "cfx", "fosa5", "tetm", "cats", "mrma"]


rule acquired_v3_calls_table:
    """acquired_v3_selected_calls.tsv (acquired_v3_calls.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules acquired_v3_calls_table` builds from the existing tables.
        curation="config/megares_curation.tsv",
        aliases="config/card_aliases.tsv",
        stage3c=[f"{RESULTS}/stage3c_assembly{s}/hits_card_internal.tsv" for s in MC_SETS.values()],
        labels=f"{CD}/contig_domain_labels.tsv.gz",
        hits=f"{RESULTS}/resistome_curated/hits.tsv",
        bin_function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        run_bins=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        card_json=as_db("card/card.json"),
        animal_genes=f"{T1F1_DIR}/acquired_v3_animal_genes.tsv",
        script=f"{workflow.basedir}/scripts/acquired_v3_calls.py",
        helpers=[f"{workflow.basedir}/scripts/contig_domain_common.py",
                 f"{workflow.basedir}/scripts/card_call_common.py"],
    output:
        calls=f"{T1F1_DIR}/acquired_v3_selected_calls.tsv",
    params:
        units=",".join(ACQ_V3_CALL_UNITS),
    log:
        f"{LOGS}/manuscript/acquired_v3_calls.log",
    benchmark:
        f"{LOGS}/manuscript/acquired_v3_calls.benchmark.tsv"
    conda:
        "../../envs/blast.yaml"
    shell:
        "(set -e; blastp -version; python -I {input.script} {RESULTS} {input.curation} {input.aliases} "
        "{input.bin_function} {input.card_json} {input.animal_genes} {output.calls} --units {params.units}) "
        "> {log} 2>&1"


rule acquired_v3_calls:
    input:
        rules.acquired_v3_calls_table.output,
