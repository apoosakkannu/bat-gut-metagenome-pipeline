"""Table 7b of the manuscript, target `table7b`.

The Pantoea ananatis result of bat 13_1 in five rows: the 13_1 contigs that match the P. ananatis reference
(GCF_000233595.1, PA13) at ANIb >= 95 % with their depth range, the read mapping to that reference (breadth and
mean depth, all reads and reads at >= 97 % identity), and the coverage of the two phosphonate clusters.
Read off the docs tables of `pananatis_contigs`, `pananatis_mapping` and `pananatis_identity_coverage` only; nothing
is re-mapped or re-called. Written next to the Table 1 outputs.

The inputs are taken as `ancient()`, the way Table 5 takes its origin table: they are the published results, and
building Table 7b must not pull the read mapping and the eggNOG run back into the DAG. Rebuild them with their own
targets when the results themselves change.
"""

# ANIb floor for a contig to count as P. ananatis (aligned fraction is reported, not filtered on).
T7B_MIN_ANI = 95
T7B_RUN = config["pananatis_mapping"]["identity_coverage"]["run"]
T7B_CLUSTERS = ",".join(c["name"] for c in config["pananatis_mapping"]["clusters"]
                        if c["name"].startswith("phosphonate"))


rule table7b:
    """table7b_pananatis_13_1.tsv (make_table7b.py)."""
    input:
        contigs=ancient(PAN_DOCS),
        genome=ancient(rules.pananatis_mapping_table.output.docs_genome),
        identity=ancient(rules.pananatis_identity_coverage.output.docs),
        clusters=ancient(rules.pananatis_mapping_table.output.docs_clusters),
        script=f"{workflow.basedir}/scripts/make_table7b.py",
    output:
        table=f"{T1F1_DIR}/table7b_pananatis_13_1.tsv",
    params:
        run=T7B_RUN,
        min_ani=T7B_MIN_ANI,
        clusters=T7B_CLUSTERS,
        min_identity=config["pananatis_mapping"]["identity_coverage"]["min_identity"],
        mapq=config["pananatis_mapping"]["mapq"],
    log:
        f"{LOGS}/manuscript/table7b.log",
    benchmark:
        f"{LOGS}/manuscript/table7b.benchmark.tsv"
    shell:
        "python -I {input.script} {input.contigs} {input.genome} {input.identity} {input.clusters} "
        "{params.run} {params.min_ani} {params.clusters} {params.min_identity} {params.mapq} {output.table} "
        "> {log} 2>&1"
