"""Table 3 of the manuscript, target `table3`.

Taxonomy of the 509 bacterial analysis bins by host group, built from supplement/S4_bins.tsv with the RED value from
supplement/S3c_bin_gtdb.tsv (no other input). Written next to the Table 1 outputs.
"""


rule table3:
    """table3_bin_taxonomy.tsv from S4 and S3c."""
    input:
        s4=f"{workflow.basedir}/../supplement/S4_bins.tsv",
        s3c=f"{workflow.basedir}/../supplement/S3c_bin_gtdb.tsv",
        script=f"{workflow.basedir}/scripts/make_table3.py",
    output:
        table=f"{T1F1_DIR}/table3_bin_taxonomy.tsv",
    log:
        f"{LOGS}/manuscript/table3.log",
    benchmark:
        f"{LOGS}/manuscript/table3.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} {input.s4} {input.s3c} {output.table} > {log} 2>&1"
