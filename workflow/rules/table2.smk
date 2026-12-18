"""Table 2 of the manuscript, target `table2`.

Domain composition of the assemblies by host group, built from supplement/S3b_contig_domain.tsv only (no other input).
The two extraction blanks get their own small table. The script takes an output directory, so both files land next to
the Table 1 outputs.
"""


rule table2:
    """table2_domain_composition.tsv and table2_blanks.tsv from S3b."""
    input:
        s3b=f"{workflow.basedir}/../supplement/S3b_contig_domain.tsv",
        script=f"{workflow.basedir}/scripts/make_table2.py",
    output:
        table=f"{T1F1_DIR}/table2_domain_composition.tsv",
        blanks=f"{T1F1_DIR}/table2_blanks.tsv",
    params:
        outdir=T1F1_DIR,
    log:
        f"{LOGS}/manuscript/table2.log",
    benchmark:
        f"{LOGS}/manuscript/table2.benchmark.tsv"
    conda:
        "../../envs/treeplot.yaml"
    shell:
        "python -I {input.script} {input.s3b} {params.outdir} > {log} 2>&1"
