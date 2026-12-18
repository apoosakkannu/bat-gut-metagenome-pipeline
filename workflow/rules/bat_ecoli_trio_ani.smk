"""The three bat Escherichia coli bins against each other and against the panel, target `bat_ecoli_trio_ani`.

`workflow/scripts/bat_ecoli_trio_ani.py` has been committed and its tables are in
`docs/bat_ecoli_trio_ani/`, but it was never wired into Snakemake, so those tables are written by no rule.
This file wires it, without changing the script or its tables.

Everything the script reads is an existing result, declared here by path, so no producer is pulled into this
DAG and nothing upstream is rebuilt:

  results/escherichia_pathotype/ani.tsv, serotype.tsv, work/serotype_hits.tsv   the panel comparison
  results/escherichia_check/escherichia_check.tsv                              bin sizes and contigs
  results/funcgen/eggnog/eggnog.annotations.tsv, runs/<run>/genes.tsv          the flagellar genes
  metadata/prjna1204523_biosample_metadata.tsv                                 host and sample names

The script takes the `skani` binary and an output directory. skani comes from `envs/skani.yaml`, the same
environment the other ANI steps use, so no binary path is written into the settings.
"""

BETA_RUNS = ["SRR31861040", "SRR31861042", "SRR31861043"]
BETA_OUT = f"{RESULTS}/bat_ecoli_trio_ani"
BETA_DOCS = f"{workflow.basedir}/../docs/bat_ecoli_trio_ani"
BETA_SCRIPT = f"{workflow.basedir}/scripts/bat_ecoli_trio_ani.py"
BETA_TABLES = ["bin_assemblies.tsv", "bin_vs_bin_ani.tsv", "bin_vs_bin_ani_matrix.tsv",
               "bin_vs_reference_ani.tsv", "flagellar_genes.tsv", "flic_contig_neighbourhood.tsv",
               "flic_h7_pairwise.tsv", "serotype.tsv", "skani_bin_vs_bin.tsv"]


rule bat_ecoli_trio_ani_tables:
    """The trio's ANI, serotype and flagellar tables."""
    input:
        ani=f"{RESULTS}/escherichia_pathotype/ani.tsv",
        serotype=f"{RESULTS}/escherichia_pathotype/serotype.tsv",
        serotype_hits=f"{RESULTS}/escherichia_pathotype/work/serotype_hits.tsv",
        check=f"{RESULTS}/escherichia_check/escherichia_check.tsv",
        eggnog=f"{RESULTS}/funcgen/eggnog/eggnog.annotations.tsv",
        genes=expand(f"{RESULTS}/funcgen/runs/{{run}}/genes.tsv", run=BETA_RUNS),
        meta="metadata/prjna1204523_biosample_metadata.tsv",
        script=BETA_SCRIPT,
    output:
        tables=expand(f"{BETA_OUT}/{{table}}", table=BETA_TABLES),
        fasta=f"{BETA_OUT}/flic_h7.fna",
    params:
        out=BETA_OUT,
        nice="nice -n 19 ionice -c 3",
    log:
        f"{LOGS}/bat_ecoli_trio_ani/tables.log",
    benchmark:
        f"{BENCH}/bat_ecoli_trio_ani/tables.tsv"
    threads: 1
    conda:
        "../../envs/skani.yaml"
    shell:
        "(set -e; mkdir -p {params.out}; {params.nice} python -I {input.script} "
        "$(command -v skani) {params.out}) > {log} 2>&1"


rule bat_ecoli_trio_ani_docs:
    """The committed copy: results/ is git-ignored, docs/ is not."""
    input:
        tables=rules.bat_ecoli_trio_ani_tables.output.tables,
        fasta=rules.bat_ecoli_trio_ani_tables.output.fasta,
    output:
        tables=expand(f"{BETA_DOCS}/{{table}}", table=BETA_TABLES),
        fasta=f"{BETA_DOCS}/flic_h7.fna",
    params:
        docs=BETA_DOCS,
    log:
        f"{LOGS}/bat_ecoli_trio_ani/docs.log",
    shell:
        "(set -e; mkdir -p {params.docs}; cp {input.tables} {input.fasta} {params.docs}/) > {log} 2>&1"


rule bat_ecoli_trio_ani:
    """Target: the trio comparison, committed copy included."""
    input:
        rules.bat_ecoli_trio_ani_docs.output,
