"""Reductive (anaerobic) uric acid degradation gene cluster on the assembled contigs, target `uric_acid_cluster`.

The gut-bacterial cluster that reduces uric acid instead of oxidising it: the Escherichia coli K-12 MG1655
b2869-b2888 locus (UacR, YgeW, YgeX, YgeY, HyuA, YqeA, YqeB, YqeC, MocA, YgfK, SsnA, YgfM, XdhD, YgfS, UacF,
UacT) and the Clostridioides difficile 630 purine island CD630_20690-CD630_20920 with its second XdhD module
CD630_20990-CD630_21010. The 40 reference proteins are downloaded from UniProt by accession and grouped into
17 families in `uric_acid_cluster:` in config/config.yaml; each sequence is pinned by sha256 there.

Three steps:

  uric_acid_cluster_reference  fetch the reference proteins (UniProt REST, standard library only);
  uric_acid_cluster_search     DIAMOND blastp of the predicted proteins on the kept contigs against them;
  uric_acid_cluster_tables     family call per gene, cluster call per contig, and the four tables.

Contigs and proteins are the same set the other contig tables use and nothing is re-annotated: the MEGAHIT
contigs of the 60 binned animals (`BIN_RUNS`) of at least `min_contig_bp` kept by the bacteria-only filter
(results/contig_domain labels `bacteria` and `unclassified`), and the Stage 3c pyrodigal meta-mode calls on
them. The pyrodigal coordinates are read from the FASTA headers, because the eggNOG gene table of
`contig_function_annotation` does not carry them and the cluster call is a distance on the contig.

A cluster is `min_genes` genes with an accepted reference hit inside a window of `window_bp` on one contig
(overlapping windows merged), carrying at least one family outside `xdh_families`: xanthine dehydrogenase
subunits on their own are not counted as a cluster.

Outputs in results/uric_acid_cluster: clusters.tsv (one row per cluster), clusters_per_mb_by_animal.tsv,
cluster_by_bin.tsv (the Stage 3m analysis bins, high + medium quality) and top_genera_by_host_group.tsv.
README: docs/uric_acid_cluster/README.md, copied beside the tables.
Run: `uric_acid_cluster --allowed-rules uric_acid_cluster,uric_acid_cluster_reference,uric_acid_cluster_search,uric_acid_cluster_tables --nolock`.
"""

UAC = config["uric_acid_cluster"]
UACW = f"{RESULTS}/uric_acid_cluster"
UAC_README = f"{workflow.basedir}/../docs/uric_acid_cluster/README.md"
UAC_SETTINGS = json.dumps(
    {
        "runs": BIN_RUNS,
        "min_contig_bp": UAC["min_contig_bp"],
        "domains": UAC["domains"],
        "bacteria_domain": UAC["bacteria_domain"],
        "max_evalue": UAC["max_evalue"],
        "min_identity": UAC["min_identity"],
        "min_query_cover": UAC["min_query_cover"],
        "min_subject_cover": UAC["min_subject_cover"],
        "min_genes": UAC["min_genes"],
        "window_bp": UAC["window_bp"],
        "xdh_families": UAC["xdh_families"],
        "top_genera": UAC["top_genera"],
        "unclassified_genus": UAC["unclassified_genus"],
        "families": UAC["families"],
    },
    separators=(",", ":"),
)


rule uric_acid_cluster_reference:
    """The 40 UniProt reference proteins of the cluster (uric_acid_cluster_reference.py)."""
    input:
        script=f"{workflow.basedir}/scripts/uric_acid_cluster_reference.py",
    output:
        faa=f"{UACW}/reference/cluster_proteins.faa",
        table=f"{UACW}/reference/reference_proteins.tsv",
    params:
        # A lambda, because `uniprot_url` contains `{accession}` and Snakemake would read it as a wildcard.
        settings=lambda wildcards: json.dumps(
            {"uniprot_url": UAC["uniprot_url"], "sha256": UAC["sha256"], "families": UAC["families"]},
            separators=(",", ":"),
        ),
    log:
        f"{LOGS}/uric_acid_cluster/reference.log",
    benchmark:
        f"{BENCH}/uric_acid_cluster/reference.tsv"
    resources:
        download_slots=1,
    conda:
        "../../envs/refpy.yaml"
    shell:
        "python -I {input.script} '{params.settings}' {output.faa} {output.table} > {log} 2>&1"


rule uric_acid_cluster_search:
    """Kept-contig proteins with their coordinates, and DIAMOND blastp against the reference proteins."""
    input:
        # Paths, not rules.<rule>.output, so the rule builds from the existing assembly and contig labels.
        labels=UAC["labels"],
        contigs=expand(f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa", run=BIN_RUNS),
        faa=expand(f"{ASM}/{{run}}/genes/{{run}}.faa", run=BIN_RUNS),
        reference=rules.uric_acid_cluster_reference.output.faa,
        script=f"{workflow.basedir}/scripts/uric_acid_cluster.py",
    output:
        genes=f"{UACW}/contig_genes.tsv.gz",
        hits=f"{UACW}/hits.tsv.gz",
    params:
        settings=UAC_SETTINGS,
        asm=ASM,
        work=f"{UACW}/work",
        block_size=UAC["diamond_block_size"],
        # DIAMOND is asked for a looser set than the rule keeps, so the acceptance thresholds live in one place
        # (the tables step) and the rejected hits stay visible in hits.tsv.gz.
        evalue=1e-5,
        identity=25,
    log:
        f"{LOGS}/uric_acid_cluster/search.log",
    benchmark:
        f"{BENCH}/uric_acid_cluster/search.tsv"
    threads: UAC["diamond_threads"]
    conda:
        "../../envs/diamond.yaml"
    shell:
        "(set -e; rm -rf {params.work}; mkdir -p {params.work}; "
        "python -I {input.script} select '{params.settings}' {input.labels} {params.asm} "
        "{params.work}/contigs.faa {output.genes}; "
        "diamond makedb --in {input.reference} --db {params.work}/reference.dmnd --threads {threads}; "
        "diamond blastp --query {params.work}/contigs.faa --db {params.work}/reference.dmnd "
        "--out {params.work}/hits.tsv --outfmt 6 qseqid sseqid pident length qlen slen qcovhsp scovhsp "
        "evalue bitscore --evalue {params.evalue} --id {params.identity} --max-target-seqs 5 "
        "--threads {threads} --block-size {params.block_size} --tmpdir {params.work}; "
        "(printf 'qseqid\\tsseqid\\tpident\\tlength\\tqlen\\tslen\\tqcovhsp\\tscovhsp\\tevalue\\tbitscore\\n'; "
        "cat {params.work}/hits.tsv) | gzip -c > {output.hits}; "
        "rm -rf {params.work}) > {log} 2>&1"


rule uric_acid_cluster_tables:
    """Clusters, per-animal rates, per-bin carriage and the top genera (uric_acid_cluster.py tables)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        genes=rules.uric_acid_cluster_search.output.genes,
        hits=rules.uric_acid_cluster_search.output.hits,
        summary=UAC["summary"],
        run_tables=expand(f"{BINA}/runs/{{run}}/bins.tsv", run=BIN_RUNS),
        bin_function=UAC["bin_function_table"],
        script=f"{workflow.basedir}/scripts/uric_acid_cluster.py",
        readme=UAC_README,
    output:
        clusters=f"{UACW}/clusters.tsv",
        animal=f"{UACW}/clusters_per_mb_by_animal.tsv",
        bins=f"{UACW}/cluster_by_bin.tsv",
        genera=f"{UACW}/top_genera_by_host_group.tsv",
        readme=f"{UACW}/README.md",
    params:
        settings=UAC_SETTINGS,
        bina_runs=f"{BINA}/runs",
    log:
        f"{LOGS}/uric_acid_cluster/tables.log",
    benchmark:
        f"{BENCH}/uric_acid_cluster/tables.tsv"
    shell:
        "(set -e; python -I {input.script} tables '{params.settings}' {input.s1} {input.genes} {input.summary} "
        "{input.hits} {params.bina_runs} {input.bin_function} {output.clusters} {output.animal} "
        "{output.bins} {output.genera}; cp {input.readme} {output.readme}) > {log} 2>&1"


rule uric_acid_cluster:
    """Target: the four tables and the reference record."""
    input:
        rules.uric_acid_cluster_tables.output,
        rules.uric_acid_cluster_reference.output.table,
