"""Pantoea ananatis read mapping (target `pananatis_mapping`): one sample's host-free reads against the
Pantoea ananatis PA13 reference, as breadth and depth over the whole genome and over every annotated gene.

The plant taxa contig screen put 25 contigs of the Nathusius' bat sample 13_1 at 97-99.8% ANIb to
GCF_000233595.1 (docs/pananatis_contigs.tsv). Contigs are an assembly product, so they say nothing about how
much of that genome the sample actually holds. This stage asks the reads directly: bowtie2 against the single
reference, then breadth (fraction of reference positions covered at or above `min_depth`) and mean depth per
replicon, per annotated gene, and per named gene cluster.

The clusters come from `pananatis_mapping.clusters` in config/config.yaml, and a cluster carries its own
`status`. Two of the four this stage was asked about are not in this reference at all:

* `hrp_hrc_t3ss` - PA13 has no hrp/hrc type III secretion cluster. The GFF does carry `hrpA` and `hrpB`, but
  they are ATP-dependent RNA helicases (PAGR_RS10755, PAGR_RS17580), a name collision, not the T3SS genes;
  they are listed as `decoy_locus_tags` so the absence stays checkable.
* `alt` - no allicin-tolerance genes are annotated under any name.

Neither is given a coverage row; `pananatis_cluster_coverage.tsv` records them as `not_annotated_in_reference`
so the question is answered in the table rather than only in prose.

The pantaphos/HiVir question is reported as what the reference actually annotates: two pepM-containing
phosphonate biosynthesis clusters, both under generic RefSeq product names. `phosphonate_hivir_like` is the
7-gene block at 4,149,395-4,157,170 (pepM/`aepX`, `aepY` phosphonopyruvate decarboxylase, AfsA-hotdog, acyl
carrier protein, asparagine synthase, MFS transporter, NAD(P)H oxidoreductase), which is HiVir-like in
composition but not the canonical 11-gene hvrA-hvrK cluster, and sits between integrases and a Y-family
polymerase. `phosphonate_second` is an 11-gene pepM block at 833,775-844,079. Calling either one HiVir would
need gene-by-gene comparison against the published cluster, which this stage does not do.

Rule `pananatis_identity_coverage` (run on its own, not part of the target) repeats genome breadth and depth for
one run from only the primary MAPQ >= 10 reads at or above `identity_coverage.min_identity`, with
scripts/identity_filtered_coverage.py, into docs/pananatis_identity_coverage.tsv.

Settings: `pananatis_mapping:` in config/config.yaml. Reference files are the pinned `erwiniaceae_references`
entry in config/databases.yaml, verified by sha256 on download.
"""

import csv
import json

import yaml

PAM = config["pananatis_mapping"]
PAMW = PAM["work_dir"].rstrip("/")
PAMR = f"{RESULTS}/pananatis_mapping"
PAM_SCRIPT = f"{workflow.basedir}/scripts/pananatis_mapping.py"
PAM_REFDIR = f"{PAMW}/ref"

with open(DATABASES_FILE) as _handle:
    _PAM_REFS = yaml.safe_load(_handle)["erwiniaceae_references"]

if PAM["reference"] not in _PAM_REFS:
    raise WorkflowError(
        f"pananatis_mapping.reference {PAM['reference']!r} not in {DATABASES_FILE}"
    )
PAM_REF = _PAM_REFS[PAM["reference"]]

PAM_RUNS = [r["run"] for r in PAM["runs"]]
_dupes = sorted({r for r in PAM_RUNS if PAM_RUNS.count(r) > 1})
if _dupes:
    raise WorkflowError(f"pananatis_mapping.runs repeats {_dupes}")

for _c in PAM["clusters"]:
    if _c["status"] not in ("annotated", "not_annotated_in_reference"):
        raise WorkflowError(
            f"pananatis_mapping.clusters[{_c['name']}].status is {_c['status']!r}"
        )
    if _c["status"] == "annotated" and not _c.get("locus_tags"):
        raise WorkflowError(
            f"pananatis_mapping cluster {_c['name']!r} is annotated but lists no locus_tags"
        )

PAM_SETTINGS = json.dumps(
    {
        "reference": PAM["reference"],
        "accession": PAM_REF["accession"],
        "organism": PAM_REF["organism"],
        "runs": PAM["runs"],
        "min_depth": PAM["min_depth"],
        "mapq": PAM["mapq"],
        "clusters": PAM["clusters"],
    },
    separators=(",", ":"),
)


wildcard_constraints:
    pam_run="|".join(PAM_RUNS),
    pam_kind="genomic|gff",


def pam_hostfree(wildcards):
    """The host-free read pair of one run, from the first configured directory that holds it."""
    for d in PAM["hostfree_dirs"]:
        p = f"{d.rstrip('/')}/{wildcards.pam_run}"
        mates = [f"{p}/{wildcards.pam_run}_hostfree_{m}.fastq.gz" for m in (1, 2)]
        if all(os.path.exists(m) for m in mates):
            return mates
    raise WorkflowError(
        f"no host-free reads for {wildcards.pam_run} in pananatis_mapping.hostfree_dirs"
    )


rule pananatis_mapping_reference:
    """One pinned RefSeq file of the reference, verified against its recorded sha256 and size."""
    output:
        path=f"{PAM_REFDIR}/{PAM['reference']}.{{pam_kind}}.gz",
    params:
        url=lambda w: f"{PAM_REF['base_url']}_{PAM_REF[w.pam_kind]['suffix']}",
        sha256=lambda w: PAM_REF[w.pam_kind]["sha256"],
        nbytes=lambda w: PAM_REF[w.pam_kind]["bytes"],
    log:
        f"{LOGS}/pananatis_mapping/fetch.{{pam_kind}}.log",
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        mkdir -p $(dirname {output.path})
        curl -fsSL --retry 3 -o {output.path} "{params.url}"
        got=$(sha256sum {output.path} | cut -d' ' -f1)
        if [ "$got" != "{params.sha256}" ]; then
            echo "sha256 mismatch for {wildcards.pam_kind}: $got" >&2
            exit 1
        fi
        size=$(stat -c %s {output.path})
        if [ "$size" != "{params.nbytes}" ]; then
            echo "size mismatch for {wildcards.pam_kind}: $size" >&2
            exit 1
        fi
        echo "ok {wildcards.pam_kind} $size bytes"
        """


rule pananatis_mapping_index:
    """The reference unpacked, faidx'd and bowtie2-indexed. One genome, so one index."""
    input:
        gz=f"{PAM_REFDIR}/{PAM['reference']}.genomic.gz",
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
    output:
        fasta=f"{PAM_REFDIR}/{PAM['reference']}.fna",
        fai=f"{PAM_REFDIR}/{PAM['reference']}.fna.fai",
        done=touch(f"{PAMW}/idx/{PAM['reference']}.done"),
    params:
        prefix=f"{PAMW}/idx/{PAM['reference']}",
    threads: PAM["threads"]
    log:
        f"{LOGS}/pananatis_mapping/index.log",
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {params.prefix}); zcat {input.gz} > {output.fasta}; "
        "$(cat {input.samtools})/bin/samtools faidx {output.fasta}; "
        "nice -n {PAM[nice]} bowtie2-build --threads {threads} {output.fasta} {params.prefix}) > {log} 2>&1"


rule pananatis_mapping_map:
    """One run's host-free reads against the reference; primary mapped alignments, sorted and indexed."""
    input:
        reads=pam_hostfree,
        index=rules.pananatis_mapping_index.output.done,
        samtools=ancient(f"{RESULTS}/conda_envs/samtools.path"),
    output:
        bam=f"{PAMW}/bam/{{pam_run}}.bam",
        bai=f"{PAMW}/bam/{{pam_run}}.bam.bai",
        flagstat=f"{PAMW}/bam/{{pam_run}}.flagstat.txt",
    params:
        prefix=f"{PAMW}/idx/{PAM['reference']}",
        tmp=f"{PAMW}/tmp/{{pam_run}}",
        args=PAM["bowtie2_args"],
    threads: PAM["threads"]
    log:
        f"{LOGS}/pananatis_mapping/bt2.{{pam_run}}.log",
    benchmark:
        f"{BENCH}/pananatis_mapping/bt2.{{pam_run}}.tsv"
    conda:
        "../../envs/bowtie2.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {params.tmp}) $(dirname {output.bam}); "
        "nice -n {PAM[nice]} bowtie2 {params.args} -p {threads} -x {params.prefix} "
        "-1 {input.reads[0]} -2 {input.reads[1]} --no-unal 2> {log} "
        "| nice -n {PAM[nice]} $(cat {input.samtools})/bin/samtools view -b -F 0x900 - "
        "| nice -n {PAM[nice]} $(cat {input.samtools})/bin/samtools sort -m 1G -T {params.tmp} -o {output.bam} -; "
        "$(cat {input.samtools})/bin/samtools index {output.bam}; "
        "$(cat {input.samtools})/bin/samtools flagstat {output.bam} > {output.flagstat})"


rule pananatis_mapping_depth:
    """Per-position depth of one run over the whole reference, at the configured MAPQ."""
    input:
        bam=rules.pananatis_mapping_map.output.bam,
        fai=rules.pananatis_mapping_index.output.fai,
    output:
        depth=f"{PAMW}/depth/{{pam_run}}.depth.tsv.gz",
    params:
        mapq=PAM["mapq"],
    log:
        f"{LOGS}/pananatis_mapping/depth.{{pam_run}}.log",
    conda:
        "../../envs/samtools.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {output.depth}); "
        "nice -n {PAM[nice]} samtools depth -a -q 0 -Q {params.mapq} {input.bam} "
        "| gzip -c > {output.depth}) 2> {log}"


rule pananatis_mapping_table:
    """Genome, gene and cluster coverage tables, copied to docs/."""
    input:
        depth=expand(f"{PAMW}/depth/{{pam_run}}.depth.tsv.gz", pam_run=PAM_RUNS),
        flagstat=expand(f"{PAMW}/bam/{{pam_run}}.flagstat.txt", pam_run=PAM_RUNS),
        fai=rules.pananatis_mapping_index.output.fai,
        gff=f"{PAM_REFDIR}/{PAM['reference']}.gff.gz",
        script=PAM_SCRIPT,
    output:
        genome=f"{PAMR}/pananatis_genome_coverage.tsv",
        genes=f"{PAMR}/pananatis_gene_coverage.tsv",
        clusters=f"{PAMR}/pananatis_cluster_coverage.tsv",
        docs_genome=f"{workflow.basedir}/../docs/pananatis_genome_coverage.tsv",
        docs_genes=f"{workflow.basedir}/../docs/pananatis_gene_coverage.tsv",
        docs_clusters=f"{workflow.basedir}/../docs/pananatis_cluster_coverage.tsv",
    params:
        settings=PAM_SETTINGS,
        depth_dir=f"{PAMW}/depth",
        bam_dir=f"{PAMW}/bam",
    log:
        f"{LOGS}/pananatis_mapping/table.log",
    shell:
        "(set -e; python -I {input.script} table {input.gff} {input.fai} {params.depth_dir} {params.bam_dir} "
        "'{params.settings}' {output.genome} {output.genes} {output.clusters}; "
        "cp {output.genome} {output.docs_genome}; cp {output.genes} {output.docs_genes}; "
        "cp {output.clusters} {output.docs_clusters}) > {log} 2>&1"


rule pananatis_mapping:
    input:
        rules.pananatis_mapping_table.output,


if PAM["identity_coverage"]["run"] not in PAM_RUNS:
    raise WorkflowError(
        f"pananatis_mapping.identity_coverage.run {PAM['identity_coverage']['run']!r} "
        "is not in pananatis_mapping.runs"
    )


rule pananatis_identity_coverage:
    """Breadth and mean depth of one run's BAM from only the reads at or above the identity cut-off."""
    input:
        bam=f"{PAMW}/bam/{PAM['identity_coverage']['run']}.bam",
        bai=f"{PAMW}/bam/{PAM['identity_coverage']['run']}.bam.bai",
        script=f"{workflow.basedir}/scripts/identity_filtered_coverage.py",
    output:
        table=f"{PAMR}/pananatis_identity_coverage.tsv",
        docs=f"{workflow.basedir}/../docs/pananatis_identity_coverage.tsv",
    params:
        min_identity=PAM["identity_coverage"]["min_identity"],
    log:
        f"{LOGS}/pananatis_mapping/identity_coverage.log",
    conda:
        "../../envs/pysam.yaml"
    shell:
        "(set -e; mkdir -p $(dirname {output.table}); "
        "nice -n {PAM[nice]} python -I {input.script} {input.bam} {params.min_identity} > {output.table}; "
        "cp {output.table} {output.docs}) 2> {log}"
