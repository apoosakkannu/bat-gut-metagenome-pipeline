"""CSC route: host read removal before MEGAHIT (second paper, Anbu 2026-12-03).

The fastp-cleaned pairs of each sample are mapped with bowtie2 (CSC module, through scripts/csc/bin/modtool) to ONE
combined index: the sample's bat nuclear genome, the bat mitochondrial genome(s), human GCF_009914755.1 and human
NC_012920.1 (docs/csc/host_genomes.tsv, built by scripts/csc/build_host_index.sh). Pairs where neither read aligns
are kept; MEGAHIT, the read mapping for the binners and everything after them use only those host-free pairs.
Pattern of Stage 2 of the first manuscript (sample_path.smk host_removal / host_stats / host_free_reads): end-to-end
--sensitive, global seed, primary alignments, flags 4+8 for host-free pairs, MAPQ 10 as the second count. Unlike Stage
2, the SAM stream is counted and converted on the fly (no BAM on disk), and the host genomes are not masked.

How it fits without changing workflow files: fastp writes to <work>/cleaned/ (rule public_bats_fastp_csc), this rule
writes the host-free pairs to <work>/trimmed/, the path MEGAHIT and public_bats_map read; `ruleorder` picks these
rules over public_bats_fastp. The Kraken2 contig labels and the exclusion of host contigs stay as they are.
"""


def csc_host_prefix(wc):
    return f"{CSC_HOST['index_root']}/{CSC_HOST['samples'][wc.run]['index']}/index"


use rule fastp as public_bats_fastp_csc with:
    input:
        r1=pb_reads("raw", 1),
        r2=pb_reads("raw", 2),
    output:
        r1=temp(pb_reads("cleaned", 1)),
        r2=temp(pb_reads("cleaned", 2)),
        json=f"{PBS}/fastp.json",
        html=f"{PBS}/fastp.html",
    wildcard_constraints:
        run=PB_RUN,
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.fastp.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.fastp.tsv"
    threads: PB["threads"]


rule csc_host_removal:
    """bowtie2 to the combined bat + human index; count reads per reference group; keep the pairs aligning nowhere."""
    input:
        r1=pb_reads("cleaned", 1),
        r2=pb_reads("cleaned", 2),
        index=lambda wc: ancient(f"{CSC_HOST['index_root']}/{CSC_HOST['samples'][wc.run]['index']}/.done"),
    output:
        r1=temp(pb_reads("trimmed", 1)),
        r2=temp(pb_reads("trimmed", 2)),
        counts=f"{PBS}/host_removal_counts.tsv",
        bowtie2=f"{PBS}/host_removal.bowtie2.log",
    wildcard_constraints:
        run=PB_RUN,
    params:
        prefix=csc_host_prefix,
        preset=CSC_HOST.get("preset", "--sensitive"),
        min_mapq=CSC_HOST.get("min_mapq", 10),
        seed=config["seeds"]["global"],
        awk=workflow.source_path("../host_counts.awk"),
    log:
        f"{LOGS}/{PB_NAME}/{{run}}.host_removal.log",
    benchmark:
        f"{BENCH}/{PB_NAME}/{{run}}.host_removal.tsv"
    threads: PB["threads"]
    resources:
        mem_mb=CSC_HOST.get("mem_mb", 16000),
    shell:
        "(set -euo pipefail; mkdir -p $(dirname {output.r1}); "
        "bowtie2 {params.preset} --seed {params.seed} -p {threads} -x {params.prefix} -1 {input.r1} -2 {input.r2} "
        "2> {output.bowtie2} "
        "| awk -v out={output.counts}.part -v q={params.min_mapq} -f {params.awk} "
        "| samtools fastq -@ 4 -f 12 -F 0x900 -c 6 -1 {output.r1}.tmp.gz -2 {output.r2}.tmp.gz -0 /dev/null -s /dev/null -; "
        "mv {output.r1}.tmp.gz {output.r1}; mv {output.r2}.tmp.gz {output.r2}; "
        "mv {output.counts}.part {output.counts}) > {log} 2>&1"


ruleorder: csc_host_removal > public_bats_fastp_csc > public_bats_fastp
