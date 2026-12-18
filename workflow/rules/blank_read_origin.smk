"""Origin of the extraction blank reads in the 60 animal assemblies, target `blank_read_origin`.

The host-free reads of both blanks (each mate a read) are aligned with minimap2 (short-read preset) to the contigs
>= 1.5 kb of every binned animal, one animal at a time, so a read is counted for every animal it matches. A read
matches an animal when one of its alignments has >= `min_identity` identity (matching bases / alignment columns) over
>= `min_query_cover` of the read. Each blank read pair gets the Kraken2 call of the Stage 3d reads profile (same
index, main confidence); the pair is a blank-genus pair when that call lies in one of the `blank_genera` of
blank_audit_parts. Per blank x animal (and over all 60 animals): reads matched and their share of the blank's reads,
overall and for the blank-genus reads, plus the same per blank genus.
Definitions in workflow/scripts/blank_read_origin.py. Settings are fixed here (no config block).
Run: `--allowed-rules blank_read_origin_reads blank_read_origin_kraken2 blank_read_origin_map blank_read_origin --nolock`.
"""

BRO_SETTINGS = {
    "min_contig_bp": 1500,
    "min_identity": 0.99,
    "min_query_cover": 0.90,
    "blank_genera": BAP_SETTINGS["blank_genera"],
    "kraken2_confidence": RP_CONF["main"],
}
BRO = f"{RESULTS}/blank_read_origin"
BRO_BLANKS = [r["run_accession"] for r in SAMPLES if r["group"] == "control"]
BRO_SCRIPT = f"{workflow.basedir}/scripts/blank_read_origin.py"


def bro_reads(run):
    d = rp_local_dir(run)
    if d is None:
        raise ValueError(f"no local host-free reads for blank {run} in reads_profile.hostfree_dirs")
    return [f"{d}/{run}_hostfree_{m}.fastq.gz" for m in (1, 2)]


rule blank_read_origin_reads:
    """Both blanks' host-free reads as one FASTA, every mate its own read `<run>:<pair>:<mate>`."""
    input:
        reads=[f for run in BRO_BLANKS for f in bro_reads(run)],
        script=BRO_SCRIPT,
    output:
        fasta=f"{BRO}/blank_reads.fa.gz",
        counts=f"{BRO}/blank_reads.tsv",
    params:
        runs=" ".join(BRO_BLANKS),
    log:
        f"{LOGS}/blank_read_origin/reads.log",
    shell:
        "python -I {input.script} reads '{params.runs}' {output.fasta} {output.counts} {input.reads} > {log} 2>&1"


rule blank_read_origin_kraken2:
    """Per-pair Kraken2 call of one blank (Stage 3d index and main confidence), with its report for the lineages.
    `--output -` would suppress the per-pair calls, hence /dev/stdout."""
    input:
        reads=lambda wc: bro_reads(wc.run),
    output:
        calls=f"{BRO}/kraken2/{{run}}.calls.tsv.gz",
        report=f"{BRO}/kraken2/{{run}}.report",
    wildcard_constraints:
        run="|".join(BRO_BLANKS),
    params:
        db=RP["kraken2_db"],
        confidence=BRO_SETTINGS["kraken2_confidence"],
        mmap="--memory-mapping" if RP["memory_mapping"] else "",
    log:
        f"{LOGS}/blank_read_origin/{{run}}.kraken2.log",
    benchmark:
        f"{BENCH}/blank_read_origin/{{run}}.kraken2.tsv"
    threads: RP["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "(set -o pipefail; kraken2 --db {params.db} --threads {threads} --confidence {params.confidence} --paired "
        "--gzip-compressed {params.mmap} --report {output.report} --output /dev/stdout {input.reads} "
        "| cut -f 1-3 | gzip -c > {output.calls}) 2> {log}"


rule blank_read_origin_map:
    """Blank reads matching one animal's contigs >= min_contig_bp at the identity and read-cover thresholds."""
    input:
        reads=rules.blank_read_origin_reads.output.fasta,
        contigs=f"{ASM}/{{run}}/megahit/asm/{{run}}.contigs.fa",
        script=BRO_SCRIPT,
    output:
        hits=f"{BRO}/hits/{{run}}.tsv.gz",
    wildcard_constraints:
        run="|".join(BIN_RUNS),
    params:
        settings=json.dumps({k: BRO_SETTINGS[k] for k in ("min_contig_bp", "min_identity", "min_query_cover")},
                            separators=(",", ":")),
        ref=f"{BRO}/work/{{run}}.contigs.fa",
    log:
        f"{LOGS}/blank_read_origin/{{run}}.map.log",
    benchmark:
        f"{BENCH}/blank_read_origin/{{run}}.map.tsv"
    threads: 4
    resources:
        mem_mb=8000,
    conda:
        "../../envs/minimap2.yaml"
    shell:
        "(set -euo pipefail; mkdir -p $(dirname {params.ref}); "
        "python -I {input.script} contigs '{params.settings}' {input.contigs} {params.ref}; "
        "minimap2 -x sr -c -t {threads} {params.ref} {input.reads} "
        "| python -I {input.script} hits '{params.settings}' {output.hits}; "
        "rm -f {params.ref}) > {log} 2>&1"


rule blank_read_origin:
    """blank_read_origin.tsv (blank x animal) and blank_read_origin_genera.tsv (blank x blank genus x animal)."""
    input:
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        counts=rules.blank_read_origin_reads.output.counts,
        calls=expand(rules.blank_read_origin_kraken2.output.calls, run=BRO_BLANKS),
        reports=expand(rules.blank_read_origin_kraken2.output.report, run=BRO_BLANKS),
        hits=expand(rules.blank_read_origin_map.output.hits, run=BIN_RUNS),
        script=BRO_SCRIPT,
    output:
        table=f"{T1F1_DIR}/blank_read_origin.tsv",
        genera=f"{T1F1_DIR}/blank_read_origin_genera.tsv",
    params:
        settings=lambda wc, input: json.dumps(
            {**BRO_SETTINGS, "s1": input.s1, "counts": input.counts, "blanks": BRO_BLANKS, "animals": BIN_RUNS,
             "calls": list(input.calls), "reports": list(input.reports), "hits": list(input.hits)},
            separators=(",", ":")),
    log:
        f"{LOGS}/manuscript/blank_read_origin.log",
    benchmark:
        f"{LOGS}/manuscript/blank_read_origin.benchmark.tsv"
    shell:
        "python -I {input.script} tables '{params.settings}' {output.table} {output.genera} > {log} 2>&1"
