"""Stage 3d: Kraken2 + Bracken taxonomic profile of the Stage 2b host-free reads.

Per run: Kraken2 at the main confidence and at the summary confidence (reports only), Bracken genus and species
re-estimation of both reports. Host-free reads are read from the first `reads_profile.hostfree_dirs` folder that holds
both mates; otherwise they are fetched from the first `reads_profile.hostfree_s3` prefix that has them and removed
after use. Their sizes and md5 are recorded per run (checked against a `md5.txt` beside them when one exists).
Tables per `reads_profile.table_sets` entry (its batches plus the controls). Target: `reads_profile`.
"""

RP = config["reads_profile"]
RPW = f"{RESULTS}/stage3d_reads_profile"
RP_CONF = {"main": RP["confidence"]["main"], "summary": RP["confidence"]["summary"]}
RP_CONTROLS = [r["run_accession"] for r in SAMPLES if r["group"] == "control"]
RP_SETS = {
    name: [r["run_accession"] for r in SAMPLES if r["batch"] in batches] + RP_CONTROLS
    for name, batches in RP["table_sets"].items()
}
RP_RUNS = sorted({r for runs in RP_SETS.values() for r in runs})


def rp_local_dir(run):
    for d in RP["hostfree_dirs"]:
        d = f"{d.rstrip('/')}/{run}"
        if all(os.path.exists(f"{d}/{run}_hostfree_{m}.fastq.gz") for m in (1, 2)):
            return d
    return None


def rp_reads(wc):
    d = rp_local_dir(wc.run) or f"{RPW}/reads/{wc.run}"
    return [f"{d}/{wc.run}_hostfree_{m}.fastq.gz" for m in (1, 2)]


rule reads_profile_fetch:
    """Host-free reads of a run with no local copy, from the first S3 prefix that holds both mates."""
    output:
        r1=temp(f"{RPW}/reads/{{run}}/{{run}}_hostfree_1.fastq.gz"),
        r2=temp(f"{RPW}/reads/{{run}}/{{run}}_hostfree_2.fastq.gz"),
    params:
        prefixes=" ".join(p.rstrip("/") for p in RP["hostfree_s3"]),
        dir=f"{RPW}/reads/{{run}}",
    log:
        f"{LOGS}/reads_profile/{{run}}.fetch.log",
    benchmark:
        f"{BENCH}/reads_profile/{{run}}.fetch.tsv"
    resources:
        fetch_slots=1,
    shell:
        "(set -e; for p in {params.prefixes}; do "
        "if aws s3 ls $p/{wildcards.run}/{wildcards.run}_hostfree_2.fastq.gz > /dev/null; then "
        "aws s3 cp --recursive --only-show-errors --exclude .complete $p/{wildcards.run} {params.dir}; "
        "echo \"fetched from $p\"; exit 0; fi; done; echo 'no S3 copy'; exit 1) > {log} 2>&1"


rule reads_profile_inputs:
    """Size and md5 of the host-free reads used for one run; must match a md5.txt next to them when present."""
    input:
        rp_reads,
    output:
        f"{RPW}/runs/{{run}}/inputs.tsv",
    log:
        f"{LOGS}/reads_profile/{{run}}.inputs.log",
    benchmark:
        f"{BENCH}/reads_profile/{{run}}.inputs.tsv"
    shell:
        "(set -e; d=$(dirname {input[0]}); "
        "if [ -s $d/md5.txt ]; then (cd $d && md5sum -c md5.txt); fi; "
        "(printf 'file\\tbytes\\tmd5\\n'; for f in {input}; do "
        "printf '%s\\t%s\\t%s\\n' $(basename $f) $(stat -L -c %s $f) $(md5sum < $f | cut -d' ' -f1); done) > {output}) > {log} 2>&1"


rule reads_profile_kraken2:
    input:
        reads=rp_reads,
        checked=rules.reads_profile_inputs.output[0],
    output:
        f"{RPW}/runs/{{run}}/kraken2_{{conf}}.report",
    wildcard_constraints:
        conf="main|summary",
    params:
        db=RP["kraken2_db"],
        confidence=lambda wc: RP_CONF[wc.conf],
        mmap="--memory-mapping" if RP["memory_mapping"] else "",
    log:
        f"{LOGS}/reads_profile/{{run}}.kraken2_{{conf}}.log",
    benchmark:
        f"{BENCH}/reads_profile/{{run}}.kraken2_{{conf}}.tsv"
    threads: RP["threads"]
    resources:
        mem_mb=RP["kraken2_mem_mb"],
    conda:
        "../../envs/kraken2.yaml"
    shell:
        "kraken2 --db {params.db} --threads {threads} --confidence {params.confidence} --paired --gzip-compressed "
        "{params.mmap} --report {output} --output - {input.reads} > /dev/null 2> {log}"


rule reads_profile_bracken:
    input:
        rules.reads_profile_kraken2.output[0],
    output:
        tsv=f"{RPW}/runs/{{run}}/bracken_{{conf}}_{{level}}.tsv",
        report=f"{RPW}/runs/{{run}}/bracken_{{conf}}_{{level}}.report",
    wildcard_constraints:
        conf="main|summary",
        level="G|S",
    params:
        db=RP["kraken2_db"],
        read_len=RP["bracken_read_length"],
        threshold=RP["bracken_threshold"],
    log:
        f"{LOGS}/reads_profile/{{run}}.bracken_{{conf}}_{{level}}.log",
    benchmark:
        f"{BENCH}/reads_profile/{{run}}.bracken_{{conf}}_{{level}}.tsv"
    conda:
        "../../envs/bracken.yaml"
    shell:
        "bracken -d {params.db} -i {input} -o {output.tsv} -w {output.report} -r {params.read_len} "
        "-l {wildcards.level} -t {params.threshold} > {log} 2>&1"


def rp_run_files(run):
    out = {
        "inputs": f"{RPW}/runs/{run}/inputs.tsv",
        "main": f"{RPW}/runs/{run}/kraken2_main.report",
        "summary": f"{RPW}/runs/{run}/kraken2_summary.report",
    }
    for conf in ("main", "summary"):
        for level in ("G", "S"):
            out[f"bracken_{conf}_{level}"] = f"{RPW}/runs/{run}/bracken_{conf}_{level}.tsv"
    return out


def rp_cells(run):
    for d in RP["stage2_runs_dirs"]:
        p = f"{d.rstrip('/')}/{run}/cells.tsv"
        if os.path.exists(p):
            return p
    raise WorkflowError(f"no Stage 2b cells.tsv for {run} in reads_profile.stage2_runs_dirs")


rule reads_profile_tables:
    """Per table set: summary, top 25 genera/species, blank flags, wide genus table, reads vs contigs."""
    input:
        runs=lambda wc: [f for r in RP_SETS[wc.set] for f in rp_run_files(r).values()],
        cells=lambda wc: [rp_cells(r) for r in RP_SETS[wc.set]],
        contigs=[RP["contig_clade_shares"]] if RP["contig_clade_shares"] else [],
    output:
        summary=f"{RPW}/{{set}}/summary.tsv",
        top=f"{RPW}/{{set}}/top25_genus_species.tsv",
        blanks=f"{RPW}/{{set}}/blank_flags.tsv",
        wide=f"{RPW}/{{set}}/genus_by_sample_wide.tsv",
        contigs=f"{RPW}/{{set}}/reads_vs_contigs.tsv",
    params:
        runs=lambda wc: RP_SETS[wc.set],
        files=lambda wc: {r: rp_run_files(r) for r in RP_SETS[wc.set]},
        cells=lambda wc: {r: rp_cells(r) for r in RP_SETS[wc.set]},
        batches=lambda wc: RP["table_sets"][wc.set],
        controls=RP_CONTROLS,
        samples=SAMPLES,
        bench=BENCH,
    log:
        f"{LOGS}/reads_profile/tables.{{set}}.log",
    benchmark:
        f"{BENCH}/reads_profile/tables.{{set}}.tsv"
    script:
        "../scripts/reads_profile_tables.py"
