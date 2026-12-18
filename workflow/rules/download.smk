"""Download paired FASTQ files from ENA (SRA Toolkit fallback) and inventory them."""

# Cap concurrent downloads from config unless --resources overrides it.
workflow.global_resources.setdefault(
    "download_slots", config["download"]["max_parallel"]
)


onstart:
    # Only when this invocation downloads reads (later stages such as binning never touch the raw reads volume).
    if any(job.rule.name == "download_reads" for job in workflow.dag.needrun_jobs()):
        check_free_space()


rule download_reads:
    """Fetch one run's paired FASTQ files and verify their md5 against ENA."""
    input:
        # ancient: refreshing the ENA report must never re-download reads.
        ena_report=ancient(ENA_REPORT),
    output:
        r1=protected(fastq("{run}", 1)),
        r2=protected(fastq("{run}", 2)),
        record=f"{RESULTS}/inventory/runs/{{run}}.tsv",
    log:
        f"{LOGS}/download_reads/{{run}}.log",
    benchmark:
        f"{BENCH}/download_reads/{{run}}.tsv"
    threads: config["download"]["sra_threads"]
    resources:
        download_slots=1,
    conda:
        "../../envs/download.yaml"
    script:
        "../scripts/download_reads.py"


rule read_manifest:
    """Collect per-run records into the read manifest; fail on missing or empty files."""
    input:
        records=expand(f"{RESULTS}/inventory/runs/{{run}}.tsv", run=RUNS),
        r1=expand(fastq("{run}", 1), run=RUNS),
        r2=expand(fastq("{run}", 2), run=RUNS),
    output:
        manifest=MANIFEST,
        provenance_copy=MANIFEST_PROVENANCE,
    log:
        f"{LOGS}/read_manifest/{SAMPLE_SET}.log",
    benchmark:
        f"{BENCH}/read_manifest/{SAMPLE_SET}.tsv"
    conda:
        "../../envs/download.yaml"
    script:
        "../scripts/write_read_manifest.py"
