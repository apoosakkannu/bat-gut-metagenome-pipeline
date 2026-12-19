"""Host reads by genome, target `host_reads_by_genome`.

host_reads_by_genome.tsv: one row per run of the sample sheet (62, blanks included). The trimmed reads aligned to the
combined host index (Stage 2b host_removal, bowtie2), the host reads (primary alignments, either mate mapped) and the
share of them whose best hit lies on each of the five host genomes, plus the reads left after host removal (pairs
where neither mate maps). Read from the Stage 2b per-run host_shares.tsv, nothing is rerun; per-run copies are
searched in every directory of `HRG_RUN_DIRS` and must agree. Checked against supplement S1/S2. Settings are fixed
here (no config block). Column dictionary beside the table.
"""

HRG_RUN_DIRS = [
    f"{SPR}/runs",
    "/home/resi/workspace/.resi/work/birds-bat-s3b-1117/stage2_runs",
    "/home/resi/workspace/.resi/work/birds-bat-s3b-bb-1118/stage2_runs",
    "/home/resi/workspace/.resi/work/birds-bat-s3b-wpbat-1118/stage2_runs",
    "/home/resi/workspace/.resi/work/birds-bat-s3c-1117/stage2_runs",
    "/home/resi/workspace/.resi/work/birds-bat-rawsummary-1120/in/sample_path/runs",
]
HRG_SETTINGS = json.dumps(
    {
        "run_dirs": HRG_RUN_DIRS,
        "genomes": [{"prefix": DATABASES["host_genomes"][g]["prefix"],
                     "species": DATABASES["host_genomes"][g]["species"],
                     "accession": DATABASES["host_genomes"][g]["accession"]} for g in HOSTS],
        "samples": SAMPLE_SHEET,
        "s1": f"{workflow.basedir}/../supplement/S1_samples.tsv",
        "s2": f"{workflow.basedir}/../supplement/S2_raw_qc.tsv",
    },
    separators=(",", ":"),
)


def hrg_files(wc):
    """Every existing per-run host_shares.tsv copy (the script checks that each run has one and that copies agree)."""
    with open(SAMPLE_SHEET) as handle:
        runs = [line.split("\t")[1] for line in handle.read().splitlines()[1:] if line.strip()]
    return [f"{d}/{r}/host_shares.tsv" for r in runs for d in HRG_RUN_DIRS
            if os.path.exists(f"{d}/{r}/host_shares.tsv")]


rule host_reads_by_genome:
    """host_reads_by_genome.tsv and its column dictionary (host_reads_by_genome.py)."""
    input:
        shares=hrg_files,
        samples=SAMPLE_SHEET,
        s1=f"{workflow.basedir}/../supplement/S1_samples.tsv",
        s2=f"{workflow.basedir}/../supplement/S2_raw_qc.tsv",
        script=f"{workflow.basedir}/scripts/host_reads_by_genome.py",
    output:
        table=f"{T1F1_DIR}/host_reads_by_genome.tsv",
        columns=f"{T1F1_DIR}/host_reads_by_genome.columns.tsv",
    params:
        settings=HRG_SETTINGS,
    log:
        f"{LOGS}/manuscript/host_reads_by_genome.log",
    shell:
        "python -I {input.script} '{params.settings}' {output.table} {output.columns} > {log} 2>&1"
