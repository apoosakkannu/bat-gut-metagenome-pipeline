"""Download one run from the NCBI SRA copy on AWS and convert it to paired FASTQ.

Called by the sra_download rule. Steps: prefetch (cloud location from config)
into a scratch folder, vdb-validate, fasterq-dump --split-files, count the
reads of both files (they must be equal and match the ENA spot count), then
compress with pigz. The record lists reads, bytes and md5 per file plus the
.sra URL, size and md5. Scratch is deleted afterwards, also on failure.
"""

import csv
import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

RECORD_COLUMNS = [
    "run_accession",
    "mate",
    "file_name",
    "path",
    "reads",
    "bytes",
    "md5",
    "ena_read_count",
    "sra_url",
    "sra_location",
    "sra_bytes",
    "sra_md5",
    "vdb_validate",
    "sra_toolkit",
    "source",
]


def log(message):
    print(message, flush=True)


def md5sum(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def count_lines(path):
    lines = 0
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            lines += block.count(b"\n")
    return lines


def run(cmd, **kwargs):
    log("+ " + " ".join(cmd))
    return subprocess.run(cmd, check=True, **kwargs)


def main(smk):
    acc = smk.wildcards.run
    params = smk.params
    work = Path(params.scratch)
    dests = {1: Path(smk.output.r1), 2: Path(smk.output.r2)}
    for dest in dests.values():
        dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)

    free_gb = shutil.disk_usage(work).free / 1e9
    log(f"free space at {work}: {free_gb:.1f} GB (need {params.min_free_gb})")
    if free_gb < params.min_free_gb:
        sys.exit(f"{acc}: {free_gb:.1f} GB free at {work}, sample_path.min_free_gb is {params.min_free_gb}")

    with open(smk.input.ena_report, newline="") as handle:
        ena = {r["run_accession"]: r for r in csv.DictReader(handle, delimiter="\t")}
    ena_reads = int(ena[acc]["read_count"])

    try:
        version = run(["prefetch", "--version"], capture_output=True, text=True).stdout.split()[-1]
        url = run(
            ["srapath", "--location", params.location, acc], capture_output=True, text=True
        ).stdout.strip()
        log(f"SRA URL: {url}")
        sra = work / f"{acc}.sra"
        run(["prefetch", "--location", params.location, "--max-size", "u", "--verify", "yes",
             "--output-file", str(sra), acc])
        if not sra.exists() or sra.stat().st_size == 0:
            sys.exit(f"{acc}: prefetch wrote no {sra}")
        run(["vdb-validate", str(sra)])
        run(["fasterq-dump", "--split-files", "--threads", str(smk.threads), "--temp", str(work),
             "--outdir", str(work), str(sra)])

        fastqs = {mate: work / f"{acc}_{mate}.fastq" for mate in (1, 2)}
        extra = sorted(p.name for p in work.glob("*.fastq") if p not in fastqs.values())
        if extra:
            sys.exit(f"{acc}: fasterq-dump wrote unexpected files {extra} (unpaired reads?)")
        reads = {}
        for mate, fq in fastqs.items():
            if not fq.exists() or fq.stat().st_size == 0:
                sys.exit(f"{acc}: fasterq-dump produced no {fq.name}")
            lines = count_lines(fq)
            if lines % 4:
                sys.exit(f"{acc}: {fq.name} has {lines} lines, not a multiple of 4")
            reads[mate] = lines // 4
        log(f"reads: R1 {reads[1]}, R2 {reads[2]}, ENA read_count {ena_reads}")
        if reads[1] != reads[2]:
            sys.exit(f"{acc}: R1 has {reads[1]} reads, R2 {reads[2]}")
        if reads[1] != ena_reads:
            sys.exit(f"{acc}: {reads[1]} read pairs, ENA read_count is {ena_reads}")

        for mate, fq in fastqs.items():
            part = Path(str(dests[mate]) + ".part")
            with open(part, "wb") as out:
                run(["pigz", "--processes", str(params.compress_threads), "-c", str(fq)], stdout=out)
            part.rename(dests[mate])
            fq.unlink()

        sra_bytes, sra_md5 = sra.stat().st_size, md5sum(sra)
        with open(smk.output.record, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(RECORD_COLUMNS)
            for mate, dest in dests.items():
                writer.writerow([
                    acc, mate, dest.name, str(dest), reads[mate], dest.stat().st_size, md5sum(dest),
                    ena_reads, url, params.location, sra_bytes, sra_md5, "ok", version, "SRA (AWS)",
                ])
    finally:
        shutil.rmtree(work, ignore_errors=True)
    log(f"{acc}: done")


if __name__ == "__main__":
    log_fd = os.open(snakemake.log[0], os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.dup2(log_fd, 1)
    os.dup2(log_fd, 2)
    main(snakemake)
