"""Download one run's paired FASTQ files from ENA, falling back to the SRA Toolkit.

Called by the download_reads rule. ENA files are verified against the md5 in
the ENA file report and retried on mismatch. SRA Toolkit output is converted
locally, so it has no ENA checksum to compare with; its md5 is recorded and the
record says so in `md5_status`.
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
    "bytes",
    "md5",
    "ena_md5",
    "ena_bytes",
    "md5_status",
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


def ena_entry(report, run):
    with open(report, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["run_accession"] == run:
                return row
    return None


def paired_files(entry):
    """Return {mate: (url, md5, bytes)} for the _1/_2 files of an ENA entry."""
    if not entry or not entry.get("fastq_ftp"):
        return {}
    urls = entry["fastq_ftp"].split(";")
    md5s = entry["fastq_md5"].split(";")
    sizes = entry["fastq_bytes"].split(";")
    files = {}
    for url, md5, size in zip(urls, md5s, sizes):
        for mate in (1, 2):
            if url.endswith(f"_{mate}.fastq.gz"):
                files[mate] = (url, md5, int(size))
    return files if set(files) == {1, 2} else {}


def fetch_ena(url, dest, expected_md5, settings):
    scheme = settings["ena_url_scheme"]
    full_url = url if "://" in url else f"{scheme}://{url}"
    part = Path(str(dest) + ".part")
    for attempt in range(1, settings["ena_attempts"] + 1):
        log(f"ENA attempt {attempt}: {full_url}")
        result = subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--connect-timeout",
                str(settings["curl_connect_timeout_s"]),
                "--retry",
                str(settings["curl_retry"]),
                "--retry-all-errors",
                "--continue-at",
                "-",
                "--output",
                str(part),
                full_url,
            ]
        )
        if result.returncode == 0 and part.exists():
            observed = md5sum(part)
            if observed == expected_md5:
                part.rename(dest)
                return observed
            log(f"md5 mismatch: got {observed}, ENA says {expected_md5}")
        else:
            log(f"curl exited {result.returncode}")
        part.unlink(missing_ok=True)
    return None


def fetch_sra(run, dests, settings, tmp_root):
    """prefetch + fasterq-dump --split-files, then gzip into the final paths."""
    work = Path(tmp_root) / run
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    try:
        threads = str(settings["sra_threads"])
        subprocess.run(
            ["prefetch", "--max-size", "u", "--output-directory", str(work), run],
            check=True,
        )
        subprocess.run(
            [
                "fasterq-dump",
                "--split-files",
                "--threads",
                threads,
                "--temp",
                str(work),
                "--outdir",
                str(work),
                str(work / run),
            ],
            check=True,
        )
        md5s = {}
        for mate, dest in dests.items():
            fq = work / f"{run}_{mate}.fastq"
            if not fq.exists() or fq.stat().st_size == 0:
                raise RuntimeError(f"fasterq-dump produced no {fq.name}")
            part = Path(str(dest) + ".part")
            with open(part, "wb") as out:
                subprocess.run(
                    ["pigz", "--processes", str(settings["compress_threads"]), "-c", str(fq)],
                    stdout=out,
                    check=True,
                )
            part.rename(dest)
            md5s[mate] = md5sum(dest)
        return md5s
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(smk):
    run = smk.wildcards.run
    settings = smk.config["download"]
    dests = {1: Path(smk.output.r1), 2: Path(smk.output.r2)}
    for dest in dests.values():
        dest.parent.mkdir(parents=True, exist_ok=True)

    entry = ena_entry(smk.input.ena_report, run)
    files = paired_files(entry)
    records = {}

    if files:
        for mate, (url, ena_md5, ena_bytes) in files.items():
            dest = dests[mate]
            if dest.exists() and dest.stat().st_size == ena_bytes and md5sum(dest) == ena_md5:
                log(f"{dest} already present with matching md5, skipping")
                observed = ena_md5
            else:
                observed = fetch_ena(url, dest, ena_md5, settings)
            if observed is None:
                records = {}
                break
            records[mate] = (observed, ena_md5, ena_bytes, "match", "ENA")
    else:
        log(f"ENA lists no paired FASTQ files for {run}")

    if not records:
        if not settings["sra_fallback"]:
            sys.exit(f"{run}: ENA download failed and sra_fallback is false")
        log(f"{run}: falling back to the SRA Toolkit")
        for dest in dests.values():
            dest.unlink(missing_ok=True)
        md5s = fetch_sra(run, dests, settings, smk.config["paths"]["tmp_dir"])
        for mate in dests:
            records[mate] = (md5s[mate], "", "", "no_ena_checksum", "SRA")

    with open(smk.output.record, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(RECORD_COLUMNS)
        for mate in (1, 2):
            md5, ena_md5, ena_bytes, status, source = records[mate]
            dest = dests[mate]
            size = dest.stat().st_size
            if size == 0:
                sys.exit(f"{dest} is empty")
            writer.writerow(
                [run, mate, dest.name, str(dest), size, md5, ena_md5, ena_bytes, status, source]
            )
    log(f"{run}: done")


if __name__ == "__main__":
    # Send this script's and every child process's output to the rule log.
    log_fd = os.open(snakemake.log[0], os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.dup2(log_fd, 1)
    os.dup2(log_fd, 2)
    main(snakemake)
