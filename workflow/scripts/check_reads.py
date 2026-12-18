"""Checks before the raw and trimmed FASTQ of a run may be deleted.

Called by check_reads. Fails (keeping the files) unless: all four files exist
and are non-empty; R1 and R2 have equal read counts, raw and trimmed; the raw
counts equal the download record; fastp's JSON parses and its before/after
read totals equal the raw/trimmed counts; the HTML report is complete.
"""

import csv
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor


def log(message):
    print(message, flush=True)


def count_reads(path):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        sys.exit(f"{path} is missing or empty")
    unzip = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE)
    lines = 0
    for block in iter(lambda: unzip.stdout.read(1 << 24), b""):
        lines += block.count(b"\n")
    if unzip.wait() != 0:
        sys.exit(f"{path}: pigz -dc failed (corrupt gzip?)")
    if lines % 4:
        sys.exit(f"{path}: {lines} lines, not a multiple of 4")
    return lines // 4


def main(smk):
    inp = smk.input
    files = {"raw_r1": inp.raw_r1, "raw_r2": inp.raw_r2,
             "trimmed_r1": inp.trimmed_r1, "trimmed_r2": inp.trimmed_r2}
    with ThreadPoolExecutor(max_workers=4) as pool:
        counts = dict(zip(files, pool.map(count_reads, files.values())))
    log(f"read counts: {counts}")

    with open(inp.record, newline="") as handle:
        recorded = {int(r["mate"]): int(r["reads"]) for r in csv.DictReader(handle, delimiter="\t")}
    with open(inp.json) as handle:
        report = json.load(handle)
    before = report["summary"]["before_filtering"]["total_reads"]
    after = report["summary"]["after_filtering"]["total_reads"]
    with open(inp.html, "rb") as handle:
        html_complete = b"</html>" in handle.read()[-4096:]

    checks = [
        ("raw_r1_equals_raw_r2", counts["raw_r1"] == counts["raw_r2"]),
        ("raw_equals_download_record", counts["raw_r1"] == recorded[1] and counts["raw_r2"] == recorded[2]),
        ("trimmed_r1_equals_trimmed_r2", counts["trimmed_r1"] == counts["trimmed_r2"]),
        ("fastp_before_equals_raw", before == counts["raw_r1"] + counts["raw_r2"]),
        ("fastp_after_equals_trimmed", after == counts["trimmed_r1"] + counts["trimmed_r2"]),
        ("fastp_html_complete", html_complete),
    ]
    with open(smk.output.checks, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["run_accession", "raw_pairs", "trimmed_pairs", "fastp_reads_before",
                         "fastp_reads_after", *[name for name, _ in checks]])
        writer.writerow([smk.wildcards.run, counts["raw_r1"], counts["trimmed_r1"], before, after,
                         *["pass" if ok else "FAIL" for _, ok in checks]])
    failed = [name for name, ok in checks if not ok]
    if failed:
        os.replace(smk.output.checks, smk.output.checks + ".failed")
        sys.exit(f"{smk.wildcards.run}: checks failed: {failed}; raw and trimmed files kept")
    log("all checks pass")


if __name__ == "__main__":
    log_fd = os.open(snakemake.log[0], os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.dup2(log_fd, 1)
    os.dup2(log_fd, 2)
    main(snakemake)
