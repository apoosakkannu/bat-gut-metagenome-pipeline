#!/usr/bin/env python3
"""Fetch the ENA read_run file report (FASTQ URLs, sizes, md5) for every run.

Writes resources/ena_file_report.tsv and a sidecar YAML with the query URL,
the retrieval time and the row count. The download rule reads URLs and md5
checksums from this table, so refresh it only deliberately.

Usage:
    python workflow/scripts/fetch_ena_file_report.py \
        --samples resources/samples.tsv --out resources/ena_file_report.tsv
"""

import argparse
import csv
import datetime as dt
import hashlib
import io
import sys
import urllib.parse
import urllib.request
from pathlib import Path

API = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = [
    "run_accession",
    "sample_accession",
    "experiment_accession",
    "instrument_model",
    "library_layout",
    "library_strategy",
    "read_count",
    "base_count",
    "fastq_ftp",
    "fastq_bytes",
    "fastq_md5",
    "submitted_ftp",
]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--bioproject", default="PRJNA1204523")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    with args.samples.open(newline="") as handle:
        runs = [r["run_accession"] for r in csv.DictReader(handle, delimiter="\t")]

    query = urllib.parse.urlencode(
        {"accession": args.bioproject, "result": "read_run", "fields": ",".join(FIELDS), "format": "tsv"}
    )
    url = f"{API}?{query}"
    with urllib.request.urlopen(url, timeout=120) as response:
        text = response.read().decode()
    report = {r["run_accession"]: r for r in csv.DictReader(io.StringIO(text), delimiter="\t")}

    missing = [run for run in runs if run not in report]
    if missing:
        sys.exit(f"ENA report lacks {len(missing)} runs: {', '.join(missing)}")

    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        for run in runs:
            writer.writerow(report[run])

    no_pair = [r for r in runs if report[r]["fastq_ftp"].count("_1.fastq.gz") != 1
               or report[r]["fastq_ftp"].count("_2.fastq.gz") != 1]
    total = sum(int(b) for r in runs for b in report[r]["fastq_bytes"].split(";") if b)
    sidecar = args.out.with_name(args.out.name + ".provenance.yaml")
    sidecar.write_text(
        f"output: {args.out}\n"
        f"output_sha256: {hashlib.sha256(args.out.read_bytes()).hexdigest()}\n"
        f"query_url: {url}\n"
        f"retrieved_utc: {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}\n"
        f"sample_sheet: {args.samples}\n"
        f"row_count: {len(runs)}\n"
        f"runs_without_paired_ena_fastq: {len(no_pair)}\n"
        f"total_fastq_bytes: {total}\n"
    )
    print(f"{len(runs)} runs, {total / 1e9:.1f} GB of FASTQ listed; "
          f"{len(no_pair)} runs without a paired ENA FASTQ: {', '.join(no_pair) or 'none'}")


if __name__ == "__main__":
    main()
