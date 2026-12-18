#!/usr/bin/env python3
"""Pick the test set: the smallest run (total FASTQ bytes in ENA) of each host.

Blank controls are excluded. Writes rows in the sample sheet format so the
workflow can use the file as a drop-in sample sheet.

Usage:
    python workflow/scripts/select_test_samples.py --samples resources/samples.tsv \
        --ena-report resources/ena_file_report.tsv --out tests/test_samples.tsv
"""

import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--ena-report", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    with args.samples.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        samples = [r for r in reader if r["group"] == "sample"]
    with args.ena_report.open(newline="") as handle:
        sizes = {
            r["run_accession"]: sum(int(b) for b in r["fastq_bytes"].split(";") if b)
            for r in csv.DictReader(handle, delimiter="\t")
        }

    chosen = []
    for host in sorted({r["host"] for r in samples}):
        candidates = [r for r in samples if r["host"] == host and sizes.get(r["run_accession"])]
        best = min(candidates, key=lambda r: (sizes[r["run_accession"]], r["run_accession"]))
        chosen.append(best)
        print(f"{host}: {best['sample_id']} {best['run_accession']} "
              f"{sizes[best['run_accession']] / 1e9:.2f} GB")

    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(chosen)


if __name__ == "__main__":
    main()
