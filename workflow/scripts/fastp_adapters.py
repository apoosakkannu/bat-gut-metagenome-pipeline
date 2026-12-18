"""Adapter fields of the Stage 2 fastp reports, one row per run.

    python workflow/scripts/fastp_adapters.py <stage 2 runs dir> resources/samples.tsv <out.tsv>

Reads <runs dir>/<run>/fastp.json for every run of the sample sheet and writes, per run: the read 1 and read 2
adapter sequences fastp recorded (`adapter_cutting.read1_adapter_sequence` / `read2_adapter_sequence`;
"unspecified" when none was detected or given), the sequences listed in `read1_adapter_counts` /
`read2_adapter_counts`, the reads and bases with adapter trimmed, the share of input reads with adapter trimmed,
the fastp version, the fastp options (paths and run name removed) and the sha256 of the report. Prints a summary.
"""
import csv
import hashlib
import json
import re
import statistics
import sys
from collections import Counter
from pathlib import Path


def options(command):
    """fastp command line without the program name, file paths and the run name."""
    words = command.split()[1:]
    keep, skip = [], False
    for word in words:
        if skip:
            skip = False
            continue
        if word in ("-i", "-I", "-o", "-O", "--json", "--html", "--report_title"):
            skip = True
            continue
        keep.append(word)
    return " ".join(keep)


def main(runs_dir, sample_sheet, out_path):
    with open(sample_sheet, newline="") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    rows = []
    for sample in samples:
        report = Path(runs_dir) / sample["run_accession"] / "fastp.json"
        raw = report.read_bytes()
        data = json.loads(raw)
        cutting = data["adapter_cutting"]
        total = data["summary"]["before_filtering"]["total_reads"]
        rows.append({
            "run": sample["run_accession"],
            "sample_id": sample["sample_id"],
            "batch": sample["batch"],
            "read1_adapter_sequence": cutting["read1_adapter_sequence"],
            "read2_adapter_sequence": cutting["read2_adapter_sequence"],
            "read1_adapter_counts": ";".join(f"{k}={v}" for k, v in cutting["read1_adapter_counts"].items()),
            "read2_adapter_counts": ";".join(f"{k}={v}" for k, v in cutting["read2_adapter_counts"].items()),
            "reads_before_filtering": total,
            "adapter_trimmed_reads": cutting["adapter_trimmed_reads"],
            "adapter_trimmed_bases": cutting["adapter_trimmed_bases"],
            "adapter_trimmed_reads_pct": f"{100 * cutting['adapter_trimmed_reads'] / total:.3f}",
            "fastp_version": data["summary"]["fastp_version"],
            "fastp_options": options(data["command"]),
            "report_sha256": hashlib.sha256(raw).hexdigest(),
        })
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"runs: {len(rows)}")
    pairs = Counter((r["read1_adapter_sequence"], r["read2_adapter_sequence"]) for r in rows)
    for (r1, r2), n in pairs.items():
        print(f"read1 {r1} / read2 {r2}: {n} runs")
    print("fastp options:", dict(Counter(r["fastp_options"] for r in rows)))
    groups = {"all": rows}
    for row in rows:
        groups.setdefault(row["batch"], []).append(row)
    for name, group in groups.items():
        pct = [float(r["adapter_trimmed_reads_pct"]) for r in group]
        print(f"{name} (n={len(group)}): adapter-trimmed reads median {statistics.median(pct):.2f}% "
              f"range {min(pct):.2f}-{max(pct):.2f}%")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
