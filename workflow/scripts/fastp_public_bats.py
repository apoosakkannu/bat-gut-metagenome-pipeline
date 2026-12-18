"""Filtering and adapter fields of the fastp reports of the 23 public bat samples, per sample and per BioProject.

    python workflow/scripts/fastp_public_bats.py <public_bats results dir> config/config.yaml <out dir>

Reads <results dir>/<sample>/fastp.json for every sample of config `public_bats.samples` (rule
`public_bats_fastp`, workflow/rules/public_bats.smk) and <results dir>/<sample>/download.tsv. Writes
fastp_public_bats_per_sample.tsv (one row per sample) and fastp_public_bats_by_bioproject.tsv (median and range per
BioProject). Shares are of the reads entering fastp (`summary.before_filtering.total_reads`, read 1 + read 2).
"""
import csv
import hashlib
import json
import statistics
import sys
from pathlib import Path

import yaml

OURS = ("--detect_adapter_for_pe --trim_poly_g --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 20 "
        "--qualified_quality_phred 15 --length_required 50")


def options(command):
    """fastp command line without the program name, file paths, run name and --thread."""
    words = command.split()[1:]
    keep, skip = [], False
    for word in words:
        if skip:
            skip = False
            continue
        if word in ("-i", "-I", "-o", "-O", "--json", "--html", "--report_title", "--thread"):
            skip = True
            continue
        keep.append(word)
    return " ".join(keep)


def thread(command):
    words = command.split()
    return words[words.index("--thread") + 1] if "--thread" in words else ""


def pct(n, total):
    return 100 * n / total


def main(results_dir, config_path, out_dir):
    with open(config_path) as handle:
        samples = yaml.safe_load(handle)["public_bats"]["samples"]
    rows = []
    for s in samples:
        base = Path(results_dir) / s["sample"]
        raw = (base / "fastp.json").read_bytes()
        d = json.loads(raw)
        before = d["summary"]["before_filtering"]["total_reads"]
        after = d["summary"]["after_filtering"]["total_reads"]
        f = d["filtering_result"]
        with open(base / "download.tsv", newline="") as handle:
            downloaded = sum(int(r["read_pairs"]) for r in csv.DictReader(handle, delimiter="\t"))
        if before != 2 * downloaded or before != 2 * s["read_pairs"]:
            raise ValueError(f"{s['sample']}: fastp input {before} reads, download {downloaded} pairs, "
                             f"config {s['read_pairs']} pairs")
        if f["passed_filter_reads"] != after:
            raise ValueError(f"{s['sample']}: passed_filter_reads {f['passed_filter_reads']} != after {after}")
        removed = before - after
        if removed != f["low_quality_reads"] + f["too_many_N_reads"] + f["too_short_reads"] + f["too_long_reads"]:
            raise ValueError(f"{s['sample']}: removed reads do not add up to the filter reasons")
        rows.append({
            "sample": s["sample"],
            "bioproject": s["project"],
            "group": s["group"],
            "sra_runs": ",".join(s["runs"]),
            "reads_before_filtering": before,
            "reads_after_filtering": after,
            "reads_removed": removed,
            "reads_removed_pct": f"{pct(removed, before):.3f}",
            "low_quality_reads": f["low_quality_reads"],
            "too_many_N_reads": f["too_many_N_reads"],
            "too_short_reads": f["too_short_reads"],
            "too_long_reads": f["too_long_reads"],
            "adapter_trimmed_reads": d["adapter_cutting"]["adapter_trimmed_reads"],
            "adapter_trimmed_reads_pct": f"{pct(d['adapter_cutting']['adapter_trimmed_reads'], before):.3f}",
            "read1_adapter_sequence": d["adapter_cutting"]["read1_adapter_sequence"],
            "read2_adapter_sequence": d["adapter_cutting"]["read2_adapter_sequence"],
            "duplication_rate_pct": f"{100 * d['duplication']['rate']:.3f}",
            "read1_mean_length_before": d["summary"]["before_filtering"]["read1_mean_length"],
            "fastp_version": d["summary"]["fastp_version"],
            "fastp_options": options(d["command"]),
            "same_options_as_stage2": "yes" if options(d["command"]) == OURS else "no",
            "fastp_thread": thread(d["command"]),
            "report_sha256": hashlib.sha256(raw).hexdigest(),
        })
    out = Path(out_dir)
    with open(out / "fastp_public_bats_per_sample.tsv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    def summary(name, group):
        rm = [float(r["reads_removed_pct"]) for r in group]
        ad = [float(r["adapter_trimmed_reads_pct"]) for r in group]
        return {"bioproject": name, "samples": len(group),
                "reads_removed_pct_median": f"{statistics.median(rm):.2f}",
                "reads_removed_pct_min": f"{min(rm):.2f}", "reads_removed_pct_max": f"{max(rm):.2f}",
                "adapter_trimmed_reads_pct_median": f"{statistics.median(ad):.2f}",
                "adapter_trimmed_reads_pct_min": f"{min(ad):.2f}", "adapter_trimmed_reads_pct_max": f"{max(ad):.2f}"}

    projects = sorted({r["bioproject"] for r in rows})
    table = [summary(p, [r for r in rows if r["bioproject"] == p]) for p in projects]
    table.append(summary("all 23", rows))
    with open(out / "fastp_public_bats_by_bioproject.tsv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    for t in table:
        print("\t".join(str(v) for v in t.values()))
    for r in rows:
        print(r["sample"], r["bioproject"], r["reads_removed_pct"], r["low_quality_reads"], r["too_many_N_reads"],
              r["too_short_reads"], r["too_long_reads"], r["adapter_trimmed_reads_pct"], r["read1_adapter_sequence"],
              r["read2_adapter_sequence"], r["duplication_rate_pct"], r["read1_mean_length_before"],
              r["same_options_as_stage2"], r["fastp_thread"], r["fastp_version"])


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
