"""Stage 3m: combine the per-run bin tables and summarise each run (bins by quality, binned bp, runtime, peak memory).

Runtime and memory come from the Snakemake benchmark files of the binning rules (max_rss, summed over steps for time).
"""

import csv
import os

runs = snakemake.params.runs
samples = {r["run_accession"]: r for r in snakemake.params.samples}
steps = ["depth", "metabat2", "maxbin2", "concoct", "metawrap", "checkm2"]

all_rows, summary = [], []
for run, path in zip(runs, snakemake.input):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    all_rows += rows
    seconds, peak = 0.0, 0.0
    for step in steps:
        bench = f"{snakemake.params.bench}/binning/{run}.{step}.tsv"
        if os.path.exists(bench):
            b = next(csv.DictReader(open(bench), delimiter="\t"))
            seconds += float(b["s"])
            peak = max(peak, float(b["max_rss"]) if b["max_rss"] not in ("", "-", "NA") else 0.0)
    s = samples[run]
    summary.append({
        "run_accession": run, "sample_id": s["sample_id"], "host": s["host"], "batch": s["batch"],
        "bins": len(rows),
        "high_quality_bins": sum(r["quality"] == "high" for r in rows),
        "medium_quality_bins": sum(r["quality"] == "medium" for r in rows),
        "low_quality_bins": sum(r["quality"] == "low" for r in rows),
        "binned_bp": sum(int(r["size_bp"]) for r in rows),
        "binned_bp_high_quality": sum(int(r["size_bp"]) for r in rows if r["quality"] == "high"),
        "runtime_s": round(seconds), "peak_rss_mb": round(peak),
    })


def write(path, rows, cols):
    with open(path, "w", newline="") as out:
        w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


with open(snakemake.input[0]) as h:
    cols = h.readline().rstrip("\n").split("\t")
write(snakemake.output.bins, all_rows, cols)
write(snakemake.output.summary, summary, list(summary[0]))
