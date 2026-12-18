#!/usr/bin/env python3
"""Stage 3i: per-sample QC from existing Stage 2 outputs (no new alignments).

Reads each run's Stage 2 `done.tsv` (cells, marker reads, host-free pairs, per-genome
host shares) and `host_shares.tsv` (MAPQ>=10 per-genome shares), selects runs by batch,
and writes one row per run with the detection limit, load tier and host-label check.

With `--kraken2-reports <pattern with {run}>` the row also carries the Kraken2 read counts of the host-free
pairs: the records Kraken2 saw, the records under Bacteria, their share, and `cells_per_million_bacterial_pairs`
beside `cells_per_million_pairs`. That column is the read-level counterpart of the bacteria-only contig filter:
a read cannot be split off a contig, so the only read-level normalisation that excludes host, dietary and other
eukaryotic DNA is one per bacterial read. Without the flag those columns are blank and nothing else changes.

Example (Nathusius bat, once its Stage 2 runs are synced):
  sample_qc.py --samples resources/samples.tsv --batches nathusius_bat,controls \
      --stage2-runs <dir with SRR*/done.tsv> [...] --out results/sample_qc_nathusius_bat/sample_qc.tsv
"""
import argparse
import csv
import glob
import os
import sys

GENOMES = ["mallard", "blackbird", "wood_pigeon", "nathusius_bat", "human"]
HOST_TO_GENOME = {"Mallard": "mallard", "Black bird": "blackbird", "Wood pigeon": "wood_pigeon",
                  "Nathusius bat": "nathusius_bat"}
LOD_COPIES = 1.5          # copies detectable in the whole sample -> detection_limit_cpc = 1.5 / cells
TARGET_CELLS = 350.0
OTHER_HOST_FLAG = 0.01    # share of all trimmed reads
BACTERIA_TAXID = "2"


def kraken2_read_counts(path):
    """(records Kraken2 saw, records in the Bacteria clade) of one Kraken2 report of host-free reads."""
    total, bacteria = 0, None
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            # Every record is counted once at the top of its own branch: unclassified, root, and the
            # handful of taxa Kraken2 places outside the root (other sequences).
            depth = (len(f[5]) - len(f[5].lstrip(" "))) // 2
            if depth == 0:
                total += int(f[1])
            if f[4] == BACTERIA_TAXID:
                bacteria = int(f[1])
    if bacteria is None:
        bacteria = 0
    return total, bacteria


def load_tier(cells):
    if cells >= 350:
        return "adequate_high"
    if cells >= 80:
        return "adequate_low"
    if cells >= 42:
        return "near_blank"
    return "below_blank"


def read_one(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if len(rows) != 1:
        sys.exit(f"{path}: expected one row, found {len(rows)}")
    return rows[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--batches", required=True, help="comma-separated batch names from samples.tsv")
    ap.add_argument("--stage2-runs", nargs="+", required=True,
                    help="directories holding <run>/done.tsv and <run>/host_shares.tsv; first one wins")
    ap.add_argument("--kraken2-reports", default="",
                    help="path pattern with {run} to the Kraken2 report of that run's host-free reads; "
                         "without it the Kraken2 read columns are blank")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    batches = set(a.batches.split(","))
    with open(a.samples) as fh:
        sheet = [r for r in csv.DictReader(fh, delimiter="\t") if r["batch"] in batches]
    order = {b: i for i, b in enumerate(a.batches.split(","))}
    sheet.sort(key=lambda r: (order[r["batch"]], r["sample_id"]))

    out = []
    for s in sheet:
        run = s["run_accession"]
        done_paths = [os.path.join(d, run, "done.tsv") for d in a.stage2_runs]
        done_paths = [p for p in done_paths if os.path.exists(p)]
        if not done_paths:
            sys.exit(f"{run}: no Stage 2 done.tsv in {a.stage2_runs}")
        d = read_one(done_paths[0])
        hs = read_one(os.path.join(os.path.dirname(done_paths[0]), "host_shares.tsv"))
        cells = float(d["cells"])
        pairs = int(d["hostfree_pairs"])
        cells_per_m = cells / pairs * 1e6
        k2_total, k2_bact = (None, None)
        if a.kraken2_reports:
            report = a.kraken2_reports.format(run=run)
            if not os.path.exists(report):
                sys.exit(f"{run}: no Kraken2 read report at {report}")
            k2_total, k2_bact = kraken2_read_counts(report)
        needed = TARGET_CELLS / cells_per_m * 1e6
        shares = {g: float(d[f"{g}_share"]) for g in GENOMES}
        shares_q = {g: float(hs[f"{g}_share_min_mapq"]) for g in GENOMES}
        dominant = max(GENOMES, key=lambda g: shares[g])
        dominant_q = max(GENOMES, key=lambda g: shares_q[g])
        label = HOST_TO_GENOME.get(s["host"], "")
        host_share = float(d["host_share"])
        others = {g: v for g, v in shares.items() if g not in (label, "human")}
        others_q = {g: v for g, v in shares_q.items() if g not in (label, "human")}
        flags = []
        if label:
            if dominant != label:
                flags.append(f"dominant_{dominant}")
            if dominant_q != label and dominant_q != dominant:
                flags.append(f"dominant_mapq10_{dominant_q}")
            for g, v in sorted(others.items()):
                if v > OTHER_HOST_FLAG:
                    flags.append(f"{g}_{v * 100:.2f}pct")
        else:
            flags.append("control_no_host_label")
        out.append({
            "run_accession": run,
            "sample_id": s["sample_id"],
            "batch": s["batch"],
            "host": s["host"],
            "country": s["country"],
            "cell_equivalents": f"{cells:.2f}",
            "host_share": f"{host_share:.4f}",
            "host_free_pairs": pairs,
            "marker_reads": d["marker_reads"],
            "detection_limit_cpc": f"{LOD_COPIES / cells:.4g}",
            "cells_per_million_pairs": f"{cells_per_m:.3f}",
            "kraken2_read_pairs": k2_total if k2_total is not None else "",
            "kraken2_bacterial_read_pairs": k2_bact if k2_total is not None else "",
            "kraken2_bacterial_share": f"{k2_bact / k2_total:.5f}" if k2_total else "",
            "cells_per_million_bacterial_pairs": f"{1e6 * cells / k2_bact:.3f}" if k2_bact else "",
            "host_free_pairs_for_350_cells": f"{needed:.0f}",
            "fold_more_pairs_for_350_cells": f"{needed / pairs:.2f}",
            "load_tier": load_tier(cells),
            "dominant_genome": dominant,
            "dominant_genome_mapq10": dominant_q,
            "labelled_host_share": f"{shares[label]:.4f}" if label else "NA",
            "labelled_host_frac_of_host_reads": f"{shares[label] / host_share:.4f}" if label and host_share else "NA",
            "labelled_host_share_mapq10": f"{shares_q[label]:.4f}" if label else "NA",
            "max_other_host": max(others, key=others.get) if label else "NA",
            "max_other_host_share": f"{max(others.values()):.4f}" if label else "NA",
            "max_other_host_share_mapq10": f"{max(others_q.values()):.4f}" if label else "NA",
            "human_share": f"{shares['human']:.4f}",
            "human_share_mapq10": f"{shares_q['human']:.4f}",
            **{f"{g}_share": f"{shares[g]:.5f}" for g in GENOMES},
            **{f"{g}_share_mapq10": f"{shares_q[g]:.5f}" for g in GENOMES},
            "host_label_flag": ";".join(flags) if flags else "ok",
            "stage2_source": os.path.relpath(done_paths[0]),
        })

    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(f"{len(out)} runs -> {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
