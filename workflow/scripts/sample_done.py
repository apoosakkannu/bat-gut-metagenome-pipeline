"""One summary row for a finished sample. Called by sample_done; its output
is also the lane gate that lets the next run in the lane start downloading."""

import csv
import sys

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

log = Log(snakemake.log[0])


def first_row(path):
    with open(path, newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def copies_status(marker_reads, cells, threshold):
    if threshold is not None and marker_reads < threshold:
        return "NA_below_min_marker_reads"
    if cells <= 0:
        return "NA_no_marker_reads"
    return "ok"


info = snakemake.params.info
reads = first_row(snakemake.input.reads)
shares = first_row(snakemake.input.shares)
hostfree = first_row(snakemake.input.hostfree)
cells = first_row(snakemake.input.cells)
with open(snakemake.input.hits, newline="") as handle:
    hits = [r for r in csv.DictReader(handle, delimiter="\t") if r["pass"] == "1"]

n_cells = float(cells["cells"])
marker_reads = int(cells["marker_reads"])
status = copies_status(marker_reads, n_cells, snakemake.params.min_marker_reads)
depth = sum(float(h["depth"]) for h in hits)
row = {
    "run_accession": info["run_accession"],
    "sample_id": info["sample_id"],
    "batch": info["batch"],
    "group": info["group"],
    "host": info["host"],
    "country": info["country"],
    "year": info["year"],
    "raw_pairs": reads["raw_pairs"],
    "trimmed_pairs": reads["trimmed_pairs"],
    "trimmed_reads": shares["reads"],
    "host_share": shares["host_share"],
    "host_share_min_mapq": shares["host_share_min_mapq"],
    "min_mapq": shares["min_mapq"],
    "human_share": shares["human_share"],
    **{k: v for k, v in shares.items() if k.endswith("_share") and k not in ("host_share", "human_share")},
    "hostfree_pairs": hostfree["hostfree_r1"],
    "marker_reads": marker_reads,
    "cells": cells["cells"],
    "resfinder_genes_pass": len(hits),
    "resfinder_reads_pass": sum(int(h["read_count"]) for h in hits),
    "resfinder_copies": f"{depth:.6f}",
    "resfinder_copies_per_cell": f"{depth / n_cells:.6g}" if status == "ok" else "NA",
    "copies_per_cell_status": status,
}
with open(snakemake.output.done, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerow(row)
log(f"{row['run_accession']}: done ({status})")
