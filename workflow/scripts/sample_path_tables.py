"""Batch tables of the Stage 2b sample path. Called by sample_path_tables.

- download_manifest.tsv (+ tracked copy in provenance/): reads, bytes and md5
  per FASTQ file, .sra URL, size and md5.
- samples.tsv: one summary row per run (read counts, host shares, cells).
- marker_reads.tsv: every run's ko30 marker-gene read count and cells, the
  threshold and whether copies per cell are reported.
- resistance_genes.tsv: ResFinder templates passing the cut-offs in the
  host-free reads, with copies (KMA depth) and copies per cell (NA when the
  run's marker-gene reads are below sample_path.cell_count.min_marker_reads).
- control_overlap.tsv: sample hits whose gene also has reads in a control
  (any ResFinder template of that gene with aligned reads in the control).
- host_removal_comparison.tsv: per template, reads and copies in the trimmed
  reads (no host removal) and the host-free reads of the comparison runs.
"""

import csv
import shutil
import sys

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

log = Log(snakemake.log[0])
inp, out, params = snakemake.input, snakemake.output, snakemake.params


def read(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, columns, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def concat(paths, path):
    rows = [row for p in paths for row in read(p)]
    write(path, list(rows[0]), rows)
    return rows


manifest = concat(inp.downloads, out.manifest)
shutil.copyfile(out.manifest, out.manifest_copy)
samples = {r["run_accession"]: r for r in concat(inp.done, out.samples)}

write(out.markers,
      ["run_accession", "sample_id", "group", "marker_reads", "cells", "min_marker_reads",
       "copies_per_cell_status"],
      [{**s, "min_marker_reads": "" if params.min_marker_reads is None else params.min_marker_reads}
       for s in samples.values()])

hits = {run: read(path) for run, path in zip(params.runs, inp.hits)}
gene_rows = []
for run in params.runs:
    s = samples[run]
    cells = float(s["cells"])
    for h in hits[run]:
        if h["pass"] != "1":
            continue
        per_cell = f"{float(h['depth']) / cells:.6g}" if s["copies_per_cell_status"] == "ok" else "NA"
        gene_rows.append({**h, "sample_id": s["sample_id"], "batch": s["batch"], "group": s["group"],
                          "copies": h["depth"], "cells": s["cells"], "copies_per_cell": per_cell})
write(out.genes,
      ["run_accession", "sample_id", "batch", "group", "gene", "template", "template_identity",
       "template_coverage", "read_count", "fragment_count", "copies", "cells", "copies_per_cell"],
      gene_rows)

controls = [run for run in params.runs if samples[run]["group"] == "control"]
control_genes = {}
for run in controls:
    for h in hits[run]:
        if int(h["read_count"]) > 0:
            entry = control_genes.setdefault((run, h["gene"]), {"templates": [], "reads": 0, "pass": 0})
            entry["templates"].append(h["template"])
            entry["reads"] += int(h["read_count"])
            entry["pass"] = max(entry["pass"], int(h["pass"]))
overlap = []
for g in gene_rows:
    if g["group"] != "sample":
        continue
    for run in controls:
        c = control_genes.get((run, g["gene"]))
        if c:
            overlap.append({
                "run_accession": g["run_accession"], "sample_id": g["sample_id"], "gene": g["gene"],
                "template": g["template"], "read_count": g["read_count"],
                "copies_per_cell": g["copies_per_cell"], "control_run": run,
                "control_sample_id": samples[run]["sample_id"],
                "control_templates": ";".join(sorted(c["templates"])),
                "control_read_count": c["reads"], "control_passes_cutoffs": c["pass"],
            })
write(out.controls,
      ["run_accession", "sample_id", "gene", "template", "read_count", "copies_per_cell", "control_run",
       "control_sample_id", "control_templates", "control_read_count", "control_passes_cutoffs"],
      overlap)

comparison = []
for run, path in zip(params.compare, inp.trimmed_hits):
    before = {h["template"]: h for h in read(path)}
    after = {h["template"]: h for h in hits[run]}
    for template in sorted(set(before) | set(after)):
        b, a = before.get(template, {}), after.get(template, {})
        comparison.append({
            "run_accession": run, "template": template, "gene": (b or a)["gene"],
            "read_count_without_host_removal": b.get("read_count", 0),
            "read_count_host_free": a.get("read_count", 0),
            "copies_without_host_removal": b.get("depth", 0), "copies_host_free": a.get("depth", 0),
            "pass_without_host_removal": b.get("pass", 0), "pass_host_free": a.get("pass", 0),
        })
write(out.comparison,
      ["run_accession", "gene", "template", "read_count_without_host_removal", "read_count_host_free",
       "copies_without_host_removal", "copies_host_free", "pass_without_host_removal", "pass_host_free"],
      comparison)
log(f"{len(samples)} runs, {len(manifest)} files, {len(gene_rows)} gene hits, "
    f"{len(overlap)} control overlaps, {len(comparison)} comparison rows")
