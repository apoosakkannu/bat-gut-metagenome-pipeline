"""Stage 3m analysis set: the refined bins of the `binning.analysis_qualities` classes (high and medium by default).

Per run: the run's bin table restricted to those classes and a refined_bins folder of relative symlinks to their
FASTAs, in the layout of stage3m_binning/runs, so the downstream bin analyses read it in place of the full set.
Combined: the combined bin table restricted the same way and the per-run summary (all classes, unchanged).
Low-quality bins stay in stage3m_binning/runs and stage3m_binning/<tag> but enter no analysis.
"""

import csv
import os
import shutil

keep = set(snakemake.params.qualities)


def filtered(path):
    with open(path) as h:
        reader = csv.DictReader(h, delimiter="\t")
        return reader.fieldnames, [r for r in reader if r["quality"] in keep]


def write(path, cols, rows):
    with open(path, "w", newline="") as out:
        w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if snakemake.rule == "binning_analysis_run":
    cols, rows = filtered(snakemake.input.table)
    write(snakemake.output.table, cols, rows)
    out = snakemake.output.bins
    os.makedirs(out)
    for r in rows:
        src = os.path.join(snakemake.input.bins, f"{r['bin']}.fa")
        if not os.path.exists(src):
            raise SystemExit(f"{src} missing for a bin of {snakemake.input.table}")
        os.symlink(os.path.relpath(src, out), os.path.join(out, f"{r['bin']}.fa"))
    print(f"{snakemake.wildcards.run}\tkept {len(rows)} bins of classes {sorted(keep)}")
else:
    cols, rows = filtered(snakemake.input.bins)
    write(snakemake.output.bins, cols, rows)
    shutil.copyfile(snakemake.input.summary, snakemake.output.summary)
    print(f"kept {len(rows)} bins of classes {sorted(keep)}")
