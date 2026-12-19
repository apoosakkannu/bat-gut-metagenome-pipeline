"""Cell number of one public bat sample from its ARGs-OAP 3.2.4 stage one (CSC route; no extra compute).

usage: python3 -I scripts/csc/cells_from_args_oap.py <stage3b run dir> <sample> <out cells.tsv>
The first manuscript counted cells in Stage 2b (rule cell_count: DIAMOND of the host-free reads on the ARGs-OAP ko30
marker proteins, workflow/scripts/cell_count.py, "as ARGs-OAP 3.2.4 count_cells"). ARGs-OAP stage one, which the read
screens already run on the same host-free reads, makes the same estimate (nCell of out/metadata.txt). Checked on the
first manuscript's 65 runs that have both (2026-12-04): 55 equal to all 6 printed decimals (every single-part run);
the 10 runs ARGs-OAP split into 6 parts (reads_args_oap.sh, > 1 GB) differ by 0.001-0.023 %, from the split itself
(per-part counts summed). nCell is read at full precision: out/metadata.txt of a single-part run, or the sum over the
parts' args_oap_c*/out/metadata.txt (the merged file keeps only 6 significant digits).
Writes the Stage 2b cells.tsv layout where the values exist (run_accession, cells; marker_reads NA) plus cells_source,
nRead, n16S and parts. Standard library only.
"""
import csv
import glob
import os
import sys

RUN_DIR, SAMPLE, OUT = sys.argv[1:4]


def meta(path):
    with open(path, newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    if len(rows) != 1:
        sys.exit(f"{path}: {len(rows)} rows, expected 1")
    return rows[0]


mode_file = os.path.join(RUN_DIR, "args_oap", "out", "mode.txt")
mode = open(mode_file).read().strip() if os.path.exists(mode_file) else "single"
if mode.startswith("chunked_"):
    n = int(mode.split("_")[1])
    parts = sorted(glob.glob(os.path.join(RUN_DIR, "args_oap_c*", "out", "metadata.txt")))
    if len(parts) != n:
        sys.exit(f"{mode}: {len(parts)} part metadata files under {RUN_DIR}/args_oap_c*/out/")
    rows = [meta(p) for p in parts]
    source = f"args_oap_3.2.4_stage_one_ko30, sum of {n} parts"
else:
    rows = [meta(os.path.join(RUN_DIR, "args_oap", "out", "metadata.txt"))]
    source = "args_oap_3.2.4_stage_one_ko30"
cells = sum(float(r["nCell"]) for r in rows)
n_read = sum(int(float(r["nRead"])) for r in rows)
n16s = sum(float(r["n16S"]) for r in rows)
if not cells > 0:
    sys.exit(f"{SAMPLE}: nCell {cells}, no cell estimate")
os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
with open(OUT + ".part", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["run_accession", "marker_reads", "cells", "cells_source", "args_oap_nRead", "args_oap_n16S", "parts"])
    w.writerow([SAMPLE, "NA", f"{cells:.6f}", source, n_read, f"{n16s:.6f}", len(rows)])
os.replace(OUT + ".part", OUT)
print(f"{SAMPLE}: {cells:.6f} cells ({source})")
