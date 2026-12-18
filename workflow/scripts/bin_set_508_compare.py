"""Cell-level comparison of a 509/517-bin table and its `_508` rebuild (docs/bin_set_508/rebuild).

usage: bin_set_508_compare.py <item> <before tsv> <after tsv> <out tsv> [key column ...]

Rows are matched on the key columns (default: `bin_id`, else `run_accession` + `bin`, else the first column; made
unique by occurrence number). Writes one line
per difference: removed or added rows, and every changed cell with its before and after value and, when both are
numbers, the difference. Appends to <out tsv> (header written when the file is new). Prints a one-line summary.
"""
import csv
import gzip
import os
import sys

item, before, after, out = sys.argv[1:5]
keys = sys.argv[5:]
csv.field_size_limit(sys.maxsize)


def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        rows = list(r)
    return rows[0], rows[1:]


def keyed(header, rows):
    if keys:
        idx = [header.index(k) for k in keys]
    elif "bin_id" in header:
        idx = [header.index("bin_id")]
    elif "run_accession" in header and "bin" in header:
        idx = [header.index("run_accession"), header.index("bin")]
    else:
        idx = [0]
    seen, out_rows = {}, {}
    for row in rows:
        row = row + [""] * (len(header) - len(row))
        k = " | ".join(row[i] for i in idx)
        seen[k] = seen.get(k, 0) + 1
        if seen[k] > 1:
            k = f"{k} #{seen[k]}"
        out_rows[k] = dict(zip(header, row))
    return out_rows


def num(v):
    try:
        return float(v.rstrip("%"))
    except ValueError:
        return None


hb, rb = read(before)
ha, ra = read(after)
kb, ka = keyed(hb, rb), keyed(ha, ra)
lines = []
for c in hb:
    if c not in ha:
        lines.append((item, "", c, "column removed", "", ""))
for c in ha:
    if c not in hb:
        lines.append((item, "", c, "", "column added", ""))
for k in kb:
    if k not in ka:
        lines.append((item, k, "(row)", "present", "removed", ""))
for k in ka:
    if k not in kb:
        lines.append((item, k, "(row)", "absent", "added", ""))
n_cells = 0
for k in kb:
    if k in ka:
        for c in hb:
            if c in ha and kb[k][c] != ka[k][c]:
                x, y = num(kb[k][c]), num(ka[k][c])
                d = "" if x is None or y is None else f"{y - x:+.6g}"
                lines.append((item, k, c, kb[k][c], ka[k][c], d))
                n_cells += 1
new = not os.path.exists(out)
with open(out, "a", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    if new:
        w.writerow(["item", "row", "column", "before", "after", "difference"])
    w.writerows(lines)
rm = sum(1 for l in lines if l[4] == "removed")
add = sum(1 for l in lines if l[4] == "added")
print(f"{item}\trows_before={len(rb)}\trows_after={len(ra)}\trows_removed={rm}\trows_added={add}\tcells_changed={n_cells}")
