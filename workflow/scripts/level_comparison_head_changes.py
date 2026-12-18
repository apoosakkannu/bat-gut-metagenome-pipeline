"""results/level_comparison rebuilt at HEAD, against the committed tables, cell by cell.

Why. config/megares_curation.tsv gained its `carb` and `sfo` rows after results/level_comparison was last built,
so the committed tables still count those two gene units as acquired. The rebuild moves them (and `cgb`) into the
species-intrinsic set, under the curated unit names `blacarb7`, `blasfo1` and `cgb`. Nothing else in the rule's
inputs changed, so every other row reproduces.

This script does not rerun level_comparison.py - the rule does that into a directory of its own - it compares the
rebuilt tables with the committed ones and writes the differences out, one row per cell that moves, plus a
per-table summary. New files only: the committed results/level_comparison is read, never written.

usage: level_comparison_head_changes.py @<settings file> <out dir>
"""
import csv
import json
import os
import sys

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)

# The quantities the manuscript quotes, by the prefix of the column that carries them.
MANUSCRIPT = {
    "genes_reads": "genes called at read level (filtered)",
    "genes_reads_unfiltered": "genes called at read level (unfiltered)",
    "genes_contigs": "genes called on contigs",
    "genes_bins": "genes called in bins",
    "genes_bins_hq": "genes called in high-quality bins",
    "reads_only": "genes seen at read level only",
    "contigs_only": "genes seen on contigs only",
    "both": "genes seen at both levels",
    "in_bins": "genes also found in a bin",
    "in_hq_bins": "genes also found in a high-quality bin",
    "contigs_as_pct_of_reads": "contig genes as a percentage of read genes",
    "reads_genes_in_contigs_pct": "share of read genes recovered on contigs",
    "bins_as_pct_of_contigs": "share of contig genes recovered in bins",
    "reads_only_cpc_median": "median copies per cell of the reads-only genes",
    "reads_only_cpc_sum": "summed copies per cell of the reads-only genes",
}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def manuscript_label(column):
    base = column[:-len("_bacteria_only")] if column.endswith("_bacteria_only") else column
    label = MANUSCRIPT.get(base, "")
    if label and column.endswith("_bacteria_only"):
        label += " (bacteria-only contig pass)"
    return label


changes, summary = [], []
for name, keys in S["tables"]:
    key_cols = keys.split(",")
    old_rows, new_rows = rd(f"{S['committed']}/{name}"), rd(f"{S['rebuilt']}/{name}")
    old = {tuple(r[k] for k in key_cols): r for r in old_rows}
    new = {tuple(r[k] for k in key_cols): r for r in new_rows}
    cells = 0
    for key in sorted(set(old) | set(new)):
        a, b = old.get(key), new.get(key)
        if a is None or b is None:
            changes.append({"table": name, "key": " | ".join(key), "column": "(whole row)",
                            "committed": "" if a is None else "present", "rebuilt": "" if b is None else "present",
                            "manuscript_quantity": "a gene unit moved between gene sets"})
            cells += 1
            continue
        for column in a:
            if a[column] != b[column]:
                changes.append({"table": name, "key": " | ".join(key), "column": column,
                                "committed": a[column], "rebuilt": b[column],
                                "manuscript_quantity": manuscript_label(column)})
                cells += 1
    moved_keys = len({(c["table"], c["key"]) for c in changes if c["table"] == name})
    summary.append({"table": name, "rows_committed": len(old_rows), "rows_rebuilt": len(new_rows),
                    "rows_changed": moved_keys, "cells_changed": cells})

wr(f"{OUT}/level_comparison_head_changes.tsv",
   ["table", "key", "column", "committed", "rebuilt", "manuscript_quantity"], changes)
wr(f"{OUT}/level_comparison_head_summary.tsv", list(summary[0]), summary)

quantities = sorted({c["manuscript_quantity"] for c in changes if c["manuscript_quantity"]})
wr(f"{OUT}/level_comparison_head_manuscript_quantities.tsv", ["manuscript_quantity", "cells_changed", "tables"],
   [{"manuscript_quantity": q,
     "cells_changed": sum(1 for c in changes if c["manuscript_quantity"] == q),
     "tables": "; ".join(sorted({c["table"] for c in changes if c["manuscript_quantity"] == q}))}
    for q in quantities])

for s in summary:
    print(s["table"], s["rows_changed"], "rows,", s["cells_changed"], "cells")
print(len(quantities), "manuscript quantities move")
