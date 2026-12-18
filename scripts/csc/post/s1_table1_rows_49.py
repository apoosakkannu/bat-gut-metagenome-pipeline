"""Patch 49: the Table 1 row(s) each S1 column is counted for, added to that column's description.

  s1_table1_rows_49.py <table1_s1_columns.tsv> <S1.columns.tsv>

table1_s1_columns.tsv (written by table1_fig1_10e.py with `table_s1_columns`) has one line per Table 1 row and the S1
column(s) it is counted from; Table 1's caption no longer lists them. Each S1 column named there (as a whole word)
gets " Table 1: <row>; <row>." at the end of its description. Run by make_manuscript_folder.sh on the folder's copy of
the S1 column descriptions only, so S1 and its step are unchanged. Stops when a description already has the note or
an S1 column named for a row is not in the file. Standard library only.
"""
import csv
import os
import re
import sys


def main(rows_path, columns_path):
    with open(rows_path, newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    with open(columns_path, newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        fields, cols = list(r.fieldnames), list(r)
    names = [c["column"] for c in cols]
    used = {n: [x["table_1_row"] for x in rows if re.search(rf"(?<![\w]){re.escape(n)}(?![\w])", x["s1_columns"])]
            for n in names}
    unnamed = [x["table_1_row"] for x in rows if not any(x["table_1_row"] in v for v in used.values())]
    if unnamed:
        sys.exit(f"Table 1 rows with no S1 column of {columns_path}: {unnamed}")
    for c in cols:
        if " Table 1: " in c["description"]:
            sys.exit(f"{columns_path}: {c['column']} already names its Table 1 rows")
        if used[c["column"]]:
            c["description"] = c["description"].rstrip() + " Table 1: " + "; ".join(used[c["column"]]) + "."
    with open(columns_path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cols)
    os.replace(columns_path + ".part", columns_path)
    print(f"{sum(1 for v in used.values() if v)} S1 column descriptions name their Table 1 rows")


if __name__ == "__main__":
    main(*sys.argv[1:3])
