"""Copy a table, or (first argument 0) copy it with the columns that depend on a step not yet in place set to NA (not 0)
and list them. Used for the plant lens of virulence_families (plant_taxa_contigs is patch 4: until then the family
table reads an empty plant-contig table, so its plant-lens counts would read as zeros).

usage: python -I set_na.py <0|1> <in tsv> <out tsv> <not-computed list tsv> <reason> <column prefix>...
"""
import csv
import shutil
import sys

csv.field_size_limit(10**9)
ready, src, dst, na_out, reason, prefixes = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6:]
with open(src, newline="") as h:
    r = csv.DictReader(h, delimiter="\t")
    cols, rows = list(r.fieldnames), list(r)
hit = [] if ready == "1" else [c for c in cols if c.startswith(tuple(prefixes))]
if ready == "1":
    shutil.copyfile(src, dst)
else:
    for row in rows:
        row.update({c: "NA" for c in hit})
    with open(dst, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
with open(na_out, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["table", "column", "reason"])
    for c in hit:
        w.writerow([dst.rsplit("/", 1)[-1], c, reason])
print(f"{dst}: {len(hit)} columns set to NA" if hit else f"{dst}: copied unchanged")
