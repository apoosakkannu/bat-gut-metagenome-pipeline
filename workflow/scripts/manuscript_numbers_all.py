"""One registry for every quoted number: the table cells of `manuscript_numbers` and the text numbers of
`manuscript_text_numbers`, in one file with a `source` column saying which registry a row comes from.

usage: manuscript_numbers_all.py <table registry> <text registry> <out tsv>
"""
import csv
import sys

FIELDS = ["id", "value", "unit", "table", "deliverable", "source_table", "source_column", "source_row", "rule",
          "state", "numbering", "source", "kind", "status", "text_values", "text_rows", "note"]


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


if __name__ == "__main__":
    table_reg, text_reg, out = sys.argv[1:4]
    rows = []
    for r in rd(table_reg):
        r = dict(r)
        r["source"] = "table cell (rule manuscript_numbers)"
        rows.append(r)
    for r in rd(text_reg):
        r = dict(r)
        r["source"] = "manuscript text (rule manuscript_text_numbers)"
        rows.append(r)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FIELDS})
    print(f"{len(rows)} rows")
