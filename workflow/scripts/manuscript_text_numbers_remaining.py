"""What became of the numbers `manuscript_text_numbers` could not reproduce.

Reads the registry of commit 7766c57 and `config/manuscript_text_numbers_remaining.tsv`, the disposition of
every quantity it marked `not reproducible`, and writes one row per quantity and one row per place in the
text. Three dispositions:

  rule_written    a rule of this repository now produces the number; the table and the column are named
  literature      a value quoted from a cited publication, with the reference number of the same sentence
  missing_input   no rule can produce it here; the exact missing input is named

The join is checked both ways: every `not reproducible` quantity must have a disposition, no disposition may
name a quantity that is not one, and `rule_written` must name a table and a column.

usage: manuscript_text_numbers_remaining.py <registry> <rows> <disposition> <quantities out> <rows out>
"""
import collections
import csv
import os
import sys

NOT_REPRODUCIBLE = "not reproducible"
RULE_WRITTEN = "rule_written"
DISPOSITIONS = {RULE_WRITTEN, "literature", "missing_input"}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows", file=sys.stderr)


def main(registry_path, rows_path, disposition_path, out_quant, out_rows):
    registry = {r["id"]: r for r in rd(registry_path)}
    remaining = {qid: r for qid, r in registry.items() if r["status"] == NOT_REPRODUCIBLE}
    disp = {r["quantity_id"]: r for r in rd(disposition_path)}

    missing = sorted(set(remaining) - set(disp))
    extra = sorted(set(disp) - set(remaining))
    bad = sorted(q for q, r in disp.items() if r["disposition"] not in DISPOSITIONS)
    unnamed = sorted(q for q, r in disp.items()
                     if r["disposition"] == RULE_WRITTEN and not (r["new_table"] and r["new_column"]))
    problems = []
    if missing:
        problems.append(f"{len(missing)} quantities have no disposition: {', '.join(missing)}")
    if extra:
        problems.append(f"{len(extra)} dispositions name a quantity that is reproducible: "
                        f"{', '.join(extra)}")
    if bad:
        problems.append(f"{len(bad)} unknown dispositions: {', '.join(bad)}")
    if unnamed:
        problems.append(f"{len(unnamed)} rule_written rows name no table and column: {', '.join(unnamed)}")
    if problems:
        sys.exit("manuscript_text_numbers_remaining: " + "; ".join(problems))

    quant = []
    for qid in sorted(remaining):
        reg, d = remaining[qid], disp[qid]
        quant.append(dict(
            quantity_id=qid, text_values=reg["text_values"], text_rows=reg["text_rows"],
            unit=reg["unit"], topic=reg.get("table", ""),
            disposition=d["disposition"], rule=d["rule"], new_table=d["new_table"],
            new_column=d["new_column"], missing_input=d["missing_input"], reference=d["reference"],
            disposition_note=d["note"], registry_note=reg["note"]))
    wr(out_quant, ["quantity_id", "text_values", "text_rows", "unit", "topic", "disposition", "rule",
                   "new_table", "new_column", "missing_input", "reference", "disposition_note",
                   "registry_note"], quant)

    by_quant = {q["quantity_id"]: q for q in quant}
    rows = []
    for r in rd(rows_path):
        qid = f"text.{r['quantity_id']}" if not r["quantity_id"].startswith("text.") else r["quantity_id"]
        q = by_quant.get(qid)
        if not q:
            continue
        rows.append(dict(row=r["row"], text_row=r["id"], value=r["value"], **q))
    wr(out_rows, ["row", "text_row", "value", "quantity_id", "disposition", "rule", "new_table",
                  "new_column", "missing_input", "reference", "disposition_note"], rows)

    counts = collections.Counter(q["disposition"] for q in quant)
    row_counts = collections.Counter(r["disposition"] for r in rows)
    print("quantities: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
          + f", total {len(quant)}", file=sys.stderr)
    print("places in the text: " + ", ".join(f"{k} {v}" for k, v in sorted(row_counts.items()))
          + f", total {len(rows)}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:6])
