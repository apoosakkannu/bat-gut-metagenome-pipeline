"""The written report of the text-number registration: counts by status, every mismatch, and what cannot be
reproduced and why.

usage: manuscript_text_numbers_report.py <summary tsv> <filled tsv> <registry tsv> <tables tsv> <out md>
"""
import collections
import csv
import sys

csv.field_size_limit(10**9)


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(summary_path, filled_path, registry_path, tables_path, out_path):
    summary, filled, registry, tables = (rd(p) for p in (summary_path, filled_path, registry_path, tables_path))
    byq = {r["id"]: r for r in registry}
    L = []
    w = L.append
    w("# Numbers quoted in the manuscript text")
    w("")
    w("Every number of `docs/manuscript_text_numbers/manuscript_text_numbers_to_register.tsv` is registered with "
      "the table and column it comes from, the rule that writes that table, and whether the pipeline reproduces "
      "it. The cleaned tables are the reference; the unfiltered twin is used only where the number is explicitly "
      "about the unfiltered data. One quantity can be quoted in several places and then carries one id.")
    w("")
    w("## Counts by status")
    w("")
    w("| status | numbers in the text | distinct quantities |")
    w("| --- | --- | --- |")
    for r in summary:
        w(f"| {r['status']} | {r['text_rows']} | {r['quantities']} |")
    w("")
    w("- **reproduced**: the value is a cell, a row count or a distinct-value count of an existing table and "
      "agrees with the text as written.")
    w("- **new rule**: the value is computed from the tables by the new rules of "
      "`workflow/rules/manuscript_text_numbers.smk` (`results/manuscript_text_numbers/derived_quantities.tsv`, "
      "plus the two new tables) and agrees with the text.")
    w("- **mismatch**: a table gives the quantity, but not the value the text gives.")
    w("- **parameter**: not a data value (a threshold, a table or figure label, a reference number, a sample or "
      "gene name, a date, a word count); linked to `config/manuscript_text_parameters.yaml`.")
    w("- **not reproducible**: no table in this checkout produces the number.")
    w("")
    w("## Mismatches")
    w("")
    mm = [r for r in filled if r["status"] == "mismatch"]
    if not mm:
        w("None.")
    else:
        w("| id | in the text | from the table | quantity | source |")
        w("| --- | --- | --- | --- | --- |")
        for r in sorted(mm, key=lambda x: x["id"]):
            src = r["source_table_and_column (pipeline)"].split(" :: ")[0]
            w(f"| {r['id']} | {r['value']} | {r['table_value']} | `{r['quantity_id']}` | {src} |")
        w("")
        for r in sorted(mm, key=lambda x: x["id"]):
            if r.get("note"):
                w(f"- `{r['quantity_id']}` ({r['id']}, text {r['value']}, table {r['table_value']}): {r['note']}")
    w("")
    w("## Numbers that cannot be reproduced")
    w("")
    nr = [r for r in registry if r["status"] == "not reproducible"]
    w(f"{len(nr)} quantities, quoted in "
      f"{sum(1 for r in filled if r['status'] == 'not reproducible')} places. Grouped by reason:")
    w("")
    groups = collections.defaultdict(list)
    for r in nr:
        groups[r["note"] or "no reason recorded"].append(r["id"].replace("text.", ""))
    for reason, ids in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        w(f"- **{len(ids)}** – {reason}")
        w(f"  - {', '.join(sorted(ids))}")
    w("")
    w("## Source tables and their rules")
    w("")
    norule = [t for t in tables if t["rule"].startswith("none")]
    w(f"{len(tables)} source tables; {len(norule)} of them are written by no rule of this workflow:")
    w("")
    for t in norule:
        w(f"- `{t['path']}` – {t['rule']}")
    w("")
    w("Numbers taken from those tables are reported as reproduced or new rule, because the value is in the "
      "repository and the registry rebuilds from it, but the table itself is not rebuildable here.")
    w("")
    with open(out_path, "w") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:6])
