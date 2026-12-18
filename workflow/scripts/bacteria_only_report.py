"""What the bacteria-only contig filter drops, per host group.

One row per host group, source table and column that the filter changed: the old value, the bacteria-only
value, the fall and its percentage. Everything is read back off the merged tables, so the report cannot
disagree with them.

Three kinds of row:
  contigs   from results/contig_domain/contig_domain_summary.tsv - contigs and bases dropped per host group,
            split by domain, with the kept but flagged unclassified contigs beside them.
  hits      every numeric column of a per-host-group table whose `_bacteria_only` twin is lower.
  genes     every list column whose `_bacteria_only` twin lost entries; `dropped_items` names them.

A table argument is `<host column>:<table>` for a table that already has one row per host group, or
`sum:<host column>:<table>` for a per-sample, per-bin or per-call table, whose rows are then summed (numbers)
or unioned (lists) within each host group.

usage: bacteria_only_report.py <contig domain summary> <out tsv> [sum:]<host column>:<table> ...
"""
import csv
import sys

summary_tsv, out_tsv = sys.argv[1:3]
TABLES = []
for arg in sys.argv[3:]:
    if arg.startswith("sum:"):
        col, path = arg[4:].split(":", 1)
        TABLES.append((col, path, True))
    else:
        col, path = arg.split(":", 1)
        TABLES.append((col, path, False))
SUFFIX = "_bacteria_only"
csv.field_size_limit(10 ** 9)
rows = []


def read(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames or [], list(reader)


def fmt(value):
    """A summed number as text, keeping whole numbers whole (base pairs must not become 6.5e+08)."""
    return str(int(value)) if float(value).is_integer() else repr(round(value, 6))


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def items(value):
    """A list column's entries; these tables use `,` or `;` and never both in one column."""
    sep = ";" if ";" in value else ","
    return {v for v in value.split(sep) if v}


# --- contigs ---------------------------------------------------------------------------
_cols, summary = read(summary_tsv)
for row in summary:
    if row["level"] != "host_group":
        continue
    for col in ("contigs", "contigs_bp"):
        total = int(row[col])
        dropped = int(row["contigs_dropped" if col == "contigs" else "bp_dropped"])
        rows.append({"host_group": row["name"], "table": "contig_domain_summary.tsv", "kind": "contigs",
                     "column": col, "value": total, "value_bacteria_only": total - dropped,
                     "dropped": dropped, "dropped_pct": round(100 * dropped / total, 4) if total else "",
                     "dropped_items": ""})
    for label in ("eukaryota", "archaea", "viruses"):
        rows.append({"host_group": row["name"], "table": "contig_domain_summary.tsv", "kind": "contigs",
                     "column": f"contigs_{label}", "value": int(row[f"contigs_{label}"]),
                     "value_bacteria_only": 0, "dropped": int(row[f"contigs_{label}"]),
                     "dropped_pct": 100.0 if int(row[f"contigs_{label}"]) else "", "dropped_items": ""})
    rows.append({"host_group": row["name"], "table": "contig_domain_summary.tsv", "kind": "contigs",
                 "column": "contigs_unclassified_kept_and_flagged", "value": int(row["contigs_unclassified"]),
                 "value_bacteria_only": int(row["contigs_unclassified"]), "dropped": 0, "dropped_pct": 0.0,
                 "dropped_items": ""})

# --- everything the merged per-host-group tables lost ------------------------------------
for host_col, path, summed in TABLES:
    cols, table = read(path)
    name = path.rsplit("/", 1)[-1]
    if summed:
        # One row per host group: numbers added up, lists unioned, over the table's rows.
        merged = {}
        for row in table:
            acc = merged.setdefault(row[host_col], {})
            for col in cols:
                if col == host_col:
                    continue
                value = row[col]
                num = number(value)
                # A column that is a number in some rows and a label or list in others (a blank, `NA`, a gene
                # name) is treated as a list throughout, so the two kinds never add up to a wrong total.
                if isinstance(acc.get(col), set) or (num is None and value != ""):
                    acc[col] = acc.get(col) if isinstance(acc.get(col), set) else set()
                    acc[col].update(items(value))
                elif num is not None:
                    acc[col] = (acc.get(col) or 0.0) + num
                else:
                    acc.setdefault(col, 0.0)
        table = [{host_col: host,
                  **{c: (";".join(sorted(v)) if isinstance(v, set) else fmt(v)) for c, v in acc.items()}}
                 for host, acc in merged.items()]
        name = f"{name} (summed per host group)"
    for row in table:
        host = row[host_col]
        for col in cols:
            if col.endswith(SUFFIX) or col + SUFFIX not in cols:
                continue
            old, new = row[col], row[col + SUFFIX]
            if old == new:
                continue
            a, b = number(old), number(new)
            if a is not None and b is not None:
                if b >= a:
                    continue
                rows.append({"host_group": host, "table": name, "kind": "hits", "column": col, "value": old,
                             "value_bacteria_only": new, "dropped": fmt(a - b),
                             "dropped_pct": round(100 * (a - b) / a, 4) if a else "", "dropped_items": ""})
            else:
                lost = items(old) - items(new)
                if not lost:
                    continue
                rows.append({"host_group": host, "table": name, "kind": "genes", "column": col,
                             "value": len(items(old)), "value_bacteria_only": len(items(new)),
                             "dropped": len(lost), "dropped_pct": round(100 * len(lost) / len(items(old)), 4),
                             "dropped_items": ",".join(sorted(lost))})

fields = ["host_group", "table", "kind", "column", "value", "value_bacteria_only", "dropped", "dropped_pct",
          "dropped_items"]
with open(out_tsv, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print(f"{out_tsv}: {len(rows)} rows", file=sys.stderr)
