"""Put a table's bacteria-only rebuild beside the original, column by column.

Both files come from the same script: the first pass counts every contig, the second the same thing after the
bacteria-only contig filter (results/contig_domain). This merge writes one table in which every column of the
first pass is immediately followed by its second-pass counterpart, named `<column>_bacteria_only`, so no old
number moves or disappears. Rows are joined on the key columns; a row the filter empties keeps its key, its old
values and zeros or blanks in the new columns, and a row only the second pass has is an error.

The optional changes file lists every column whose value the filter lowered or altered, one row per key and
column, in a schema that does not depend on the table's own key columns (`key_columns` names them and `key`
joins their values with `|`), so the changes of several tables concatenate.

usage: bacteria_only_merge.py <all tsv> <bacteria-only tsv> <keys, comma separated> <out tsv> [<changes tsv>]
"""
import csv
import sys

all_tsv, bo_tsv, keys_arg, out_tsv = sys.argv[1:5]
changes_tsv = sys.argv[5] if len(sys.argv) > 5 else ""
KEYS = [k for k in keys_arg.split(",") if k]
SUFFIX = "_bacteria_only"
csv.field_size_limit(10 ** 9)


def read(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames or [], list(reader)


def numeric(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


all_cols, all_rows = read(all_tsv)
bo_cols, bo_rows = read(bo_tsv)
if all_cols != bo_cols:
    sys.exit(f"{all_tsv} and {bo_tsv} have different columns: "
             f"{sorted(set(all_cols) ^ set(bo_cols))}")
missing = [k for k in KEYS if k not in all_cols]
if missing:
    sys.exit(f"{all_tsv} has no key column {missing}")


def key_of(row):
    return tuple(row[k] for k in KEYS)


bo_by_key = {}
for row in bo_rows:
    k = key_of(row)
    if k in bo_by_key:
        sys.exit(f"{bo_tsv}: key {k} is not unique; pick key columns that identify a row")
    bo_by_key[k] = row
if len(bo_by_key) != len(bo_rows):
    sys.exit(f"{bo_tsv}: keys {KEYS} do not identify its rows")
seen = set()
for row in all_rows:
    k = key_of(row)
    if k in seen:
        sys.exit(f"{all_tsv}: key {k} is not unique; pick key columns that identify a row")
    seen.add(k)
extra = sorted(set(bo_by_key) - seen)
if extra:
    sys.exit(f"{bo_tsv} has {len(extra)} rows the unfiltered table does not, e.g. {extra[:3]}")

value_cols = [c for c in all_cols if c not in KEYS]
out_cols = []
for c in all_cols:
    out_cols.append(c)
    if c not in KEYS:
        out_cols.append(c + SUFFIX)

changes = []
with open(out_tsv, "w", newline="") as handle:
    writer = csv.DictWriter(handle, out_cols, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in all_rows:
        bo = bo_by_key.get(key_of(row))
        out = dict(row)
        fell = []
        for c in value_cols:
            old = row[c]
            if bo is not None:
                new = bo[c]
            else:
                # The filter emptied this row: a number becomes 0, a list or label becomes blank.
                new = "0" if numeric(old) is not None else ""
            out[c + SUFFIX] = new
            a, b = numeric(old), numeric(new)
            if a is not None and b is not None and b < a:
                fell.append((c, a, b))
            elif a is None and old != new:
                fell.append((c, old, new))
        writer.writerow(out)
        for c, old, new in fell:
            changes.append({"table": out_tsv.rsplit("/", 1)[-1],
                            "key_columns": "|".join(KEYS), "key": "|".join(key_of(row)),
                            "column": c,
                            "value": f"{old:g}" if isinstance(old, float) else old,
                            "value_bacteria_only": f"{new:g}" if isinstance(new, float) else new,
                            "dropped": f"{old - new:g}" if isinstance(old, float) else "",
                            "dropped_pct": round(100 * (old - new) / old, 4)
                            if isinstance(old, float) and old else ""})

if changes_tsv:
    cols = ["table", "key_columns", "key", "column", "value", "value_bacteria_only", "dropped", "dropped_pct"]
    with open(changes_tsv, "w", newline="") as handle:
        writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(changes)
print(f"{out_tsv}: {len(all_rows)} rows, {len(changes)} columns changed", file=sys.stderr)
