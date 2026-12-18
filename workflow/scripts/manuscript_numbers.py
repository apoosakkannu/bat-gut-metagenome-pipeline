"""The numbers registry: one row per quoted number, built from the tables only.

Two sources, both read from the released tables, never typed in:
  - every numeric cell of every main table (cleaned file and, where it has one, its unfiltered twin): the printed
    tables are quoted whole. A cell is numeric when it is a number, a percentage, a thousands-separated count, an
    `a/b` fraction or a number followed by a bracketed number (`119 (107)`); each part becomes its own row.
  - the `numbers:` list of config/manuscript.yaml: numbers quoted from supplementary tables (count of rows, distinct
    values, one cell).
Table labels come from the numbering file (config/table_numbers.yaml, else the template; column `numbering`).

Columns: id, value, unit, table (printed label), deliverable, source_table (file), source_column, source_row,
rule (the rule that writes the file), state (cleaned | unfiltered), numbering.

usage: manuscript_numbers.py <spec json> <out.tsv>
"""
import csv
import gzip
import json
import re
import sys

csv.field_size_limit(10**9)
NUM = r"-?\d[\d,]*(?:\.\d+)?"
PATTERNS = [
    (re.compile(rf"^({NUM})%?$"), ["value"]),
    (re.compile(rf"^({NUM})\s*/\s*({NUM})(?:\s*\(({NUM})%\))?$"), ["numerator", "denominator", "percent"]),
    (re.compile(rf"^({NUM})\s*\(({NUM})(?:\s*[-–]\s*({NUM}))?\)$"), ["value", "bracket", "bracket_high"]),
]


def rd(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def parse(cell):
    cell = (cell or "").strip()
    for pattern, names in PATTERNS:
        m = pattern.match(cell)
        if m:
            return [(n, g.replace(",", "")) for n, g in zip(names, m.groups()) if g is not None]
    return []


def unit_of(column):
    c = column.lower()
    if "pct" in c or "%" in c or "share" in c:
        return "percent"
    if c.startswith("carriers"):
        return "animals"
    if "bins" in c:
        return "bins"
    if "genes" in c:
        return "genes"
    if "hits" in c:
        return "hits"
    if "contigs" in c:
        return "contigs"
    if "mb" in c:
        return "Mb"
    return "count"


def slug(text):
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    spec = json.load(open(sys.argv[1]))
    out_path = sys.argv[2]
    labels, numbering = spec["labels"], spec["numbering"]
    rows, seen = [], set()

    def add(row):
        key = (row["id"], row["state"])
        if key in seen:
            sys.exit(f"duplicate number id {row['id']} ({row['state']})")
        seen.add(key)
        rows.append(row)

    for d in spec["main_tables"]:
        label = labels.get(d["id"]) or d["id"]
        for f in d["files"]:
            for state in ("cleaned", "unfiltered"):
                path = f.get(state)
                if not path or not path.endswith((".tsv", ".tsv.gz")):
                    continue
                table = rd(spec["paths"][path])
                if not table:
                    continue
                key_col = list(table[0].keys())[0]
                keys = [c for c in table[0].keys()]
                # Row key: the first column, plus the second when the first repeats (e.g. length tier + group).
                firsts = [r[key_col] for r in table]
                two = len(set(firsts)) < len(firsts)
                row_keys = [r[key_col] + (f" | {r[keys[1]]}" if two else "") for r in table]
                # Still not unique (one row per call, e.g. Table 5): number the rows.
                if len(set(row_keys)) < len(row_keys):
                    row_keys = [f"row {i + 1}: {k}" for i, k in enumerate(row_keys)]
                for r, row_key in zip(table, row_keys):
                    for col in keys[1 if not two else 2:]:
                        for part, value in parse(r[col]):
                            nid = f"{d['id']}{('.' + f['part']) if f.get('part') else ''}.{slug(row_key)}.{slug(col)}"
                            if part != "value":
                                nid += f".{part}"
                            add({"id": nid, "value": value,
                                 "unit": "percent" if part == "percent" else ("animals" if part in ("numerator", "denominator") and col.startswith("carriers") else unit_of(col)),
                                 "table": label, "deliverable": d["id"], "source_table": path, "source_column": col,
                                 "source_row": row_key, "rule": spec["rules"].get(path, ""),
                                 "state": f.get("state", state) if state == "cleaned" else state,
                                 "numbering": numbering})

    for n in spec["numbers"]:
        table = rd(spec["paths"][n["file"]])
        where = n.get("where") or {}

        def ok(r):
            for k, v in where.items():
                vals = v if isinstance(v, list) else [v]
                if k not in r:
                    sys.exit(f"{n['file']}: no column {k} (number {n['id']})")
                if r[k] not in [str(x) for x in vals]:
                    return False
            return True

        sel = [r for r in table if ok(r)]
        if n["type"] == "count":
            value, column, row = len(sel), "", json.dumps(where, ensure_ascii=False) if where else "all rows"
        elif n["type"] == "distinct":
            value, column, row = len({r[n["column"]] for r in sel}), n["column"], "distinct values"
        elif n["type"] == "cell":
            if len(sel) != 1:
                sys.exit(f"number {n['id']}: {len(sel)} rows of {n['file']} match {where}, need exactly one")
            value, column, row = sel[0][n["column"]], n["column"], json.dumps(where, ensure_ascii=False)
        else:
            sys.exit(f"number {n['id']}: unknown type {n['type']}")
        add({"id": n["id"], "value": value, "unit": n.get("unit", ""), "table": labels.get(n["table"]) or n["table"],
             "deliverable": n["table"], "source_table": n["file"], "source_column": column, "source_row": row,
             "rule": spec["rules"].get(n["file"], ""), "state": n["state"], "numbering": numbering})

    cols = ["id", "value", "unit", "table", "deliverable", "source_table", "source_column", "source_row", "rule",
            "state", "numbering"]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out_path}: {len(rows)} numbers")


if __name__ == "__main__":
    main()
