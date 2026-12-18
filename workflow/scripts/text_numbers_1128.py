"""Text-number register under the 27 Nov numbering, and the Figure 7 numbers (request of 28 Nov).

    python -I workflow/scripts/text_numbers_1128.py <filled register> <out dir>

<filled register> is the filled v3 list written by `manuscript_text_numbers_from_config`
(results/manuscript_text_numbers_from_config/manuscript_text_numbers_to_register_filled.tsv). Writes:

  register_v3_new_sources.tsv  every register row with `cited_sources_new` (the text's cited sources under the
                               27 Nov numbering, config/text_numbers_1128_cited_map.tsv) and `read_from_new`
                               (the released labels of the tables the register actually read the value from)
  cited_sources_map.tsv        each cited source once: old name, new name, rows, and the basis of the change
  source_tables_new_labels.tsv every alias of config/manuscript_text_tables_v3.tsv with its released label
  figure7_numbers.tsv          the Figure 7 numbers of config/text_numbers_1128_figure7.tsv against their tables

Labels come from config/manuscript.yaml (deliverable files) and config/table_numbers.yaml (printed labels).
"""
import csv
import os
import re
import sys

import yaml

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import manuscript_text_numbers_lib as L  # noqa: E402

FILLED, OUT = sys.argv[1], sys.argv[2]
CITED_MAP = "config/text_numbers_1128_cited_map.tsv"
FIG7 = "config/text_numbers_1128_figure7.tsv"
TABLES = "config/manuscript_text_tables_v3.tsv"
PATH_RE = re.compile(r"(?:supplement|results|docs)/[\w./-]+?\.tsv")


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


os.makedirs(OUT, exist_ok=True)
ms = yaml.safe_load(open("config/manuscript.yaml"))
labels = yaml.safe_load(open("config/table_numbers.yaml"))["labels"]
label_of_path = {}
for d in ms["deliverables"]:
    lab = labels.get(d["id"])
    for f in d["files"]:
        for state in ("cleaned", "unfiltered"):
            p = f.get(state)
            if p:
                part = f" {f['part']}" if f.get("part") else ""
                tag = "" if state == "cleaned" else " (unfiltered)"
                label_of_path.setdefault(p, f"{lab}{part}{tag}" if lab else f"{d['id']} (no number)")

cmap = {r["cited_v3"]: r for r in rd(CITED_MAP)}


def new_cited(s):
    return "; ".join(cmap[c]["cited_new"] if c in cmap else c for c in s.split("; ") if c)


# ---- 1. every register row ----
rows = rd(FILLED)
counts = {}
for r in rows:
    r["cited_sources_new"] = new_cited(r["cited_sources"])
    paths = []
    for p in PATH_RE.findall(r.get("source_table_and_column (pipeline)", "")):
        if p.startswith("results/manuscript_text_numbers/"):  # the derived table, its real source follows
            continue
        if p not in paths:
            paths.append(p)
    r["read_from"] = "; ".join(paths)
    r["read_from_new"] = "; ".join(label_of_path.get(p, "repository file (no number)") for p in paths)
    for c in r["cited_sources"].split("; "):
        if c:
            counts[c] = counts.get(c, 0) + 1
keep = ["id", "value", "context", "cited_sources", "cited_sources_new", "quantity_id", "status", "table_value",
        "read_from", "read_from_new"]
wr(f"{OUT}/register_v3_new_sources.tsv", rows, keep)

# ---- 2. each cited source once ----
mrows = []
for c in sorted(counts, key=lambda x: (not x.startswith("Fig"), not x.startswith("Table"), x)):
    m = cmap.get(c)
    mrows.append({"cited_v3": c, "cited_new": m["cited_new"] if m else c, "changed": "yes" if m and m["cited_new"] != c else "no",
                  "register_rows": counts[c], "basis": m["basis"] if m else "unchanged name"})
wr(f"{OUT}/cited_sources_map.tsv", mrows, ["cited_v3", "cited_new", "changed", "register_rows", "basis"])

# ---- 3. the register's source tables ----
trows = [{"alias": t["alias"], "path": t["path"], "released_as": label_of_path.get(t["path"], "repository file (no number)")}
         for t in rd(TABLES)]
wr(f"{OUT}/source_tables_new_labels.tsv", trows, ["alias", "path", "released_as"])

# ---- 4. the Figure 7 numbers ----
L.load_aliases(TABLES)
frows = []
for q in rd(FIG7):
    try:
        v = L.evaluate(q["expr"])
        tv, dec, _ = L.parse_text(q["text_value"])
        status = "reproduced" if L.agrees(float(v), tv, dec) else "mismatch"
    except Exception as e:  # noqa: BLE001
        v, status = f"{type(e).__name__}: {e}", "error"
    frows.append({**q, "table_value": v, "status": status,
                  "released_as": "; ".join(label_of_path.get(p, "repository file (no number)") for p in PATH_RE.findall(q["expr"]))})
wr(f"{OUT}/figure7_numbers.tsv", frows, ["quantity_id", "text_value", "table_value", "status", "unit", "released_as", "expr", "note"])
bad = [r["quantity_id"] for r in frows if r["status"] != "reproduced"]
print(f"{len(rows)} register rows; {sum(m['changed'] == 'yes' for m in mrows)} of {len(mrows)} cited sources renamed; "
      f"Figure 7: {len(frows) - len(bad)} of {len(frows)} reproduced" + (f", NOT: {bad}" if bad else ""))
