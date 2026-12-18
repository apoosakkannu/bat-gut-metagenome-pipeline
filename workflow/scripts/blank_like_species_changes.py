"""Which cells change when the genus blank-like flag is replaced by the species flag, and why.

Every pair is a committed table (genus flag) and its new version (species flag) with the same rows in the same order.
Each differing cell is listed with the row's key columns and a reason: a per-animal flag cell names the animal and its
flagged-species share; a count cell names the added or removed animals it covers. Any change in a column that does
not carry the flag is an error, so a figure or table that moved for another reason stops the run. Captions are
compared sentence by sentence.

usage: blank_like_species_changes.py <settings json> <out cells tsv> <out captions tsv>
settings: changes (changes_vs_genus_rule.tsv), tables: [[label, old, new, [key columns]]], captions: [[label, old, new]],
          flag_columns, count_columns
"""
import csv
import json
import re
import sys

if len(sys.argv) != 4:
    sys.exit(__doc__)
S = json.loads(sys.argv[1])
OUT_CELLS, OUT_CAPTIONS = sys.argv[2:4]


def rd(path):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames, list(r)


_, ch = rd(S["changes"])
moved = {r["run_accession"]: r for r in ch if r["change"] != "unchanged"}
by_sample = {r["sample_id"]: r for r in moved.values()}
by_host = {}
for r in moved.values():
    by_host.setdefault(r["host_group"], []).append(r)
HOST_NAMES = {"mallard": ["Mallard"], "nathusius_bat": ["Nathusius bat", "Nathusius' bat", "Nathusius’ bat"],
              "blackbird": ["Black bird", "Blackbird"], "wood_pigeon": ["Wood pigeon"]}


def who(r):
    return f"{r['sample_id']} ({r['host_group']}, {r['change']}, flagged species {float(r['flagged_species_share']):.1%})"


cells = []
for label, old, new, keys in S["tables"]:
    f_old, r_old = rd(old)
    f_new, r_new = rd(new)
    if len(r_old) != len(r_new):
        sys.exit(f"{label}: {len(r_old)} rows before, {len(r_new)} after")
    for a, b in zip(r_old, r_new):
        if any(a[k] != b[k] for k in keys):
            sys.exit(f"{label}: row keys differ {[a[k] for k in keys]} / {[b[k] for k in keys]}")
        for c in f_new:
            if c not in a:
                continue  # added column, reported as a new column, not a change
            if a[c] == b[c]:
                continue
            row_ids = " ".join(f"{k}={a[k]}" for k in keys)
            if c in S["flag_columns"]:
                key = next((v for v in a.values() if v in moved or v in by_sample), None)
                if key is None:
                    sys.exit(f"{label}: flag column {c} changed on a row of no moved animal: {row_ids}")
                reason = who(moved.get(key) or by_sample[key])
            elif c in S["count_columns"]:
                hosts = [g for g, names in HOST_NAMES.items() if any(v in names for v in a.values())]
                rs = [r for g in hosts for r in by_host.get(g, [])] or list(moved.values())
                reason = "count now includes " + "; ".join(who(r) for r in rs)
            else:
                sys.exit(f"{label}: column {c} changed ({a[c]} -> {b[c]}) on {row_ids}; it does not carry the flag")
            cells.append({"table": label, "row": row_ids, "column": c, "genus_rule": a[c], "species_rule": b[c],
                          "reason": reason})
with open(OUT_CELLS, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["table", "row", "column", "genus_rule", "species_rule", "reason"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(cells)


def sentences(text):
    return [s.strip() for s in re.split(r"(?<=[.;])\s+|\n+", text) if s.strip()]


caps = []
for label, old, new in S["captions"]:
    a, b = sentences(open(old).read()), sentences(open(new).read())
    for s in b:
        if s not in a:
            caps.append({"caption": label, "change": "new text", "text": s})
    for s in a:
        if s not in b:
            caps.append({"caption": label, "change": "old text", "text": s})
with open(OUT_CAPTIONS, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["caption", "change", "text"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(caps)
summary = {}
for c in cells:
    summary[c["table"]] = summary.get(c["table"], 0) + 1
print(f"{len(cells)} changed cells: {summary}; caption sentences changed: {len(caps)}")
