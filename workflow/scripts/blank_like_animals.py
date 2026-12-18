"""Animals with a blank-like read profile (blank_audit_parts, part 2), one row per animal.

An animal is blank-like when the summed share of the `blank_genera` among its bacterial reads (Bracken genus level,
supplement/S3a_read_profiles.tsv) is >= `blank_like_share`, the definition of `blank_like_profile` in
blank_audit_parts.py. Columns: the animal (S1), its bacterial cell equivalents and load tier, low load (< `min_cells`),
the summed blank-genus share, the share of each blank genus, and its analysis bins (S4 via blank_audit_part2_bins.tsv):
all, in a blank genus, flagged. The two extraction blanks are not listed. Rows sorted by host group, then share.

usage: blank_like_animals.py <settings json> <out>
"""
import csv
import json
import sys
from collections import defaultdict

if len(sys.argv) != 3:
    sys.exit(__doc__)
S = json.loads(sys.argv[1])
OUT = sys.argv[2]
GENERA = list(S["blank_genera"])
MIN_CELLS, BL_SHARE = float(S["min_cells"]), float(S["blank_like_share"])
HOST_OF = {"Mallard": "mallard", "Black bird": "blackbird", "Nathusius bat": "nathusius_bat", "Wood pigeon": "wood_pigeon"}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


s1 = {r["run_accession"]: r for r in rd(S["s1"]) if r["group"] == "sample"}
genus_share = defaultdict(dict)
for r in rd(S["s3a"]):
    if r["rank"] == "genus":
        genus_share[r["run_accession"]][r["taxon"]] = float(r["share_of_bacterial_reads"])
bins = defaultdict(lambda: [0, 0, 0])
for r in rd(S["part2"]):
    b = bins[r["run_accession"]]
    b[0] += 1
    b[1] += r["blank_genus"] == "yes"
    b[2] += r["flag"] == "1"

rows = []
for run, a in s1.items():
    if run not in genus_share:
        sys.exit(f"{run}: no genus rows in S3a")
    gs = genus_share[run]
    share = sum(gs.get(g, 0.0) for g in GENERA)
    if share < BL_SHARE:
        continue
    cells = float(a["cell_equivalents"])
    row = {"run_accession": run, "sample_id": a["sample_id"], "host_group": HOST_OF[a["host"]],
           "cell_equivalents": a["cell_equivalents"], "load_tier": a["load_tier"],
           "low_load": "yes" if cells < MIN_CELLS else "no", "blank_genus_share": f"{share:.4f}"}
    for g in GENERA:
        row[f"share_{g}"] = f"{gs.get(g, 0.0):.4f}"
    row["analysis_bins"], row["blank_genus_bins"], row["flagged_bins"] = bins[run]
    rows.append(row)
rows.sort(key=lambda r: (r["host_group"], -float(r["blank_genus_share"]), r["run_accession"]))

fields = ["run_accession", "sample_id", "host_group", "cell_equivalents", "load_tier", "low_load", "blank_genus_share"]
fields += [f"share_{g}" for g in GENERA] + ["analysis_bins", "blank_genus_bins", "flagged_bins"]
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
counts = defaultdict(int)
for r in rows:
    counts[r["host_group"]] += 1
print(f"animals {len(s1)}, blank-like {len(rows)}: {dict(sorted(counts.items()))}")
