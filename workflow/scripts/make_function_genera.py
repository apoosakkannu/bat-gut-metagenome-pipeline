"""Function groups and specialist classes of the 509 bacterial analysis bins by host group, with the genera carrying them.

Same bins, groups and classes as make_function_summary.py (results/bin_function_table/bin_function_table.tsv, the
unfiltered columns): the eight function groups of config/function_catalogue.tsv (`<group>_present`) and the five
specialist classes (chitinase, plant_polymer, mucin, fermenter = fermentation_scfa_present, vitamin_synthesiser =
vitamin_cofactor_supply_present) plus specialist_any. One row per host group (mallard, Nathusius' bat, blackbird,
wood pigeon, then `all`) and group or class.

Columns
- host_group, kind (function_group / specialist_class), feature, host_group_bins, bins (bins with the feature),
  bins_pct (of host_group_bins, 1 decimal).
- genera: distinct GTDB genera (`gtdb_genus`) among those bins; bins_no_gtdb_genus: bins of the feature GTDB-Tk left
  without a genus. These are not ranked.
- top_genera: the ten genera with the most bins carrying the feature, `Genus (bins)` joined by `; `, ordered by bins
  then name. GTDB genus names are kept as written (e.g. Campylobacter_E). genera_tied_with_10th_not_listed counts
  genera left out that have as many bins as the tenth, so a cut through a tie is visible.

usage: make_function_genera.py <bin_function_table.tsv> <out tsv>
"""
import collections
import csv
import sys

BFT, OUT = sys.argv[1:3]

HOST_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
EXPECTED_BINS = 509
TOP = 10
GROUPS = ["carbohydrate_use", "fermentation_scfa", "vitamin_cofactor_supply", "plant_growth_benefit",
          "host_interface", "virulence_related", "defence_and_resistance", "mobile_genetic_elements"]
SPECIALISTS = {
    "chitinase": "chitinase_specialist",
    "plant_polymer": "plant_polymer_specialist",
    "mucin": "mucin_specialist",
    "fermenter": "fermentation_scfa_present",
    "vitamin_synthesiser": "vitamin_cofactor_supply_present",
}

rows = list(csv.DictReader(open(BFT, newline=""), delimiter="\t"))
if len(rows) != EXPECTED_BINS:
    sys.exit(f"{len(rows)} bins in {BFT}, expected {EXPECTED_BINS}")
if {r["gtdb_domain"] for r in rows} != {"Bacteria"}:
    sys.exit("non-bacterial bin in the function table")
if {r["host_group"] for r in rows} - set(HOST_ORDER):
    sys.exit(f"unknown host group: {sorted({r['host_group'] for r in rows} - set(HOST_ORDER))}")

flag = {"0": False, "1": True}
for r in rows:
    feats = {("function_group", g): flag[r[f"{g}_present"]] for g in GROUPS}
    spec = {("specialist_class", k): flag[r[c]] for k, c in SPECIALISTS.items()}
    feats.update(spec)
    feats[("specialist_class", "specialist_any")] = any(spec.values())
    r["_feats"] = feats
FEATURES = list(rows[0]["_feats"])

table = []
for host in HOST_ORDER + ["all"]:
    sub = [r for r in rows if host in ("all", r["host_group"])]
    for kind, feat in FEATURES:
        carriers = [r for r in sub if r["_feats"][(kind, feat)]]
        counts = collections.Counter(r["gtdb_genus"] for r in carriers if r["gtdb_genus"])
        ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        top = ranked[:TOP]
        tied = sum(1 for _, n in ranked[TOP:] if top and n == top[-1][1])
        table.append({
            "host_group": host, "kind": kind, "feature": feat, "host_group_bins": len(sub),
            "bins": len(carriers), "bins_pct": f"{100 * len(carriers) / len(sub):.1f}",
            "genera": len(counts), "bins_no_gtdb_genus": len(carriers) - sum(counts.values()),
            "top_genera": "; ".join(f"{g} ({n})" for g, n in top),
            "genera_tied_with_10th_not_listed": tied,
        })

total = {t["feature"]: t["bins"] for t in table if t["host_group"] == "all"}
for feat, n in total.items():
    if n != sum(t["bins"] for t in table if t["host_group"] != "all" and t["feature"] == feat):
        sys.exit(f"{feat}: host-group bins do not add up")

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(table)
print(len(table), "rows", file=sys.stderr)
