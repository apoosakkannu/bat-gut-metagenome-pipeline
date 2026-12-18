"""Function summary of the 509 bacterial analysis bins by host group.

One row per host group (mallard, Nathusius' bat, blackbird, wood pigeon) and one `all` row. Built from
results/bin_function_table/bin_function_table.tsv only (the 517 analysis-set bins minus the 8 non-bacterial ones);
the unfiltered columns are used, not the `_bacteria_only` twins. Nothing is re-called.

Columns
- bins, and insufficient_evidence_bins (bin_roles rule; these bins are still counted everywhere below).
- <group>_bins: bins with `<group>_present` = 1, for the eight function groups of config/function_catalogue.tsv
  (presence as the function table calls it, including the plant_growth_benefit group rule).
- <class>_specialist_bins: five per-bin classes, independent, so a bin can be in several or none:
  chitinase, plant_polymer, mucin = the function table's specialist calls (config bin_function_table.specialist:
  >= 2 GH18/GH19 genes, or 1 with CBM5/CBM12; >= 3 cellulose + hemicellulose + pectin CAZyme genes; >= 3
  GH20/GH29/GH33/GH95 genes);
  fermenter = `fermentation_scfa_present` (buk + ptb butyrate route, pduC + pduP propanediol route, or mmdA
  succinate route);
  vitamin_synthesiser = `vitamin_cofactor_supply_present` (>= 3 complete B-vitamin KEGG modules, or >= 1 complete
  menaquinone module).
  specialist_any_bins and specialist_none_bins count bins in at least one / none of the five.
- <set>_genes_per_mb_median / _min / _max: genes per megabase of bin sequence (genes / size_bp * 1e6), over every
  bin of the row, zeros included. chitinase = GH18 + GH19; plant_cell_wall = cellulose (GH5/6/8/9/12/44/45/48),
  hemicellulose (GH10/11/43/51) and pectin (GH28, PL1/2/3/9/10/11, CE8) families; mucin = host glycan and mucin
  foraging GH20/GH29/GH33/GH95. Rounded to 2 decimals. <set>_bins_with_genes counts the bins with at least one
  such gene, since most bins have none and the median is then 0.

usage: make_function_summary.py <bin_function_table.tsv> <out tsv> [expected bins, default 509]
"""
import csv
import statistics
import sys

BFT, OUT = sys.argv[1:3]

HOST_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
EXPECTED_BINS = int(sys.argv[3]) if len(sys.argv) > 3 else 509
GROUPS = ["carbohydrate_use", "fermentation_scfa", "vitamin_cofactor_supply", "plant_growth_benefit",
          "host_interface", "virulence_related", "defence_and_resistance", "mobile_genetic_elements"]
SPECIALISTS = {
    "chitinase": "chitinase_specialist",
    "plant_polymer": "plant_polymer_specialist",
    "mucin": "mucin_specialist",
    "fermenter": "fermentation_scfa_present",
    "vitamin_synthesiser": "vitamin_cofactor_supply_present",
}
DENSITY = {
    "chitinase": ["fn_chitin_cazy_count"],
    "plant_cell_wall": ["fn_cellulose_cazy_count", "fn_hemicellulose_cazy_count", "fn_pectin_cazy_count"],
    "mucin": ["fn_host_glycan_mucin_cazy_count"],
}
# The function table's own totals, checked against the family counts above.
DENSITY_CHECK = {"chitinase": "chitinase_genes", "plant_cell_wall": "plant_polymer_genes", "mucin": "mucin_genes"}

rows = list(csv.DictReader(open(BFT, newline=""), delimiter="\t"))
if len(rows) != EXPECTED_BINS:
    sys.exit(f"{len(rows)} bins in {BFT}, expected {EXPECTED_BINS}")
if {r["gtdb_domain"] for r in rows} != {"Bacteria"}:
    sys.exit("non-bacterial bin in the function table")
if {r["host_group"] for r in rows} - set(HOST_ORDER):
    sys.exit(f"unknown host group: {sorted({r['host_group'] for r in rows} - set(HOST_ORDER))}")

flag = {"0": 0, "1": 1}
for r in rows:
    size = int(r["size_bp"])
    if size <= 0:
        sys.exit(f"{r['bin_id']}: size_bp {size}")
    r["_density"] = {}
    for name, cols in DENSITY.items():
        genes = sum(int(r[c]) for c in cols)
        if genes != int(r[DENSITY_CHECK[name]]):
            sys.exit(f"{r['bin_id']}: {name} family sum {genes} != {DENSITY_CHECK[name]} {r[DENSITY_CHECK[name]]}")
        r["_density"][name] = genes / size * 1e6
    r["_spec"] = {k: flag[r[c]] for k, c in SPECIALISTS.items()}


def summarise(label, sub):
    out = {"host_group": label, "bins": len(sub),
           "insufficient_evidence_bins": sum(flag[r["insufficient_evidence"]] for r in sub)}
    for g in GROUPS:
        out[f"{g}_bins"] = sum(flag[r[f"{g}_present"]] for r in sub)
    for k in SPECIALISTS:
        out[f"{k}_specialist_bins"] = sum(r["_spec"][k] for r in sub)
    out["specialist_any_bins"] = sum(any(r["_spec"].values()) for r in sub)
    out["specialist_none_bins"] = len(sub) - out["specialist_any_bins"]
    for name in DENSITY:
        vals = [r["_density"][name] for r in sub]
        out[f"{name}_bins_with_genes"] = sum(v > 0 for v in vals)
        out[f"{name}_genes_per_mb_median"] = f"{statistics.median(vals):.2f}"
        out[f"{name}_genes_per_mb_min"] = f"{min(vals):.2f}"
        out[f"{name}_genes_per_mb_max"] = f"{max(vals):.2f}"
    return out


table = [summarise(h, [r for r in rows if r["host_group"] == h]) for h in HOST_ORDER]
table.append(summarise("all", rows))
if sum(t["bins"] for t in table[:-1]) != EXPECTED_BINS:
    sys.exit("host-group bins do not add up")

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(table)
for t in table:
    print(t["host_group"], t["bins"], file=sys.stderr)
