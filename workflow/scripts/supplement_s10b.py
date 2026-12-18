"""Supplementary Table S10b: animal-level comparisons between mallards and Nathusius' bats.

S10 compares representative bins (one per GTDB species per host group), so its bin rows treat bins as independent.
S10b makes the animal the unit. For every animal, over its bacterial analysis bins:
  share       % of its bins with at least one chitinase / plant cell wall / mucin-foraging gene (genes > 0, the S10
              bin-row rule)
  genes/Mb    the genes of that function per megabase, pooled: sum of genes / sum of bin bp over the animal's bins
Mallards (group 1) against Nathusius' bats (group 2), Mann-Whitney U, two-sided; Holm-Bonferroni correction over
every row of S10b; Cliff's delta with Cliff's 95% consistent-variance interval. Three subsets: all animals, animals
with at least `load_low` and at least `load_high` bacterial cell equivalents. Animals with no bacterial analysis bin
have no share and no density; they are left out of the test and counted per row.

Sources (existing tables only, nothing is recomputed):
  supplement/S1_samples.tsv                         animals (`group` sample), host, cell_equivalents
  results/stage3m_binning/analysis/all/bins.tsv     bin metadata of the high + medium analysis set: run_accession,
                                                    host, size_bp (bin_id = <run_accession>__<bin>)
  results/bin_function_table/bin_function_table.tsv the 509 bacterial analysis bins: chitinase_genes,
                                                    plant_polymer_genes, mucin_genes
The 8 analysis bins that are not in the function table (GTDB archaea, eukaryote-flagged) are not bacterial bins and
are left out. The statistics are imported from supplement_s10.py (path given on the command line).

A positive Cliff's delta means the mallards are higher.

usage: supplement_s10b.py @<settings json> <supplement_s10.py> <supplement dir>
"""
import csv
import importlib.util
import json
import statistics
import sys
from collections import defaultdict

M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
FUNCTIONS = (("chitinase", "chitinase_genes", "chitinase"),
             ("plant_cell_wall", "plant_polymer_genes", "plant cell wall"),
             ("mucin", "mucin_genes", "mucin-foraging"))


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def die(msg):
    sys.exit(f"S10b: {msg}")


def load_statistics(path):
    """supplement_s10.py as a module: mann_whitney, cliffs_delta_ci, holm, fmt, fmt_p, med_range."""
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    args = sys.argv[1:]
    if len(args) != 3 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    st = load_statistics(args[1])
    out_dir = args[2].rstrip("/")

    low, high = float(settings["load_low"]), float(settings["load_high"])
    subsets = [("all animals", 0.0),
               (f"cell equivalents >= {low:g}", low),
               (f"cell equivalents >= {high:g}", high)]

    # --- animals
    load, host_of = {}, {}
    for r in rd(settings["samples"]):
        if r["host"] not in HOSTS or r["group"] != "sample":
            continue
        host_of[r["run_accession"]] = r["host"]
        load[r["run_accession"]] = float(r["cell_equivalents"])
    for h in HOSTS:
        got = sum(1 for v in host_of.values() if v == h)
        if got != settings["expected_animals"][h]:
            die(f"{h}: {got} animals, expected {settings['expected_animals'][h]}")

    # --- bin metadata (analysis set) joined to the function table (bacterial bins)
    meta = {}
    for r in rd(settings["bin_metadata"]):
        meta[f"{r['run_accession']}__{r['bin']}"] = r
    bf = rd(settings["bin_function_table"])
    if len(bf) != settings["expected_bacterial_bins"]:
        die(f"{len(bf)} bins in the function table, expected {settings['expected_bacterial_bins']}")
    bins_of = defaultdict(list)
    for r in bf:
        m = meta.get(r["bin_id"])
        if m is None:
            die(f"{r['bin_id']}: in the function table but not in the bin metadata")
        if m["run_accession"] != r["run_accession"] or m["size_bp"] != r["size_bp"]:
            die(f"{r['bin_id']}: run or size_bp differ between the function table and the bin metadata")
        run = m["run_accession"]
        if run not in host_of:
            continue
        if m["host"] != host_of[run]:
            die(f"{r['bin_id']}: host {m['host']} in the bin metadata, {host_of[run]} in the sample sheet")
        size = int(m["size_bp"])
        if size <= 0:
            die(f"{r['bin_id']}: size_bp {size}")
        bins_of[run].append({"size_bp": size, **{name: int(r[col]) for name, col, _ in FUNCTIONS}})

    rows = []

    def add_rank(cid, measure, unit, subset, runs_m, runs_b, value, dec, note):
        with_m, with_b = [r for r in runs_m if bins_of[r]], [r for r in runs_b if bins_of[r]]
        m_vals, b_vals = [value(bins_of[r]) for r in with_m], [value(bins_of[r]) for r in with_b]
        u, p, how = st.mann_whitney(m_vals, b_vals)
        d, lo, hi = st.cliffs_delta_ci(m_vals, b_vals)
        no_m, no_b = len(runs_m) - len(with_m), len(runs_b) - len(with_b)
        rows.append({
            "comparison_id": cid, "comparison": measure, "unit": unit, "subset": subset,
            "test": f"Mann-Whitney U, two-sided ({how})",
            "mallard_n": len(m_vals), "bat_n": len(b_vals),
            "mallard_animals_no_bins": no_m, "bat_animals_no_bins": no_b,
            "mallard_bins": sum(len(bins_of[r]) for r in with_m), "bat_bins": sum(len(bins_of[r]) for r in with_b),
            "mallard_summary": st.med_range(m_vals, dec), "bat_summary": st.med_range(b_vals, dec),
            "mallard_value": f"{statistics.median(m_vals):.{dec}f}",
            "bat_value": f"{statistics.median(b_vals):.{dec}f}",
            "statistic": f"{u:g}", "p_value": p,
            "effect_measure": "Cliff's delta (mallard vs bat)",
            "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
            "note": note + (f"; {no_m + no_b} animal(s) with no bacterial analysis bin left out"
                            if no_m + no_b else ""),
        })

    for subset, floor in subsets:
        runs_m = sorted(r for r, h in host_of.items() if h == M and load[r] >= floor)
        runs_b = sorted(r for r, h in host_of.items() if h == B and load[r] >= floor)
        for name, _col, label in FUNCTIONS:
            add_rank(f"{name}_bin_share_per_animal", f"Share of the animal's bins with a {label} gene",
                     "% of bins", subset, runs_m, runs_b,
                     lambda bs, k=name: 100.0 * sum(1 for b in bs if b[k] > 0) / len(bs), 1,
                     "per animal over all its bacterial analysis bins; a bin counts with at least one gene")
            add_rank(f"{name}_genes_per_mb_per_animal", f"{label.capitalize()} genes per megabase, pooled per animal",
                     "genes/Mb", subset, runs_m, runs_b,
                     lambda bs, k=name: 1e6 * sum(b[k] for b in bs) / sum(b["size_bp"] for b in bs), 2,
                     "sum of genes / sum of bin bp over the animal's bacterial analysis bins")

    for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
        r["p_holm"] = p

    cols = ["comparison_id", "comparison", "unit", "subset", "test", "mallard_n", "bat_n",
            "mallard_animals_no_bins", "bat_animals_no_bins", "mallard_bins", "bat_bins", "mallard_summary",
            "bat_summary", "mallard_value", "bat_value", "statistic", "p_value", "p_holm", "effect_measure",
            "effect", "ci_low", "ci_high", "note"]
    with open(f"{out_dir}/S10b_animal_level_comparisons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in cols])

    dictionary = [
        ("comparison_id", "Stable identifier of the comparison; the same id appears once per sensitivity subset."),
        ("comparison", "What is compared between mallards and Nathusius' bats, with the animal as the unit."),
        ("unit", "The unit of the per-animal value: % of the animal's bins, or genes per megabase."),
        ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                   "equivalents (S1_samples.tsv cell_equivalents)."),
        ("test", "Mann-Whitney U, two-sided, with how the p was obtained (exact null distribution, or the "
                 "tie-corrected normal approximation with a continuity correction); same implementation as S10."),
        ("mallard_n", "Mallards tested: animals in the subset with at least one bacterial analysis bin."),
        ("bat_n", "Nathusius' bats tested, on the same basis."),
        ("mallard_animals_no_bins", "Mallards in the subset left out because they have no bacterial analysis bin."),
        ("bat_animals_no_bins", "Nathusius' bats in the subset left out for the same reason."),
        ("mallard_bins", "Bacterial analysis bins (high- or medium-quality, in the function table) of the tested "
                         "mallards."),
        ("bat_bins", "The same for the tested bats."),
        ("mallard_summary", "Median (min-max) of the per-animal values of the mallards."),
        ("bat_summary", "The same for the bats."),
        ("mallard_value", "Median of the per-animal values of the mallards (the figure the test compares)."),
        ("bat_value", "The same for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats."),
        ("p_value", "Two-sided p of the test, uncorrected."),
        ("p_holm", "Holm-Bonferroni adjusted p over every row of S10b (all six comparisons and all three subsets "
                   "corrected together; S10 is corrected separately)."),
        ("effect_measure", "Cliff's delta, oriented mallard against bat: above 0 means the mallards are higher."),
        ("effect", "Cliff's delta (the rank-biserial correlation, 2U/(n1 n2) - 1)."),
        ("ci_low", "Lower bound of Cliff's 95% consistent-variance interval for the delta."),
        ("ci_high", "Upper bound of the same interval."),
        ("note", "How the per-animal value was defined, and the animals left out."),
    ]
    with open(f"{out_dir}/S10b_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)

    print(f"S10b: {len(rows)} rows, {len(subsets)} subsets, mallards with bins "
          f"{sum(1 for r, h in host_of.items() if h == M and bins_of[r])}/{settings['expected_animals'][M]}, "
          f"bats with bins {sum(1 for r, h in host_of.items() if h == B and bins_of[r])}/"
          f"{settings['expected_animals'][B]}")


if __name__ == "__main__":
    main()
