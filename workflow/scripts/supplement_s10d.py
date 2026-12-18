"""Supplementary Table S10d: acquired resistance genes version 5, mallards against Nathusius' bats.

The animal is the unit; acquired genes are those of acquired genes version 5 (version 4 without mphB) on
bacteria-only contigs, from results/manuscript/acquired_v5_by_animal.tsv. Two comparisons, each on all animals and
on animals with at least `load_low` and at least `load_high` bacterial cell equivalents (S1 cell_equivalents):
  1 animals carrying at least one acquired gene     Fisher's exact test, two-sided; odds ratio with a 95% Wald
                                                    interval (0.5 added to every cell when one is zero)
  2 distinct acquired genes per animal              Mann-Whitney U, two-sided; Cliff's delta with Cliff's 95%
                                                    consistent-variance interval
Holm-Bonferroni correction over the six rows of S10d (S10d is corrected on its own). The statistics are imported
from supplement_s10.py (path given on the command line), so S10 and S10d use the same code.

An odds ratio above 1 and a positive Cliff's delta mean the mallards are higher.

usage: supplement_s10d.py @<settings json> <supplement_s10.py> <supplement dir>
"""
import csv
import importlib.util
import json
import statistics
import sys

M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
BY_ANIMAL_HOST = {"Mallard": M, "Nathusius' bat": B}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def die(msg):
    sys.exit(f"S10d: {msg}")


def load_statistics(path):
    """supplement_s10.py as a module: fisher_exact, odds_ratio_ci, mann_whitney, cliffs_delta_ci, holm, fmt..."""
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

    # --- acquired genes version 5 per animal
    genes = {}
    for r in rd(settings["by_animal"]):
        host = BY_ANIMAL_HOST.get(r["host_group"])
        if host is None:
            continue
        run = r["run_accession"]
        if host_of.get(run) != host:
            die(f"{run}: {r['host_group']} in by_animal, {host_of.get(run)} in S1")
        g = {x for x in r["acquired_genes_contig"].split(";") if x}
        if len(g) != int(r["acquired_genes_contig_n"]) or bool(g) != (r["carrier_v3"] == "1"):
            die(f"{run}: gene list, count and carrier flag disagree")
        if any(x in g for x in settings["excluded_units"]):
            die(f"{run}: an excluded unit is still in the acquired set")
        genes[run] = g
    if set(genes) != set(host_of):
        die(f"{len(set(host_of) - set(genes))} S1 animals missing from by_animal")

    rows = []
    for subset, floor in subsets:
        m = sorted(r for r, h in host_of.items() if h == M and load[r] >= floor)
        b = sorted(r for r, h in host_of.items() if h == B and load[r] >= floor)
        gene_lists = {"mallard_genes": ";".join(sorted(set().union(*[genes[r] for r in m]), key=str.lower)),
                      "bat_genes": ";".join(sorted(set().union(*[genes[r] for r in b]), key=str.lower))}

        a, c = sum(1 for r in m if genes[r]), sum(1 for r in b if genes[r])
        tab = (a, len(m) - a, c, len(b) - c)
        or_, lo, hi, corrected = st.odds_ratio_ci(*tab)
        rows.append({
            "comparison_id": "1_acquired_v5_carriers",
            "comparison": "Animals carrying at least one acquired resistance gene (acquired genes v5)",
            "unit": "animals", "subset": subset, "test": "Fisher's exact test, two-sided",
            "mallard_n": len(m), "bat_n": len(b),
            "mallard_summary": f"{a}/{len(m)} ({100.0 * a / len(m):.1f}%)",
            "bat_summary": f"{c}/{len(b)} ({100.0 * c / len(b):.1f}%)",
            "mallard_value": st.fmt(100.0 * a / len(m), 1), "bat_value": st.fmt(100.0 * c / len(b), 1),
            "statistic": "NA", "p_value": st.fisher_exact(*tab),
            "effect_measure": "odds ratio (mallard vs bat)",
            "effect": st.fmt(or_), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi), **gene_lists,
            "note": "acquired genes version 5 (version 4 without mphB) on bacteria-only contigs"
                    + ("; 0.5 added to every cell of the odds ratio (a cell was zero)" if corrected else "")})

        mv, bv = [len(genes[r]) for r in m], [len(genes[r]) for r in b]
        u, p, how = st.mann_whitney(mv, bv)
        d, dlo, dhi = st.cliffs_delta_ci(mv, bv)
        rows.append({
            "comparison_id": "2_acquired_v5_genes_per_animal",
            "comparison": "Distinct acquired resistance genes per animal (acquired genes v5)",
            "unit": "genes per animal", "subset": subset, "test": f"Mann-Whitney U, two-sided ({how})",
            "mallard_n": len(m), "bat_n": len(b),
            "mallard_summary": st.med_range(mv, 1), "bat_summary": st.med_range(bv, 1),
            "mallard_value": st.fmt(statistics.median(mv), 1), "bat_value": st.fmt(statistics.median(bv), 1),
            "statistic": f"{u:g}", "p_value": p,
            "effect_measure": "Cliff's delta (mallard vs bat)",
            "effect": st.fmt(d), "ci_low": st.fmt(dlo), "ci_high": st.fmt(dhi), **gene_lists,
            "note": "curated gene units of acquired genes version 5 on bacteria-only contigs; animals with none count 0"})

    for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
        r["p_holm"] = p

    cols = ["comparison_id", "comparison", "unit", "subset", "test", "mallard_n", "bat_n", "mallard_summary",
            "bat_summary", "mallard_value", "bat_value", "statistic", "p_value", "p_holm", "effect_measure",
            "effect", "ci_low", "ci_high", "mallard_genes", "bat_genes", "note"]
    with open(f"{out_dir}/S10d_acquired_v5_comparisons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in cols])

    dictionary = [
        ("comparison_id", "Stable identifier of the comparison; the same id appears once per sensitivity subset."),
        ("comparison", "What is compared between mallards and Nathusius' bats."),
        ("unit", "The unit each group value is in."),
        ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                   "equivalents (S1_samples.tsv cell_equivalents)."),
        ("test", "Fisher's exact test for the carrier proportion, Mann-Whitney U for the gene count, with how the "
                 "Mann-Whitney p was obtained (exact null distribution, or the tie-corrected normal approximation "
                 "with a continuity correction)."),
        ("mallard_n", "Mallards in the subset."),
        ("bat_n", "Nathusius' bats in the subset."),
        ("mallard_summary", "Mallards: carriers/n (%) for the proportion, median (min-max) for the gene count."),
        ("bat_summary", "Nathusius' bats, on the same basis."),
        ("mallard_value", "The single mallard figure tested: percentage carrying, or the median gene count."),
        ("bat_value", "The same figure for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats; NA for the Fisher rows."),
        ("p_value", "Two-sided p of the test in `test`, uncorrected."),
        ("p_holm", "Holm-Bonferroni adjusted p over the six rows of S10d."),
        ("effect_measure", "The effect size in `effect`, oriented mallard against bat: above 1 (odds ratio) or above "
                           "0 (Cliff's delta) means the mallards are higher."),
        ("effect", "Odds ratio, or Cliff's delta (2U/(n1 n2) - 1)."),
        ("ci_low", "Lower bound of the 95% interval: Wald interval on the log odds ratio (0.5 added to every cell "
                   "when one is zero), or Cliff's consistent-variance interval for the delta."),
        ("ci_high", "Upper bound of the same interval."),
        ("mallard_genes", "Distinct acquired gene units (version 5) over the mallards of the subset."),
        ("bat_genes", "The same for the bats."),
        ("note", "How the rows were defined."),
    ]
    with open(f"{out_dir}/S10d_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)
    print(f"S10d: {len(rows)} rows")


if __name__ == "__main__":
    main()
