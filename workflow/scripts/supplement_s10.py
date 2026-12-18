"""Supplementary Table S10: group comparisons between mallards and Nathusius' bats.

Every comparison is mallard (group 1) against Nathusius' bat (group 2), run three ways: all animals of the two
groups, animals with at least `load_low` bacterial cell equivalents, and animals with at least `load_high`.

Comparisons (one row each per sensitivity subset):
  1 animals carrying at least one acquired resistance gene        proportion, Fisher's exact test
  2 distinct acquired resistance genes per animal                 count, Mann-Whitney U
  3 share of representative bins with a chitinase / plant cell wall / mucin-foraging gene (proportion, Fisher)
    and the genes per megabase of each of the three (count-like, Mann-Whitney), one representative bin per species
  4 human, animal and plant lens share per sample                 share, Mann-Whitney U

Sources (existing tables only, nothing is recomputed):
  supplement/S1_samples.tsv                      animals, host, cell_equivalents (the subset filter)
  results/resistome_curated/hits.tsv             acquired genes per animal: route contigs, curated_category
                                                 acquired, curated_headline 1, bacteria_only 1 (the Table 4 v2 rule)
  results/bin_function_table/bin_function_table.tsv
                                                 the 509 bacterial analysis bins: chitinase_genes,
                                                 plant_polymer_genes, mucin_genes, size_bp, gtdb_species
  supplement/S7a_lens_by_sample.tsv              bacterial_{human,animal,plant}_diagnostic_hits_bacteria_only
                                                 (strict `all` filter, PHI-base bacterial scope), share of their sum

Statistics, all implemented here because the workflow's python is the plain interpreter (no scipy):
  - Fisher's exact test, two-sided, by summing the hypergeometric probabilities of every table no more probable
    than the observed one. Effect size: odds ratio with a 95% Wald confidence interval on the log scale; 0.5 is
    added to every cell (Haldane-Anscombe) when any cell is zero, which is also what makes the interval finite.
  - Mann-Whitney U, two-sided. Without ties the exact null distribution is used (dynamic programming); with ties
    the normal approximation with the tie correction and a continuity correction. Effect size: Cliff's delta
    (= 2U/(n1 n2) - 1, the rank-biserial correlation) with Cliff's 95% consistent-variance interval.
  - Holm-Bonferroni correction over every row of the table (all comparisons and all three subsets together).

A positive Cliff's delta and an odds ratio above 1 mean the mallards are higher.

usage: supplement_s10.py @<settings json> <supplement dir>
"""
import csv
import json
import math
import statistics
import sys
from collections import defaultdict
from fractions import Fraction

M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
FUNCTIONS = (("chitinase", "chitinase_genes", "chitinase"),
             ("plant_cell_wall", "plant_polymer_genes", "plant cell wall"),
             ("mucin", "mucin_genes", "mucin-foraging"))
LENSES = ("human", "animal", "plant")
Z = 1.959963984540054  # two-sided 95%


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def die(msg):
    sys.exit(f"S10: {msg}")


# ---------------------------------------------------------------- statistics

def _logcomb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact(a, b, c, d):
    """Two-sided Fisher's exact p for [[a, b], [c, d]] (row 1 = mallard: a carriers, b not)."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    if min(r1, r2, c1, n - c1) < 0 or n == 0:
        die("empty contingency table")

    def prob(x):
        return math.exp(_logcomb(r1, x) + _logcomb(r2, c1 - x) - _logcomb(n, c1))

    lo, hi = max(0, c1 - r2), min(r1, c1)
    p_obs = prob(a)
    return min(1.0, sum(p for x in range(lo, hi + 1) if (p := prob(x)) <= p_obs * (1 + 1e-7)))


def odds_ratio_ci(a, b, c, d):
    """Odds ratio of [[a, b], [c, d]] with a 95% Wald interval; 0.5 added to every cell when one is zero."""
    corrected = min(a, b, c, d) == 0
    aa, bb, cc, dd = (x + 0.5 for x in (a, b, c, d)) if corrected else (a, b, c, d)
    or_ = (aa * dd) / (bb * cc)
    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    return or_, or_ * math.exp(-Z * se), or_ * math.exp(Z * se), corrected


def _u_statistic(x, y):
    """U of x against y, counting ties as half, and whether any value is tied across or within the samples."""
    u = 0.0
    for xi in x:
        for yj in y:
            u += 1.0 if xi > yj else (0.5 if xi == yj else 0.0)
    tied = len(set(x) | set(y)) < len(x) + len(y)
    return u, tied


def _u_exact_p(u, n1, n2):
    """Two-sided exact p of U with no ties, by the number of rank arrangements with each U (exact fractions)."""
    # Counts of rank arrangements by U: f(i, j, u) = f(i - 1, j, u - j) + f(i, j - 1, u), f(i, 0, 0) = f(0, j, 0) = 1.
    f = [[[0] * (n1 * n2 + 1) for _ in range(n2 + 1)] for _ in range(n1 + 1)]
    for i in range(n1 + 1):
        f[i][0][0] = 1
    for j in range(n2 + 1):
        f[0][j][0] = 1
    for i in range(1, n1 + 1):
        for j in range(1, n2 + 1):
            for u_ in range(i * j + 1):
                f[i][j][u_] = (f[i - 1][j][u_ - j] if u_ >= j else 0) + f[i][j - 1][u_]
    dist = f[n1][n2]
    total = sum(dist)
    mean = n1 * n2 / 2
    dev = abs(u - mean)
    tail = sum(d for k, d in enumerate(dist) if abs(k - mean) >= dev - 1e-9)
    return min(1.0, float(Fraction(tail, total)))


def _u_normal_p(u, x, y):
    """Two-sided normal-approximation p with the tie correction and a continuity correction."""
    n1, n2, n = len(x), len(y), len(x) + len(y)
    mean = n1 * n2 / 2
    ties = defaultdict(int)
    for v in list(x) + list(y):
        ties[v] += 1
    tie_term = sum(t ** 3 - t for t in ties.values())
    var = n1 * n2 / 12 * ((n + 1) - tie_term / (n * (n - 1)))
    if var <= 0:
        return 1.0
    z = (abs(u - mean) - 0.5) / math.sqrt(var)
    z = max(z, 0.0)
    return min(1.0, math.erfc(z / math.sqrt(2)))


def mann_whitney(x, y):
    """U of x vs y and its two-sided p (exact without ties, tie-corrected normal otherwise)."""
    if not x or not y:
        die("Mann-Whitney with an empty group")
    u, tied = _u_statistic(x, y)
    if not tied and len(x) * len(y) <= 2000:
        return u, _u_exact_p(u, len(x), len(y)), "exact"
    return u, _u_normal_p(u, x, y), "normal approximation, tie-corrected"


def cliffs_delta_ci(x, y):
    """Cliff's delta of x against y with Cliff's 95% consistent-variance interval."""
    n1, n2 = len(x), len(y)
    dij = [[(xi > yj) - (xi < yj) for yj in y] for xi in x]
    d = sum(sum(row) for row in dij) / (n1 * n2)
    di = [sum(row) / n2 for row in dij]                       # per x value
    dj = [sum(dij[i][j] for i in range(n1)) / n1 for j in range(n2)]  # per y value
    if n1 < 2 or n2 < 2:
        return d, float("nan"), float("nan")
    s_di = sum((v - d) ** 2 for v in di)
    s_dj = sum((v - d) ** 2 for v in dj)
    s_dij = sum((dij[i][j] - d) ** 2 for i in range(n1) for j in range(n2))
    var = (n2 * n2 * s_di + n1 * n1 * s_dj - s_dij) / (n1 * n2 * (n1 - 1) * (n2 - 1))
    if var <= 0:
        return d, d, d
    s = math.sqrt(var)
    denom = 1 - d * d + Z * Z * s * s
    root = Z * s * math.sqrt((1 - d * d) ** 2 + Z * Z * s * s)
    return d, (d - d ** 3 - root) / denom, (d - d ** 3 + root) / denom


def holm(pvalues):
    """Holm-Bonferroni adjusted p values, in the order given."""
    order = sorted(range(len(pvalues)), key=lambda i: pvalues[i])
    out = [0.0] * len(pvalues)
    running = 0.0
    for rank, i in enumerate(order):
        adj = min(1.0, (len(pvalues) - rank) * pvalues[i])
        running = max(running, adj)
        out[i] = running
    return out


# ---------------------------------------------------------------- formatting

def fmt(v, dec=3):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "NA"
    return f"{v:.{dec}f}"


def fmt_p(p):
    return f"{p:.2e}" if p < 1e-4 else f"{p:.4f}"


def med_range(vals, dec=2):
    return f"{statistics.median(vals):.{dec}f} ({min(vals):.{dec}f}-{max(vals):.{dec}f})"


# ---------------------------------------------------------------- the table

def main():
    args = sys.argv[1:]
    if len(args) != 2 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    out_dir = args[1].rstrip("/")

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
    n_expected = settings["expected_animals"]
    for h in HOSTS:
        got = sum(1 for v in host_of.values() if v == h)
        if got != n_expected[h]:
            die(f"{h}: {got} animals, expected {n_expected[h]}")

    # --- acquired genes per animal (curated headline acquired genes on bacteria-only contigs)
    acquired = defaultdict(set)
    for r in rd(settings["hits"]):
        if (r["route"] == "contigs" and r["curated_category"] == "acquired"
                and r["curated_headline"] == "1" and r["bacteria_only"] == "1"
                and r["run_accession"] in host_of):
            acquired[r["run_accession"]].add(r["gene_unit"])

    # --- representative bins, one per species per host group
    bins = defaultdict(list)
    bf = rd(settings["bin_function_table"])
    if len(bf) != settings["expected_bacterial_bins"]:
        die(f"{len(bf)} bins in the function table, expected {settings['expected_bacterial_bins']}")
    for r in bf:
        run = r["run_accession"]
        if run not in host_of:
            continue
        size = int(r["size_bp"])
        if size <= 0:
            die(f"{r['bin_id']}: size_bp {size}")
        # Bins without a GTDB species name are each their own taxon (they are not known to be the same species).
        taxon = r["gtdb_species"] or f"unnamed:{r['bin_id']}"
        bins[(host_of[run], taxon)].append({
            "bin_id": r["bin_id"], "run": run, "size_bp": size,
            "completeness": float(r["checkm2_completeness"]), "contamination": float(r["checkm2_contamination"]),
            **{name: int(r[col]) for name, col, _ in FUNCTIONS}})

    # --- lens shares per sample (strict filter, bacterial scope, bacteria-only contigs)
    lens = {}
    for r in rd(settings["lens_by_sample"]):
        run = r["run_accession"]
        if run not in host_of:
            continue
        hits = {k: int(r[f"bacterial_{k}_diagnostic_hits_bacteria_only"]) for k in LENSES}
        total = sum(hits.values())
        lens[run] = {k: 100.0 * v / total for k, v in hits.items()} if total else None

    rows = []

    def animals(host, floor):
        return sorted(r for r, h in host_of.items() if h == host and load[r] >= floor)

    def rep_bins(host, floor):
        """One representative bin per species: most complete, then least contaminated, then largest, then by id."""
        out = []
        for (h, _taxon), group in sorted(bins.items()):
            if h != host:
                continue
            kept = [b for b in group if load[b["run"]] >= floor]
            if kept:
                out.append(sorted(kept, key=lambda b: (-b["completeness"], b["contamination"],
                                                       -b["size_bp"], b["bin_id"]))[0])
        return out

    def add_proportion(cid, measure, unit, subset, m_events, m_n, b_events, b_n, note):
        a, b_, c, d = m_events, m_n - m_events, b_events, b_n - b_events
        p = fisher_exact(a, b_, c, d)
        or_, lo, hi, corrected = odds_ratio_ci(a, b_, c, d)
        rows.append({
            "comparison_id": cid, "comparison": measure, "unit": unit, "subset": subset,
            "test": "Fisher's exact test, two-sided",
            "mallard_n": m_n, "bat_n": b_n,
            "mallard_summary": f"{m_events}/{m_n} ({100.0 * m_events / m_n:.1f}%)" if m_n else "NA",
            "bat_summary": f"{b_events}/{b_n} ({100.0 * b_events / b_n:.1f}%)" if b_n else "NA",
            "mallard_value": fmt(100.0 * m_events / m_n, 1) if m_n else "NA",
            "bat_value": fmt(100.0 * b_events / b_n, 1) if b_n else "NA",
            "statistic": "NA", "p_value": p,
            "effect_measure": "odds ratio (mallard vs bat)",
            "effect": fmt(or_), "ci_low": fmt(lo), "ci_high": fmt(hi),
            "note": note + ("; 0.5 added to every cell of the odds ratio (a cell was zero)" if corrected else ""),
        })

    def add_rank(cid, measure, unit, subset, m_vals, b_vals, dec, note):
        u, p, how = mann_whitney(m_vals, b_vals)
        d, lo, hi = cliffs_delta_ci(m_vals, b_vals)
        rows.append({
            "comparison_id": cid, "comparison": measure, "unit": unit, "subset": subset,
            "test": f"Mann-Whitney U, two-sided ({how})",
            "mallard_n": len(m_vals), "bat_n": len(b_vals),
            "mallard_summary": med_range(m_vals, dec), "bat_summary": med_range(b_vals, dec),
            "mallard_value": f"{statistics.median(m_vals):.{dec}f}",
            "bat_value": f"{statistics.median(b_vals):.{dec}f}",
            "statistic": f"{u:g}", "p_value": p,
            "effect_measure": "Cliff's delta (mallard vs bat)",
            "effect": fmt(d), "ci_low": fmt(lo), "ci_high": fmt(hi), "note": note,
        })

    for subset, floor in subsets:
        m_runs, b_runs = animals(M, floor), animals(B, floor)
        # 1 carriers of at least one acquired resistance gene
        add_proportion("1_acquired_carriers", "Animals carrying at least one acquired resistance gene", "animals",
                       subset, sum(1 for r in m_runs if acquired[r]), len(m_runs),
                       sum(1 for r in b_runs if acquired[r]), len(b_runs),
                       "curated headline acquired genes on bacteria-only contigs")
        # 2 distinct acquired genes per animal
        add_rank("2_acquired_genes_per_animal", "Distinct acquired resistance genes per animal", "genes per animal",
                 subset, [len(acquired[r]) for r in m_runs], [len(acquired[r]) for r in b_runs], 1,
                 "curated gene units, bacteria-only contigs")
        # 3 representative bins: share carrying each function, and its gene density
        m_bins, b_bins = rep_bins(M, floor), rep_bins(B, floor)
        for name, _col, label in FUNCTIONS:
            add_proportion(f"3_{name}_bin_share", f"Representative bins with a {label} gene", "bins", subset,
                           sum(1 for x in m_bins if x[name] > 0), len(m_bins),
                           sum(1 for x in b_bins if x[name] > 0), len(b_bins),
                           "one representative bin per GTDB species per host group")
            add_rank(f"3_{name}_genes_per_mb", f"{label.capitalize()} genes per megabase, representative bins",
                     "genes/Mb", subset,
                     [1e6 * x[name] / x["size_bp"] for x in m_bins], [1e6 * x[name] / x["size_bp"] for x in b_bins],
                     2, "one representative bin per GTDB species per host group")
        # 4 lens shares per sample
        for k in LENSES:
            m_vals = [lens[r][k] for r in m_runs if lens.get(r)]
            b_vals = [lens[r][k] for r in b_runs if lens.get(r)]
            dropped = (len(m_runs) - len(m_vals)) + (len(b_runs) - len(b_vals))
            add_rank(f"4_{k}_lens_share", f"{k.capitalize()} lens share of diagnostic hits per sample", "% of hits",
                     subset, m_vals, b_vals, 1,
                     "PHI-base bacterial scope, strict filter, bacteria-only contigs; the three shares sum to 100%"
                     + (f"; {dropped} animal(s) with no diagnostic hit left out" if dropped else ""))

    adjusted = holm([r["p_value"] for r in rows])
    for r, p in zip(rows, adjusted):
        r["p_holm"] = p

    cols = ["comparison_id", "comparison", "unit", "subset", "test", "mallard_n", "bat_n", "mallard_summary",
            "bat_summary", "mallard_value", "bat_value", "statistic", "p_value", "p_holm", "effect_measure",
            "effect", "ci_low", "ci_high", "note"]
    with open(f"{out_dir}/S10_group_comparisons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            r = dict(r, p_value=fmt_p(r["p_value"]), p_holm=fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in cols])

    dictionary = [
        ("comparison_id", "Stable identifier of the comparison; the same id appears once per sensitivity subset."),
        ("comparison", "What is compared between mallards and Nathusius' bats."),
        ("unit", "The unit each group value is in."),
        ("subset", "Sensitivity subset: all animals, or animals with at least "
                   f"{low:g} or {high:g} bacterial cell equivalents (S1_samples.tsv cell_equivalents). Bin rows keep "
                   "the bins of the animals in the subset."),
        ("test", "Test used: Fisher's exact test for proportions, Mann-Whitney U for counts and shares, with how "
                 "the Mann-Whitney p was obtained (exact null distribution, or the tie-corrected normal "
                 "approximation with a continuity correction)."),
        ("mallard_n", "Mallard sample size: animals, or representative bins for the bin rows."),
        ("bat_n", "Nathusius' bat sample size on the same basis."),
        ("mallard_summary", "Mallards: events/n (%) for proportions, median (min-max) otherwise."),
        ("bat_summary", "Nathusius' bats, on the same basis."),
        ("mallard_value", "The single mallard figure tested: percentage for proportions, median otherwise."),
        ("bat_value", "The same figure for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats; NA for Fisher rows, which have no useful statistic "
                      "beyond the table itself."),
        ("p_value", "Two-sided p of the test in `test`, uncorrected."),
        ("p_holm", "Holm-Bonferroni adjusted p over every row of this table (all comparisons and all three subsets "
                   "corrected together)."),
        ("effect_measure", "The effect size reported in `effect`; both are oriented mallard against bat, so above 1 "
                           "(odds ratio) or above 0 (Cliff's delta) means the mallards are higher."),
        ("effect", "Odds ratio, or Cliff's delta (the rank-biserial correlation, 2U/(n1 n2) - 1)."),
        ("ci_low", "Lower bound of the 95% confidence interval: Wald interval on the log odds ratio (0.5 added to "
                   "every cell when one is zero), or Cliff's consistent-variance interval for the delta."),
        ("ci_high", "Upper bound of the same interval."),
        ("note", "How the rows were defined, and anything left out."),
    ]
    with open(f"{out_dir}/S10_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)

    print(f"S10: {len(rows)} rows, {len(subsets)} subsets, "
          f"mallards {len(animals(M, 0.0))}, bats {len(animals(B, 0.0))}, "
          f"representative bins all animals {len(rep_bins(M, 0.0))}/{len(rep_bins(B, 0.0))}")


if __name__ == "__main__":
    main()
