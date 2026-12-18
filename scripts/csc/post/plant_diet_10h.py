"""Patch 10h: the plant marker screens compared between the five diets (scripts/csc/post/rules/p10h_plant_diet.smk).

usage: python3 -I plant_diet_10h.py MARKERS_BY_SAMPLE SAMPLES POST_SAMPLES OUT_DIR MIN_SET_B_MB STUDY [STUDY ...]

  MARKERS_BY_SAMPLE  results/public_bats_csc/tables/<set>/plant_screens/markers_by_sample.tsv (plant_screens.py
                     combine): one row per animal, panel, tier and marker set
  SAMPLES            results/public_bats_csc/tables/<set>/samples.tsv (combine_tables.py): the diet and study of every
                     animal. The diet_group column of MARKERS_BY_SAMPLE has three values only (plant_eating,
                     insect_eating, other), so the diet is taken from here: the sheet's six diets with fruit and nectar
                     merged as plant
  POST_SAMPLES       one sample per line: the post set's samples with finished screens (written by the rule), only
                     for the in_post_set column of by_animal.tsv
  MIN_SET_B_MB       the second animal set: set B contigs >= 500 bp of at least this many Mb (set_b_mb)
  STUDY ...          the third animal set: the animals of these studies

Animal sets: all (every animal of MARKERS_BY_SAMPLE), set_b_<MIN_SET_B_MB>mb, two_studies (the studies given).
For each animal set, tier, panel and marker set, per diet: animals, animals with at least one marker (and %), median
markers, median genes per Mb; and a Kruskal-Wallis test between the diets present (H corrected for ties, p from the
chi-square distribution with diets - 1 degrees of freedom) for markers and for genes_per_mb, with Benjamini-Hochberg q
over the 8 tests (2 panels x 2 marker sets x 2 measures) of each tier and animal set. An animal with genes_per_mb NA
(no set B Mb) is left out of the genes_per_mb columns and test only.

Outputs in OUT_DIR: by_animal.tsv (one row per animal: diet, study, set_b_mb, the three set memberships, markers and
genes_per_mb of every panel x marker set x tier), by_diet.tsv, tests.tsv. Standard library only.
"""
import csv
import math
import os
import sys

DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
DIET_ORDER = ["plant", "insect", "blood", "meat", "fish"]
PANELS = ["plant_pathogen", "plant_association"]
MARKER_SETS = ["all", "no_hrpR_hrpS_ams"]
TIERS = ["primary", "sens60", "sens40"]
MEASURES = ["markers", "genes_per_mb"]


def die(msg):
    sys.exit(f"plant_diet_10h: {msg}")


def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def num(x, fmt="{:.3f}"):
    return "NA" if x is None else fmt.format(x)


def sig(x):
    return "NA" if x is None else f"{x:.3g}"


def median(v):
    v = sorted(v)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def chi2_sf(x, df):
    """Upper tail of the chi-square distribution, closed form for integer df (even: Poisson sum; odd: erfc + sum)."""
    if x <= 0:
        return 1.0
    h = x / 2
    if df % 2 == 0:
        term, s = 1.0, 1.0
        for i in range(1, df // 2):
            term *= h / i
            s += term
        return min(1.0, math.exp(-h) * s)
    s = math.erfc(math.sqrt(h))
    for i in range(1, (df - 1) // 2 + 1):
        s += math.exp((i - 0.5) * math.log(h) - h - math.lgamma(i + 0.5))
    return min(1.0, s)


def kruskal(groups):
    """Kruskal-Wallis H corrected for ties, df and p, over the non-empty groups (lists of values)."""
    groups = [g for g in groups if g]
    k = len(groups)
    allv = sorted((v, gi) for gi, g in enumerate(groups) for v in g)
    n = len(allv)
    if k < 2:
        return None, None, None
    ranks = [0.0] * k
    ties = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and allv[j + 1][0] == allv[i][0]:
            j += 1
        r = (i + j) / 2 + 1
        t = j - i + 1
        ties += t ** 3 - t
        for m in range(i, j + 1):
            ranks[allv[m][1]] += r
        i = j + 1
    c = 1 - ties / (n ** 3 - n)
    if c <= 0:
        return None, k - 1, None          # every value tied: no test
    h = (12 / (n * (n + 1)) * sum(ranks[gi] ** 2 / len(g) for gi, g in enumerate(groups)) - 3 * (n + 1)) / c
    h = max(h, 0.0)
    return h, k - 1, chi2_sf(h, k - 1)


def bh(ps):
    """Benjamini-Hochberg q of a list of p (None stays None; m = the p that are not None)."""
    idx = sorted((p, i) for i, p in enumerate(ps) if p is not None)
    m = len(idx)
    q = [None] * len(ps)
    run = 1.0
    for rank in range(m, 0, -1):
        p, i = idx[rank - 1]
        run = min(run, p * m / rank)
        q[i] = run
    return q, m


def main(markers_path, samples_path, post_samples_path, out_dir, min_mb, studies):
    min_mb = float(min_mb)
    sheet = {}
    for r in read(samples_path):
        if r["sample"] in sheet:
            die(f"{r['sample']} twice in {samples_path}")
        sheet[r["sample"]] = r
    post = {line.strip() for line in open(post_samples_path) if line.strip()}

    vals, mb = {}, {}
    for r in read(markers_path):
        s = r["sample"]
        if r["panel"] not in PANELS or r["marker_set"] not in MARKER_SETS:
            die(f"unexpected panel / marker set {r['panel']} / {r['marker_set']} ({s})")
        if r["tier"] not in TIERS:
            continue
        key = (s, r["panel"], r["marker_set"], r["tier"])
        if key in vals:
            die(f"two rows for {key} in {markers_path}")
        gpm = None if r["genes_per_mb"] in ("", "NA") else float(r["genes_per_mb"])
        vals[key] = (int(r["markers"]), gpm)
        m = float(r["set_b_mb"]) if r["set_b_mb"] not in ("", "NA") else 0.0
        if s in mb and abs(mb[s] - m) > 1e-3:
            die(f"{s}: set_b_mb differs between rows ({mb[s]} and {m})")
        mb[s] = m
    animals = sorted(mb)
    if not animals:
        die(f"no rows of tiers {TIERS} in {markers_path}")
    for s in animals:
        if s not in sheet:
            die(f"{s} is in {markers_path} but not in {samples_path}")
        if sheet[s]["diet"] not in DIET5:
            die(f"{s}: diet {sheet[s]['diet']!r} is none of {sorted(DIET5)}")
        for pn in PANELS:
            for ms in MARKER_SETS:
                for t in TIERS:
                    if (s, pn, ms, t) not in vals:
                        die(f"{s}: no row for {pn} / {ms} / {t} in {markers_path}")
    missing_studies = [st for st in studies if not any(sheet[s]["study"] == st for s in animals)]
    if missing_studies:
        die(f"no animal of study {missing_studies} in {markers_path}")

    diet = {s: DIET5[sheet[s]["diet"]] for s in animals}
    set_b_name = f"set_b_{min_mb:g}mb"
    sets = [("all", animals),
            (set_b_name, [s for s in animals if mb[s] >= min_mb]),
            ("two_studies", [s for s in animals if sheet[s]["study"] in studies])]
    os.makedirs(out_dir, exist_ok=True)

    cols = ["sample", "study", "batch", "species", "diet_sheet", "diet", "set_b_mb", "in_" + set_b_name,
            "in_two_studies", "in_post_set"]
    rows = []
    for s in sorted(animals, key=lambda s: (DIET_ORDER.index(diet[s]), sheet[s]["study"], s)):
        row = {"sample": s, "study": sheet[s]["study"], "batch": sheet[s].get("batch", "NA"),
               "species": sheet[s].get("species", "NA"), "diet_sheet": sheet[s]["diet"], "diet": diet[s],
               "set_b_mb": num(mb[s]), "in_" + set_b_name: "yes" if mb[s] >= min_mb else "no",
               "in_two_studies": "yes" if sheet[s]["study"] in studies else "no",
               "in_post_set": "yes" if s in post else "no"}
        for pn in PANELS:
            for ms in MARKER_SETS:
                for t in TIERS:
                    mk, g = vals[(s, pn, ms, t)]
                    row[f"{pn}__{ms}__{t}__markers"] = mk
                    row[f"{pn}__{ms}__{t}__genes_per_mb"] = num(g)
        rows.append(row)
    cols += [f"{pn}__{ms}__{t}__{me}" for pn in PANELS for ms in MARKER_SETS for t in TIERS for me in MEASURES]
    write(f"{out_dir}/by_animal.tsv", cols, rows)

    diet_rows, test_rows = [], []
    for sname, members in sets:
        for t in TIERS:
            block = []
            for pn in PANELS:
                for ms in MARKER_SETS:
                    per = {d: [vals[(s, pn, ms, t)] for s in members if diet[s] == d] for d in DIET_ORDER}
                    for d in DIET_ORDER:
                        v = per[d]
                        if not v:
                            continue
                        with_m = sum(1 for mk, _ in v if mk > 0)
                        g = [x for _, x in v if x is not None]
                        diet_rows.append({
                            "animal_set": sname, "tier": t, "panel": pn, "marker_set": ms, "diet": d,
                            "animals": len(v), "animals_with_marker": with_m,
                            "animals_with_marker_pct": num(100 * with_m / len(v), "{:.1f}"),
                            "median_markers": num(median([mk for mk, _ in v]), "{:g}"),
                            "animals_genes_per_mb": len(g), "median_genes_per_mb": num(median(g), "{:.4f}")})
                    for me in MEASURES:
                        groups = [[(mk if me == "markers" else x) for mk, x in per[d]
                                   if (mk if me == "markers" else x) is not None] for d in DIET_ORDER]
                        h, df, p = kruskal(groups)
                        block.append({"animal_set": sname, "tier": t, "panel": pn, "marker_set": ms, "measure": me,
                                      "diets": sum(1 for g in groups if g), "animals": sum(len(g) for g in groups),
                                      "H": num(h), "df": "NA" if df is None else df, "p": p})
            q, m = bh([r["p"] for r in block])
            for r, qq in zip(block, q):
                r["p"], r["q_bh"], r["bh_tests"] = sig(r["p"]), sig(qq), m
                test_rows.append(r)
    write(f"{out_dir}/by_diet.tsv", ["animal_set", "tier", "panel", "marker_set", "diet", "animals",
                                     "animals_with_marker", "animals_with_marker_pct", "median_markers",
                                     "animals_genes_per_mb", "median_genes_per_mb"], diet_rows)
    write(f"{out_dir}/tests.tsv", ["animal_set", "tier", "panel", "marker_set", "measure", "diets", "animals", "H",
                                   "df", "p", "q_bh", "bh_tests"], test_rows)
    print(f"plant_diet_10h: {len(animals)} animals ({', '.join(f'{n} {len(m)}' for n, m in sets)}); "
          f"{len(test_rows)} tests, {sum(1 for r in test_rows if r['q_bh'] != 'NA' and float(r['q_bh']) < 0.05)} "
          f"with q < 0.05", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) < 7:
        die(__doc__)
    main(*sys.argv[1:6], sys.argv[6:])
