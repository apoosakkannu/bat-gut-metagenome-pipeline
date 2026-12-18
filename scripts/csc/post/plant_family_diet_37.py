"""Patch 37b, addition 1: the plant-pathogen panel per marker family and diet, and the specific families per diet.

usage: python3 -I plant_family_diet_37.py CONTIG_GLOB_DIR SAMPLES LOOSE_TIER_PANEL OUT_DIR

  CONTIG_GLOB_DIR   results/public_bats_csc/plant_screens/runs — the per-animal files
                    <run>/markers_by_contig_plant_pathogen_primary.tsv.gz are read from it, one per animal.
                    No new screen is needed: these are the files the finished screens left behind.
  SAMPLES           the sample table with the diet and study of every animal (the same file Table S16c reads), which
                    also fixes the denominator: every animal of this table that has a primary contig file.
  LOOSE_TIER_PANEL  docs/plant_markers_loose_tier/loose_tier_panel.tsv — the `specific` column (yes / no) per family.
  OUT_DIR           by_family_diet.tsv, specific_by_diet.tsv, specific_tests.tsv, family_checks.tsv

Primary tier only, plant-pathogen panel only; the plant-association panel is not read. The five diets are patch
10h's (fruit and nectar merged as plant), so the tables line up with Tables S16a and S16b.

  by_family_diet.tsv   (S16g) one row per marker family and diet: family_id, family, specific, diet, the animals of
                       that diet, the animals carrying at least one marker of the family, and that as a per cent.
                       Decoy families are not rows: a decoy is never a marker call.
  specific_by_diet.tsv (S16h) one row per diet, in the form of Table S16a: animals, animals with at least one marker
                       of a specific family and that as a per cent, median specific families per animal, median
                       markers of a specific family per animal.
  specific_tests.tsv   (S16i) in the form of Table S16b: the Kruskal-Wallis test between the five diets, corrected
                       for ties, of the per-animal number of specific families, of the markers of a specific family,
                       and of carrying one at all (0/1), with the Benjamini-Hochberg q over the three tests.
  family_checks.tsv    the animals found and read, the animals of the sample table without a file, and the families
                       of the loose-tier panel whose `specific` flag disagrees with the screens' own column.

The test, the tie correction, the chi-square tail and the Benjamini-Hochberg q are patch 10h's, imported from
scripts/csc/post/plant_diet_10h.py. Nothing of patch 10h is changed and no table of it is rewritten.
"""
import collections
import csv
import glob
import gzip
import importlib.util
import os
import sys

DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
DIET_ORDER = ["plant", "insect", "blood", "meat", "fish"]
CONTIG_FILE = "markers_by_contig_plant_pathogen_primary.tsv.gz"
MEASURES = [("specific_families", "distinct specific families of the animal"),
            ("specific_markers", "markers of a specific family of the animal"),
            ("has_specific_family", "carries at least one marker of a specific family (0/1)")]

FAM_COLS = ["family_id", "family", "specific", "diet", "animals", "animals_with_family",
            "animals_with_family_pct"]
DIET_COLS = ["animal_set", "tier", "panel", "diet", "animals", "animals_with_specific_family",
             "animals_with_specific_family_pct", "median_specific_families", "median_specific_markers"]
TEST_COLS = ["animal_set", "tier", "panel", "measure", "description", "diets", "animals", "H", "df", "p", "q_bh",
             "bh_tests"]


def die(msg):
    sys.exit(f"plant_family_diet_37: {msg}")


def p10h():
    """scripts/csc/post/plant_diet_10h.py, loaded by path; its statistics are used unchanged."""
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("plant_diet_10h", f"{here}/plant_diet_10h.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main(runs_dir, samples_path, panel_path, out_dir):
    m = p10h()
    os.makedirs(out_dir, exist_ok=True)

    panel = rd(panel_path)
    families, spec_flag = {}, {}
    for r in panel:
        if r["role"] != "marker":
            continue
        fid = r["family_id"]
        if fid in spec_flag and spec_flag[fid] != r["specific"]:
            die(f"{panel_path}: family {fid} is both specific and not specific")
        spec_flag[fid] = r["specific"]
        families[fid] = r["family"]
    if not families:
        die(f"{panel_path}: no marker row")
    specific = {f for f, v in spec_flag.items() if v == "yes"}

    sheet = {r["sample"]: r for r in rd(samples_path)}
    found, missing, disagree = [], [], set()
    per_animal = {}
    for s in sorted(sheet):
        path = f"{runs_dir}/{s}/{CONTIG_FILE}"
        if not os.path.exists(path):
            missing.append(s)
            continue
        found.append(s)
        fams, marks = collections.Counter(), collections.Counter()
        with gzip.open(path, "rt", newline="") as h:
            for row in csv.DictReader(h, delimiter="\t"):
                fid = row["family_id"]
                if fid not in families:          # a decoy family, or a family of another panel
                    continue
                # the screens write their own `specific` column; it must agree with the loose-tier panel
                want = "yes" if fid in specific else "no"
                if row["specific"] != want:
                    disagree.add(fid)
                fams[fid] += 1
                if fid in specific:
                    marks[row["marker"]] += 1
        per_animal[s] = {"families": set(fams), "specific_markers": sum(marks.values()),
                         "specific_families": len(set(fams) & specific)}
    if not found:
        die(f"no {CONTIG_FILE} under {runs_dir} for any animal of {samples_path}")
    for s in found:
        d = sheet[s].get("diet", "")
        if d not in DIET5:
            die(f"{s}: diet {d!r} is none of {sorted(DIET5)}")
    diet = {s: DIET5[sheet[s]["diet"]] for s in found}
    by_diet = {d: [s for s in found if diet[s] == d] for d in DIET_ORDER}

    fam_rows = []
    for fid in sorted(families):
        for d in DIET_ORDER:
            animals = by_diet[d]
            if not animals:
                continue
            n = sum(1 for s in animals if fid in per_animal[s]["families"])
            fam_rows.append({"family_id": fid, "family": families[fid],
                             "specific": spec_flag[fid], "diet": d, "animals": len(animals),
                             "animals_with_family": n,
                             "animals_with_family_pct": m.num(100 * n / len(animals), "{:.1f}")})

    diet_rows = []
    for d in DIET_ORDER:
        animals = by_diet[d]
        if not animals:
            continue
        with_s = sum(1 for s in animals if per_animal[s]["specific_families"] > 0)
        diet_rows.append({
            "animal_set": "all", "tier": "primary", "panel": "plant_pathogen", "diet": d, "animals": len(animals),
            "animals_with_specific_family": with_s,
            "animals_with_specific_family_pct": m.num(100 * with_s / len(animals), "{:.1f}"),
            "median_specific_families": m.num(m.median([per_animal[s]["specific_families"] for s in animals]), "{:g}"),
            "median_specific_markers": m.num(m.median([per_animal[s]["specific_markers"] for s in animals]), "{:g}")})

    block = []
    for key, desc in MEASURES:
        groups = []
        for d in DIET_ORDER:
            if not by_diet[d]:
                continue
            groups.append([(1 if per_animal[s]["specific_families"] > 0 else 0)
                           if key == "has_specific_family" else per_animal[s][key] for s in by_diet[d]])
        h, df, p = m.kruskal(groups)
        block.append({"animal_set": "all", "tier": "primary", "panel": "plant_pathogen", "measure": key,
                      "description": desc, "diets": sum(1 for g in groups if g),
                      "animals": sum(len(g) for g in groups), "H": m.num(h),
                      "df": "NA" if df is None else df, "p": p})
    q, n_tests = m.bh([r["p"] for r in block])
    for r, qq in zip(block, q):
        r["p"], r["q_bh"], r["bh_tests"] = m.sig(r["p"]), m.sig(qq), n_tests

    wr(f"{out_dir}/by_family_diet.tsv", FAM_COLS, fam_rows)
    wr(f"{out_dir}/specific_by_diet.tsv", DIET_COLS, diet_rows)
    wr(f"{out_dir}/specific_tests.tsv", TEST_COLS, block)
    checks = [{"check": "animals read", "value": len(found), "detail": f"{CONTIG_FILE} under {runs_dir}"},
              {"check": "animals of the sample table without a file", "value": len(missing),
               "detail": ";".join(missing[:20]) or "none"},
              {"check": "marker families", "value": len(families),
               "detail": f"{len(specific)} specific: {';'.join(sorted(specific))}"},
              {"check": "families whose specific flag disagrees with the screens", "value": len(disagree),
               "detail": ";".join(sorted(disagree)) or "none"}]
    wr(f"{out_dir}/family_checks.tsv", ["check", "value", "detail"], checks)
    if disagree:
        die(f"the `specific` column of the screens disagrees with {panel_path} for {sorted(disagree)}")
    print(f"{len(found)} animals ({len(missing)} of the sample table without a file), {len(families)} families "
          f"({len(specific)} specific); {len(block)} tests, "
          f"{sum(1 for r in block if r['q_bh'] != 'NA' and float(r['q_bh']) < 0.05)} with q < 0.05", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 5:
        die(__doc__)
    main(*sys.argv[1:5])
