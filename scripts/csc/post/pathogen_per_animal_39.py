"""Patch 39 (scripts/csc/post/rules/p39_pathogen_per_animal.smk; Anbu, 2026-12-17): the pathogen species of each
animal in one table, and the animals carrying at least one, which the Results need. CHECK ONLY: nothing of the
paper is rebuilt, no existing table or figure changes, and every output is a new file.

usage:
  pathogen_per_animal_39.py COMBINED ANIMAL_PLANT S12BG S12BJ S12BK P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR \
                            SETTINGS OUT_DIR

  COMBINED      human_combined_33/human_pathogens_combined.tsv (S12bf): the combined human-pathogen list, one row
                per species with `combined_call` (established, emerging, not_counted). The human calls are read
                from it, never derived again.
  ANIMAL_PLANT  human_combined_33/pathogen_calls_animal_plant.tsv (S12bh): the animal and plant literature calls,
                patch 27's rows byte for byte. Only the calls of settings `pathogen_calls` count.
  S12BG         human_combined_33/human_combined_per_animal.tsv: the published per-diet distribution of the human
                counts, which this table must reproduce
  S12BJ         human_combined_33/pathogen_calls_per_animal_animal_plant.tsv: the same for animal and plant
  S12BK         human_combined_33/figure/figure_2_data.tsv: its `animal` rows hold the human counts per animal, so
                the human columns here are checked animal by animal, not only through their medians
  P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR   the animals, their diets and animal sets, and patch 26's presence rule
                (human_pathogen_screen_26.screen), exactly as patches 27, 32 and 33 read them

The count of one animal and one (host group, call) is pubmed_tables_27.per_animal's own:

    sum(1 for k in present[sample] if k[0] == "S" and k[1] in taxids[(host_group, call)])

`either` is the union of the established and the emerging species of that host group, so for one host group it is
the sum of the two (a species carries one call), and it is computed as a union all the same.

Tables
  pathogen_species_per_animal.tsv   one row per animal: sample, diet, study, the three animal sets of patch 12, and
                                    for each host group the established, emerging and either species of that animal
  pathogen_species_animals.tsv      per host group and call (established, emerging, either), the animals with at
                                    least one species and their share, over all animals and per diet, with the
                                    check rows
  distribution_check.tsv            not numbered: every (animal set, host group, call, diet) statistic recomputed
                                    from the per-animal table beside the published value of S12bg (human) and S12bj
                                    (animal, plant), with `agrees`

Standard library only; reads only, writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import sys
from collections import defaultdict

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P27 = load("pubmed_tables_27")
P12 = P27.P12
P26 = P27.P26
DIET_ORDER = P27.DIET_ORDER
read, write, fmt = P12.read, P12.write, P12.fmt
CALLS = ["established", "emerging", "either"]
STATS = ["median", "q1", "q3", "min", "max"]
DEFAULTS = {"host_groups": ["human", "animal", "plant"], "pathogen_calls": ["established", "emerging"],
            "either_label": "either", "expected": {}}


def die(msg):
    sys.exit(f"pathogen_per_animal_39: {msg}")


def need(path, cols, what):
    rows = read(path)
    have = rows[0] if rows else {}
    missing = [c for c in cols if c not in have]
    if missing:
        die(f"{path} ({what}) has no column {missing}")
    return rows


def main(combined, animal_plant, s12bg, s12bj, s12bk, p12_path, p17_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    os.makedirs(out, exist_ok=True)
    groups, calls = st["host_groups"], st["pathogen_calls"]
    either = st["either_label"]
    for key in ("main_rule", "min_bp"):
        if key not in st:
            die(f"the settings carry no `{key}`; patch 26's presence rule needs patch 27's settings")

    # ---- the animals, their diets and sets, and patch 26's presence rule (as patches 27, 32 and 33) --------------
    p12 = {r["sample"]: r for r in need(p12_path, ["sample", "diet"], "patch 12 by_animal.tsv")}
    animals = []
    for r in need(p17_path, ["sample", f"contigs_needed_{st['main_rule']}"], "patch 17 richness"):
        if r["sample"] not in p12:
            die(f"{r['sample']} of {p17_path} is not in {p12_path}")
        animals.append({**p12[r["sample"]], **r})
    if not animals:
        die(f"{p17_path} has no animal")
    members = [a["sample"] for a in animals]
    diet_of = {a["sample"]: a["diet"] for a in animals}
    study_of = {a["sample"]: a.get("study", "") for a in animals}
    diets = [d for d in DIET_ORDER if d in diet_of.values()]
    set_cols = [c for c in animals[0] if c.startswith("in_")]
    sets = [(c[3:], [a["sample"] for a in animals if a[c] == "yes"]) for c in set_cols] or [("all", list(members))]
    in_sets = {a["sample"]: {c: a[c] for c in set_cols} for a in animals}
    present, _names, _parent = P26.screen(animals, sdir, st)

    # ---- the species of each (host group, call): human from the combined list, the rest from the calls table ----
    cb = need(combined, ["taxid", "ncbi_name", "combined_call"], "S12bf, the combined list")
    ap = need(animal_plant, ["taxid", "species", "host_group", "call"], "S12bh, the animal and plant calls")
    taxids = {}
    for g in groups:
        for call in calls:
            if g == "human":
                taxids[(g, call)] = {r["taxid"] for r in cb if r["combined_call"] == call}
            else:
                taxids[(g, call)] = {r["taxid"] for r in ap if r["host_group"] == g and r["call"] == call}
        taxids[(g, either)] = set().union(*(taxids[(g, c)] for c in calls))
    for g in groups:
        if g != "human" and not any(r["host_group"] == g for r in ap):
            die(f"{animal_plant} has no row for host group {g}")

    def count(sample, key):
        """pubmed_tables_27.per_animal's own count: the species of `key` present in this animal."""
        return sum(1 for k in present[sample] if k[0] == "S" and k[1] in taxids[key])

    n_of = {(s, key): count(s, key) for s in members for key in taxids}

    # ---- the per-animal table ------------------------------------------------------------------------------------
    qcols = [f"{g}_{c}" for g in groups for c in CALLS]
    pcols = ["sample", "diet", "study"] + set_cols + qcols
    prows = []
    for s in sorted(members, key=lambda s: (diets.index(diet_of[s]) if diet_of[s] in diets else len(diets), s)):
        prows.append({"sample": s, "diet": diet_of[s], "study": study_of[s], **in_sets[s],
                      **{f"{g}_{c}": n_of[(s, (g, c))] for g in groups for c in CALLS}})
    write(f"{out}/pathogen_species_per_animal.tsv", pcols, prows)

    # ---- the published distributions, recomputed from the table above --------------------------------------------
    published = {}
    for path, label, want in ((s12bg, "S12bg", ["human"]), (s12bj, "S12bj", [g for g in groups if g != "human"])):
        rows = need(path, ["row_type", "animal_set", "host_group", "call", "diet"] + STATS, label)
        for r in rows:
            if r["row_type"] != "diet" or r["host_group"] not in want:
                continue
            key = (r["animal_set"], r["host_group"], r["call"], r["diet"])
            if key in published:
                die(f"{path}: two `diet` rows for {key}")
            published[key] = {"table": label, **{c: r[c] for c in STATS}, "animals": r.get("animals", "NA")}
    dcols = ["animal_set", "host_group", "call", "diet", "published_table", "animals_here", "animals_published",
             "statistic", "recomputed", "published", "agrees"]
    drows, disagree = [], defaultdict(int)
    for set_name, set_members in sets:
        for g in groups:
            for call in calls:
                for d in diets + ["all"]:
                    key = (set_name, g, call, d)
                    pub = published.get(key)
                    if pub is None:
                        continue
                    dm = [s for s in set_members if d == "all" or diet_of[s] == d]
                    if not dm:
                        continue
                    mine = P27.summary([n_of[(s, (g, call))] for s in dm])
                    for stat in STATS:
                        agrees = "yes" if str(mine[stat]) == str(pub[stat]) else "no"
                        if agrees == "no":
                            disagree[pub["table"]] += 1
                        drows.append({"animal_set": set_name, "host_group": g, "call": call, "diet": d,
                                      "published_table": pub["table"], "animals_here": len(dm),
                                      "animals_published": pub["animals"], "statistic": stat,
                                      "recomputed": mine[stat], "published": pub[stat], "agrees": agrees})
                    if str(len(dm)) != str(pub["animals"]):
                        disagree[pub["table"]] += 1
                        drows.append({"animal_set": set_name, "host_group": g, "call": call, "diet": d,
                                      "published_table": pub["table"], "animals_here": len(dm),
                                      "animals_published": pub["animals"], "statistic": "animals",
                                      "recomputed": len(dm), "published": pub["animals"], "agrees": "no"})
    write(f"{out}/distribution_check.tsv", dcols, drows)
    covered = {(k[1], k[2]) for k in published}
    missing_pairs = [f"{g}/{c}" for g in groups for c in calls if (g, c) not in covered]

    # ---- the human counts animal by animal, against the `animal` rows of S12bk ------------------------------------
    bk = need(s12bk, ["row_type", "host_group", "call", "sample", "value"], "S12bk, the Figure 2 table")
    bk_rows = [r for r in bk if r["row_type"] == "animal"]
    bk_diff, bk_missing = [], []
    for r in bk_rows:
        key = (r["sample"], (r["host_group"], r["call"]))
        if key not in n_of:
            bk_missing.append(f"{r['sample']}/{r['host_group']}/{r['call']}")
            continue
        if str(n_of[key]) != str(r["value"]):
            bk_diff.append(f"{r['sample']} {r['host_group']} {r['call']}: {n_of[key]} here, "
                           f"{r['value']} in S12bk")

    # ---- the summary: animals with at least one species ----------------------------------------------------------
    scols = ["row_type", "host_group", "call", "diet", "animals", "animals_with_at_least_one", "share_pct",
             "species_in_the_group", "item", "value", "expected", "agrees", "reason"]
    srows = []
    for g in groups:
        for call in CALLS:
            for d in ["all"] + diets:
                dm = [s for s in members if d == "all" or diet_of[s] == d]
                if not dm:
                    continue
                with_one = sum(1 for s in dm if n_of[(s, (g, call))] > 0)
                srows.append({"row_type": "summary", "host_group": g, "call": call, "diet": d,
                              "animals": len(dm), "animals_with_at_least_one": with_one,
                              "share_pct": fmt(100.0 * with_one / len(dm), "{:.1f}"),
                              "species_in_the_group": len(taxids[(g, call)])})
    exp = st.get("expected") or {}
    checks = []
    for call in CALLS:
        value = sum(1 for s in members if n_of[(s, ("human", call))] > 0)
        checks.append((f"human_{call}_animals_with_at_least_one", value, exp.get(f"human_{call}", "NA"),
                       f"Anbu's count from Table S12bk: animals with at least one {call} human-pathogen species"))
    checks.append(("animals", len(members), exp.get("animals", "NA"), "the animals of the post set"))
    checks.append(("human_per_animal_vs_s12bk", len(bk_diff), 0,
                   f"animal rows of {s12bk} whose value differs from the human columns here "
                   f"({len(bk_rows)} rows compared)"))
    checks.append(("samples_of_s12bk_not_here", len(set(bk_missing)), 0,
                   "animals or quantities of S12bk that this table does not hold"
                   + (": " + ";".join(sorted(set(bk_missing))[:5]) if bk_missing else "")))
    checks.append(("distribution_vs_s12bg", disagree.get("S12bg", 0), 0,
                   "statistics of S12bg that the per-animal table does not reproduce (distribution_check.tsv)"))
    checks.append(("distribution_vs_s12bj", disagree.get("S12bj", 0), 0,
                   "statistics of S12bj that the per-animal table does not reproduce (distribution_check.tsv)"))
    checks.append(("host_group_calls_without_a_published_distribution", len(missing_pairs), 0,
                   "host group and call with no `diet` row in S12bg or S12bj: "
                   + (";".join(missing_pairs) if missing_pairs else "none")))
    for item, value, expected, why in checks:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        srows.append({"row_type": "check", "host_group": "NA", "call": "NA", "diet": "NA", "item": item,
                      "value": value, "expected": expected, "agrees": agrees, "reason": why})
    for r in srows:
        for c in scols:
            r.setdefault(c, "NA")
    write(f"{out}/pathogen_species_animals.tsv", scols, srows)

    print(f"{len(members)} animals, diets {diets}, animal sets {[s[0] for s in sets]}")
    for g in groups:
        for call in CALLS:
            with_one = sum(1 for s in members if n_of[(s, (g, call))] > 0)
            print(f"  {g} {call}: {len(taxids[(g, call)])} species, {with_one} of {len(members)} animals carry one "
                  f"({fmt(100.0 * with_one / len(members), '{:.1f}')} %)")
    print(f"  S12bk: {len(bk_rows)} animal rows compared, {len(bk_diff)} differ")
    for line in bk_diff[:10]:
        print(f"    DIFFERENCE {line}")
    print(f"  distributions: {sum(1 for r in drows if r['agrees'] == 'yes')} of {len(drows)} statistics agree with "
          f"S12bg and S12bj")
    for r in drows:
        if r["agrees"] == "no":
            print(f"    DIFFERENCE {r['animal_set']} {r['host_group']} {r['call']} {r['diet']} {r['statistic']}: "
                  f"{r['recomputed']} here, {r['published']} in {r['published_table']}")
    for r in srows:
        if r["row_type"] == "check" and r["agrees"] == "no":
            print(f"  DIFFERENCE {r['item']}: {r['value']} here, {r['expected']} expected ({r['reason']})")
    for name in ("pathogen_species_per_animal.tsv", "pathogen_species_animals.tsv", "distribution_check.tsv"):
        print(f"-> {out}/{name}")


if __name__ == "__main__":
    if len(sys.argv) != 11:
        die(__doc__)
    main(*sys.argv[1:])
