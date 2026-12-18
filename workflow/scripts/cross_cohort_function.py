"""Cross-cohort function comparison: the 23 public bats against the 60 animals of this study.

Genes per megabase of set B contig (>= 1.5 kb) for the 13 S5e marker families and the 13 counted plant-association
functions (KEGG / CAZy), one row per animal, compared with the animal as the unit. Nothing is annotated or counted
again: the counts are those of the two committed runs,
  public bats   docs/public_bat_function_set_b/  (b7af0c2, set B unfiltered: they have no blanks of their own)
  60 animals    docs/function_b_clean_density/   (06ec7e0, set B, version B_clean_density)
and genes per megabase is recomputed as genes / kept megabases of the same row (the committed per-Mb column is
rounded to 3 decimals).

Comparisons (group 1 vs group 2; a positive Cliff's delta means group 1 is higher):
  a                 plant-eating public bats (fruit/nectar) vs insect-eating bats (public insectivores + Nathusius')
  b                 Nathusius' bats (this study) vs public insect-eating bats: same diet, different studies
  c_PRJNA1185808    within that study: plant-eating vs insect-eating
  c_PRJNA954561     within that study: plant-eating vs insect-eating
  d                 mallards vs all bats (Nathusius' + public), as S10c
  d_s10c            mallards vs Nathusius' bats only = S10c on set B, a regression reference that must reproduce
                    docs/function_b_clean_density/s10c_set_b.tsv (B_clean_density, genes/Mb)
Each comparison is run on three animal sets: all, without F_1378 (12.4 Mb of set B), and without the eight wild
Chinese fruit bats of PRJNA1185808 (bacterial share of the assembly 2.2-4.4 %, S11a).

Tests: Mann-Whitney U and Cliff's delta with its 95 % interval, from supplement_s10.py (exact U without ties,
tie-corrected normal approximation otherwise). Holm-Bonferroni over the 23 distinct rows of the same comparison and
animal set: the plant rows cellulose, hemicellulose and pectin are the S5e families themselves (same catalogue CAZy
families, same genes) and are tested once. Blank2 never enters a test; its values are a reference line in the medians table.

usage: cross_cohort_function.py <supplement_s10.py> <out dir> <input tsv> ...  (inputs by keyword, see INPUTS)
"""
import csv
import importlib.util
import math
import os
import statistics
import sys

INPUTS = ("pub_s5e", "pub_plant", "pub_totals", "own_s5e", "own_plant", "own_plant_groups", "own_blank2",
          "own_s10c", "s11a")
OWN_VERSION = "B_clean_density"
OWN_STUDY = "PRJNA1204523"
DROP_F1378 = "F_1378"
CHINESE_FRUIT_STUDY = "PRJNA1185808"
PLANT, INSECT = "fruit/nectar", "insect"
SETS = (("all", "all animals"),
        ("without_F_1378", "without F_1378 (12.4 Mb of set B contig)"),
        ("without_wild_chinese_fruit_bats",
         "without the 8 wild Chinese fruit bats of PRJNA1185808 (2.2-4.4 % bacterial)"))
OWN_DIET = {"Nathusius' bat": INSECT}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def die(msg):
    sys.exit(f"cross_cohort_function: {msg}")


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def f4(v):
    return "NA" if v is None or (isinstance(v, float) and math.isnan(v)) else f"{v:.4f}"


def quartiles(vals):
    if len(vals) == 1:
        return vals[0], vals[0], vals[0]
    q1, q2, q3 = statistics.quantiles(vals, n=4, method="inclusive")
    return q1, statistics.median(vals), q3


def main():
    s10_path, out = sys.argv[1], sys.argv[2]
    paths = dict(zip(INPUTS, sys.argv[3:]))
    if len(paths) != len(INPUTS) or len(sys.argv) != 3 + len(INPUTS):
        die(f"expected {len(INPUTS)} inputs: {INPUTS}")
    spec = importlib.util.spec_from_file_location("supplement_s10", s10_path)
    st = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(st)
    os.makedirs(out, exist_ok=True)

    # ---------- the functions: (source, id) in table order ----------------------------------------------------
    pub_s5e, own_s5e = rd(paths["pub_s5e"]), rd(paths["own_s5e"])
    pub_pl, own_pl = rd(paths["pub_plant"]), rd(paths["own_plant"])
    funcs, info = [], {}
    for src, rows, idk, namek in (("S5e", own_s5e, "family_id", "family"), ("plant", own_pl, "function_id", "function")):
        for r in rows:
            key = (src, r[idk])
            if key not in info:
                funcs.append(key)
                info[key] = {"name": r[namek], "evidence": r["evidence"],
                             "category": "S5e marker family" if src == "S5e" else r["category"]}
    for src, rows, idk in (("S5e", pub_s5e, "family_id"), ("plant", pub_pl, "function_id")):
        got = {(src, r[idk]) for r in rows}
        want = {k for k in funcs if k[0] == src}
        if got != want:
            die(f"{src}: the two cohorts do not have the same functions: {sorted(got ^ want)}")
    n_s5e = sum(1 for k in funcs if k[0] == "S5e")
    n_pl = len(funcs) - n_s5e

    # ---------- animals --------------------------------------------------------------------------------------
    s11 = {r["sample"]: r for r in rd(paths["s11a"])}
    animals, order = {}, []

    def animal(r, cohort):
        sid = r["sample_id"]
        if sid not in animals:
            if cohort == "public_bats":
                meta = dict(host_species=r["host_species"], host_group="Public bats", diet_group=r["diet_group"],
                            study=r["study"], bacterial_bp_pct=s11[sid]["bacterial_bp_pct"],
                            wild_captive=s11[sid]["wild_captive"])
            else:
                meta = dict(host_species=r["host"], host_group=r["host_group"],
                            diet_group=OWN_DIET.get(r["host_group"], "bird (not in a diet test)"),
                            study=OWN_STUDY, bacterial_bp_pct="NA", wild_captive="wild")
            animals[sid] = dict(run_accession=r["run_accession"], sample_id=sid, cohort=cohort, values={},
                                genes={}, kept_mb=None, **meta)
            order.append(sid)
        return animals[sid]

    for cohort, src, rows, idk, ver in (("public_bats", "S5e", pub_s5e, "family_id", "B"),
                                        ("public_bats", "plant", pub_pl, "function_id", "B"),
                                        ("this_study", "S5e", own_s5e, "family_id", OWN_VERSION),
                                        ("this_study", "plant", own_pl, "function_id", OWN_VERSION)):
        for r in rows:
            a = animal(r, cohort)
            mb, g = float(r[f"kept_mb_{ver}"]), int(r[f"genes_{ver}"])
            if a["kept_mb"] is None:
                a["kept_mb"] = mb
            elif abs(a["kept_mb"] - mb) > 1e-9:
                die(f"{a['sample_id']}: kept Mb differs between tables ({a['kept_mb']} vs {mb})")
            key = (src, r[idk])
            if key in a["genes"]:
                die(f"{a['sample_id']} {key}: duplicate row")
            a["genes"][key] = g
            a["values"][key] = g / mb
    for a in animals.values():
        if len(a["genes"]) != len(funcs):
            die(f"{a['sample_id']}: {len(a['genes'])} of {len(funcs)} functions")
    for path, ver in ((paths["pub_totals"], "B"),):
        for r in rd(path):
            if abs(float(r[f"kept_mb_{ver}"]) - animals[r["sample_id"]]["kept_mb"]) > 1e-9:
                die(f"{r['sample_id']}: kept Mb differs from totals_by_animal.tsv")
    # Plant rows that are the S5e family itself (cellulose, hemicellulose, pectin: the same catalogue CAZy families,
    # same name and the same gene count in every animal) are kept in the tables but tested once: they take the S5e
    # row's result and are not counted again in the Holm correction.
    dup_of = {}
    for k in funcs:
        if k[0] != "plant":
            continue
        twin = ("S5e", k[1])
        if twin in info and info[twin]["name"] == info[k]["name"] and \
                all(a["genes"][k] == a["genes"][twin] for a in animals.values()):
            dup_of[k] = twin
    distinct = [k for k in funcs if k not in dup_of]
    pub = [s for s in order if animals[s]["cohort"] == "public_bats"]
    own = [s for s in order if animals[s]["cohort"] == "this_study"]
    if len(pub) != 23 or len(own) != 60:
        die(f"expected 23 public bats and 60 animals, got {len(pub)} and {len(own)}")
    chinese_fruit = [s for s in pub if animals[s]["study"] == CHINESE_FRUIT_STUDY and animals[s]["diet_group"] == PLANT]
    shares = [float(animals[s]["bacterial_bp_pct"]) for s in chinese_fruit]
    if len(chinese_fruit) != 8 or min(shares) < 2 or max(shares) > 4.5:
        die(f"wild Chinese fruit bats: {chinese_fruit} {shares}")
    if DROP_F1378 not in animals:
        die("F_1378 missing")

    def pick(pred):
        return [s for s in order if pred(animals[s])]

    groups = {
        "plant_eating_public_bats": ("plant-eating public bats (fruit/nectar)",
                                     pick(lambda a: a["cohort"] == "public_bats" and a["diet_group"] == PLANT)),
        "insect_eating_public_bats": ("insect-eating public bats",
                                      pick(lambda a: a["cohort"] == "public_bats" and a["diet_group"] == INSECT)),
        "nathusius_bats": ("Nathusius' bats (this study)", pick(lambda a: a["host_group"] == "Nathusius' bat")),
        "insect_eating_bats": ("insect-eating bats (public insectivores + Nathusius')",
                               pick(lambda a: a["diet_group"] == INSECT)),
        "mallards": ("mallards (this study)", pick(lambda a: a["host_group"] == "Mallard")),
        "all_bats": ("all bats (Nathusius' + public)",
                     pick(lambda a: a["cohort"] == "public_bats" or a["host_group"] == "Nathusius' bat")),
    }
    for study in ("PRJNA1185808", "PRJNA954561", "PRJNA415003"):
        for diet, lab in ((PLANT, "plant-eating"), (INSECT, "insect-eating")):
            ids = pick(lambda a, s=study, d=diet: a["study"] == s and a["diet_group"] == d)
            if ids:
                groups[f"{study}_{lab.replace('-', '_')}"] = (f"{study} {lab} bats", ids)
    expect = {"plant_eating_public_bats": 13, "insect_eating_public_bats": 10, "nathusius_bats": 18,
              "insect_eating_bats": 28, "mallards": 13, "all_bats": 41, "PRJNA1185808_plant_eating": 8,
              "PRJNA1185808_insect_eating": 4, "PRJNA954561_plant_eating": 2, "PRJNA954561_insect_eating": 6}
    for g, n in expect.items():
        if len(groups[g][1]) != n:
            die(f"group {g}: {len(groups[g][1])} animals, expected {n}")

    comparisons = (
        ("a", "plant-eating vs insect-eating bats", "plant_eating_public_bats", "insect_eating_bats"),
        ("b", "study-effect check: Nathusius' vs public insect-eating bats (same diet)", "nathusius_bats",
         "insect_eating_public_bats"),
        ("c_PRJNA1185808", "within PRJNA1185808: plant-eating vs insect-eating", "PRJNA1185808_plant_eating",
         "PRJNA1185808_insect_eating"),
        ("c_PRJNA954561", "within PRJNA954561: plant-eating vs insect-eating", "PRJNA954561_plant_eating",
         "PRJNA954561_insect_eating"),
        ("d", "mallards vs all bats (as S10c)", "mallards", "all_bats"),
        ("d_s10c", "mallards vs Nathusius' bats (S10c on set B, regression reference)", "mallards",
         "nathusius_bats"),
    )
    excluded = {"all": set(), "without_F_1378": {DROP_F1378}, "without_wild_chinese_fruit_bats": set(chinese_fruit)}

    # ---------- per-animal table -----------------------------------------------------------------------------
    meta_cols = ["run_accession", "sample_id", "cohort", "host_species", "host_group", "diet_group", "study",
                 "wild_captive", "bacterial_bp_pct", "counts_from", "kept_mb_set_b", "in_comparisons",
                 "dropped_in_animal_sets"]
    fcols = []
    for src, fid in funcs:
        fcols += [f"{src}_{fid}_genes", f"{src}_{fid}_genes_per_mb"]
    a_rows = []
    for s in order:
        a = animals[s]
        member = [c for c, _, g1, g2 in comparisons if s in groups[g1][1] or s in groups[g2][1]]
        dropped = [k for k, ex in excluded.items() if s in ex]
        row = {k: a[k] for k in ("run_accession", "sample_id", "cohort", "host_species", "host_group", "diet_group",
                                 "study", "wild_captive", "bacterial_bp_pct")}
        row.update(counts_from="b7af0c2, set B unfiltered" if a["cohort"] == "public_bats"
                   else f"06ec7e0, set B {OWN_VERSION}",
                   kept_mb_set_b=f"{a['kept_mb']:.3f}", in_comparisons=",".join(member) or "none",
                   dropped_in_animal_sets=",".join(dropped) or "none")
        for k in funcs:
            row[f"{k[0]}_{k[1]}_genes"] = a["genes"][k]
            row[f"{k[0]}_{k[1]}_genes_per_mb"] = f4(a["values"][k])
        a_rows.append(row)
    write_tsv(f"{out}/animals_genes_per_mb.tsv", meta_cols + fcols, a_rows)

    # ---------- tests ----------------------------------------------------------------------------------------
    def summary(ids, k):
        vals = [animals[s]["values"][k] for s in ids]
        q1, med, q3 = quartiles(vals)
        return vals, med, q1, q3, sum(1 for s in ids if animals[s]["genes"][k] > 0), \
            sum(animals[s]["genes"][k] for s in ids)

    t_rows = []
    for cid, clabel, g1, g2 in comparisons:
        for set_id, set_label in SETS:
            ex = excluded[set_id]
            ids1 = [s for s in groups[g1][1] if s not in ex]
            ids2 = [s for s in groups[g2][1] if s not in ex]
            changed = len(ids1) + len(ids2) < len(groups[g1][1]) + len(groups[g2][1])
            block = []
            for k in funcs:
                row = {"comparison": cid, "comparison_label": clabel, "animal_set": set_id,
                       "animal_set_label": set_label, "source": k[0], "function_id": k[1],
                       "function": info[k]["name"], "category": info[k]["category"], "evidence": info[k]["evidence"],
                       "group1": groups[g1][0], "group2": groups[g2][0], "group1_n": len(ids1), "group2_n": len(ids2)}
                for gi, ids in (("group1", ids1), ("group2", ids2)):
                    if ids:
                        _, med, q1, q3, n_with, g_tot = summary(ids, k)
                        row.update({f"{gi}_animals_with_a_gene": n_with, f"{gi}_genes": g_tot,
                                    f"{gi}_median": f4(med), f"{gi}_iqr": f"{f4(q1)}-{f4(q3)}"})
                    else:
                        row.update({f"{gi}_animals_with_a_gene": 0, f"{gi}_genes": 0, f"{gi}_median": "NA",
                                    f"{gi}_iqr": "NA"})
                notes = []
                if set_id != "all" and not changed:
                    notes.append("no animal of this comparison is dropped in this set; identical to 'all'")
                if ids1 and ids2:
                    v1 = [animals[s]["values"][k] for s in ids1]
                    v2 = [animals[s]["values"][k] for s in ids2]
                    u, p, how = st.mann_whitney(v1, v2)
                    d, lo, hi = st.cliffs_delta_ci(v1, v2)
                    row.update(test=f"Mann-Whitney U, two-sided ({how})", U=f"{u:g}", p_value=st.fmt_p(p),
                               cliffs_delta=f"{d:.3f}", ci_low=f4(lo) if lo == lo else "NA",
                               ci_high=f4(hi) if hi == hi else "NA",
                               higher=("group 1" if d > 0 else "group 2" if d < 0 else "neither"))
                    row["_p"] = p
                    if min(len(ids1), len(ids2)) < 3:
                        notes.append(f"{min(len(ids1), len(ids2))} animal(s) in the smaller group: the smallest "
                                     "attainable two-sided p is far above 0.05, descriptive only")
                else:
                    row.update(test="not testable", U="NA", p_value="NA", cliffs_delta="NA", ci_low="NA",
                               ci_high="NA", higher="NA", p_holm="NA", mark="NA")
                    notes.append("a group is empty in this animal set")
                row["note"] = "; ".join(notes)
                block.append(row)
            tested = [r for r in block if "_p" in r and (r["source"], r["function_id"]) not in dup_of]
            for r, ph in zip(tested, st.holm([r["_p"] for r in tested])):
                r["p_holm"] = st.fmt_p(ph)
                r["mark"] = "***" if ph < 0.001 else "**" if ph < 0.01 else "*" if ph < 0.05 else "ns"
                r["holm_rows"] = len(tested)
                r["_ph"] = ph
            by_key = {(r["source"], r["function_id"]): r for r in block}
            for k, twin in dup_of.items():
                r, t = by_key[k], by_key[twin]
                for c in ("p_holm", "mark", "holm_rows"):
                    if c in t:
                        r[c] = t[c]
                r["note"] = "; ".join(x for x in (r["note"], f"the same gene set as S5e family {twin[1]}: tested "
                                                  "once, not counted again in the Holm correction") if x)
            for r in block:
                r.setdefault("holm_rows", "NA")
            t_rows += block
    t_cols = ["comparison", "comparison_label", "animal_set", "animal_set_label", "source", "function_id", "function",
              "category", "evidence", "group1", "group2", "group1_n", "group2_n", "group1_animals_with_a_gene",
              "group2_animals_with_a_gene", "group1_genes", "group2_genes", "group1_median", "group1_iqr",
              "group2_median", "group2_iqr", "test", "U", "p_value", "p_holm", "holm_rows", "mark", "cliffs_delta",
              "ci_low", "ci_high", "higher", "note"]
    write_tsv(f"{out}/tests.tsv", t_cols, [{c: r[c] for c in t_cols} for r in t_rows])

    # ---------- regression check: d_s10c must reproduce s10c_set_b (B_clean_density, genes/Mb, all animals) -----
    ref = {r["family_id"]: r for r in rd(paths["own_s10c"])
           if r["version"] == OWN_VERSION and r["unit"] == "genes/Mb" and r["subset"] == "all animals"}
    mine = {r["function_id"]: r for r in t_rows
            if r["comparison"] == "d_s10c" and r["animal_set"] == "all" and r["source"] == "S5e"}
    if set(ref) != set(mine):
        die(f"s10c_set_b families differ: {sorted(set(ref) ^ set(mine))}")
    for fid, r in ref.items():
        if r["p_value"] != mine[fid]["p_value"] or r["statistic"] != mine[fid]["U"] \
                or r["effect"] != mine[fid]["cliffs_delta"]:
            die(f"d_s10c {fid} does not reproduce s10c_set_b: U {mine[fid]['U']} vs {r['statistic']}, "
                f"p {mine[fid]['p_value']} vs {r['p_value']}, delta {mine[fid]['cliffs_delta']} vs {r['effect']}")

    # ---------- group medians with IQR + Blank2 reference line -------------------------------------------------
    blank_s5e = {r["family_id"]: r for r in rd(paths["own_blank2"])}
    blank_pl = {}
    for r in rd(paths["own_plant_groups"]):
        blank_pl.setdefault(r["function_id"], r)
    blank_mb = {r["kept_mb"] for r in blank_s5e.values()}
    if len(blank_mb) != 1:
        die(f"Blank2 kept Mb not unique: {blank_mb}")
    blank_mb = float(blank_mb.pop())
    m_rows = []
    m_groups = ["plant_eating_public_bats", "insect_eating_public_bats", "nathusius_bats", "insect_eating_bats",
                "PRJNA1185808_plant_eating", "PRJNA1185808_insect_eating", "PRJNA954561_plant_eating",
                "PRJNA954561_insect_eating", "PRJNA415003_plant_eating", "all_bats", "mallards"]
    for set_id, set_label in SETS:
        for k in funcs:
            for g in m_groups:
                ids = [s for s in groups[g][1] if s not in excluded[set_id]]
                row = {"animal_set": set_id, "source": k[0], "function_id": k[1], "function": info[k]["name"],
                       "group_id": g, "group": groups[g][0], "animals": len(ids)}
                if ids:
                    _, med, q1, q3, n_with, g_tot = summary(ids, k)
                    row.update(animals_with_a_gene=n_with, genes=g_tot, median_genes_per_mb=f4(med), q1=f4(q1),
                               q3=f4(q3), median_iqr=f"{f4(med)} ({f4(q1)}-{f4(q3)})", note="")
                else:
                    row.update(animals_with_a_gene=0, genes=0, median_genes_per_mb="NA", q1="NA", q3="NA",
                               median_iqr="NA", note="no animal left in this set")
                m_rows.append(row)
            if k[0] == "S5e":
                bg = int(blank_s5e[k[1]]["genes"])
            else:
                bg = int(blank_pl[k[1]]["blank2_genes"])
            m_rows.append({"animal_set": set_id, "source": k[0], "function_id": k[1], "function": info[k]["name"],
                           "group_id": "blank2_reference", "group": "Blank2 extraction blank of this study (reference "
                           "line only)", "animals": 1, "animals_with_a_gene": int(bg > 0), "genes": bg,
                           "median_genes_per_mb": f4(bg / blank_mb), "q1": "NA", "q3": "NA",
                           "median_iqr": f4(bg / blank_mb),
                           "note": f"one sample, {blank_mb:.3f} Mb of set B contig; never in a test; the public "
                                   "bats have no blanks"})
    m_cols = ["animal_set", "source", "function_id", "function", "group_id", "group", "animals",
              "animals_with_a_gene", "genes", "median_genes_per_mb", "q1", "q3", "median_iqr", "note"]
    write_tsv(f"{out}/group_medians.tsv", m_cols, m_rows)

    # ---------- diet direction against the study-effect check ----------------------------------------------------
    idx = {(r["comparison"], r["animal_set"], r["source"], r["function_id"]): r for r in t_rows}

    def direction(r, hi1, hi2):
        if r["cliffs_delta"] == "NA":
            return "NA"
        d = float(r["cliffs_delta"])
        return hi1 if d > 0 else hi2 if d < 0 else "no difference"

    d_rows = []
    for set_id, _ in SETS:
        for k in funcs:
            ra, rb = idx[("a", set_id) + k], idx[("b", set_id) + k]
            da = direction(ra, "plant-eating higher", "insect-eating higher")
            db = direction(rb, "Nathusius' higher", "public insect-eating higher")
            if "NA" in (da, db) or "no difference" in (da, db):
                agree = "no direction"
            else:
                agree = "yes" if (da, db) in (("insect-eating higher", "Nathusius' higher"),
                                              ("plant-eating higher", "public insect-eating higher")) else "no"
            row = {"animal_set": set_id, "source": k[0], "function_id": k[1], "function": info[k]["name"],
                   "a_cliffs_delta": ra["cliffs_delta"], "a_p_holm": ra["p_holm"], "a_mark": ra["mark"],
                   "a_direction": da, "b_cliffs_delta": rb["cliffs_delta"], "b_p_holm": rb["p_holm"],
                   "b_mark": rb["mark"], "b_direction": db, "diet_direction_agrees_with_study_effect": agree}
            for st_id in ("c_PRJNA1185808", "c_PRJNA954561"):
                rc = idx[(st_id, set_id) + k]
                row[f"{st_id}_cliffs_delta"] = rc["cliffs_delta"]
                row[f"{st_id}_direction"] = direction(rc, "plant-eating higher", "insect-eating higher")
            d_rows.append(row)
    d_cols = list(d_rows[0])
    write_tsv(f"{out}/diet_vs_study_direction.tsv", d_cols, d_rows)
    print(f"{len(order)} animals, {n_s5e} S5e families + {n_pl} plant functions, {len(t_rows)} test rows; "
          f"({len(distinct)} distinct, {len(dup_of)} plant rows = S5e families); "
          f"d_s10c reproduces s10c_set_b for {len(ref)} families")


if __name__ == "__main__":
    main()
