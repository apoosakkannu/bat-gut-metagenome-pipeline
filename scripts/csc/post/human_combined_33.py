"""Patch 33 (scripts/csc/post/rules/p33_human_combined.smk; Anbu, 2026-12-16): ONE human-pathogen list, combined from
Bartlett et al. 2022's list (patch 26) and the human rows of the PubMed literature screen (patches 27 and 28), with
the whole human-pathogen analysis run on it.

usage: python3 -I human_combined_33.py S12AN S12AT S12AU S12AV NAMES_DMP NODES_DMP LISTS_CONFIG LISTS_DIR \
                                       P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR SETTINGS_JSON OUT_DIR

  S12AN  human_pathogen_screen_26/taxa_found.tsv     the species found on contigs, with the Bartlett status and the
                                                     list names (on_pathogen_list, pathogen_status, list_names)
  S12AT  pubmed_screen_27/pathogen_calls.tsv         the checked classification; its `human` rows are the screen call
  S12AU  pubmed_screen_27/pathogen_calls_species_diet.tsv  } read only to check that the animal and plant rows written
  S12AV  pubmed_screen_27/pathogen_calls_per_animal.tsv    } here are patch 27's, apart from the BH q
  NAMES_DMP NODES_DMP LISTS_CONFIG LISTS_DIR         patch 27's MBPD and NEMESISdb cross-check (a comparison only)
  P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR            the animals and patch 26's presence rule, unchanged

The rule (Anbu, 16 December 2026), per species:

  established  established on Bartlett et al. 2022's list, OR established in the screen (human row of S12at)
  emerging     not established, and putative on the list OR emerging in the screen
  not_counted  everything else. The screen's beneficial_or_commensal, needs_check and no_evidence give no support.

  how_found    list (only the list supports the call), screen (only the screen: established or emerging), both, or
               none for a species that is not counted
  flag_list_only_established  yes for an established species that only the list supports, so its screen call
               (written beside it) differs

A listed species without a human row in S12at keeps its list call (screen_call `not_searched`); setting
count_listed_without_screen_row false leaves it uncounted instead. combined_counts.tsv gives the counts over the
human-searched species found on contigs (the denominator of Anbu's trial on S12at: 917 species, 439 established =
423 both + 15 list + 1 screen, 132 emerging = 53 both + 45 screen + 34 list, 571 in all) beside the expected
numbers of the settings, and separately over every species of the combined list. A difference is written and
printed; it does not stop the step.

Tables
  human_pathogens_combined.tsv              one row per species: all listed species found on contigs, every species
                                            with a human row found in at least `screen_min_animals` (5) animals, and
                                            any other species the rule counts; taxon number, NCBI and GTDB-Tk name,
                                            list status and names, screen call with its papers and PMIDs, combined
                                            call, how_found, the flag, animals per diet and shares, the Pearson
                                            chi-square of the carrier share between the diets for COUNTED species in
                                            at least `min_carriers_test` (5) animals (asymptotic p, BH q over the
                                            tested rows, permutation p beside it), in_MBPD and in_NEMESISdb
  human_combined_per_animal.tsv             established and emerging species of the combined list per animal,
                                            per diet (median, quartiles, range) and the tie-corrected Kruskal-Wallis
                                            test in patch 12's three animal sets, BH over the six tests and over the
                                            two calls of a set; patch 27's per_animal(), so the layout is S12av's
  pathogen_calls_animal_plant.tsv           S12at's animal and plant rows, byte for byte (the human rows are in the
                                            combined table now)
  pathogen_calls_species_diet_animal_plant.tsv  S12au without its human rows, BH q over the remaining tested rows
  pathogen_calls_per_animal_animal_plant.tsv    S12av without its human rows, BH q over the remaining tests
  combined_counts.tsv          not numbered: the counts per call and how_found, against the expected numbers
  combined_crosstab.tsv        not numbered: list status x screen call -> combined call, species counted
  animal_plant_q_changes.tsv   not numbered: every animal or plant test row whose q moved when the human rows left
                               its BH family, with the q of patch 27 beside the new one
  figure2_species.tsv          not numbered: the input of Figure 2 (S12au's layout): the counted human rows of the
                               combined table and the animal and plant rows, with the table each comes from
  external_lists_status.tsv    not numbered: patch 27's report on the two comparison lists

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import sys
import tempfile

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = _load("pathogen_contigs_12")
P26 = _load("human_pathogen_screen_26")
P27 = _load("pubmed_tables_27")
read, write, fmt = P12.read, P12.write, P12.fmt
DIET_ORDER = P12.DIET_ORDER

COMBINED = ["established", "emerging", "not_counted"]
HOW = ["both", "list", "screen", "none"]
LIST_STATUS = ["established", "putative", "not_listed"]
DEFAULTS = {**P27.DEFAULTS, "screen_min_animals": 5, "count_listed_without_screen_row": True,
            "animal_plant": ["animal", "plant"], "expected_counts": {}}


def die(msg):
    sys.exit(f"human_combined_33: {msg}")


def need(path, cols, what):
    """Stop when a column the step reads is not in the table (a missing column must never read as empty)."""
    with open(path, newline="") as h:
        have = next((line.rstrip("\r\n").split("\t") for line in h if not line.startswith("#")), [])
    miss = [c for c in cols if c not in have]
    if miss:
        die(f"{path} ({what}) has no column {miss}")


def clean(s):
    return " ".join((s or "").replace("\u00a0", " ").split())


def combine(list_status, screen_call):
    """(combined call, how_found) of one species under Anbu's rule."""
    by_list = list_status in ("established", "putative")
    by_screen = screen_call in ("established", "emerging")
    if list_status == "established" or screen_call == "established":
        call = "established"
    elif list_status == "putative" or screen_call == "emerging":
        call = "emerging"
    else:
        return "not_counted", "none"
    # how_found names the sources that support the species at all, whatever the strength of their call
    return call, ("both" if by_list and by_screen else "list" if by_list else "screen")


def main(s12an, s12at, s12au, s12av, names_path, nodes_path, lists_cfg, lists_dir, p12_path, p17_path, sdir,
         settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    os.makedirs(out, exist_ok=True)
    need(s12an, ["rank", "taxid", "ncbi_name", "gtdb_tk_name", "animals", "on_pathogen_list", "pathogen_status",
                 "list_names"], "S12an")
    need(s12at, ["species", "gtdb_tk_name", "taxid", "searched_because", "host_group", "call",
                 "n_supporting_papers", "supporting_PMIDs", "animals"], "S12at")
    need(s12au, ["taxid", "host_group", "call", "q_bh_asymptotic"], "S12au")
    need(s12av, ["row_type", "animal_set", "host_group", "call", "diet", "q_bh_asymptotic",
                 "q_bh_asymptotic_within_set"], "S12av")
    need(p12_path, ["sample", "diet"], "patch 12 by_animal.tsv")
    need(p17_path, ["sample", f"contigs_needed_{st['main_rule']}"], "patch 17 taxa_richness_by_animal.tsv")

    # ---- the animals and the presence of a species: patch 26's screen, as patch 27 ---------------------------------
    p12 = {r["sample"]: r for r in read(p12_path)}
    animals = []
    for r in read(p17_path):
        if r["sample"] not in p12:
            die(f"{r['sample']} of {p17_path} is not in {p12_path}")
        animals.append({**p12[r["sample"]], **r})
    if not animals:
        die(f"{p17_path} has no animal")
    members = [a["sample"] for a in animals]
    diet_of = {a["sample"]: a["diet"] for a in animals}
    diets = [d for d in DIET_ORDER if d in diet_of.values()]
    present, _names, _parent = P26.screen(animals, sdir, st)
    carriers = {}
    for s, got in present.items():
        for k in got:
            if k[0] == "S":
                carriers.setdefault(k[1], set()).add(s)

    taxa = {r["taxid"]: r for r in read(s12an) if r["rank"] == "species"}
    for t, r in taxa.items():
        if len(carriers.get(t, ())) != int(r["animals"]):
            die(f"{r['ncbi_name']} ({t}): {len(carriers.get(t, ()))} animals by the screen, S12an says "
                f"{r['animals']}; the two are from different runs")

    at = read(s12at)
    human = {}
    for r in at:
        if r["host_group"] != "human":
            continue
        if r["taxid"] in human:
            die(f"{s12at}: two human rows for taxon {r['taxid']} ({r['species']})")
        human[r["taxid"]] = r
        if r["taxid"] in taxa and int(r["animals"] or 0) != len(carriers.get(r["taxid"], ())):
            die(f"{s12at}: {r['species']} is in {r['animals']} animals there, {len(carriers.get(r['taxid'], ()))} "
                f"by the screen")

    # ---- the combined call of every species found on contigs ----------------------------------------------------
    info = {}
    for t, r in taxa.items():
        ls = r["pathogen_status"] if r["on_pathogen_list"] == "yes" else "not_listed"
        if ls not in LIST_STATUS:
            die(f"{r['ncbi_name']} ({t}): list status {ls!r} is none of {LIST_STATUS}")
        h = human.get(t)
        sc = clean(h["call"]) if h else "not_searched"
        call, how = combine(ls, sc)
        if not h and not st["count_listed_without_screen_row"]:
            call, how = "not_counted", "none"
        n = len(carriers.get(t, ()))
        why = [w for w, yes in (("listed", ls != "not_listed"),
                                (f"screen_at_least_{st['screen_min_animals']}_animals",
                                 bool(h) and n >= st["screen_min_animals"]),
                                ("counted", call != "not_counted")) if yes]
        info[t] = {"ls": ls, "sc": sc, "call": call, "how": how, "human_row": h, "n": n, "why": why}
    rows_t = [t for t in taxa if info[t]["why"]]

    lists = P27.external_lists(lists_cfg, lists_dir, names_path, nodes_path,
                               [{"taxid": t, "call": info[t]["call"]} for t in rows_t],
                               {**st, "calls": COMBINED}, out)

    counted = [t for t in rows_t if info[t]["call"] != "not_counted"]
    res = P12.diet_tests(members, diet_of, [(t, carriers.get(t, set())) for t in counted], st["n_perm"], st["seed"],
                         min_carriers=lambda _t: st["min_carriers_test"])
    rows = []
    for t in rows_t:
        r, i = taxa[t], info[t]
        h = i["human_row"] or {}
        car = carriers.get(t, set())
        tr = res.get(t)
        tested = tr is not None and tr["statistic"] is not None
        pm = [p.strip() for p in (h.get("supporting_PMIDs") or "").replace(";", ",").split(",") if p.strip()]
        rows.append({"taxid": t, "ncbi_name": r["ncbi_name"], "gtdb_tk_name": r["gtdb_tk_name"],
                     "list_status": i["ls"], "list_names": r["list_names"],
                     "screen_call": i["sc"],
                     "n_supporting_papers": clean(h.get("n_supporting_papers", "")) if h else "NA",
                     "supporting_PMIDs": ",".join(pm),
                     "combined_call": i["call"], "how_found": i["how"],
                     "flag_list_only_established": "yes" if i["call"] == "established" and i["how"] == "list"
                     else "no",
                     "in_table_because": ";".join(i["why"]),
                     "animals": len(car), "animals_total": len(members),
                     **{f"{d}_animals": sum(1 for s in car if diet_of[s] == d) for d in diets},
                     **{f"{d}_share": fmt(sum(1 for s in car if diet_of[s] == d)
                                          / sum(1 for s in members if diet_of[s] == d)) for d in diets},
                     "tested": "yes" if tested else "no",
                     "not_tested_because": "" if tested else
                     ("not counted" if i["call"] == "not_counted" else
                      f"fewer than {st['min_carriers_test']} animals" if len(car) < st["min_carriers_test"]
                      else "found in every animal"),
                     "min_animals_tested": st["min_carriers_test"],
                     "diets": tr["diets"] if tested else "NA",
                     "chi_square": fmt(tr["statistic"]) if tested else "NA",
                     "df": tr["df"] if tested else "NA",
                     "p_asymptotic": fmt(tr["p_asym"]) if tested else "NA",
                     "p_permutation": fmt(tr["p_perm"]) if tested else "NA", "n_perm": st["n_perm"],
                     **{c: lists.get(t, {}).get(c, "") for c in P27.LIST_COLS},
                     "_p": tr["p_asym"] if tested else None})
    for r, q in zip(rows, P12.bh([x["_p"] for x in rows])):
        r["q_bh_asymptotic"] = fmt(q)
    rows.sort(key=lambda r: (COMBINED.index(r["combined_call"]), HOW.index(r["how_found"]), -r["animals"],
                             r["ncbi_name"]))
    cols = ["taxid", "ncbi_name", "gtdb_tk_name", "list_status", "list_names", "screen_call", "n_supporting_papers",
            "supporting_PMIDs", "combined_call", "how_found", "flag_list_only_established", "in_table_because",
            "animals", "animals_total"] + [f"{d}_animals" for d in diets] + [f"{d}_share" for d in diets] \
        + ["tested", "not_tested_because", "min_animals_tested", "diets", "chi_square", "df", "p_asymptotic",
           "q_bh_asymptotic", "p_permutation", "n_perm"] + P27.LIST_COLS
    write(f"{out}/human_pathogens_combined.tsv", cols, rows)

    # ---- per animal on the combined list: patch 27's per_animal(), human only -----------------------------------
    calls_c = [{"taxid": t, "species": taxa[t]["ncbi_name"], "host_group": "human", "call": info[t]["call"]}
               for t in counted]
    st_c = {**st, "host_groups": ["human"], "pathogen_calls": ["established", "emerging"]}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        P27.per_animal(calls_c, present, animals, diet_of, st_c, tmp)
        os.replace(f"{tmp}/pathogen_calls_per_animal.tsv", f"{out}/human_combined_per_animal.tsv")

    # ---- S12at, S12au and S12av without their human rows ----------------------------------------------------------
    ap = st["animal_plant"]
    with open(s12at, newline="") as h:
        lines = h.readlines()
    head = next(i for i, line in enumerate(lines) if not line.startswith("#"))
    hcol = lines[head].rstrip("\r\n").split("\t").index("host_group")
    with open(f"{out}/pathogen_calls_animal_plant.tsv", "w", newline="") as h:
        h.writelines(lines[:head + 1] + [line for line in lines[head + 1:]
                                         if line.rstrip("\r\n").split("\t")[hcol] in ap])
    calls_ap = [{**r, "species": r["species"], "taxid": r["taxid"], "host_group": r["host_group"],
                 "call": r["call"]} for r in at if r["host_group"] in ap]
    gtdb = {t: clean(r.get("gtdb_tk_name", "")) for t, r in taxa.items()}
    because = {r["taxid"]: r["searched_because"] for r in at}
    st_ap = {**st, "host_groups": ap}
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        P27.species_diet(calls_ap, None, gtdb, because, present, animals, diet_of, diets, st_ap, tmp)
        P27.per_animal(calls_ap, present, animals, diet_of, st_ap, tmp)
        os.replace(f"{tmp}/pathogen_calls_species_diet.tsv", f"{out}/pathogen_calls_species_diet_animal_plant.tsv")
        os.replace(f"{tmp}/pathogen_calls_per_animal.tsv", f"{out}/pathogen_calls_per_animal_animal_plant.tsv")
    q_changes = same_as_27(s12au, f"{out}/pathogen_calls_species_diet_animal_plant.tsv",
                           ["taxid", "host_group"], ["q_bh_asymptotic"], "S12au", ap)
    q_changes += same_as_27(s12av, f"{out}/pathogen_calls_per_animal_animal_plant.tsv",
                            ["row_type", "animal_set", "host_group", "call", "diet"],
                            ["q_bh_asymptotic", "q_bh_asymptotic_within_set"], "S12av", ap)
    write(f"{out}/animal_plant_q_changes.tsv",
          ["table", "row", "q_column", "q_patch_27", "q_now", "crosses_0.05"], q_changes)

    # ---- the figure input: the counted human rows and the animal and plant rows, in S12au's layout -----------------
    fig_rows = [{**r, "species": r["ncbi_name"], "host_group": "human", "call": r["combined_call"],
                 "source_table": "combined"} for r in rows if r["combined_call"] != "not_counted"]
    fig_rows += [{**r, "source_table": "animal_plant"}
                 for r in read(f"{out}/pathogen_calls_species_diet_animal_plant.tsv")]
    write(f"{out}/figure2_species.tsv",
          ["species", "taxid", "host_group", "call", "animals", "animals_total"]
          + [f"{d}_animals" for d in diets] + [f"{d}_share" for d in diets] + ["source_table"], fig_rows)

    # ---- the counts against Anbu's trial ------------------------------------------------------------------------
    universe = [t for t in taxa if t in human]
    counts_rows = []
    for scope, ts in (("human_searched_found_on_contigs", universe), ("combined_table", rows_t)):
        for call in ["established", "emerging", "counted", "not_counted", "all"]:
            for how in HOW + ["all"]:
                mine = [t for t in ts
                        if (call == "all" or (call == "counted" and info[t]["call"] != "not_counted")
                            or info[t]["call"] == call)
                        and (how == "all" or info[t]["how"] == how)]
                if not mine and how != "all":
                    continue
                exp = str(st["expected_counts"].get(f"{call}/{how}", "")) \
                    if scope == "human_searched_found_on_contigs" else ""
                counts_rows.append({"scope": scope, "combined_call": call, "how_found": how,
                                    "species": len(mine), "expected": exp,
                                    "agrees": "" if exp == "" else ("yes" if exp == str(len(mine)) else "no")})
    for key, exp in st["expected_counts"].items():
        if "/" not in key:                                    # a note row, compared below
            continue
        call, how = key.split("/")
        if not any(r["scope"] == "human_searched_found_on_contigs" and r["combined_call"] == call
                   and r["how_found"] == how for r in counts_rows):
            counts_rows.append({"scope": "human_searched_found_on_contigs", "combined_call": call,
                                "how_found": how, "species": 0, "expected": str(exp),
                                "agrees": "yes" if str(exp) == "0" else "no"})
    extra = [("listed species found on contigs", sum(1 for t in taxa if info[t]["ls"] != "not_listed")),
             ("listed species with no human row (screen_call not_searched)",
              sum(1 for t in taxa if info[t]["ls"] != "not_listed" and t not in human)),
             ("list-only established with a human row (flagged, screen call differs)",
              sum(1 for t in universe if info[t]["call"] == "established" and info[t]["how"] == "list")),
             ("human rows of S12at not found on contigs", sum(1 for t in human if t not in taxa))]
    for what, n in extra:
        exp = str(st["expected_counts"].get(what, ""))
        counts_rows.append({"scope": "note", "combined_call": what, "how_found": "", "species": n, "expected": exp,
                            "agrees": "" if exp == "" else ("yes" if exp == str(n) else "no")})
    write(f"{out}/combined_counts.tsv", ["scope", "combined_call", "how_found", "species", "expected", "agrees"],
          counts_rows)
    cross = {}
    for t in universe + [t for t in taxa if t not in human and info[t]["ls"] != "not_listed"]:
        k = (info[t]["ls"], info[t]["sc"], info[t]["call"], info[t]["how"])
        cross[k] = cross.get(k, 0) + 1
    write(f"{out}/combined_crosstab.tsv", ["list_status", "screen_call", "combined_call", "how_found", "species"],
          [{"list_status": k[0], "screen_call": k[1], "combined_call": k[2], "how_found": k[3], "species": n}
           for k, n in sorted(cross.items(), key=lambda x: (COMBINED.index(x[0][2]), x[0]))])

    def n_of(scope, call, how):
        return next((r["species"] for r in counts_rows
                     if r["scope"] == scope and r["combined_call"] == call and r["how_found"] == how), 0)
    u = "human_searched_found_on_contigs"
    print(f"human-searched species found on contigs: {len(universe)}; "
          + "; ".join(f"{c} {n_of(u, c, 'all')} (" + ", ".join(f"{n_of(u, c, h)} {h}" for h in HOW[:3]) + ")"
                      for c in ("established", "emerging")) + f"; counted {n_of(u, 'counted', 'all')}")
    print(f"combined table: {len(rows)} species, counted {len(counted)} "
          f"(established {sum(1 for t in counted if info[t]['call'] == 'established')}, "
          f"emerging {sum(1 for t in counted if info[t]['call'] == 'emerging')}); "
          + "; ".join(f"{w}: {n}" for w, n in extra))
    bad = [r for r in counts_rows if r["agrees"] == "no"]
    for r in bad:
        print(f"WARNING: {r['combined_call']} / {r['how_found']}: {r['species']} species, expected {r['expected']} "
              f"(combined_counts.tsv)")
    print(f"animal and plant test rows whose q moved without the human rows: {len(q_changes)} "
          f"({sum(1 for r in q_changes if r['crosses_0.05'] == 'yes')} cross 0.05)")


def same_as_27(old_path, new_path, key_cols, q_cols, label, ap):
    """Every animal or plant row of patch 27's table must come back unchanged but for its BH q; the q that moved."""
    old = {tuple(r[c] for c in key_cols): r for r in read(old_path) if r["host_group"] in ap}
    new = {tuple(r[c] for c in key_cols): r for r in read(new_path)}
    if set(old) != set(new):
        die(f"{label}: the animal and plant rows written here are not patch 27's "
            f"(only here {sorted(set(new) - set(old))[:3]}, only in patch 27 {sorted(set(old) - set(new))[:3]})")
    moved = []
    for k, n in new.items():
        o = old[k]
        diff = [c for c in n if c not in q_cols and c in o and o[c] != n[c]]
        if diff:
            die(f"{label} row {k}: {diff[0]} is {n[diff[0]]} here, {o[diff[0]]} in patch 27; "
                f"only the q may change when the human rows leave the table")
        for c in q_cols:
            if o.get(c, "NA") != n[c]:
                cross = "NA" in (o.get(c, "NA"), n[c]) or ((float(o[c]) < 0.05) != (float(n[c]) < 0.05))
                moved.append({"table": label, "row": ";".join(k), "q_column": c, "q_patch_27": o.get(c, "NA"),
                              "q_now": n[c], "crosses_0.05": "yes" if cross else "no"})
    return moved


if __name__ == "__main__":
    if len(sys.argv) != 14:
        die(__doc__)
    main(*sys.argv[1:])
