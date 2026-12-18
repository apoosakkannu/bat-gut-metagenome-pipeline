"""Patch 42 (scripts/csc/post/rules/p42_lens_flag_bins.smk; Anbu, 2026-12-17): the bins flagged for a host group,
numbered, so the Results can cite them. CHECK ONLY: nothing of the paper is rebuilt, no existing table, figure,
script or settings string changes, and every output is a new file.

usage:
  lens_flag_bins_42.py LENS_BY_BIN BIN_MAP S12BF S12BH P12_BY_ANIMAL SETTINGS OUT_DIR

  LENS_BY_BIN   paper_11/work/lens_by_bin.tsv (Table S14g): one row per analysed bacterial bin, written by
                paper_tables_11.py lens from stage3f_virulence_lens/virulence_lens_by_bin.tsv. THE FLAGS ARE READ
                FROM IT AS THEY STAND; this step recomputes no flag.
  BIN_MAP       patch 29's bin_species_map.tsv: the only place a GTDB-Tk name is carried to an NCBI species. Read
                through patch 30's own bins_by_taxid, imported rather than copied.
  S12BF S12BH   human_combined_33/human_pathogens_combined.tsv and pathogen_calls_animal_plant.tsv, read through
                patch 30's own groups(), so a species is marked a counted human or animal (veterinary) pathogen
                here exactly when Tables S12ax and S14ad count it.
  P12_BY_ANIMAL patch 12's by_animal.tsv: the animals of the set and their diets, the denominators of the shares
                (the raw `diet_sheet` label, fruit and nectar merged as plant through paper_tables_11.DIET5).

What a flag is (workflow/scripts/virulence_lens.py, bin_flag(); NOT recomputed here, only described):

  a bin is flagged for a lens when its Kraken2 majority genus is one of that lens's genera
  (`bin_flag.genera`) AND it carries at least `bin_flag.min_diagnostic_hits` diagnostic PHI-base hits of that
  lens, each tested under the filter that lens reads (`lens_filter`: human and animal commensal, plant all).

The label is about the reference entry a hit matched, not the sample: it says the bin looks like an organism of
that lens and carries that lens's genes, and it is a shortlist, never a call that the organism is a pathogen here.

The flag columns. virulence_lens.py writes the flag over all PHI-base source organisms (`lens_flag`) and over
bacterial source organisms only (`bacterial_lens_flag`); bacteria_only_merge.py then puts the bacteria-only contig
layer beside each (`<column>_bacteria_only`). So Table S14g carries four flag columns, and this step reads one of
them (settings `flag_column`) and checks the other three against it bin by bin.

Tables
  lens_flagged_bins.tsv     one row per flagged bin: the animal, its diet, study and host species, the bin's
                            quality, its Kraken2 majority genus, its GTDB-Tk genus and species, the NCBI species
                            name of patch 29's map, the flag, the diagnostic hits of each host group, the four
                            flag columns and whether they agree
  lens_flag_summary.tsv     per host group: the bins and animals, the animals per diet with their shares, and
                            every Kraken2 genus, GTDB-Tk genus and GTDB-Tk species with its bins and animals,
                            marked where the species is a counted human or animal pathogen
  lens_flag_checks.tsv      one row per number of the Results, each with agrees yes or no; a count that is a sum
                            over the host groups is named `_summed_over_host_groups` and is followed by its
                            `_distinct` row, so no two rows of this table are the same count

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


P11 = load("paper_tables_11")
P30 = load("bin_groups_30")
P12 = P30.P12
read, write, fmt = P12.read, P12.write, P12.fmt
DIET5, DIET_ORDER = P11.DIET5, P11.DIET_ORDER
DEFAULTS = {"host_groups": ["animal", "human", "plant"],
            "flag_columns": ["lens_flag", "lens_flag_bacteria_only",
                             "bacterial_lens_flag", "bacterial_lens_flag_bacteria_only"],
            "flag_column": "lens_flag_bacteria_only",
            "figure1_flag_column": "lens_flag",
            "combined_calls": ["established", "emerging"],
            "pathogen_calls": ["established", "emerging"],
            "lens_filter": {}, "bin_flag": {}, "expected": {}}


def die(msg):
    sys.exit(f"lens_flag_bins_42: {msg}")


def clean(v):
    return (v or "").strip()


def flags_of(row, col):
    """The lenses a flag cell names, in the file's own `;` form."""
    return [p for p in (clean(row.get(col, "")).split(";")) if p]


def split_column(col):
    """(scope, layer) of a flag column name: `bacterial_` / `` and `_bacteria_only` / ``."""
    layer = "_bacteria_only" if col.endswith("_bacteria_only") else ""
    base = col[: len(col) - len(layer)] if layer else col
    sc = "bacterial_" if base.startswith("bacterial_") else ""
    if base[len(sc):] != "lens_flag":
        die(f"{col} is not a flag column (expected [bacterial_]lens_flag[_bacteria_only])")
    return sc, layer


def main(lens_by_bin, bin_map, s12bf, s12bh, p12_by_animal, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    groups = list(st["host_groups"])
    col = st["flag_column"]
    sc, layer = split_column(col)
    os.makedirs(out, exist_ok=True)

    bins = read(lens_by_bin)
    if not bins:
        die(f"{lens_by_bin} has no bin")
    diag_col = {g: P11.diag_col(sc, g, st) + layer for g in groups}
    need = ["bin_id", "run_accession", "sample_id", "study", "species", "diet", "diet_sheet", "quality",
            "kraken2_majority_genus", "gtdb_genus", "gtdb_species"]
    need += list(st["flag_columns"]) + list(diag_col.values())
    missing = [c for c in need if c not in bins[0]]
    if missing:
        die(f"{lens_by_bin} has no column {missing}; it is Table S14g, paper_tables_11.py lens over both "
            f"contig layers (the `_bacteria_only` columns come from bacteria_only_merge.py)")

    # ---- the animals and their diets: the denominators of every share ------------------------------------------
    animals = read(p12_by_animal)
    if not animals:
        die(f"{p12_by_animal} has no animal")
    diet_of = {}
    for r in animals:
        # `diet_sheet` is the sheet's own label (fruit, nectar, ...); `diet` already holds the merged one (plant)
        s, d = clean(r["sample"]), clean(r["diet_sheet"])
        if d not in DIET5:
            die(f"{s}: diet_sheet {d!r} is none of {sorted(DIET5)}")
        diet_of[s] = DIET5[d]
    n_animals = len(diet_of)
    diets = [d for d in DIET_ORDER if any(v == d for v in diet_of.values())]
    diet_total = {d: sum(1 for v in diet_of.values() if v == d) for d in diets}

    # ---- the NCBI species of a bin and the two pathogen lists, patch 29's map and patch 30's own functions ------
    gr = P30.groups(s12bf, s12bh, st)
    # `-` for the S4 path: patch 30 reads S4 only for the bin size, which this patch never uses.
    kept, by_taxid, unmapped, _size = P30.bins_by_taxid(bin_map, lens_by_bin, "-", st)
    unmapped_reason = {r["bin_id"]: clean(r.get("reason_unmatched", "")) or "no ncbi_taxid in the map"
                       for r in unmapped}
    taxid_of = {b: clean(r.get("ncbi_taxid", "")) for b, r in kept.items()}
    ncbi_of = {b: clean(r.get("ncbi_name", "")) for b, r in kept.items()}
    call_of = {g: {t: v["call"] for (gg, t), v in gr.items() if gg == g} for g in ("human", "animal", "plant")}

    # ---- Table S14ag: one row per flagged bin -------------------------------------------------------------------
    rows, by_group_bins, by_group_animals = [], defaultdict(set), defaultdict(set)
    combo_bins, combo_animals = defaultdict(set), defaultdict(set)
    flagged_any, animals_any, disagree = set(), set(), []
    per_column = {c: set() for c in st["flag_columns"]}
    for b in bins:
        bid, animal = clean(b["bin_id"]), clean(b["sample_id"])
        for c in st["flag_columns"]:
            if flags_of(b, c):
                per_column[c].add(bid)
        mine = flags_of(b, col)
        sets = {c: tuple(sorted(flags_of(b, c))) for c in st["flag_columns"]}
        agree = len(set(sets.values())) == 1
        if not agree:
            disagree.append({"bin_id": bid, **{c: ";".join(sets[c]) or "-" for c in st["flag_columns"]}})
        if not mine:
            continue
        unknown = [g for g in mine if g not in groups]
        if unknown:
            die(f"{bid}: {col} names {unknown}, which settings host_groups does not hold")
        taxid = taxid_of.get(bid, "")
        flagged_any.add(bid)
        animals_any.add(animal)
        combo_bins[";".join(sorted(mine))].add(bid)
        combo_animals[";".join(sorted(mine))].add(animal)
        for g in mine:
            by_group_bins[g].add(bid)
            by_group_animals[g].add(animal)
        rows.append({
            "bin_id": bid, "run_accession": clean(b["run_accession"]), "animal": animal,
            "host_species": clean(b["species"]), "diet": clean(b["diet"]), "diet_sheet": clean(b["diet_sheet"]),
            "study": clean(b["study"]), "quality": clean(b["quality"]),
            "kraken2_majority_genus": clean(b["kraken2_majority_genus"]),
            "gtdb_genus": clean(b["gtdb_genus"]), "gtdb_species": clean(b["gtdb_species"]),
            "ncbi_species": ncbi_of.get(bid, ""), "ncbi_taxid": taxid,
            "ncbi_species_unmapped_reason": unmapped_reason.get(bid, ""),
            "flag": ";".join(sorted(mine)), "flagged_host_groups": len(mine),
            **{f"flagged_{g}": "yes" if g in mine else "no" for g in groups},
            **{f"{g}_diagnostic_hits": clean(b.get(diag_col[g], "")) for g in groups},
            "human_pathogen_call_S12bf": call_of["human"].get(taxid, ""),
            "animal_pathogen_call_S12bh": call_of["animal"].get(taxid, ""),
            "plant_pathogen_call_S12bh": call_of["plant"].get(taxid, ""),
            **{c: ";".join(sets[c]) for c in st["flag_columns"]},
            "flag_columns_agree": "yes" if agree else "no",
        })
    if not rows:
        die(f"{col} flags no bin in {lens_by_bin}")
    rows.sort(key=lambda r: (DIET_ORDER.index(r["diet"]), r["animal"], r["bin_id"]))
    cols = ["bin_id", "run_accession", "animal", "host_species", "diet", "diet_sheet", "study", "quality",
            "kraken2_majority_genus", "gtdb_genus", "gtdb_species", "ncbi_species", "ncbi_taxid",
            "ncbi_species_unmapped_reason", "flag", "flagged_host_groups"] \
        + [f"flagged_{g}" for g in groups] + [f"{g}_diagnostic_hits" for g in groups] \
        + ["human_pathogen_call_S12bf", "animal_pathogen_call_S12bh", "plant_pathogen_call_S12bh"] \
        + list(st["flag_columns"]) + ["flag_columns_agree"]
    write(f"{out}/lens_flagged_bins.tsv", cols, rows)

    # ---- Table S14ah: the summary per host group ----------------------------------------------------------------
    sm = []

    def srow(row_type, **kw):
        sm.append({"row_type": row_type, "host_group": "", "diet": "", "name": "", "rank": "",
                   "ncbi_species": "", "bins": "", "animals": "", "denominator": "", "denominator_animals": "",
                   "animals_share_pct": "", "human_pathogen_call_S12bf": "", "animal_pathogen_call_S12bh": "",
                   "plant_pathogen_call_S12bh": "", "note": "", **kw})

    srow("all_host_groups", bins=len(flagged_any), animals=len(animals_any),
         denominator="animals of the set", denominator_animals=n_animals,
         animals_share_pct=fmt(100 * len(animals_any) / n_animals),
         note="distinct bins and distinct animals over the host groups; a bin flagged for two groups is one bin")
    srow("all_host_groups_summed", bins=sum(len(by_group_bins[g]) for g in groups),
         animals=sum(len(by_group_animals[g]) for g in groups),
         note="the sum over the host-group rows below, in which a bin or animal flagged for two groups is counted "
              "twice; it is NOT the number of flagged bins or animals")
    for g in groups:
        srow("host_group", host_group=g, bins=len(by_group_bins[g]), animals=len(by_group_animals[g]),
             denominator="animals of the set", denominator_animals=n_animals,
             animals_share_pct=fmt(100 * len(by_group_animals[g]) / n_animals),
             note=f"genera: {', '.join(st['bin_flag'].get('genera', {}).get(g, []))}; at least "
                  f"{st['bin_flag'].get('min_diagnostic_hits', '')} diagnostic hits under the "
                  f"{st['lens_filter'].get(g, 'all')} filter")
    for combo in sorted(combo_bins, key=lambda k: (-len(combo_bins[k]), k)):
        srow("flag_combination", host_group=combo, bins=len(combo_bins[combo]),
             animals=len(combo_animals[combo]),
             note="bins whose flag is exactly this; the combination rows add up to the distinct bins")
    for g in groups:
        for d in diets:
            mine = [r for r in rows if r[f"flagged_{g}"] == "yes" and r["diet"] == d]
            an = {r["animal"] for r in mine}
            srow("diet", host_group=g, diet=d, bins=len(mine), animals=len(an),
                 denominator=f"animals of the {d} diet", denominator_animals=diet_total[d],
                 animals_share_pct=fmt(100 * len(an) / diet_total[d]) if diet_total[d] else "NA",
                 note="fruit and nectar merged as plant, as everywhere in this paper")
    for g in groups:
        mine = [r for r in rows if r[f"flagged_{g}"] == "yes"]
        for rank, field in (("kraken2_genus", "kraken2_majority_genus"), ("gtdb_genus", "gtdb_genus"),
                            ("gtdb_species", "gtdb_species")):
            seen = defaultdict(set)
            seen_an = defaultdict(set)
            extra = {}
            for r in mine:
                name = r[field] or "(none)"
                seen[name].add(r["bin_id"])
                seen_an[name].add(r["animal"])
                extra.setdefault(name, {"ncbi": set(), "h": set(), "a": set(), "p": set()})
                extra[name]["ncbi"].add(r["ncbi_species"])
                for k, c in (("h", "human_pathogen_call_S12bf"), ("a", "animal_pathogen_call_S12bh"),
                             ("p", "plant_pathogen_call_S12bh")):
                    if r[c]:
                        extra[name][k].add(r[c])
            for name in sorted(seen, key=lambda n: (-len(seen[n]), n)):
                e = extra[name]
                srow(rank, host_group=g, name=name, rank=rank, bins=len(seen[name]),
                     animals=len(seen_an[name]),
                     ncbi_species=";".join(sorted(x for x in e["ncbi"] if x)) if rank == "gtdb_species" else "",
                     human_pathogen_call_S12bf=";".join(sorted(e["h"])),
                     animal_pathogen_call_S12bh=";".join(sorted(e["a"])),
                     plant_pathogen_call_S12bh=";".join(sorted(e["p"])),
                     note="the Kraken2 majority genus is the one the flag rule tests"
                          if rank == "kraken2_genus" else
                          "a pathogen call is the species of patch 29's map in Table S12bf (human) or S12bh "
                          "(animal = veterinary, plant), counted when established or emerging")
    write(f"{out}/lens_flag_summary.tsv",
          ["row_type", "host_group", "diet", "rank", "name", "ncbi_species", "bins", "animals", "denominator",
           "denominator_animals", "animals_share_pct", "human_pathogen_call_S12bf", "animal_pathogen_call_S12bh",
           "plant_pathogen_call_S12bh", "note"], sm)

    # ---- Table S14ai: the check rows ------------------------------------------------------------------------------
    exp = st["expected"]
    checks = []

    def check(name, kind, value, key=None, note=""):
        e = exp.get(key if key is not None else name)
        checks.append({"check": name, "kind": kind, "value": value,
                       "expected": "" if e is None else e,
                       "agrees": "" if e is None else ("yes" if int(value) == int(e) else "no"),
                       "difference": "" if e is None else int(value) - int(e), "note": note})

    check("bins_in_table_S14g", "count", len(bins), note="the analysed bacterial bins the flags are read from")
    check("animals_in_the_set", "count", n_animals, note="patch 12's by_animal.tsv, the denominator of the shares")
    check("bins_flagged_distinct", "distinct", len(flagged_any),
          note=f"a bin with any lens in {col}, counted once")
    for g in groups:
        check(f"bins_flagged_{g}", "count", len(by_group_bins[g]))
    check("bins_flagged_summed_over_host_groups", "sum", sum(len(by_group_bins[g]) for g in groups),
          note="the host-group rows added up; a bin flagged for two groups is counted twice, so this is NOT "
               "bins_flagged_distinct")
    for combo in sorted(combo_bins):
        check(f"bins_flagged_exactly_{combo.replace(';', '_and_')}", "count", len(combo_bins[combo]),
              note="the flag is exactly this combination")
    check("bins_flagged_summed_over_flag_combinations", "sum", sum(len(v) for v in combo_bins.values()),
          note="the combinations are disjoint, so this must equal bins_flagged_distinct",
          key="bins_flagged_distinct")
    check("animals_with_a_flagged_bin_distinct", "distinct", len(animals_any))
    for g in groups:
        check(f"animals_with_a_flagged_bin_{g}", "count", len(by_group_animals[g]))
    check("animals_with_a_flagged_bin_summed_over_host_groups", "sum",
          sum(len(by_group_animals[g]) for g in groups),
          note="the host-group rows added up; an animal with bins flagged for two groups is counted twice, so "
               "this is NOT animals_with_a_flagged_bin_distinct")
    for c in st["flag_columns"]:
        checks.append({"check": f"bins_flagged_in_column_{c}", "kind": "count", "value": len(per_column[c]),
                       "expected": len(flagged_any),
                       "agrees": "yes" if len(per_column[c]) == len(flagged_any) else "no",
                       "difference": len(per_column[c]) - len(flagged_any),
                       "note": f"against {col}, the column this patch reads"})
    checks.append({"check": "bins_whose_four_flag_columns_differ", "kind": "count", "value": len(disagree),
                   "expected": 0, "agrees": "yes" if not disagree else "no", "difference": len(disagree),
                   "note": "bin by bin, not only in total: " + (", ".join(
                       f"{d['bin_id']} [" + " | ".join(d[c] for c in st["flag_columns"]) + "]"
                       for d in disagree[:5]) if disagree else "the four columns are identical")})
    checks.append({"check": "flag_column_read_by_this_patch", "kind": "column", "value": col, "expected": "",
                   "agrees": "", "difference": "",
                   "note": "settings flag_column; the other three are checked against it above"})
    checks.append({"check": "flag_column_behind_Figure_1", "kind": "column",
                   "value": st["figure1_flag_column"], "expected": "", "agrees": "", "difference": "",
                   "note": "Figure 1's flag band reads bin_function_table.tsv, which takes lens_flag and "
                           "bacterial_lens_flag from bin_omes.tsv (bin_omes.py); those are the all-contig layer "
                           "of the merged table, so the figure uses the unsuffixed columns"})
    checks.append({"check": "species_to_lens_table_behind_the_flags", "kind": "column", "value": "none",
                   "expected": "", "agrees": "", "difference": "",
                   "note": "the flag counts PHI-base diagnostic hits only (virulence_lens.py bin_flag -> "
                           "lens_counts -> bin_diag / bin_com), and a PHI-base hit takes the host label of its own "
                           "reference entry (virulence_lens_common.host_label). The species-to-lens table labels "
                           "the VFDB / Victors / E. coli set hits, which reach the <db>_<lens>_hits columns and no "
                           "flag, so neither config/virulence_species_lens.tsv nor the set's table changes a flag"})
    write(f"{out}/lens_flag_checks.tsv",
          ["check", "kind", "value", "expected", "agrees", "difference", "note"], checks)
    if disagree:
        write(f"{out}/flag_column_disagreements.tsv",
              ["bin_id"] + list(st["flag_columns"]), disagree)

    print(f"{len(bins)} analysed bins, {len(flagged_any)} flagged in {col} "
          + ", ".join(f"{g} {len(by_group_bins[g])}" for g in groups)
          + f"; {len(animals_any)} of {n_animals} animals have a flagged bin ("
          + ", ".join(f"{g} {len(by_group_animals[g])}" for g in groups) + ")")
    bad = [c["check"] for c in checks if c["agrees"] == "no"]
    print("checks that disagree: " + (", ".join(bad) if bad else "none") + f" -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    main(*sys.argv[1:8])
