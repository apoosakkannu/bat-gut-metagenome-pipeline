"""Patch 16: two Methods tables of the second paper (Anbu, 2026-12-14; docs/csc/post/p16b_methods_figures.md).

usage:
  python3 -I methods_16.py sizes TAXA_BY_ANIMAL SAMPLES_TSV SAMPLES_DIR SETTINGS_JSON OUT_DIR
  python3 -I methods_16.py tests TESTS_CONFIG POST_SET_DIR OUT_TSV

sizes  The size of the screened contigs (bacterial and unclassified contigs >= 500 bp, `set_b_mb` of patch 12's
       by_animal.tsv, the value every per-Mb column of the paper divides by) and of the whole assembly (total_bp of
       samples/<sample>/summary.tsv) per animal, per diet (fruit and nectar as plant) and their Kruskal-Wallis tests
       between the diets in patch 12's three animal sets (all, set_b_20mb, two_studies). Writes
       contig_size_by_animal.tsv, contig_size_by_diet.tsv and contig_size_tests.tsv. The test is pathogen_contigs_12's
       kw_tests (tie-corrected H, asymptotic chi-square p with df = diets - 1, permutation p beside it); q_bh is
       Benjamini-Hochberg over the two measures of an animal set, q_bh_all_sets over all six rows.

tests  One row per numbered table and animal set: the measure, the test, how many tests the table holds, the
       correction family and the diets, counted from the table itself. TESTS_CONFIG
       (config/csc/post/statistical_tests_16.tsv) names, per table, the source file under POST_SET_DIR and its
       columns; see that file's header.

Standard library only.
"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = load("pathogen_contigs_12", "pathogen_contigs_12.py")
R14 = load("relative_14", "relative_14.py")
DIET_ORDER = P12.DIET_ORDER
read, write, fmt = P12.read, P12.write, P12.fmt
MEASURES = (("screened_contigs_mb", "screened_mb"), ("assembly_mb", "total_mb"))


def die(msg):
    sys.exit(f"methods_16: {msg}")


# ---- sizes -----------------------------------------------------------------------------------------------------------
def sizes(taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {"n_perm": 9999, "seed": 20261214, **json.loads(settings_json)}
    meta, set_names, _sheet = R14.animals_of(taxa_by_animal, samples_path, sdir)
    os.makedirs(out, exist_ok=True)
    animals = sorted(meta, key=lambda a: (DIET_ORDER.index(meta[a]["diet"]), a))
    by_animal = [{"sample": a, "study": meta[a]["study"], "diet": meta[a]["diet"],
                  "screened_contigs_mb": fmt(meta[a]["screened_mb"], "{:.3f}"),
                  "assembly_mb": fmt(meta[a]["total_mb"], "{:.3f}"),
                  "screened_share_of_assembly_pct": fmt(100 * meta[a]["screened_mb"] / meta[a]["total_mb"], "{:.1f}"),
                  **{f"in_{s}": "yes" if s in meta[a]["sets"] else "no" for s in set_names}} for a in animals]
    write(f"{out}/contig_size_by_animal.tsv", list(by_animal[0]), by_animal)

    diet_rows, test_rows = [], []
    for s in set_names:
        members = [a for a in animals if s in meta[a]["sets"]]
        if not members:
            die(f"animal set {s} is empty")
        for d in DIET_ORDER + ["all diets"]:
            mine = [a for a in members if d == "all diets" or meta[a]["diet"] == d]
            if not mine:
                continue
            row = {"animal_set": s, "diet": d, "animals": len(mine)}
            for name, key in MEASURES:
                row.update(R14.stats([meta[a][key] for a in mine], f"{name}_"))
                row[f"{name}_sum"] = fmt(sum(meta[a][key] for a in mine), "{:.1f}")
            row.update(R14.stats([100 * meta[a]["screened_mb"] / meta[a]["total_mb"] for a in mine],
                                 "screened_share_of_assembly_pct_"))
            diet_rows.append(row)
        res = P12.kw_tests(members, {a: meta[a]["diet"] for a in members},
                           [(name, {a: meta[a][key] for a in members}) for name, key in MEASURES],
                           int(st["n_perm"]), int(st["seed"]))
        per = {d: sum(meta[a]["diet"] == d for a in members) for d in DIET_ORDER}
        block = []
        for name, _ in MEASURES:
            r = res[name]
            block.append({"animal_set": s, "measure": name, "animals": r["animals"], "diets": r["diets"],
                          "animals_per_diet": ";".join(f"{d}={n}" for d, n in per.items() if n),
                          "H": fmt(r["H"]), "df": r["df"], "p_asymptotic": fmt(r["p_asym"]),
                          "_p": r["p_asym"], "p_permutation": fmt(r["p_perm"]), "n_perm": st["n_perm"]})
        for row, q in zip(block, P12.bh([r["_p"] for r in block])):
            row["q_bh"] = fmt(q)
        test_rows += block
    for row, q in zip(test_rows, P12.bh([r["_p"] for r in test_rows])):
        row["q_bh_all_sets"] = fmt(q)
    write(f"{out}/contig_size_by_diet.tsv", list(diet_rows[0]), diet_rows)
    cols = ["animal_set", "measure", "animals", "diets", "animals_per_diet", "H", "df", "p_asymptotic", "q_bh",
            "q_bh_all_sets", "p_permutation", "n_perm"]
    write(f"{out}/contig_size_tests.tsv", cols, test_rows)
    for r in test_rows:
        print(f"contig size: {r['animal_set']} {r['measure']} n={r['animals']} H={r['H']} p={r['p_asymptotic']} "
              f"q={r['q_bh']}")


# ---- tests -----------------------------------------------------------------------------------------------------------
def is_num(x):
    try:
        float(x)
    except (TypeError, ValueError):
        return False
    return x not in ("", "NA", "nan")


def diet_names(values):
    """The diets of a table's `diets` cells: names joined by ; or , (optionally name=n), or a count."""
    names, counts = set(), set()
    for v in values:
        v = (v or "").strip()
        if not v or v == "NA":
            continue
        if v.isdigit():
            counts.add(int(v))
            continue
        for part in v.replace(",", ";").split(";"):
            part = part.split("=")[0].strip()
            if part:
                names.add(part)
    if names:
        order = [d for d in DIET_ORDER if d in names] + sorted(names - set(DIET_ORDER))
        return f"{len(order)}: " + ", ".join(order)
    if counts:
        return ", ".join(str(c) for c in sorted(counts)) + " (number of diets in the table)"
    return "NA"


def cols_of(cell):
    return [c.strip() for c in (cell or "").split(",") if c.strip()]


def tests(config_path, post_dir, out):
    conf = read(config_path)
    need = ["table", "source", "test", "measure", "measure_columns", "set_column", "family_columns", "p_column",
            "diets_column", "diets_fixed", "filter", "correction"]
    if not conf or [c for c in need if c not in conf[0]]:
        die(f"{config_path} needs the columns {need}")
    rows = []
    for c in conf:
        path = os.path.join(post_dir, c["source"])
        if not os.path.exists(path):
            die(f"{c['table']}: no {path}")
        src = read(path)
        if not src:
            die(f"{c['table']}: {path} has no row")
        flt = [kv.split("=", 1) for kv in cols_of(c["filter"].replace(";", ","))]
        miss = [x for x in cols_of(c["measure_columns"]) + cols_of(c["family_columns"]) + [c["p_column"]]
                + cols_of(c["set_column"]) + [k for k, _ in flt] + cols_of(c["diets_column"]) if x not in src[0]]
        if miss:
            die(f"{c['table']}: {path} has no column {miss}")
        src = [r for r in src if all(r[k] == v for k, v in flt)]
        if not src:
            die(f"{c['table']}: no row of {path} passes the filter {c['filter']}")
        set_of = (lambda r: r[c["set_column"]]) if c["set_column"] else (lambda r: "all (one animal set)")
        sets = []
        for r in src:
            if set_of(r) not in sets:
                sets.append(set_of(r))
        for s in sets:
            mine = [r for r in src if set_of(r) == s]
            tested = [r for r in mine if is_num(r[c["p_column"]])]
            fams = {}
            for r in tested:
                fams.setdefault(tuple(r[k] for k in cols_of(c["family_columns"])), []).append(r)
            measures = {tuple(r[k] for k in cols_of(c["measure_columns"])) for r in mine}
            rows.append({
                "table": c["table"], "measure": c["measure"], "test": c["test"], "animal_set": s,
                "tests": len(tested), "rows_not_tested": len(mine) - len(tested),
                "measures_or_taxa": len(measures), "correction": c["correction"],
                "correction_families": len(fams),
                "tests_per_family": ";".join(str(n) for n in sorted({len(v) for v in fams.values()})) or "NA",
                "diets": diet_names(r.get(c["diets_column"], "") for r in mine) if c["diets_column"]
                else (c["diets_fixed"] or "NA"),
                "p_column": c["p_column"], "source": c["source"], "note": c.get("note", ""),
            })
    cols = ["table", "measure", "test", "animal_set", "tests", "rows_not_tested", "measures_or_taxa", "correction",
            "correction_families", "tests_per_family", "diets", "p_column", "source", "note"]
    write(out, cols, rows)
    for t in dict.fromkeys(r["table"] for r in rows):
        mine = [r for r in rows if r["table"] == t]
        print(f"tests: {t} " + ", ".join(f"{r['animal_set']} {r['tests']}" for r in mine)
              + f" (total {sum(r['tests'] for r in mine)})")


def main():
    if len(sys.argv) < 2:
        die(__doc__)
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "sizes" and len(args) == 5:
        sizes(*args)
    elif cmd == "tests" and len(args) == 3:
        tests(*args)
    else:
        die(__doc__)


if __name__ == "__main__":
    main()
