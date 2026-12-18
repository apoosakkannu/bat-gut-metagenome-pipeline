"""Patch 14: gene and hit counts per animal made comparable between diets whose assemblies differ in size
(scripts/csc/post/rules/p14_relative.smk). Anbu, 2026-12-14. Standard library only.

Resistance version 3 per Mb is in S15n / S15o themselves since patch 14c (scripts/csc/post/resistance_v3_tables.py).

usage:
  relative_14.py lens LENS_BY_BIN TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR
  relative_14.py lens_tests LENS_BY_BIN TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR
  relative_14.py contig_vfdb LENS_CONTIGS TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR

Animals and sets
  Every animal of patch 12's by_animal.tsv (the post-set animals with screened contigs), with its diet (fruit and nectar
  as plant), study and membership of the three animal sets of patch 12: all, set_b_<N>mb (set B contigs >= 500 bp of
  at least N Mb, the 20 Mb repeat) and two_studies (the studies with more than two diets).

Megabases (patch 14b: one denominator for the paper, Mb of screened contigs)
  per Mb = per Mb of set B contigs >= 500 bp (Kraken2 bacteria + unclassified): set_b_mb of patch 12's by_animal.tsv,
  the plant screens' value, the same contig set and definition as kept_mb_B of the function table (S5e) and the set
  the 20 Mb repeat filters on. Extra, for comparison only: per Mb of assembly = total_bp / 1e6 of
  samples/<sample>/summary.tsv (every contig of the MEGAHIT assembly): columns ..._assembly_mb, not tested.

lens
  LENS_BY_BIN = patch 11's lens_by_bin.tsv (S14g: the analysed bacterial bins kept there). Per animal the sums of the
  hit columns of S14h over its kept bins (0 for an animal without a kept bin), per diet: the sum (S14h's value), the
  median and range per animal, per Mb (set B), per bin (only where the diet has a kept bin) and per Mb of assembly
  (the comparison), in both contig layers of S14h (all contigs; _bacteria_only = bacterial and unclassified contigs,
  the one the text cites).

lens_tests (patch 15, S14l: the diet tests of S14k)
  Per animal = the sum of the hit column over its kept bins (0 for an animal without a kept analysed bacterial bin), per
  megabase = per animal / set_b_mb. For each animal set of patch 12 (all; set_b_<N>mb; two_studies) and each measure
  of settings lens_tests (column, scale per_animal or per_mb): Kruskal-Wallis H between the diets present (fruit and
  nectar as plant), tie-corrected, asymptotic chi-square p (df = diets - 1) and the permutation p beside it
  (settings n_perm, seed; one shuffle per permutation serves every measure of the set), Benjamini-Hochberg q over the
  measures of each animal set (q_bh, the one the text cites) and over every row of the table (q_bh_all_sets).

contig_vfdb (patch 19, S14m: VFDB hits on all screened contigs per animal, Anbu 2026-12-14)
  LENS_CONTIGS = patch 2's stage3f_virulence_lens/virulence_lens_contigs.tsv (every screened contig with a hit, binned
  or not). Per animal = the number of gene names in settings contig_vfdb_column (vfdb_genes_bacteria_only: bacterial
  and unclassified contigs) summed over the animal's contigs, each name one hit (a cell can hold several, split on ;
  or ,); 0 for an animal without a hit. Per megabase = per animal / set_b_mb. Per animal set of patch 12 and per scale
  (per_animal, per_mb): diet rows (animals, animals with a hit, total hits, median, quartiles, range; total_hits_all_
  contigs = the same count on contig_vfdb_check_column, vfdb_genes, as a check) and one test row: Kruskal-Wallis as
  lens_tests (tie-corrected H, asymptotic chi-square p, df = diets - 1, permutation p beside it), Benjamini-Hochberg q
  over the two scales of an animal set (q_bh) and over the test rows of every set (q_bh_all_sets). Hits of runs that
  are not animals of TAXA_BY_ANIMAL are counted in the log only.
"""
import csv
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
DIET_ORDER = P12.DIET_ORDER
read, write, fmt, median, quantile = P12.read, P12.write, P12.fmt, P12.median, P12.quantile
DEFAULTS = {"min_mb": 20, "n_perm": 9999, "seed": 20261214,
            "contig_vfdb_column": "vfdb_genes_bacteria_only", "contig_vfdb_check_column": "vfdb_genes",
            "lens_tests": [["vfdb_hits", "per_mb"], ["vfdb_hits", "per_animal"],
                           ["human_commensal_diagnostic_hits_bacteria_only", "per_mb"],
                           ["animal_commensal_diagnostic_hits_bacteria_only", "per_mb"]]}


def die(msg):
    sys.exit(f"relative_14: {msg}")


def animals_of(taxa_by_animal, samples_path, sdir):
    """sample -> {diet, study, sets, screened_mb, total_mb}, and the sheet index (sample and run names -> sample).
    screened_mb = set_b_mb of patch 12's by_animal.tsv (set B contigs >= 500 bp, the plant screens' value)."""
    rows = read(taxa_by_animal)
    if not rows:
        die(f"{taxa_by_animal} has no animal")
    set_cols = [c for c in rows[0] if c.startswith("in_")]
    sheet = P12.sheet_index(read(samples_path))
    meta = {}
    for r in rows:
        s = r["sample"]
        with open(f"{sdir}/{s}/summary.tsv", newline="") as h:
            srow = next(csv.DictReader(h, delimiter="\t"), None)
        if srow is None or srow.get("total_bp") in (None, "", "NA"):
            die(f"{sdir}/{s}/summary.tsv has no total_bp")
        if r["set_b_mb"] in ("", "NA") or float(r["set_b_mb"]) <= 0:
            die(f"{s}: no set B Mb in {taxa_by_animal}")
        meta[s] = {"diet": r["diet"], "study": r["study"], "set_b_mb": r["set_b_mb"],
                   "screened_mb": float(r["set_b_mb"]), "total_mb": int(float(srow["total_bp"])) / 1e6,
                   "sets": [c[3:] for c in set_cols if r[c] == "yes"]}
        if meta[s]["total_mb"] <= 0:
            die(f"{s}: total_bp is 0")
    return meta, [c[3:] for c in set_cols], sheet


def stats(v, prefix=""):
    if not v:
        return {f"{prefix}{k}": "NA" for k in ("median", "q1", "q3", "min", "max", "mean")}
    return {f"{prefix}median": fmt(median(v)), f"{prefix}q1": fmt(quantile(v, 0.25)),
            f"{prefix}q3": fmt(quantile(v, 0.75)), f"{prefix}min": fmt(min(v)), f"{prefix}max": fmt(max(v)),
            f"{prefix}mean": fmt(sum(v) / len(v))}


# ---- virulence lens --------------------------------------------------------------------------------------------------
def lens(by_bin_path, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    p11 = load("paper_tables_11", "paper_tables_11.py")
    meta, set_names, sheet = animals_of(taxa_by_animal, samples_path, sdir)
    bins = read(by_bin_path)
    measures = [(f"{db}_hits", f"{db}_hits") for db in p11.DBS]
    measures += [(f"{sc}{lens_}_diagnostic_hits", p11.diag_col(sc, lens_, st))
                 for sc in p11.SCOPES for lens_ in ("human", "animal")]
    layers = [""] + (["_bacteria_only"] if bins and all(c + "_bacteria_only" in bins[0] for _, c in measures) else [])
    miss = [c for _, c in measures if bins and c not in bins[0]]
    if miss:
        die(f"{by_bin_path} has no column {miss}")
    per_bin = {s: [] for s in meta}
    for b in bins:
        sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", ""))
        if sr is None or sr["sample"] not in meta:
            die(f"bin {b.get('bin_id')} of {by_bin_path}: animal {b['run_accession']} is not in {taxa_by_animal}")
        per_bin[sr["sample"]].append(b)

    def num(r, col):
        return float(r.get(col) or 0)

    rows = []
    for d in DIET_ORDER + ["all"]:
        dm = [s for s in meta if d == "all" or meta[s]["diet"] == d]
        if not dm:
            continue
        dbins = [b for s in dm for b in per_bin[s]]
        for lay in layers:
            for name, col in measures:
                c = col + lay
                pa = [sum(num(b, c) for b in per_bin[s]) for s in dm]
                r = {"diet": d, "contig_layer": "bacteria_only" if lay else "all_contigs", "measure": name + lay,
                     "source_column": c, "animals": len(dm),
                     "animals_with_a_kept_bin": sum(1 for s in dm if per_bin[s]), "bins": len(dbins),
                     "sum": fmt(sum(pa), "{:g}"),
                     "screened_mb_median": fmt(median([meta[s]["screened_mb"] for s in dm])),
                     "assembly_mb_median": fmt(median([meta[s]["total_mb"] for s in dm]))}
                r.update(stats(pa, "per_animal_"))
                r.update(stats([x / meta[s]["screened_mb"] for s, x in zip(dm, pa)], "per_mb_"))
                r.update(stats([num(b, c) for b in dbins], "per_bin_"))
                r.update(stats([x / meta[s]["total_mb"] for s, x in zip(dm, pa)], "per_assembly_mb_"))
                rows.append(r)
    os.makedirs(out, exist_ok=True)
    write(f"{out}/lens_relative_by_diet.tsv", list(rows[0]), rows)
    head = [r for r in rows if r["measure"] == "vfdb_hits" + layers[-1]]
    print(f"lens: {len(bins)} kept bins in {sum(1 for s in meta if per_bin[s])} of {len(meta)} animals; layers "
          f"{layers}; {head[0]['measure'] if head else ''} per diet (sum, median per animal, median per Mb): "
          + "; ".join(f"{r['diet']} {r['sum']}, {r['per_animal_median']}, {r['per_mb_median']}" for r in head)
          + f" -> {out}")


# ---- diet tests of the lens (patch 15) --------------------------------------------------------------------------------
def lens_tests(by_bin_path, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    meta, set_names, sheet = animals_of(taxa_by_animal, samples_path, sdir)
    bins = read(by_bin_path)
    tests = [tuple(t) for t in st["lens_tests"]]
    bad = [sc for _, sc in tests if sc not in ("per_animal", "per_mb")]
    if bad:
        die(f"lens_tests scale {bad}: use per_animal or per_mb")
    miss = sorted({c for c, _ in tests if bins and c not in bins[0]})
    if miss:
        die(f"{by_bin_path} has no column {miss}")
    per_animal = {(s, c): 0.0 for s in meta for c, _ in tests}
    kept = {s: 0 for s in meta}
    for b in bins:
        sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", ""))
        if sr is None or sr["sample"] not in meta:
            die(f"bin {b.get('bin_id')} of {by_bin_path}: animal {b['run_accession']} is not in {taxa_by_animal}")
        kept[sr["sample"]] += 1
        for c in dict.fromkeys(c for c, _ in tests):           # a column tested at two scales is summed once
            per_animal[(sr["sample"], c)] += float(b.get(c) or 0)

    def value(s, c, sc):
        return per_animal[(s, c)] / meta[s]["screened_mb"] if sc == "per_mb" else per_animal[(s, c)]

    diet_of = {s: meta[s]["diet"] for s in meta}
    rows = []
    for set_name in set_names:
        members = [s for s in meta if set_name in meta[s]["sets"]]
        if not members:
            continue
        vals = [(f"{c}|{sc}", {s: value(s, c, sc) for s in members}) for c, sc in tests]
        res = P12.kw_tests(members, diet_of, vals, st["n_perm"], st["seed"])
        block = []
        for (c, sc), (key, v) in zip(tests, vals):
            r = res[key]
            row = {"animal_set": set_name, "measure": f"{c}_{sc}", "source_column": c, "scale": sc,
                   "animals": r["animals"], "animals_with_a_kept_bin": sum(1 for s in members if kept[s]),
                   "diets": r["diets"],
                   "animals_per_diet": ";".join(f"{d}={sum(1 for s in members if diet_of[s] == d)}"
                                                for d in r["diets"].split(";") if d)}
            for d in DIET_ORDER:
                dv = [v[s] for s in members if diet_of[s] == d]
                row[f"{d}_median"] = fmt(median(dv)) if dv else "NA"
            row.update({"H": fmt(r["H"]), "df": r["df"] if r["H"] is not None else "NA",
                        "p_asymptotic": fmt(r["p_asym"]), "p_permutation": fmt(r["p_perm"]), "n_perm": st["n_perm"],
                        "_p": r["p_asym"]})
            block.append(row)
        for row, q in zip(block, P12.bh([r["_p"] for r in block])):
            row["q_bh"] = fmt(q)
        rows += block
    for row, q in zip(rows, P12.bh([r["_p"] for r in rows])):
        row["q_bh_all_sets"] = fmt(q)
    cols = [c for c in rows[0] if c != "_p" and not c.startswith("q_bh")]
    cols = cols[:cols.index("p_asymptotic") + 1] + ["q_bh", "q_bh_all_sets"] + cols[cols.index("p_asymptotic") + 1:]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/lens_diet_tests.tsv", cols, rows)
    print("lens tests (q_bh per animal set): " + "; ".join(
        f"{r['animal_set']} {r['measure']} n={r['animals']} H={r['H']} p={r['p_asymptotic']} q={r['q_bh']}"
        for r in rows) + f" -> {out}")


# ---- VFDB hits on all screened contigs (patch 19) ---------------------------------------------------------------------
def split_hits(value):
    """Gene names of a cell (; or , between them), each one hit."""
    return [x for x in (value or "").replace(",", ";").split(";") if x.strip()]


def contig_vfdb(contigs_path, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    meta, set_names, sheet = animals_of(taxa_by_animal, samples_path, sdir)
    col, chk = st["contig_vfdb_column"], st["contig_vfdb_check_column"]
    contigs = read(contigs_path)
    miss = [c for c in ("run_accession", col, chk) if contigs and c not in contigs[0]]
    if miss:
        die(f"{contigs_path} has no column {miss}")
    hits = {s: 0 for s in meta}
    check = {s: 0 for s in meta}
    outside, outside_runs, total, total_check = 0, set(), 0, 0
    for c in contigs:
        n, m = len(split_hits(c[col])), len(split_hits(c[chk]))
        total += n
        total_check += m
        sr = sheet.get(c["run_accession"])
        if sr is None or sr["sample"] not in meta:
            if n or m:
                outside += n
                outside_runs.add(c["run_accession"])
            continue
        hits[sr["sample"]] += n
        check[sr["sample"]] += m

    def value(s, sc):
        return hits[s] / meta[s]["screened_mb"] if sc == "per_mb" else float(hits[s])

    diet_of = {s: meta[s]["diet"] for s in meta}
    scales = ["per_animal", "per_mb"]
    rows, tests = [], []
    for set_name in set_names:
        members = [s for s in meta if set_name in meta[s]["sets"]]
        if not members:
            continue
        vals = [(sc, {s: value(s, sc) for s in members}) for sc in scales]
        res = P12.kw_tests(members, diet_of, vals, st["n_perm"], st["seed"])
        block = []
        for sc, v in vals:
            for d in DIET_ORDER + ["all"]:
                dm = [s for s in members if d == "all" or diet_of[s] == d]
                if not dm:
                    continue
                r = {"row_type": "diet", "animal_set": set_name, "scale": sc, "diet": d, "animals": len(dm),
                     "animals_with_a_hit": sum(1 for s in dm if hits[s]),
                     "total_hits": sum(hits[s] for s in dm), "total_hits_all_contigs": sum(check[s] for s in dm),
                     "screened_mb_sum": fmt(sum(meta[s]["screened_mb"] for s in dm), "{:.3f}")}
                r.update(stats([v[s] for s in dm]))
                rows.append(r)
            t = res[sc]
            row = {"row_type": "test", "animal_set": set_name, "scale": sc, "diet": t["diets"],
                   "animals": t["animals"], "animals_with_a_hit": sum(1 for s in members if hits[s]),
                   "total_hits": sum(hits[s] for s in members),
                   "total_hits_all_contigs": sum(check[s] for s in members),
                   "screened_mb_sum": fmt(sum(meta[s]["screened_mb"] for s in members), "{:.3f}"),
                   "animals_per_diet": ";".join(f"{d}={sum(1 for s in members if diet_of[s] == d)}"
                                                for d in t["diets"].split(";") if d),
                   "H": fmt(t["H"]), "df": t["df"] if t["H"] is not None else "NA",
                   "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]), "n_perm": st["n_perm"],
                   "_p": t["p_asym"]}
            row.update(stats([v[s] for s in members]))
            block.append(row)
        for row, q in zip(block, P12.bh([r["_p"] for r in block])):
            row["q_bh"] = fmt(q)
        tests += block
    for row, q in zip(tests, P12.bh([r["_p"] for r in tests])):
        row["q_bh_all_sets"] = fmt(q)
    cols = ["row_type", "animal_set", "scale", "diet", "animals", "animals_with_a_hit", "total_hits",
            "total_hits_all_contigs", "screened_mb_sum", "median", "q1", "q3", "min", "max", "mean",
            "animals_per_diet", "H", "df", "p_asymptotic", "q_bh", "q_bh_all_sets", "p_permutation", "n_perm"]
    order = {(r["animal_set"], r["scale"]): i for i, r in enumerate(tests)}
    allrows = sorted(rows + tests, key=lambda r: (order[(r["animal_set"], r["scale"])], r["row_type"] == "test"))
    for r in allrows:
        for c in cols:
            r.setdefault(c, "NA")
    os.makedirs(out, exist_ok=True)
    write(f"{out}/vfdb_contigs_by_diet.tsv", cols, allrows)
    print(f"contig_vfdb: {len(contigs)} contig rows, {total} hits in {col} ({total_check} in {chk}); "
          f"{total - outside} on {sum(1 for s in meta if hits[s])} of {len(meta)} animals; {outside} hits on "
          f"{len(outside_runs)} runs that are not animals of {taxa_by_animal}"
          + (f" ({';'.join(sorted(outside_runs)[:10])})" if outside_runs else ""))
    for t in tests:
        print(f"  {t['animal_set']} {t['scale']}: n={t['animals']} medians "
              + ", ".join(f"{r['diet']} {r['median']}" for r in rows
                          if r["animal_set"] == t["animal_set"] and r["scale"] == t["scale"] and r["diet"] != "all")
              + f"; H={t['H']} df={t['df']} p={t['p_asymptotic']} q={t['q_bh']} p_perm={t['p_permutation']}")
    print(f"-> {out}/vfdb_contigs_by_diet.tsv")


if __name__ == "__main__":
    if len(sys.argv) == 8 and sys.argv[1] == "lens":
        lens(*sys.argv[2:])
    elif len(sys.argv) == 8 and sys.argv[1] == "lens_tests":
        lens_tests(*sys.argv[2:])
    elif len(sys.argv) == 8 and sys.argv[1] == "contig_vfdb":
        contig_vfdb(*sys.argv[2:])
    else:
        sys.exit(__doc__)
