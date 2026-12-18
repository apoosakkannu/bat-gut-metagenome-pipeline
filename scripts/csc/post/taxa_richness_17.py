"""Patch 17: bacterial taxa per animal on contigs, by Kraken2 rank (Anbu, 2026-12-14; docs/csc/post/p17_taxa_richness.md).
Patch 20 (Anbu, 14 Dec): set_b is the main rule (the first denominator) and the diet tests of taxa per animal (S12al).

usage: python3 -I taxa_richness_17.py TAXA_BY_ANIMAL SAMPLES_DIR SETTINGS_JSON OUT_DIR

Per animal (patch 12's by_animal.tsv: the post-set animals, diet with fruit and nectar as plant, study, animal sets and
`set_b_contigs`), every contig of samples/<sample>/contig_labels.tsv.gz whose Kraken2 taxon lies under
Bacteria (the sample's kraken2/report.txt tree) counts for each phylum (P), genus (G) and species (S) in its lineage: a
contig called at a strain or subspecies counts for its species, genus and phylum; a contig called at the family counts
for its phylum only. Names are Kraken2 (NCBI) names.

A taxon is present in an animal when its contigs are at least pct % of the animal's denominator contigs (contigs
needed = ceil(pct x denominator / 100), at least 1). Denominators (SETTINGS `denominators`, the first is the main rule; patch 20: set_b first):
  set_b         numerator: the taxon's contigs >= min_bp; denominator: bacterial and unclassified contigs >= min_bp
                (`set_b_contigs`), S12x's rule. The paper's rule (patch 20).
  all_labelled  numerator: the taxon's contigs of any length; denominator: every labelled contig, classified and
                unclassified, of any length (`labelled_contigs_all_lengths`). Anbu's earlier definition and his
                taxa_contigs_1214.py (Kraken2 report clade counts over U + R): a second view since patch 20.
for each pct of SETTINGS `presence_pct` (0.05 main, 0.1 check), and `any_contig` (one contig of any length).

Writes taxa_richness_by_animal.tsv (one row per animal: phyla_n, genera_n, species_n per rule), taxa_richness_phyla.tsv
(one row per phylum: animals with it per rule and per diet under the main rule, contigs), and taxa_richness_summary.tsv
(per rule and diet: distinct taxa over the animals and median / quartiles of taxa per animal) and
taxa_richness_diet_tests.tsv (patch 20, S12al): phyla, genera and species per animal under the main rule compared between
the diets per animal set of patch 12 (by_animal's in_<set> columns; one set `all` when there is none): diet rows
(animals, median, quartiles, range) and one test row per rank and set: Kruskal-Wallis H, tie-corrected, asymptotic
chi-square p (df = diets - 1), permutation p beside it (SETTINGS n_perm, seed; one shuffle per permutation serves the
three ranks of a set), Benjamini-Hochberg q over every test row of the table (3 ranks x the sets; q_bh) and within a set
(q_bh_within_set). Standard library only.
"""
import csv
import gzip
import importlib.util
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("pathogen_contigs_12", os.path.join(HERE, "pathogen_contigs_12.py"))
P12 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(P12)
read, write, fmt, median, quantile = P12.read, P12.write, P12.fmt, P12.median, P12.quantile
DIET_ORDER = P12.DIET_ORDER
RANKS = (("P", "phyla"), ("G", "genera"), ("S", "species"))
DEFAULTS = {"min_bp": 500, "presence_pct": [0.05, 0.1], "denominators": ["set_b", "all_labelled"], "n_perm": 10000,
            "seed": 7}
NUMERATOR = {"all_labelled": "all", "set_b": "min_bp", None: "all"}
DEN_COL = {"set_b": "set_b_contigs", "all_labelled": "labelled_contigs_all_lengths"}


def die(msg):
    sys.exit(f"taxa_richness_17: {msg}")


def rule_tags(st):
    tags = []
    for den in st["denominators"]:
        for pct in st["presence_pct"]:
            tags.append((f"{P12.pct_tag(pct)}_{den}", den, pct))
    return tags + [("any_contig", None, None)]


def main(by_animal_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    if any(d not in DEN_COL for d in st["denominators"]):
        die(f"denominators must be among {sorted(DEN_COL)}")
    animals = read(by_animal_path)
    if not animals:
        die(f"{by_animal_path} has no animal")
    miss = [c for c in ["sample", "study", "diet"] + [DEN_COL[d] for d in st["denominators"]] if c not in animals[0]]
    if miss:
        die(f"{by_animal_path} has no column {miss}")
    tags = rule_tags(st)
    main_tag = tags[0][0]
    os.makedirs(out, exist_ok=True)
    counts = {}                       # sample -> {(rank, name): contigs}
    for a in animals:
        s = a["sample"]
        lab, rep = f"{sdir}/{s}/contig_labels.tsv.gz", f"{sdir}/{s}/kraken2/report.txt"
        if not (os.path.exists(lab) and os.path.exists(rep)):
            die(f"{s}: no {lab} or {rep}")
        dom = P12.report_lineage(rep)
        tree = P12.report_tree(rep)
        cache, c = {}, {"all": {}, "min_bp": {}}
        with gzip.open(lab, "rt") as h:
            for r in csv.DictReader(h, delimiter="\t"):
                tx = r["kraken2_taxid"] or "0"
                if tx == "0":
                    continue
                long_enough = int(r["length"]) >= st["min_bp"]
                if tx not in cache:
                    if dom.get(tx, ("unclassified", ""))[0] != "bacteria":
                        cache[tx] = ()
                    else:
                        cache[tx] = tuple({(rank, name) for rank, name in tree.get(tx, [])
                                           if rank in ("P", "G", "S")})
                for key in cache[tx]:
                    c["all"][key] = c["all"].get(key, 0) + 1
                    if long_enough:
                        c["min_bp"][key] = c["min_bp"].get(key, 0) + 1
        counts[s] = c

    rows, present = [], {}            # present[(tag, sample)] = set of (rank, name)
    for a in animals:
        s = a["sample"]
        row = {"sample": s, "study": a["study"], "species": a.get("species", ""), "diet": a["diet"],
               **{DEN_COL[d]: a[DEN_COL[d]] for d in st["denominators"]}}
        for tag, den, pct in tags:
            need = 1 if den is None else (math.ceil(pct * int(a[DEN_COL[den]]) / 100 - 1e-9) or 1)
            got = {k for k, n in counts[s][NUMERATOR[den]].items() if n >= need}
            present[(tag, s)] = got
            if den is not None:
                row[f"contigs_needed_{tag}"] = need
            for rank, word in RANKS:
                row[f"{word}_n_{tag}"] = sum(1 for k in got if k[0] == rank)
        rows.append(row)
    write(f"{out}/taxa_richness_by_animal.tsv", list(rows[0]), rows)

    diet_of = {a["sample"]: a["diet"] for a in animals}
    diets = [d for d in DIET_ORDER if d in diet_of.values()]
    phyla = sorted({k[1] for c in counts.values() for k in c["all"] if k[0] == "P"})
    prow = []
    for p in phyla:
        r = {"phylum": p, "contigs": sum(c["all"].get(("P", p), 0) for c in counts.values())}
        for tag, _d, _p in tags:
            r[f"animals_{tag}"] = sum(1 for s in counts if ("P", p) in present[(tag, s)])
        for d in diets:
            r[f"{d}_animals_{main_tag}"] = sum(1 for s in counts if diet_of[s] == d and ("P", p) in present[(main_tag, s)])
        prow.append(r)
    prow.sort(key=lambda r: (-r[f"animals_{main_tag}"], -r["contigs"], r["phylum"]))
    write(f"{out}/taxa_richness_phyla.tsv", list(prow[0]) if prow else ["phylum"], prow)

    srow = []
    for tag, _d, _p in tags:
        for d in diets + ["all diets"]:
            mine = [a["sample"] for a in animals if d == "all diets" or a["diet"] == d]
            r = {"presence_rule": tag, "diet": d, "animals": len(mine)}
            for rank, word in RANKS:
                v = [sum(1 for k in present[(tag, s)] if k[0] == rank) for s in mine]
                r[f"{word}_distinct"] = len({k for s in mine for k in present[(tag, s)] if k[0] == rank})
                r[f"{word}_per_animal_median"] = fmt(median(v), "{:g}")
                r[f"{word}_per_animal_q1"] = fmt(quantile(v, 0.25), "{:g}")
                r[f"{word}_per_animal_q3"] = fmt(quantile(v, 0.75), "{:g}")
                r[f"{word}_per_animal_min"] = min(v)
                r[f"{word}_per_animal_max"] = max(v)
            srow.append(r)
    write(f"{out}/taxa_richness_summary.tsv", list(srow[0]), srow)
    diet_tests(animals, present, main_tag, st, out)
    for r in srow:
        if r["diet"] == "all diets":
            print(f"taxa richness {r['presence_rule']}: {r['animals']} animals; distinct phyla {r['phyla_distinct']}, "
                  f"genera {r['genera_distinct']}, species {r['species_distinct']}; median per animal "
                  f"{r['phyla_per_animal_median']} / {r['genera_per_animal_median']} / {r['species_per_animal_median']}")


def diet_tests(animals, present, tag, st, out):
    """S12al: taxa per animal under the main rule (tag) between the diets, per animal set and rank."""
    set_cols = [c for c in animals[0] if c.startswith("in_")]
    sets = [(c[3:], [a["sample"] for a in animals if a[c] == "yes"]) for c in set_cols] or \
        [("all", [a["sample"] for a in animals])]
    diet_of = {a["sample"]: a["diet"] for a in animals}
    n_of = {(s, rank): sum(1 for k in present[(tag, s)] if k[0] == rank) for s in diet_of for rank, _w in RANKS}
    rows, tests = [], []
    for set_name, members in sets:
        if not members:
            continue
        vals = [(rank, {s: float(n_of[(s, rank)]) for s in members}) for rank, _w in RANKS]
        res = P12.kw_tests(members, diet_of, vals, st["n_perm"], st["seed"])
        block = []
        for rank, word in RANKS:
            for d in DIET_ORDER + ["all"]:
                dm = [s for s in members if d == "all" or diet_of[s] == d]
                if dm:
                    rows.append({"row_type": "diet", "animal_set": set_name, "rank": word, "diet": d,
                                 "animals": len(dm), **summary([n_of[(s, rank)] for s in dm])})
            t = res[rank]
            block.append({"row_type": "test", "animal_set": set_name, "rank": word, "diet": t["diets"],
                          "animals": t["animals"], **summary([n_of[(s, rank)] for s in members]),
                          "animals_per_diet": ";".join(f"{d}={sum(1 for s in members if diet_of[s] == d)}"
                                                       for d in t["diets"].split(";") if d),
                          "H": fmt(t["H"]), "df": t["df"] if t["H"] is not None else "NA",
                          "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]),
                          "n_perm": st["n_perm"], "_p": t["p_asym"]})
        for row, q in zip(block, P12.bh([r["_p"] for r in block])):
            row["q_bh_within_set"] = fmt(q)
        tests += block
    for row, q in zip(tests, P12.bh([r["_p"] for r in tests])):
        row["q_bh"] = fmt(q)
    cols = ["row_type", "animal_set", "rank", "diet", "animals", "median", "q1", "q3", "min", "max", "animals_per_diet",
            "H", "df", "p_asymptotic", "q_bh", "q_bh_within_set", "p_permutation", "n_perm"]
    order = {(r["animal_set"], r["rank"]): i for i, r in enumerate(tests)}
    allrows = sorted(rows + tests, key=lambda r: (order[(r["animal_set"], r["rank"])], r["row_type"] == "test"))
    for r in allrows:
        r["presence_rule"] = tag
        for c in cols:
            r.setdefault(c, "NA")
    write(f"{out}/taxa_richness_diet_tests.tsv", ["presence_rule"] + cols, allrows)
    for t in tests:
        print(f"diet test {tag} {t['animal_set']} {t['rank']}: n={t['animals']} medians "
              + ", ".join(f"{r['diet']} {r['median']}" for r in rows
                          if r["animal_set"] == t["animal_set"] and r["rank"] == t["rank"] and r["diet"] != "all")
              + f"; H={t['H']} df={t['df']} p={t['p_asymptotic']} q={t['q_bh']} p_perm={t['p_permutation']}")


def summary(v):
    return {"median": fmt(median(v), "{:g}"), "q1": fmt(quantile(v, 0.25), "{:g}"),
            "q3": fmt(quantile(v, 0.75), "{:g}"), "min": min(v), "max": max(v)}


if __name__ == "__main__":
    if len(sys.argv) != 5:
        die(__doc__)
    main(*sys.argv[1:])
