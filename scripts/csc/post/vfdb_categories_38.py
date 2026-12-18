"""Patch 38 (scripts/csc/post/rules/p38_vfdb_categories.smk; Anbu, 2026-12-17): what the VFDB hits of Table S14m
are, by VFDB category, and the two groups colonisation / core virulence. CHECK ONLY: nothing of the paper is
rebuilt, no existing table or figure is changed, and every output is a new file.

usage:
  vfdb_categories_38.py genes   VFDB_FASTA GROUPS_TSV SETTINGS OUT_DIR
  vfdb_categories_38.py tables  LENS_CONTIGS GENE_CATEGORIES S14M TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR

genes   One pass over the VFDB sequence file the screens used (config/databases.yaml `vfdb`:
        <db>/abricate/vfdb/sequences, the nucleotide file abricate 1.4.0 bundles). Its headers are
        `>vfdb~~~<gene>~~~<accession>~~~ (<accession>) <product> [<VF name> (VF####) - <category> (VFC####)]
        [<source organism>]`, so the VFDB category stands in the header itself and nothing has to be downloaded:
        VFs.xls is not needed and no rule here fetches anything. The gene name is the one the lens tables count
        (`~~~` field 2, virulence_lens_common.gene_name), so the mapping joins Table S14m's hits one to one.
  vfdb_gene_categories.tsv  one row per gene name of the database: its category, the category id, the group of
                            GROUPS_TSV, how many reference sequences carry the name, and, where the name appears
                            under more than one category, every category with its reference count and how the one
                            kept was chosen (`majority`, or `precedence` when two categories tie).

        The rule for a gene name under several categories is fixed and data-driven: the category carried by the most
        reference sequences of that name wins; on a tie the `precedence` column of GROUPS_TSV decides. Table S14v
        lists every such name with its hits, so the size of the question is visible rather than assumed. A category
        of the database that GROUPS_TSV does not list stops the run.

tables  LENS_CONTIGS = patch 2's stage3f_virulence_lens/virulence_lens_contigs.tsv, the table Table S14m counts, and
        the hit unit is S14m's: one gene name of `contig_vfdb_column` (vfdb_genes_bacteria_only, bacterial and
        unclassified contigs >= 500 bp at identity >= 90 % over >= 80 % of the reference) on one contig is one hit.
        Animals, diets and the megabases are patch 12's by_animal.tsv through relative_14.animals_of, so the
        denominator is the same 270 animals and the same set_b_mb as S14m.
  vfdb_category_genes.tsv    S14s: category, group, gene, hits, contigs, animals, bins
  vfdb_category_summary.tsv  S14t: per category the genes, hits, contigs, animals of 270 and the hits per Mb of
                             screened contigs over the animals (median, quartiles, range), with the group and the
                             reason for it, an `unassigned` row for any gene with no category, a `total` row and the
                             check rows against S14M (the built Table S14m) and `expected` (Anbu's 19,779 and 215)
  vfdb_group_summary.tsv     S14u: the same per group (A colonisation, B core virulence, neither), the animals with
                             at least one group B hit, and the ten most frequent group B genes
  vfdb_category_ambiguous.tsv S14v: the gene names of the database under more than one category, their hits here,
                             which category was kept and by which rule

Standard library only; reads only, writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import re
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P14 = load("relative_14", "relative_14.py")
P12 = P14.P12
read, write, fmt = P12.read, P12.write, P12.fmt
median, quantile = P12.median, P12.quantile
UNASSIGNED = "unassigned"
DEFAULTS = {"contig_vfdb_column": "vfdb_genes_bacteria_only", "contig_vfdb_check_column": "vfdb_genes",
            "top_group_b_genes": 10, "group_b": "B", "expected": {}}
# `[<VF name> (VF####) - <category> (VFC####)]` of the abricate VFDB header; the VF name itself may hold brackets.
CATEGORY_RE = re.compile(r"\(VF\d+\) - ([^\[\]]+?) \((VFC\d+)\)\]")


def die(msg):
    sys.exit(f"vfdb_categories_38: {msg}")


def groups_of(groups_tsv):
    """category -> {vfc_id, group, group_label, precedence, decided_by, reason} from GROUPS_TSV."""
    rows = read(groups_tsv)
    if not rows:
        die(f"{groups_tsv} has no category")
    need = ["category", "vfc_id", "group", "group_label", "precedence", "decided_by", "reason"]
    missing = [c for c in need if c not in rows[0]]
    if missing:
        die(f"{groups_tsv} has no column {missing}")
    out = {}
    for r in rows:
        if r["category"] in out:
            die(f"{groups_tsv} lists {r['category']} twice")
        try:
            r["precedence"] = int(r["precedence"])
        except ValueError:
            die(f"{groups_tsv}: precedence of {r['category']} is not a number")
        out[r["category"]] = r
    return out


def gene_name(title):
    """virulence_lens_common.gene_name: the `~~~` field the lens tables count, else the first word."""
    title = title.strip()
    return title.split("~~~")[1] if "~~~" in title else title.split()[0]


# ---- genes: the database's gene name -> VFDB category ----------------------------------------------------------------
def genes(fasta, groups_tsv, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    grp = groups_of(groups_tsv)
    per_gene = defaultdict(Counter)   # gene -> category -> reference sequences
    vfc = {}
    refs = 0
    with open(fasta, newline="") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            refs += 1
            title = line[1:].rstrip("\n")
            m = CATEGORY_RE.search(title)
            if not m:
                die(f"{fasta}: no `(VF####) - <category> (VFC####)]` in the header `{title[:120]}`")
            cat, cid = m.group(1).strip(), m.group(2)
            if cat not in grp:
                die(f"{fasta}: VFDB category `{cat}` ({cid}) is not in {groups_tsv}; add it with its group")
            if vfc.setdefault(cat, cid) != cid:
                die(f"{fasta}: category `{cat}` carries both {vfc[cat]} and {cid}")
            name = gene_name(title)
            if not name:
                die(f"{fasta}: no gene name in the header `{title[:120]}`")
            per_gene[name][cat] += 1
    if not refs:
        die(f"{fasta} holds no sequence")
    for cat, r in grp.items():
        if cat in vfc and r["vfc_id"] != vfc[cat]:
            die(f"{groups_tsv}: {cat} is {r['vfc_id']} there and {vfc[cat]} in {fasta}")
    rows = []
    for name in sorted(per_gene):
        counts = per_gene[name]
        best = sorted(counts.items(), key=lambda kv: (-kv[1], grp[kv[0]]["precedence"]))
        cat = best[0][0]
        tied = [c for c, n in counts.items() if n == best[0][1]]
        rows.append({"gene": name, "category": cat, "vfc_id": vfc[cat], "group": grp[cat]["group"],
                     "group_label": grp[cat]["group_label"], "references": sum(counts.values()),
                     "categories": len(counts),
                     "categories_all": ";".join(f"{c}={counts[c]}" for c, _n in best),
                     "groups_all": ";".join(sorted({grp[c]["group"] for c in counts})),
                     "basis": "single" if len(counts) == 1 else ("precedence" if len(tied) > 1 else "majority")})
    cols = ["gene", "category", "vfc_id", "group", "group_label", "references", "categories", "categories_all",
            "groups_all", "basis"]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/vfdb_gene_categories.tsv", cols, rows)
    amb = [r for r in rows if r["categories"] > 1]
    print(f"genes: {refs} reference sequences, {len(rows)} gene names, {len(vfc)} categories "
          f"({', '.join(sorted(vfc))}); {len(amb)} gene names under more than one category "
          f"({sum(1 for r in amb if r['basis'] == 'precedence')} decided by precedence)")
    for cat in sorted(vfc, key=lambda c: -sum(1 for r in rows if r["category"] == c)):
        print(f"  {cat} ({vfc[cat]}, group {grp[cat]['group']}): "
              f"{sum(1 for r in rows if r['category'] == cat)} gene names, "
              f"{sum(per_gene[r['gene']][cat] for r in rows if cat in per_gene[r['gene']])} reference sequences")
    print(f"-> {out}/vfdb_gene_categories.tsv")


# ---- tables: the hits of S14m by category and group ------------------------------------------------------------------
def s14m_totals(path):
    """The hits and animals with a hit of the built Table S14m: its `all` / per_animal test row."""
    rows = read(path)
    for r in rows:
        if r.get("row_type") == "test" and r.get("animal_set") == "all" and r.get("scale") == "per_animal":
            return {"total_hits": r.get("total_hits", "NA"), "animals_with_a_hit": r.get("animals_with_a_hit", "NA"),
                    "animals": r.get("animals", "NA"),
                    "total_hits_all_contigs": r.get("total_hits_all_contigs", "NA")}
    die(f"{path} has no `test` row for animal set `all` at scale per_animal (is it Table S14m?)")


def per_mb_stats(per_animal, meta, order):
    """median, quartiles and range of hits per Mb of screened contigs over EVERY animal of meta (0 for an animal
    without a hit), the denominator of Table S14m."""
    vals = [per_animal.get(s, 0) / meta[s]["screened_mb"] for s in order]
    return P14.stats(vals, prefix="per_mb_")


def tables(contigs_path, gene_categories, s14m_path, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    col, chk = st["contig_vfdb_column"], st["contig_vfdb_check_column"]
    meta, _set_names, sheet = P14.animals_of(taxa_by_animal, samples_path, sdir)
    animals = sorted(meta)
    cat_of = {r["gene"]: r for r in read(gene_categories)}
    if not cat_of:
        die(f"{gene_categories} has no gene")
    contigs = read(contigs_path)
    missing = [c for c in ("run_accession", "contig", "bin", col, chk) if contigs and c not in contigs[0]]
    if missing:
        die(f"{contigs_path} has no column {missing}")

    hits = Counter()                               # category -> hits
    gene_hits = Counter()                          # (category, gene) -> hits
    cat_contigs, cat_animals, cat_bins = defaultdict(set), defaultdict(set), defaultdict(set)
    gene_contigs, gene_animals, gene_bins = defaultdict(set), defaultdict(set), defaultdict(set)
    per_animal = defaultdict(Counter)              # category -> animal -> hits
    group_hits, group_per_animal = Counter(), defaultdict(Counter)
    group_contigs, group_animals = defaultdict(set), defaultdict(set)
    group_genes, group_bins = defaultdict(set), defaultdict(set)
    total, total_check, outside, outside_runs = 0, 0, 0, set()
    unknown_genes = Counter()
    for c in contigs:
        names = P14.split_hits(c[col])
        total += len(names)
        total_check += len(P14.split_hits(c[chk]))
        sr = sheet.get(c["run_accession"])
        if sr is None or sr["sample"] not in meta:
            if names:
                outside += len(names)
                outside_runs.add(c["run_accession"])
            continue
        sample = sr["sample"]
        key = (c["run_accession"], c["contig"])
        bin_key = (c["run_accession"], c["bin"]) if c["bin"] else None
        for name in names:
            info = cat_of.get(name)
            if info is None:
                unknown_genes[name] += 1
            cat = info["category"] if info else UNASSIGNED
            group = info["group"] if info else UNASSIGNED
            hits[cat] += 1
            gene_hits[(cat, name)] += 1
            per_animal[cat][sample] += 1
            cat_contigs[cat].add(key)
            cat_animals[cat].add(sample)
            gene_contigs[(cat, name)].add(key)
            gene_animals[(cat, name)].add(sample)
            group_hits[group] += 1
            group_per_animal[group][sample] += 1
            group_contigs[group].add(key)
            group_animals[group].add(sample)
            group_genes[group].add(name)
            if bin_key:
                cat_bins[cat].add(bin_key)
                gene_bins[(cat, name)].add(bin_key)
                group_bins[group].add(bin_key)
    counted = sum(hits.values())

    # ---- S14s: one row per category and gene -------------------------------------------------------------------
    gcols = ["category", "vfc_id", "group", "group_label", "gene", "hits", "contigs", "animals", "bins",
             "animals_pct", "categories_all", "basis"]
    grows = []
    for (cat, name), n in sorted(gene_hits.items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1])):
        info = cat_of.get(name, {})
        grows.append({"category": cat, "vfc_id": info.get("vfc_id", "NA"), "group": info.get("group", UNASSIGNED),
                      "group_label": info.get("group_label", UNASSIGNED), "gene": name, "hits": n,
                      "contigs": len(gene_contigs[(cat, name)]), "animals": len(gene_animals[(cat, name)]),
                      "bins": len(gene_bins[(cat, name)]),
                      "animals_pct": fmt(100.0 * len(gene_animals[(cat, name)]) / len(animals), "{:.1f}"),
                      "categories_all": info.get("categories_all", "NA"), "basis": info.get("basis", "NA")})
    os.makedirs(out, exist_ok=True)
    write(f"{out}/vfdb_category_genes.tsv", gcols, grows)

    # Gene names the database carries under more than one category, and what they cost here (Table S14v).
    amb_rows = [r for r in cat_of.values() if int(r["categories"]) > 1]
    amb_hits = sum(gene_hits.get((r["category"], r["gene"]), 0) for r in amb_rows)
    amb_cross = sum(gene_hits.get((r["category"], r["gene"]), 0) for r in amb_rows
                    if len(set(r["groups_all"].split(";"))) > 1)

    # ---- S14t: per category, then total and the checks ----------------------------------------------------------
    grp_rows = {r["category"]: r for r in read(st["groups_tsv"])} if st.get("groups_tsv") else {}
    # Per category, what the database holds: the reference sequences come from `categories_all` (a gene name under
    # two categories splits between them), the gene names from the category the name was assigned to.
    db_refs, db_genes = Counter(), Counter()
    for r in cat_of.values():
        db_genes[r["category"]] += 1
        for part in r["categories_all"].split(";"):
            cat, _sep, n = part.rpartition("=")
            if not cat or not n.isdigit():
                die(f"{gene_categories}: categories_all of {r['gene']} is not `<category>=<n>;...`")
            db_refs[cat] += int(n)
    scols = ["row_type", "category", "vfc_id", "group", "group_label", "decided_by", "genes_hit",
             "genes_in_database", "references_in_database", "hits", "share_of_hits_pct", "contigs",
             "animals_with_a_hit", "animals", "bins", "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min",
             "per_mb_max", "per_mb_mean", "item", "value", "expected", "agrees", "reason"]
    srows = []
    for cat in sorted(hits, key=lambda c: (-hits[c], c)):
        info = next((r for r in cat_of.values() if r["category"] == cat), {})
        meta_row = grp_rows.get(cat, {})
        srows.append({"row_type": "category", "category": cat, "vfc_id": info.get("vfc_id", "NA"),
                      "group": info.get("group", UNASSIGNED), "group_label": info.get("group_label", UNASSIGNED),
                      "decided_by": meta_row.get("decided_by", "NA"),
                      "genes_hit": len({g for (c2, g) in gene_hits if c2 == cat}),
                      "genes_in_database": db_genes.get(cat, 0), "references_in_database": db_refs.get(cat, 0),
                      "hits": hits[cat],
                      "share_of_hits_pct": fmt(100.0 * hits[cat] / counted, "{:.2f}") if counted else "NA",
                      "contigs": len(cat_contigs[cat]), "animals_with_a_hit": len(cat_animals[cat]),
                      "animals": len(animals), "bins": len(cat_bins[cat]),
                      "reason": meta_row.get("reason", ""),
                      **per_mb_stats(per_animal[cat], meta, animals)})
    if UNASSIGNED not in hits:   # the row is always written, so the categories visibly add up
        srows.append({"row_type": "category", "category": UNASSIGNED, "vfc_id": "NA", "group": UNASSIGNED,
                      "group_label": UNASSIGNED, "decided_by": "NA", "genes_hit": 0, "genes_in_database": 0,
                      "references_in_database": 0, "hits": 0, "share_of_hits_pct": "0.00", "contigs": 0,
                      "animals_with_a_hit": 0, "animals": len(animals), "bins": 0,
                      "reason": "no gene name of Table S14m is missing from the VFDB sequence file",
                      **per_mb_stats({}, meta, animals)})
    all_animals = {s for c in per_animal for s in per_animal[c]}
    total_per_animal = Counter()
    for c in per_animal:
        total_per_animal.update(per_animal[c])
    srows.append({"row_type": "total", "category": "all categories", "vfc_id": "NA", "group": "all",
                  "group_label": "all", "decided_by": "NA", "genes_hit": len({g for (_c, g) in gene_hits}),
                  "genes_in_database": len(cat_of), "references_in_database": sum(db_refs.values()),
                  "hits": counted, "share_of_hits_pct": "100.00",
                  "contigs": len({k for c in cat_contigs for k in cat_contigs[c]}),
                  "animals_with_a_hit": len(all_animals), "animals": len(animals),
                  "bins": len({k for c in cat_bins for k in cat_bins[c]}),
                  "reason": "the sum of the category rows", **per_mb_stats(total_per_animal, meta, animals)})
    s14m = s14m_totals(s14m_path)
    exp = st.get("expected") or {}
    checks = [("hits_vs_s14m", counted, s14m["total_hits"], f"total_hits of {s14m_path}"),
              ("animals_with_a_hit_vs_s14m", len(all_animals), s14m["animals_with_a_hit"],
               f"animals_with_a_hit of {s14m_path}"),
              ("animals_vs_s14m", len(animals), s14m["animals"], f"animals of {s14m_path}"),
              ("hits_all_contigs_vs_s14m", total_check, s14m["total_hits_all_contigs"],
               f"total_hits_all_contigs of {s14m_path}, the {chk} column"),
              ("hits_vs_expected", counted, exp.get("hits", "NA"), "Anbu's count of 17 December"),
              ("animals_with_a_hit_vs_expected", len(all_animals), exp.get("animals_with_a_hit", "NA"),
               "Anbu's count of 17 December"),
              ("genes_with_no_category", sum(unknown_genes.values()), 0,
               "hits whose gene name is not in the VFDB sequence file (the `unassigned` row)"),
              ("hits_outside_the_animals", outside, 0,
               f"hits on runs that are not animals of {taxa_by_animal}"),
              ("hits_on_a_gene_name_with_several_categories", amb_hits, "NA",
               "hits whose gene name stands under more than one VFDB category (Table S14v)"),
              ("hits_on_a_gene_name_whose_categories_are_in_different_groups", amb_cross, "NA",
               "of those, the hits where the categories are not all in one group: what the tie rule decides")]
    for item, value, expected, why in checks:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        srows.append({"row_type": "check", "category": "NA", "item": item, "value": value, "expected": expected,
                      "agrees": agrees, "reason": why})
    for r in srows:
        for c in scols:
            r.setdefault(c, "NA")
    write(f"{out}/vfdb_category_summary.tsv", scols, srows)

    # ---- S14u: the two groups, and group B's ten most frequent genes --------------------------------------------
    b = st["group_b"]
    ucols = ["row_type", "group", "group_label", "categories", "genes", "hits", "share_of_hits_pct", "contigs",
             "animals_with_a_hit", "animals", "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max",
             "per_mb_mean", "rank", "gene", "category", "bins", "note"]
    urows = []
    cats_of_group = defaultdict(set)
    for r in cat_of.values():
        cats_of_group[r["group"]].add(r["category"])
    for group in sorted(group_hits, key=lambda g: (-group_hits[g], g)):
        urows.append({"row_type": "group", "group": group,
                      "group_label": next((r["group_label"] for r in cat_of.values() if r["group"] == group),
                                          UNASSIGNED),
                      "categories": ";".join(sorted(c for c in cats_of_group[group] if c in hits)),
                      "genes": len(group_genes[group]), "hits": group_hits[group],
                      "share_of_hits_pct": fmt(100.0 * group_hits[group] / counted, "{:.2f}") if counted else "NA",
                      "contigs": len(group_contigs[group]), "animals_with_a_hit": len(group_animals[group]),
                      "animals": len(animals), "bins": len(group_bins[group]),
                      **per_mb_stats(group_per_animal[group], meta, animals)})
    top = sorted(((n, cat, g) for (cat, g), n in gene_hits.items()
                  if cat_of.get(g, {}).get("group") == b), key=lambda t: (-t[0], t[2]))
    for i, (n, cat, g) in enumerate(top[:int(st["top_group_b_genes"])], start=1):
        urows.append({"row_type": "top_group_b_gene", "group": b, "rank": i, "gene": g, "category": cat, "hits": n,
                      "contigs": len(gene_contigs[(cat, g)]), "animals_with_a_hit": len(gene_animals[(cat, g)]),
                      "animals": len(animals), "bins": len(gene_bins[(cat, g)]),
                      "share_of_hits_pct": fmt(100.0 * n / group_hits[b], "{:.2f}") if group_hits[b] else "NA",
                      "note": f"share of the group {b} hits"})
    urows.append({"row_type": "check", "group": b, "hits": group_hits[b],
                  "animals_with_a_hit": len(group_animals[b]), "animals": len(animals),
                  "genes": len(group_genes[b]),
                  "note": f"animals with at least one group {b} (core virulence) hit, of {len(animals)}"})
    urows.append({"row_type": "check", "group": "all", "hits": sum(group_hits.values()),
                  "animals_with_a_hit": len(all_animals), "animals": len(animals),
                  "note": "the groups add up to the hits of Table S14t"})
    for r in urows:
        for c in ucols:
            r.setdefault(c, "NA")
    write(f"{out}/vfdb_group_summary.tsv", ucols, urows)

    # ---- S14v: the gene names under more than one VFDB category --------------------------------------------------
    acols = ["gene", "categories", "categories_all", "groups_all", "category_kept", "group_kept", "basis", "hits",
             "contigs", "animals_with_a_hit", "bins", "hits_in_the_tables"]
    arows = []
    for r in sorted(cat_of.values(), key=lambda r: r["gene"]):
        if int(r["categories"]) < 2:
            continue
        n = gene_hits.get((r["category"], r["gene"]), 0)
        arows.append({"gene": r["gene"], "categories": r["categories"], "categories_all": r["categories_all"],
                      "groups_all": r["groups_all"], "category_kept": r["category"], "group_kept": r["group"],
                      "basis": r["basis"], "hits": n, "contigs": len(gene_contigs[(r["category"], r["gene"])]),
                      "animals_with_a_hit": len(gene_animals[(r["category"], r["gene"])]),
                      "bins": len(gene_bins[(r["category"], r["gene"])]),
                      "hits_in_the_tables": "yes" if n else "no"})
    write(f"{out}/vfdb_category_ambiguous.tsv", acols, arows)

    print(f"tables: {len(contigs)} contig rows, {total} hits in {col} ({total_check} in {chk}); "
          f"{counted} on {len(all_animals)} of {len(animals)} animals, {outside} on "
          f"{len(outside_runs)} runs that are not animals")
    print(f"  S14m says {s14m['total_hits']} hits on {s14m['animals_with_a_hit']} of {s14m['animals']} animals; "
          f"expected {exp.get('hits', 'NA')} / {exp.get('animals_with_a_hit', 'NA')}")
    for r in srows:
        if r["row_type"] == "check" and r["agrees"] == "no":
            print(f"  DIFFERENCE {r['item']}: {r['value']} here, {r['expected']} expected ({r['reason']})")
    for r in srows:
        if r["row_type"] == "category":
            print(f"  {r['category']} [{r['group']}]: {r['hits']} hits ({r['share_of_hits_pct']} %), "
                  f"{r['genes_hit']} genes, {r['animals_with_a_hit']} animals, per Mb median {r['per_mb_median']}")
    for r in urows:
        if r["row_type"] == "group":
            print(f"  group {r['group']} ({r['group_label']}): {r['hits']} hits ({r['share_of_hits_pct']} %), "
                  f"{r['animals_with_a_hit']} animals")
    print(f"  {len(arows)} gene names of the database carry more than one category, {amb_hits} hits here, "
          f"{amb_cross} of them on a name whose categories are in different groups (Table S14v)")
    if unknown_genes:
        print(f"  {len(unknown_genes)} gene names are not in the VFDB sequence file: "
              + ", ".join(f"{g} ({n})" for g, n in unknown_genes.most_common(10)))
    for name in ("vfdb_category_genes.tsv", "vfdb_category_summary.tsv", "vfdb_group_summary.tsv",
                 "vfdb_category_ambiguous.tsv"):
        print(f"-> {out}/{name}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        die(__doc__)
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "genes" and len(args) == 4:
        genes(*args)
    elif cmd == "tables" and len(args) == 8:
        tables(*args)
    else:
        die(f"usage:\n{__doc__}")
