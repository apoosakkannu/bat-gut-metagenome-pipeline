"""Patch 38b (scripts/csc/post/rules/p38b_vfdb_secretion.smk; Anbu, 2026-12-17): the VFDB category `Effector
delivery system` split by secretion system, and group B2, strict core virulence. CHECK ONLY: patch 38's tables
S14s-S14v are not changed and nothing of the paper is rebuilt; every output is a new file.

Why: the ten most frequent group B genes of Table S14u are type II secretion (gspM, gspJ, gspG, gspH, gspK, gspF,
gspL) and type VI secretion (hcp, hcp1, hcp2). Both machines are carried by harmless gut bacteria, so group B
overstates core virulence.

usage:
  vfdb_secretion_38b.py names  VFDB_FASTA GENE_CATEGORIES SECRETION_TSV SETTINGS OUT_DIR
  vfdb_secretion_38b.py tables LENS_CONTIGS GENE_CATEGORIES GENE_VF_NAMES S14T S4_BINS TAXA_BY_ANIMAL SAMPLES \
                               SAMPLES_DIR SETTINGS OUT_DIR

names   The virulence-factor name of the abricate VFDB header, the part before the category:
        `[<vf_name> (VF####) - <category> (VFC####)]`. The step checks that EVERY reference sequence of the file
        carries one and stops if a single header does not, so the column can be trusted. For each gene name of
        patch 38's mapping it keeps the VF names of the reference sequences that sit in the gene's own category
        (patch 38 decided that category), and resolves them the same way: the VF name carried by the most
        reference sequences wins, and a tie goes to the name that sorts first, which is written in `vf_basis`.
        The secretion-system family is resolved separately and is certain whenever every VF name of the gene
        belongs to one family, which is the usual case (hcp1 is HSI-1 and T6SS, both t6ss).
  vfdb_gene_vf_names.tsv  gene, category, vf_name, vf_family, component, exclude_from_b2, the VF names with their
                          reference counts, and the two ambiguity flags

tables  The hits are Table S14m's, exactly as in patch 38 (one gene name of `contig_vfdb_column` on one contig).
  vfdb_category_genes_vf.tsv  S14w: patch 38's Table S14s with the VF name, family and component beside each gene
  vfdb_vf_name_summary.tsv    S14x: per group B VF name the genes, hits, contigs, animals, bins, the hits per Mb
                              of screened contigs over the animals, the GTDB genera of the bins carrying it, and
                              the candidate flags - THE CANDIDATE LIST, which is why nothing beyond type II and
                              type VI is excluded until Anbu has read it
  vfdb_group_b2.tsv           S14y: group B2 beside A, B, the removed secretion-system hits and neither, the ten
                              most frequent B2 genes, and the rows that make the five add up to the S14t total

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


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P38 = load("vfdb_categories_38")
P14 = P38.P14
P12 = P38.P12
read, write, fmt = P12.read, P12.write, P12.fmt
UNASSIGNED = "unassigned"
# `[<vf name> (VF####) - <category> (VFC####)]`; the VF name itself may hold brackets, so the match is greedy.
HEADER_RE = re.compile(r"\[(.*) \(VF\d+\) - ([^\[\]]+) \(VFC\d+\)\]")
DEFAULTS = {"contig_vfdb_column": "vfdb_genes_bacteria_only", "contig_vfdb_check_column": "vfdb_genes",
            "split_category": "Effector delivery system", "group_b": "B", "top_b2_genes": 10,
            "candidate_min_animals": 100, "max_genera": 12, "expected": {}}


def die(msg):
    sys.exit(f"vfdb_secretion_38b: {msg}")


def secretion_config(path):
    rows = read(path)
    need = ["vf_name", "family", "component", "references", "genes", "exclude_from_b2", "decided_by", "reason"]
    missing = [c for c in need if rows and c not in rows[0]]
    if missing:
        die(f"{path} has no column {missing}")
    out = {}
    for r in rows:
        if r["vf_name"] in out:
            die(f"{path} lists {r['vf_name']} twice")
        if r["exclude_from_b2"] not in ("yes", "no"):
            die(f"{path}: exclude_from_b2 of {r['vf_name']} is `{r['exclude_from_b2']}`, not yes or no")
        out[r["vf_name"]] = r
    if not out:
        die(f"{path} lists no VF name")
    return out


# ---- names: the gene name -> VF name of its own category -------------------------------------------------------
def names(fasta, gene_categories, secretion_tsv, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    cfg = secretion_config(secretion_tsv)
    cat_of = {r["gene"]: r for r in read(gene_categories)}
    if not cat_of:
        die(f"{gene_categories} has no gene (run patch 38's mapping step first)")
    split = st["split_category"]
    per_gene = defaultdict(lambda: defaultdict(Counter))   # gene -> category -> vf name -> references
    refs, no_name = 0, []
    with open(fasta, newline="") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            refs += 1
            title = line[1:].rstrip("\n")
            m = HEADER_RE.search(title)
            if not m or not m.group(1).strip():
                no_name.append(title[:120])
                continue
            gene = P38.gene_name(title)
            per_gene[gene][m.group(2).strip()][m.group(1).strip()] += 1
    if no_name:
        die(f"{fasta}: {len(no_name)} header(s) carry no virulence-factor name before the category, "
            f"the first is `{no_name[0]}`")
    if not refs:
        die(f"{fasta} holds no sequence")
    db = Counter()
    for gene, by_cat in per_gene.items():
        for vf, n in by_cat.get(split, {}).items():
            db[vf] += n
    unlisted = sorted(set(db) - set(cfg))
    if unlisted:
        die(f"{fasta}: the `{split}` names {unlisted} are not in {secretion_tsv}; add them with their family")
    for vf, r in cfg.items():
        if vf in db and str(db[vf]) != str(r["references"]):
            die(f"{secretion_tsv}: {vf} says {r['references']} reference sequences, {fasta} holds {db[vf]}")
    rows = []
    for gene in sorted(per_gene):
        cat = cat_of.get(gene, {}).get("category")
        if cat is None:
            continue                      # not in patch 38's mapping; its hits stay `unassigned` there too
        counts = per_gene[gene].get(cat, Counter())
        if not counts:
            die(f"{gene}: patch 38 put it in `{cat}` but no reference sequence of that category carries the name")
        best = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        vf = best[0][0]
        tied = [v for v, n in counts.items() if n == best[0][1]]
        fams = {cfg[v]["family"] for v in counts if v in cfg}
        comps = {cfg[v]["component"] for v in counts if v in cfg}
        rows.append({"gene": gene, "category": cat, "vf_name": vf,
                     "vf_family": cfg[vf]["family"] if vf in cfg else "not_in_the_split_category",
                     "component": cfg[vf]["component"] if vf in cfg else "not_in_the_split_category",
                     "exclude_from_b2": cfg[vf]["exclude_from_b2"] if vf in cfg else "no",
                     "vf_names": len(counts),
                     "vf_names_all": ";".join(f"{v}={counts[v]}" for v, _n in best),
                     "vf_basis": "single" if len(counts) == 1 else ("first_name" if len(tied) > 1 else "majority"),
                     "vf_family_ambiguous": "yes" if len(fams) > 1 else "no",
                     "component_ambiguous": "yes" if len(comps) > 1 else "no"})
    cols = ["gene", "category", "vf_name", "vf_family", "component", "exclude_from_b2", "vf_names", "vf_names_all",
            "vf_basis", "vf_family_ambiguous", "component_ambiguous"]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/vfdb_gene_vf_names.tsv", cols, rows)
    split_rows = [r for r in rows if r["category"] == split]
    print(f"names: {refs} reference sequences, every one with a virulence-factor name; {len(rows)} gene names "
          f"mapped, {len(split_rows)} of them in `{split}` over {len(db)} VF names")
    fam = Counter()
    for r in split_rows:
        fam[r["vf_family"]] += 1
    for f, n in fam.most_common():
        print(f"  {f}: {n} gene names, "
              f"{sum(1 for r in split_rows if r['vf_family'] == f and r['exclude_from_b2'] == 'yes')} of them "
              f"excluded from B2 by {secretion_tsv}")
    amb = [r for r in split_rows if r["vf_names"] > 1]
    print(f"  {len(amb)} gene names of `{split}` carry more than one VF name, "
          f"{sum(1 for r in amb if r['vf_family_ambiguous'] == 'yes')} of them across two families")
    print(f"-> {out}/vfdb_gene_vf_names.tsv")


# ---- tables ------------------------------------------------------------------------------------------------------
def tables(contigs_path, gene_categories, gene_vf_names, s14t_path, s4_bins, taxa_by_animal, samples_path, sdir,
           settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    col, chk = st["contig_vfdb_column"], st["contig_vfdb_check_column"]
    b, split = st["group_b"], st["split_category"]
    meta, _sets, sheet = P14.animals_of(taxa_by_animal, samples_path, sdir)
    animals = sorted(meta)
    cat_of = {r["gene"]: r for r in read(gene_categories)}
    vf_of = {r["gene"]: r for r in read(gene_vf_names)}
    if not cat_of or not vf_of:
        die("patch 38's gene mapping or this patch's VF-name mapping is empty")
    genus_of = {}
    for r in read(s4_bins):
        genus_of[(r["run_accession"], r["bin"])] = r.get("gtdb_genus") or "no GTDB genus"

    contigs = read(contigs_path)
    missing = [c for c in ("run_accession", "contig", "bin", col) if contigs and c not in contigs[0]]
    if missing:
        die(f"{contigs_path} has no column {missing}")

    gene_hits = Counter()
    gene_contigs, gene_animals, gene_bins = defaultdict(set), defaultdict(set), defaultdict(set)
    vf_hits = Counter()
    vf_contigs, vf_animals, vf_bins, vf_genes = (defaultdict(set) for _ in range(4))
    vf_genera = defaultdict(Counter)
    vf_per_animal = defaultdict(Counter)
    grp_hits, grp_per_animal = Counter(), defaultdict(Counter)
    grp_animals, grp_genes, grp_contigs = defaultdict(set), defaultdict(set), defaultdict(set)
    b2_gene_hits = Counter()
    counted, outside = 0, 0
    for c in contigs:
        sr = sheet.get(c["run_accession"])
        if sr is None or sr["sample"] not in meta:
            outside += len(P14.split_hits(c[col]))
            continue
        sample = sr["sample"]
        key = (c["run_accession"], c["contig"])
        bin_key = (c["run_accession"], c["bin"]) if c["bin"] else None
        for name in P14.split_hits(c[col]):
            info = cat_of.get(name)
            vinfo = vf_of.get(name, {})
            group = info["group"] if info else UNASSIGNED
            cat = info["category"] if info else UNASSIGNED
            vf = vinfo.get("vf_name", "not_mapped")
            counted += 1
            gene_hits[name] += 1
            gene_contigs[name].add(key)
            gene_animals[name].add(sample)
            # the group of this hit under B2: B stays B, B2 drops the excluded secretion-system names
            removed = group == b and vinfo.get("exclude_from_b2") == "yes"
            g2 = "removed_secretion_system" if removed else ("B2" if group == b else group)
            grp_hits[g2] += 1
            grp_per_animal[g2][sample] += 1
            grp_animals[g2].add(sample)
            grp_genes[g2].add(name)
            grp_contigs[g2].add(key)
            if g2 == "B2":
                b2_gene_hits[name] += 1
            if group == b:
                vk = (cat, vf)
                vf_hits[vk] += 1
                vf_contigs[vk].add(key)
                vf_animals[vk].add(sample)
                vf_genes[vk].add(name)
                vf_per_animal[vk][sample] += 1
            if bin_key:
                gene_bins[name].add(bin_key)
                if group == b:
                    vf_bins[(cat, vf)].add(bin_key)
                    vf_genera[(cat, vf)][genus_of.get(bin_key, "bin not in Table S4")] += 1

    # ---- S14w: patch 38's gene table with the VF name beside it ------------------------------------------------
    wcols = ["category", "vfc_id", "group", "vf_name", "vf_family", "component", "exclude_from_b2", "gene", "hits",
             "contigs", "animals", "bins", "animals_pct", "vf_names_all", "vf_basis", "vf_family_ambiguous"]
    wrows = []
    for name, n in sorted(gene_hits.items(), key=lambda kv: (cat_of.get(kv[0], {}).get("category", UNASSIGNED),
                                                             -kv[1], kv[0])):
        info, vinfo = cat_of.get(name, {}), vf_of.get(name, {})
        wrows.append({"category": info.get("category", UNASSIGNED), "vfc_id": info.get("vfc_id", "NA"),
                      "group": info.get("group", UNASSIGNED), "vf_name": vinfo.get("vf_name", "not_mapped"),
                      "vf_family": vinfo.get("vf_family", "not_mapped"),
                      "component": vinfo.get("component", "not_mapped"),
                      "exclude_from_b2": vinfo.get("exclude_from_b2", "no"), "gene": name, "hits": n,
                      "contigs": len(gene_contigs[name]), "animals": len(gene_animals[name]),
                      "bins": len(gene_bins[name]),
                      "animals_pct": fmt(100.0 * len(gene_animals[name]) / len(animals), "{:.1f}"),
                      "vf_names_all": vinfo.get("vf_names_all", "NA"), "vf_basis": vinfo.get("vf_basis", "NA"),
                      "vf_family_ambiguous": vinfo.get("vf_family_ambiguous", "NA")})
    os.makedirs(out, exist_ok=True)
    write(f"{out}/vfdb_category_genes_vf.tsv", wcols, wrows)

    # ---- S14x: per VF name of group B, the candidate list ------------------------------------------------------
    thr = int(st["candidate_min_animals"])
    xcols = ["category", "vf_name", "vf_family", "component", "exclude_from_b2", "decided_by", "genes", "hits",
             "share_of_b_hits_pct", "contigs", "animals", "animals_pct", "animals_over_threshold", "bins",
             "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean",
             "bin_genera", "candidate", "reason"]
    cfg_rows = {r["vf_name"]: r for r in read(st["secretion_tsv"])} if st.get("secretion_tsv") else {}
    # A VF name outside the split category is not in the configuration file; its family comes from the mapping.
    fam_of_vf = {r["vf_name"]: r["vf_family"] for r in vf_of.values()}
    comp_of_vf = {r["vf_name"]: r["component"] for r in vf_of.values()}
    b_total = grp_hits["B2"] + grp_hits["removed_secretion_system"]
    xrows = []
    for (cat, vf), n in sorted(vf_hits.items(), key=lambda kv: (kv[0][0], -kv[1], kv[0][1])):
        cr = cfg_rows.get(vf, {})
        nan = len(vf_animals[(cat, vf)])
        over = "yes" if nan > thr else "no"
        ex = cr.get("exclude_from_b2", "no")
        cand = "excluded" if ex == "yes" else ("yes" if over == "yes" and cat == split else "no")
        xrows.append({"category": cat, "vf_name": vf, "vf_family": cr.get("family") or fam_of_vf.get(vf, "NA"),
                      "component": cr.get("component") or comp_of_vf.get(vf, "NA"), "exclude_from_b2": ex,
                      "decided_by": cr.get("decided_by", "NA"), "genes": len(vf_genes[(cat, vf)]), "hits": n,
                      "share_of_b_hits_pct": fmt(100.0 * n / b_total, "{:.2f}") if b_total else "NA",
                      "contigs": len(vf_contigs[(cat, vf)]), "animals": nan,
                      "animals_pct": fmt(100.0 * nan / len(animals), "{:.1f}"),
                      "animals_over_threshold": over, "bins": len(vf_bins[(cat, vf)]),
                      "bin_genera": ";".join(f"{g}={k}" for g, k in
                                             vf_genera[(cat, vf)].most_common(int(st["max_genera"]))) or "no bin",
                      "candidate": cand,
                      "reason": cr.get("reason", "the VF name is not in the secretion-system file; "
                                                 "it is outside the split category"),
                      **P38.per_mb_stats(vf_per_animal[(cat, vf)], meta, animals)})
    write(f"{out}/vfdb_vf_name_summary.tsv", xcols, xrows)

    # ---- S14y: group B2 beside the others, and the reconciliation ----------------------------------------------
    s14t = read(s14t_path)
    s14t_total = next((r["hits"] for r in s14t if r.get("row_type") == "total"), "NA")
    exp = st.get("expected") or {}
    order = ["A", "B2", "removed_secretion_system", "neither", UNASSIGNED]
    ycols = ["row_type", "group", "label", "genes", "hits", "share_of_hits_pct", "contigs", "animals_with_a_hit",
             "animals", "per_mb_median", "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean",
             "rank", "gene", "vf_name", "vf_family", "bins", "item", "value", "expected", "agrees", "note"]
    LABEL = {"A": "colonisation (patch 38)", "B2": "strict core virulence",
             "removed_secretion_system": "group B hits on an excluded secretion system",
             "neither": "neither (patch 38)", UNASSIGNED: "gene name with no VFDB category"}
    yrows = []
    for g in order + [g for g in grp_hits if g not in order]:
        if g not in grp_hits:
            continue
        yrows.append({"row_type": "group", "group": g, "label": LABEL.get(g, g), "genes": len(grp_genes[g]),
                      "hits": grp_hits[g],
                      "share_of_hits_pct": fmt(100.0 * grp_hits[g] / counted, "{:.2f}") if counted else "NA",
                      "contigs": len(grp_contigs[g]), "animals_with_a_hit": len(grp_animals[g]),
                      "animals": len(animals), **P38.per_mb_stats(grp_per_animal[g], meta, animals)})
    # group B itself, unchanged, so both are shown
    b_animals = grp_animals["B2"] | grp_animals["removed_secretion_system"]
    b_per_animal = Counter()
    for g in ("B2", "removed_secretion_system"):
        b_per_animal.update(grp_per_animal[g])
    yrows.append({"row_type": "group", "group": b, "label": "core virulence (patch 38, unchanged)",
                  "genes": len(grp_genes["B2"] | grp_genes["removed_secretion_system"]), "hits": b_total,
                  "share_of_hits_pct": fmt(100.0 * b_total / counted, "{:.2f}") if counted else "NA",
                  "contigs": len(grp_contigs["B2"] | grp_contigs["removed_secretion_system"]),
                  "animals_with_a_hit": len(b_animals), "animals": len(animals),
                  **P38.per_mb_stats(b_per_animal, meta, animals)})
    for i, (gene, n) in enumerate(sorted(b2_gene_hits.items(), key=lambda kv: (-kv[1], kv[0]))[:int(st["top_b2_genes"])],
                                  start=1):
        vinfo = vf_of.get(gene, {})
        yrows.append({"row_type": "top_b2_gene", "group": "B2", "rank": i, "gene": gene,
                      "vf_name": vinfo.get("vf_name", "not_mapped"),
                      "vf_family": vinfo.get("vf_family", "not_mapped"), "hits": n,
                      "contigs": len(gene_contigs[gene]), "animals_with_a_hit": len(gene_animals[gene]),
                      "animals": len(animals), "bins": len(gene_bins[gene]),
                      "share_of_hits_pct": fmt(100.0 * n / grp_hits["B2"], "{:.2f}") if grp_hits["B2"] else "NA",
                      "note": "share of the group B2 hits"})
    add_up = sum(grp_hits[g] for g in grp_hits)
    checks = [("hits_total", add_up, s14t_total, f"the sum of the five groups against the total row of {s14t_path}"),
              ("hits_total_vs_expected", add_up, exp.get("hits", "NA"), "Anbu's count of 17 December"),
              ("b_equals_b2_plus_removed", b_total, grp_hits["B2"] + grp_hits["removed_secretion_system"],
               "group B is unchanged: B2 plus the removed secretion-system hits"),
              ("hits_moved_from_b_to_b2", grp_hits["B2"], "NA", "group B hits that stay in B2"),
              ("hits_removed_from_b", grp_hits["removed_secretion_system"], "NA",
               "group B hits on a secretion system excluded by the configuration file"),
              ("animals_with_a_b2_hit", len(grp_animals["B2"]), "NA",
               f"of {len(animals)} animals, the answer the Results need"),
              ("vf_names_still_undecided", sum(1 for r in xrows if r["decided_by"] == "not_yet_decided"),
               "NA", "VF names of group B whose place in B2 Anbu has not decided (Table S14x)"),
              ("candidates_over_the_animal_threshold",
               sum(1 for r in xrows if r["candidate"] == "yes"), "NA",
               f"VF names of `{split}` in more than {thr} animals that are still inside B2"),
              ("hits_outside_the_animals", outside, 0, "hits on runs that are not animals")]
    for item, value, expected, why in checks:
        agrees = "NA" if str(expected) in ("", "NA") else ("yes" if str(value) == str(expected) else "no")
        yrows.append({"row_type": "check", "item": item, "value": value, "expected": expected, "agrees": agrees,
                      "note": why})
    for r in yrows:
        for c in ycols:
            r.setdefault(c, "NA")
    write(f"{out}/vfdb_group_b2.tsv", ycols, yrows)

    print(f"tables: {counted} hits on {len(animals)} animals ({outside} outside); S14t total {s14t_total}")
    for r in yrows:
        if r["row_type"] == "group":
            print(f"  {r['group']} ({r['label']}): {r['hits']} hits ({r['share_of_hits_pct']} %), "
                  f"{r['animals_with_a_hit']} animals, per Mb median {r['per_mb_median']}")
    print(f"  B = {b_total} = B2 {grp_hits['B2']} + removed {grp_hits['removed_secretion_system']}")
    for r in xrows:
        if r["candidate"] == "yes":
            print(f"  CANDIDATE {r['vf_name']} ({r['vf_family']}, {r['component']}): {r['hits']} hits, "
                  f"{r['animals']} animals, genera {r['bin_genera'][:80]}")
    for r in yrows:
        if r["row_type"] == "check" and r["agrees"] == "no":
            print(f"  DIFFERENCE {r['item']}: {r['value']} here, {r['expected']} expected ({r['note']})")
    for name in ("vfdb_category_genes_vf.tsv", "vfdb_vf_name_summary.tsv", "vfdb_group_b2.tsv"):
        print(f"-> {out}/{name}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        die(__doc__)
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "names" and len(args) == 5:
        names(*args)
    elif cmd == "tables" and len(args) == 10:
        tables(*args)
    else:
        die(f"usage:\n{__doc__}")
