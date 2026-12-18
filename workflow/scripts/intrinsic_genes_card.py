"""docs/intrinsic_genes_card.tsv: distinct intrinsic / species-intrinsic CARD genes on binned contigs, per host group,
and docs/card_plain_genes.tsv: the evidence behind the aliases of CARD names that have no curation row at all.

Hits: Stage 3c RGI `main` (Perfect + Strict, protein homolog model) on bacteria-only contigs. The intrinsic table keeps
contigs in the analysis-set (high + medium quality) bins. A CARD model name takes its curation row from
config/megares_curation.tsv through the ResFinder lookup (`Curation.resfinder_row`); a name that lookup cannot join
(descriptive and species-prefixed CARD names, genes with no MEGARes row) takes it from config/card_aliases.tsv. An alias
naming a MEGARes group must carry that group's current category, so a later curation change cannot leave it stale.

usage: intrinsic_genes_card.py RESULTS CURATION ALIASES CARD_JSON OUT_TABLE OUT_PLAIN HITS...

HITS are the four `MC_SETS` hit tables `results/stage3c_assembly{,_blackbird,_nathusius_bat,_wood_pigeon}/
hits_card_internal.tsv`, passed by the rule. A glob over `stage3c_assembly*` would also pick up
`stage3c_assembly_mallard/`, a copy of the mallard set, and count every mallard hit twice.
"""
import csv
import glob
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation  # noqa: E402
from contig_domain_common import excluded_contigs  # noqa: E402

csv.field_size_limit(10**9)
results, curation, aliases, card_json, out_table, out_plain, *hit_tables = sys.argv[1:]
assert hit_tables, "no hit tables"

cur = Curation(curation)
alias = {}
for a in csv.DictReader(open(aliases, newline=""), delimiter="\t"):
    assert a["card_model_name"] not in alias, a["card_model_name"]
    if a["megares_group"]:
        row = cur.grp_row[a["megares_group"]]
        assert row["category"] == a["category"], (a["card_model_name"], a["category"], row["category"])
    alias[a["card_model_name"]] = a

DROP = excluded_contigs(f"{results}/contig_domain/contig_domain_labels.tsv.gz")
bins = {(r["run_accession"], r["bin"]): r
        for r in csv.DictReader(open(f"{results}/stage3m_binning/analysis/all/bins.tsv", newline=""), delimiter="\t")}
bin_of = {}
for fa in sorted(glob.glob(f"{results}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
    run, label = fa.split("/")[-3], os.path.basename(fa)[:-3]
    assert (run, label) in bins, (run, label)
    for line in open(fa):
        if line.startswith(">"):
            bin_of[(run, line[1:].split()[0])] = label
fg = {(r["run_accession"], r["bin"]): r
      for r in csv.DictReader(open(f"{results}/funcgen/funcgen_bins.tsv", newline=""), delimiter="\t")}


def curation_of(r):
    """(category, gene_key, megares_group, mapped_by) of an RGI hit, or None when neither table knows the name."""
    row = cur.resfinder_row(r["gene_key"], r["gene"])
    if row is not None:
        return row["category"], r["gene_key"], row["megares_group"], "curation"
    a = alias.get(r["gene"])
    if a is not None:
        return a["category"], a["gene_key"], a["megares_group"], "card_alias"
    return None


agg = defaultdict(lambda: {"hits": 0, "samples": set(), "bins": set(), "classes": set(), "genera": set()})
meta, unmapped = {}, set()
plain = {n for n, a in alias.items() if not a["megares_group"] and a["alias_type"].startswith("plain gene")}
pl = defaultdict(lambda: {"hits": 0, "control": 0, "binned": 0, "bins": set(), "ids": [], "groups": Counter(),
                          "genomad": Counter(), "taxa": Counter(), "species": Counter(), "best": None,
                          "ids_animals": [], "ids_controls": [], "best_animal": None})
for p in sorted(hit_tables):
    for r in csv.DictReader(open(p, newline=""), delimiter="\t"):
        if not (r["tool"].startswith("rgi") and r["main"] == "1"):
            continue
        run, contig = r["run_accession"], r["contig"]
        if contig in DROP.get(run, ()):           # bacteria-only contigs
            continue
        b = bin_of.get((run, contig))
        if r["gene"] in plain:
            s = pl[r["gene"]]
            s["hits"] += 1
            s["control"] += r["group"] == "control"
            s["ids"].append(float(r["identity"]))
            # animals and the two extraction blanks (group `control`) apart, so a blank hit cannot set an animal range
            s["ids_controls" if r["group"] == "control" else "ids_animals"].append(float(r["identity"]))
            if r["group"] != "control" and (s["best_animal"] is None
                                            or float(r["identity"]) > float(s["best_animal"]["identity"])):
                s["best_animal"] = r
            s["genomad"][r["genomad_call"] or "none"] += 1
            s["taxa"][r["taxon"] or "unclassified"] += 1
            if s["best"] is None or float(r["identity"]) > float(s["best"]["identity"]):
                s["best"] = r
            if b is not None:
                s["binned"] += 1
                s["bins"].add(f"{r['sample_id']}:{b}")
                s["groups"][bins[(run, b)]["batch"]] += 1
                f = fg.get((run, b), {})
                s["species"][f.get("gtdb_species") or (f.get("gtdb_genus") or "unclassified") + " sp."] += 1
        if b is None:                              # analysis-set bins only
            continue
        c = curation_of(r)
        if c is None:
            unmapped.add(r["gene"])
            continue
        cat, gk, grp, how = c
        if cat not in ("intrinsic", "species_intrinsic"):
            continue
        k = (bins[(run, b)]["batch"], cat, r["gene"])
        a = agg[k]
        a["hits"] += 1
        a["samples"].add(r["sample_id"])
        a["bins"].add(f"{r['sample_id']}:{b}")
        a["classes"].update(x for x in r["class"].split(";") if x)
        a["genera"].add((fg.get((run, b), {}).get("gtdb_genus") or "") or "unclassified")
        meta[k] = (gk, grp, how)

cols = ["host_group", "category", "card_model_name", "gene_key", "megares_group", "class", "samples", "hits",
        "bins", "bin_list", "gtdb_genera", "gtdb_genus_list", "mapped_by"]
out = []
for (hg, cat, gene), a in agg.items():
    gk, grp, how = meta[(hg, cat, gene)]
    out.append({"host_group": hg, "category": cat, "card_model_name": gene, "gene_key": gk, "megares_group": grp,
                "class": ";".join(sorted(a["classes"])), "samples": len(a["samples"]), "hits": a["hits"],
                "bins": len(a["bins"]), "bin_list": ";".join(sorted(a["bins"])),
                "gtdb_genera": len(a["genera"]), "gtdb_genus_list": ";".join(sorted(a["genera"])), "mapped_by": how})
order = {"mallard": 0, "blackbird": 1, "nathusius_bat": 2, "wood_pigeon": 3}
out.sort(key=lambda r: (order.get(r["host_group"], 9), r["category"], r["card_model_name"].lower()))
with open(out_table, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)

# CARD reference of each plain-gene model: protein accession, source organism, AMR gene family.
card = {m["model_name"]: m for m in json.load(open(card_json)).values() if isinstance(m, dict) and "model_name" in m}


def top(c, n=5):
    return ";".join(f"{k} ({v})" for k, v in c.most_common(n))


def rng(ids, f):
    return f"{f(ids):.1f}" if ids else ""


pcols = ["card_model_name", "aro_accession", "gene_key", "category", "assessment", "reference_protein",
         "reference_species", "amr_gene_family", "hits", "control_hits", "animal_hits", "identity_min", "identity_max",
         "identity_min_animals", "identity_max_animals", "identity_min_controls", "identity_max_controls",
         "best_hit_taxon", "best_hit_genomad", "best_animal_hit_taxon", "best_animal_hit_genomad", "genomad_calls", "contig_taxa", "binned_hits", "bins", "host_groups",
         "bin_gtdb_species", "reason"]
prows = []
for name in sorted(plain, key=str.lower):
    a, s, m = alias[name], pl[name], card[name]
    seqs = list(m["model_sequences"]["sequence"].values())
    fam = [c["category_aro_name"] for c in m["ARO_category"].values() if c["category_aro_class_name"] == "AMR Gene Family"]
    best = s["best"] or {}
    best_animal = s["best_animal"] or {}
    prows.append({
        "card_model_name": name, "aro_accession": a["aro_accession"], "gene_key": a["gene_key"], "category": a["category"],
        "assessment": "acquired" if a["category"] == "acquired" else "native",
        "reference_protein": ";".join(q["protein_sequence"]["accession"] for q in seqs),
        "reference_species": ";".join(q["NCBI_taxonomy"]["NCBI_taxonomy_name"] for q in seqs),
        "amr_gene_family": ";".join(fam), "hits": s["hits"], "control_hits": s["control"],
        "animal_hits": s["hits"] - s["control"],
        "identity_min": f"{min(s['ids']):.1f}" if s["ids"] else "", "identity_max": f"{max(s['ids']):.1f}" if s["ids"] else "",
        "identity_min_animals": rng(s["ids_animals"], min), "identity_max_animals": rng(s["ids_animals"], max),
        "identity_min_controls": rng(s["ids_controls"], min), "identity_max_controls": rng(s["ids_controls"], max),
        "best_hit_taxon": best.get("taxon", ""), "best_hit_genomad": best.get("genomad_call", ""),
        "best_animal_hit_taxon": best_animal.get("taxon", ""),
        "best_animal_hit_genomad": best_animal.get("genomad_call", ""),
        "genomad_calls": top(s["genomad"]), "contig_taxa": top(s["taxa"]), "binned_hits": s["binned"],
        "bins": len(s["bins"]), "host_groups": top(s["groups"]), "bin_gtdb_species": top(s["species"], 8),
        "reason": a["reason"]})
with open(out_plain, "w", newline="") as fh:
    w = csv.DictWriter(fh, pcols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(prows)

print(len(out), "rows;", sum(r["mapped_by"] == "card_alias" for r in out), "through card_aliases.tsv")
for hg in sorted({r["host_group"] for r in out}, key=lambda h: order.get(h, 9)):
    s = [r for r in out if r["host_group"] == hg]
    print(hg, "rows", len(s), "intrinsic", len({r["card_model_name"] for r in s if r["category"] == "intrinsic"}),
          "species_intrinsic", len({r["card_model_name"] for r in s if r["category"] == "species_intrinsic"}))
print("names still unmapped on binned contigs:", ";".join(sorted(unmapped)) or "none")
