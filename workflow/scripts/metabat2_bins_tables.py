"""Stage 3g tables for one set (the ad-hoc Stage 3g final_all.py and the target-family carrier table it read).

bins.tsv: one row per MetaBAT2 bin with CheckM2 completeness/contamination and quality class, mean depth, copies per
cell, Kraken2 majority genus and top species, the nearest NCBI reference by ANIb (>= 95 % ANI over >= 30 % of the
fragments = same species) and the resulting genus or species label.
acquired_carrier_contigs_to_bins.tsv: every Stage 3c hit of the target families (LNU, tetracycline ribosomal
protection, CfxA, Mef, lsa/msr, OXA - every OXA name, lumped as "OXA-48-like" as in Stage 3b) on a sample contig,
with the bin holding the contig and the gene copies per bin genome.

usage: python -I metabat2_bins_tables.py <settings.json>
"""
import csv
import json
import os
import sys

S = json.load(open(sys.argv[1]))
csv.field_size_limit(10**8)
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))  # noqa: E731
RPP = {"tetm", "teto", "tetq", "tetw", "tets", "tett", "tet32", "tet36", "tet44", "tetbp", "tetow32o", "tetow32owo",
       "tetw32o", "tetwnw", "tetprotection", "tet40"}


def fam(k):
    k = k or ""
    if k.startswith("lnu"):
        return "LNU"
    if k in RPP:
        return "tetracycline ribosomal protection"
    if k.startswith("cfx"):
        return "CfxA"
    if k.startswith("mef"):
        return "Mef"
    if k.startswith(("lsa", "msr")):
        return "lsa/msr"
    if k.startswith("oxa"):
        return "OXA-48-like"
    return None


def genus_map(report):  # taxid -> genus name from the Kraken2 report lineage (indentation = depth)
    g, stack = {}, []
    for line in open(report):
        f = line.rstrip("\n").split("\t")
        name = f[5]
        d = (len(name) - len(name.lstrip(" "))) // 2
        stack = stack[:d] + [(f[3], name.strip())]
        gs = [n for rk, n in stack if rk == "G"]
        g[f[4]] = gs[-1] if gs else ""
    return g


Q = S["quality"]


def quality(c, k):
    c, k = float(c), float(k)
    if c >= Q["high"]["completeness"] and k <= Q["high"]["contamination"]:
        return "high"
    if c >= Q["medium"]["completeness"] and k <= Q["medium"]["contamination"]:
        return "medium"
    return "low"


RUNS = S["runs"]
stats = {x["run_accession"]: x for x in rd(S["assembly_stats"])}
refs = {}
for line in open(S["refs"]):
    t, n, acc, org, lvl, how = line.rstrip("\n").split("\t")
    refs[t] = (acc, org, lvl)

B, binrow, contig_bin = [], {}, {}
for r in RUNS:
    d = S["run_files"][r]
    cm = {x["Name"]: x for x in rd(d["checkm2"])}
    ani = {}
    for line in open(d["ani"]):
        f = line.rstrip("\n").split("\t")
        ani[f[0]] = (f[1], f[2], f[3], f[5])
    for fa in os.listdir(d["bins"]):
        if fa.startswith("bin.") and fa.endswith(".fa"):
            for line in open(f"{d['bins']}/{fa}"):
                if line.startswith(">"):
                    contig_bin[(r, line[1:].split()[0])] = fa[:-3]
    cells = float(stats[r]["cells"])
    for x in rd(d["bin_taxa"]):
        bid = x["bin_id"]
        q = cm[bid]
        t, v, af, st = ani.get(bid, ("", "", "", "no Kraken2 species call"))
        acc, org, lvl = refs.get(t, ("", "", ""))
        same = v not in ("", "NA") and float(v) >= S["same_species_ani"] and float(af or 0) >= S["same_species_af"]
        name = org if same else (f"{x['kraken2_majority_genus']} sp." if x["kraken2_majority_genus"] != "(no genus call)"
                                 else "unclassified")
        row = {"sample": stats[r]["sample_id"].replace("_shotgun", ""), "run_accession": r, "binning_set": "whole assembly",
               "bin": x["bin"], "contigs": x["contigs"], "size_bp": x["bin_bp"],
               "checkm2_completeness": q["Completeness"], "checkm2_contamination": q["Contamination"],
               "quality": quality(q["Completeness"], q["Contamination"]), "mean_depth": x["mean_depth"],
               "cells": f"{cells:.6g}", "bin_copies_per_cell": f"{float(x['mean_depth']) / cells:.6g}",
               "kraken2_majority_genus": x["kraken2_majority_genus"],
               "kraken2_majority_genus_bp_share": x["kraken2_majority_genus_bp_share"],
               "kraken2_top_species": x["kraken2_top_species"], "nearest_reference_accession": acc,
               "nearest_reference_organism": org, "reference_assembly_level": lvl, "ANIb": v,
               "ANIb_aligned_fraction": af,
               "ANI_status": st if st != "ok" else ("ok" if v not in ("", "NA") else "no fragment aligned"),
               "same_species_ANI95": "yes" if same else ("no" if v else ""), "bin_genus_or_species": name}
        B.append(row)
        binrow[(r, x["bin"])] = row
B.sort(key=lambda r: (r["sample"], r["binning_set"], -float(r["checkm2_completeness"])))

# target-family carrier contigs (the ad-hoc fam_tables.py rows, minus its Blank2 read-mapping columns)
gen, C = {}, []
for x in rd(S["hits"]):
    f = fam(x["gene_key"])
    r = x["run_accession"]
    if x["group"] != "sample" or not f or r not in RUNS:
        continue
    if r not in gen:
        gen[r] = genus_map(S["run_files"][r]["kraken2_report"])
    C.append({"sample": x["sample_id"].replace("_shotgun", ""), "run_accession": r, "family": f, "gene": x["gene"],
              "database": x["database"], "identity": x["identity"], "coverage": x["coverage"],
              "passes_main_rule": "yes" if x["main"] == "1" else "no", "contig": x["contig"],
              "contig_length": x["contig_length"], "gene_region_depth": x["gene_depth"],
              "copies_per_cell": x["copies_per_cell"], "kraken2_genus": gen[r].get(x["taxid"], "") if x["taxid"] else ""})
C.sort(key=lambda x: (x["sample"], x["family"], x["contig"], x["gene"], x["database"]))
T = []
for x in C:
    r = x["run_accession"]
    b = contig_bin.get((r, x["contig"]), "")
    br = binrow.get((r, b), {})
    cpc, bcpc = float(x["copies_per_cell"]), float(br["bin_copies_per_cell"]) if br else None
    T.append({"row_type": "carrier contig", "sample": x["sample"], "run_accession": r, "family": x["family"],
              "gene": x["gene"], "database": x["database"], "identity": x["identity"], "coverage": x["coverage"],
              "passes_main_rule": x["passes_main_rule"], "contig": x["contig"], "contig_length": x["contig_length"],
              "bin": b or "UNBINNED", "bin_quality": br.get("quality", ""),
              "bin_genus_or_species": br.get("bin_genus_or_species", ""),
              "bin_kraken2_majority_genus": br.get("kraken2_majority_genus", ""),
              "bin_nearest_reference": br.get("nearest_reference_organism", ""), "bin_ANIb": br.get("ANIb", ""),
              "bin_completeness": br.get("checkm2_completeness", ""),
              "bin_contamination": br.get("checkm2_contamination", ""), "contig_kraken2_genus": x["kraken2_genus"],
              "gene_region_depth": x["gene_region_depth"], "copies_per_cell": x["copies_per_cell"],
              "bin_organism_copies_per_cell": f"{bcpc:.6g}" if bcpc else "",
              "gene_copies_per_bin_genome": f"{cpc / bcpc:.3g}" if bcpc else "",
              "unbinned_reason": "" if b else ("contig < %d bp (below MetaBAT2 minimum)" % S["min_contig"]
                                               if int(x["contig_length"]) < S["min_contig"] else "not placed by MetaBAT2")})
T.sort(key=lambda t: (t["sample"], t["row_type"] != "carrier contig", t["family"], t["contig"], t["database"]))

BCOLS = ["sample", "run_accession", "binning_set", "bin", "contigs", "size_bp", "checkm2_completeness",
         "checkm2_contamination", "quality", "mean_depth", "cells", "bin_copies_per_cell", "kraken2_majority_genus",
         "kraken2_majority_genus_bp_share", "kraken2_top_species", "nearest_reference_accession",
         "nearest_reference_organism", "reference_assembly_level", "ANIb", "ANIb_aligned_fraction", "ANI_status",
         "same_species_ANI95", "bin_genus_or_species"]
TCOLS = ["row_type", "sample", "run_accession", "family", "gene", "database", "identity", "coverage",
         "passes_main_rule", "contig", "contig_length", "bin", "bin_quality", "bin_genus_or_species",
         "bin_kraken2_majority_genus", "bin_nearest_reference", "bin_ANIb", "bin_completeness", "bin_contamination",
         "contig_kraken2_genus", "gene_region_depth", "copies_per_cell", "bin_organism_copies_per_cell",
         "gene_copies_per_bin_genome", "unbinned_reason"]
for path, cols, rows in ((S["out_bins"], BCOLS, B), (S["out_carriers"], TCOLS, T)):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
print(len(B), "bins;", len(T), "carrier rows;", len({x["sample"] for x in B}), "samples")
