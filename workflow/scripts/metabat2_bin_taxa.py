"""Stage 3g, one run: per MetaBAT2 bin the Kraken2 majority genus and top two species (contig bp-weighted, from the Stage 3c
per-contig Kraken2 calls) and the mean depth; plus the ANIb job of the bin, i.e. its top species that is not Homo sapiens
(the ad-hoc Stage 3g bin_taxa.py and its reference pick).

usage: python -I metabat2_bin_taxa.py <run> <bins dir> <depth.txt> <kraken2 report.txt> <kraken2 contigs.tsv.gz>
       <out bin_taxa.tsv> <out ani_jobs.tsv>
ani_jobs.tsv: bin_id, species taxid, species name, reason when there is no job (taxid empty).
"""
import csv
import glob
import gzip
import os
import re
import sys
from collections import defaultdict

RUN, BINS, DEPTH, REPORT, CONTIGS, OUT, JOBS = sys.argv[1:8]
HUMAN = "9606"
COLS = ["run_accession", "bin", "bin_id", "contigs", "bin_bp", "mean_depth", "kraken2_majority_genus",
        "kraken2_majority_genus_bp_share", "kraken2_top_species"]

lin, stack = {}, []
for line in open(REPORT):
    f = line.rstrip("\n").split("\t")
    nm = f[5]
    d = (len(nm) - len(nm.lstrip(" "))) // 2
    stack = stack[:d] + [(f[3], nm.strip(), f[4])]
    g = [(n, t) for rk, n, t in stack if rk == "G"]
    s = [(n, t) for rk, n, t in stack if rk == "S"]
    lin[f[4]] = (g[-1] if g else ("", ""), s[-1] if s else ("", ""))
tax = {}
with gzip.open(CONTIGS, "rt") as h:
    for line in h:
        f = line.split("\t")
        tax[f[1]] = re.search(r"taxid (\d+)\)", f[2]).group(1)
dep = {}
for line in open(DEPTH):
    if not line.startswith("contigName"):
        f = line.split("\t")
        dep[f[0]] = (int(f[1]), float(f[2]))

rows, jobs = [], []
for fa in sorted(glob.glob(f"{BINS}/bin.*.fa"), key=lambda p: int(p.split(".")[-2])):
    b = os.path.basename(fa)[:-3]
    cs = [line[1:].split()[0] for line in open(fa) if line.startswith(">")]
    gbp, sbp, tot = defaultdict(int), defaultdict(int), 0
    for c in cs:
        L = dep[c][0]
        tot += L
        (gn, gt), (sn, st) = lin.get(tax.get(c, "0"), (("", ""), ("", "")))
        gbp[(gn or "(no genus call)", gt)] += L
        if sn:
            sbp[(sn, st)] += L
    md = sum(dep[c][0] * dep[c][1] for c in cs) / tot
    (g1, _), g1bp = max(gbp.items(), key=lambda kv: kv[1])
    top_s = sorted(sbp.items(), key=lambda kv: -kv[1])[:2]
    bid = f"{RUN}_{b}"
    rows.append({"run_accession": RUN, "bin": b, "bin_id": bid, "contigs": len(cs), "bin_bp": tot,
                 "mean_depth": f"{md:.4f}", "kraken2_majority_genus": g1,
                 "kraken2_majority_genus_bp_share": f"{g1bp / tot:.3f}",
                 "kraken2_top_species": ";".join(f"{n} ({bp / tot:.3f})" for (n, t), bp in top_s)})
    pick = [(t, n) for (n, t), _ in top_s if t != HUMAN]
    if pick:
        jobs.append((bid, pick[0][0], pick[0][1], ""))
    elif top_s:
        jobs.append((bid, "", "", "not compared (only Kraken2 species is Homo sapiens)"))
    else:
        jobs.append((bid, "", "", "no Kraken2 species call"))

with open(OUT, "w", newline="") as h:
    w = csv.DictWriter(h, COLS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(JOBS, "w") as h:
    for j in jobs:
        h.write("\t".join(j) + "\n")
print(len(rows), "bins;", sum(1 for j in jobs if j[1]), "ANI jobs")
