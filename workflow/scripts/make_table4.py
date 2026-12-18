"""Table 4: resistance genes by host group, the 60 animals only (the two blanks are left out).

Rows: mallard, Nathusius' bat, blackbird, wood pigeon, all animals. Columns:
- animals with at least one acquired gene at the read or contig level;
- distinct acquired genes at read, contig and bin level;
- distinct intrinsic, species-intrinsic and biocide / metal genes at contig and bin level.

A gene is a curated gene unit (config/megares_curation.tsv; a ResFinder gene and its MEGARes group are one gene),
counted once per host group however many animals, contigs or bins carry it; the all-animals row counts distinct genes
over the four groups.

Sources (no new calls):
- reads, acquired: results/read_supported_acquired/genes.tsv, rows with read_supported = 1 (headline acquired gene
  seen by both ResFinder and MEGARes under the level_comparison read rule);
- contigs and bins, acquired / intrinsic / species-intrinsic: results/level_comparison/genes.tsv (Stage 3c `main`
  contig calls, all contigs; bins = high- and medium-quality analysis bins);
- contigs and bins, biocide / metal: results/resistome_curated/hits.tsv contig route, curated_category biocide_metal
  (the same `main` contig calls; level_comparison does not carry that category), bins from the analysis-set refined
  bin FASTAs.
The script checks that the hits.tsv contig calls of the three other categories give the same genes per host group as
level_comparison, so both contig sources rest on one call set.

usage: make_table4.py <level_comparison genes.tsv> <read_supported genes.tsv> <resistome_curated hits.tsv>
                      <binning analysis dir> <out tsv>
"""
import csv
import glob
import os
import sys
from collections import defaultdict

LC_GENES, RS_GENES, HITS, BINA, OUT = sys.argv[1:6]
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
ALL = "All animals"
LC_SET = {"resistome_acquired": "acquired", "resistome_intrinsic": "intrinsic",
          "resistome_species_intrinsic": "species_intrinsic"}


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


host_of = {}  # run -> host group, animals only
genes = defaultdict(set)  # (host, category, level) -> {gene}
carriers = defaultdict(set)  # host -> {run} with an acquired gene at reads or contigs

for r in rd(LC_GENES):
    if r["host_group"] == "blank":
        continue
    host_of[r["run_accession"]] = r["host_group"]
    cat = LC_SET.get(r["gene_set"])
    if cat is None:
        continue
    for level in ("contigs", "bins"):
        if r[level] == "1":
            genes[(r["host_group"], cat, level)].add(r["gene"])
    if cat == "acquired" and r["contigs"] == "1":
        carriers[r["host_group"]].add(r["run_accession"])

for r in rd(RS_GENES):
    if r["host_group"] == "blank" or r["read_supported"] != "1":
        continue
    genes[(r["host_group"], "acquired", "reads")].add(r["gene"])
    carriers[r["host_group"]].add(r["run_accession"])

bin_of = {}  # (run, contig) -> bin, analysis set (high + medium quality)
n_bins = 0
for fa in sorted(glob.glob(f"{BINA}/runs/*/refined_bins/*.fa")):
    run = fa.split("/")[-3]
    if run not in host_of:
        continue
    n_bins += 1
    with open(fa) as h:
        for line in h:
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = os.path.basename(fa)[:-3]

check = defaultdict(set)
for r in rd(HITS):
    if r["route"] != "contigs" or r["host_group"] == "blank":
        continue
    cat = r["curated_category"]
    if cat == "acquired" and r["curated_headline"] != "1":
        continue
    if cat == "biocide_metal":
        genes[(r["host_group"], cat, "contigs")].add(r["gene_unit"])
        if (r["run_accession"], r["contig"]) in bin_of:
            genes[(r["host_group"], cat, "bins")].add(r["gene_unit"])
    elif cat in LC_SET.values():
        check[(r["host_group"], cat)].add(r["gene_unit"])
for host, _ in HOSTS:
    for cat in LC_SET.values():
        if check[(host, cat)] != genes[(host, cat, "contigs")]:
            sys.exit(f"{host} {cat}: resistome_curated contig genes differ from level_comparison")

n_animals = {h: sum(1 for v in host_of.values() if v == h) for h, _ in HOSTS}
if sum(n_animals.values()) != 60:
    sys.exit(f"expected 60 animals, found {sum(n_animals.values())}")

R = "reads of the 60 animals"
C = "contigs of the 60 assemblies"
B = f"{n_bins} high- and medium-quality bins of the 60 animals"
cols = [
    ("Animals with >=1 acquired gene, reads or contigs (n of animals in the group)", None, None),
    (f"Distinct acquired genes, reads ({R})", "acquired", "reads"),
    (f"Distinct acquired genes, contigs ({C})", "acquired", "contigs"),
    (f"Distinct acquired genes, bins ({B})", "acquired", "bins"),
    (f"Distinct intrinsic genes, contigs ({C})", "intrinsic", "contigs"),
    (f"Distinct intrinsic genes, bins ({B})", "intrinsic", "bins"),
    (f"Distinct species-intrinsic genes, contigs ({C})", "species_intrinsic", "contigs"),
    (f"Distinct species-intrinsic genes, bins ({B})", "species_intrinsic", "bins"),
    (f"Distinct biocide or metal genes, contigs ({C})", "biocide_metal", "contigs"),
    (f"Distinct biocide or metal genes, bins ({B})", "biocide_metal", "bins"),
]

with open(OUT, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["Host group", "Animals (n)"] + [c[0] for c in cols])
    for key, label in HOSTS + [(None, ALL)]:
        keys = [key] if key else [k for k, _ in HOSTS]
        row = [label, sum(n_animals[k] for k in keys)]
        for _, cat, level in cols:
            if cat is None:
                n = sum(len(carriers[k]) for k in keys)
                row.append(f"{n}/{row[1]}")
            else:
                row.append(len(set().union(*(genes[(k, cat, level)] for k in keys))))
        w.writerow(row)
print(f"animals {n_animals}, bins {n_bins}")
