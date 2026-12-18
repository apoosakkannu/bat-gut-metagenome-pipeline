"""Patch 10e copy of workflow/scripts/make_table4_v2.py (docs/csc/post/p10e_contigs_only.md). Three changes, nothing
else: (1) no read-level column: the read_supported genes.tsv argument and the column acquired_genes_read_supported
are gone; (2) animals_n is counted from <animals.tsv> (the sample sheet's analysed animals, readfree_view.py view), not
from the runs of level_comparison/genes.tsv, so an animal with no gene call on a contig still counts in n; every
animal of level_comparison/genes.tsv must be in it; (3) the fixed check "60 animals" is N_ANIMALS (firstms.py
{n_animals}, the same file). The original docstring follows (its usage line is the original's).

Table 4 version 2: resistance genes by host group, the 60 animals only (the two blanks are left out), on
bacteria-only contigs and the 509 bacterial analysis bins.

Rows: mallard, Nathusius' bat, blackbird, wood pigeon, all animals. A gene is a curated gene unit
(config/megares_curation.tsv), counted once per host group however many animals, contigs or bins carry it; the
all-animals row counts distinct genes over the four groups.

Columns and sources (no new calls):
- animals_n: animals per host group in results/level_comparison/genes.tsv;
- animals_with_acquired_gene_curated_contig_of_n: animals with a curated headline acquired gene on a bacteria-only
  contig (results/resistome_curated/hits.tsv, route contigs, curated_category acquired, curated_headline 1,
  bacteria_only 1), written "<carriers>/<animals_n>"; reads do not count here;
- acquired_genes_read_supported: results/read_supported_acquired/genes.tsv, read_supported = 1 (headline acquired gene
  seen by both ResFinder and MEGARes under the level_comparison read rule); reads cannot be filtered to bacteria;
- {acquired,intrinsic,species_intrinsic}_genes_contig: results/level_comparison/genes.tsv, contigs_bacteria_only = 1;
- {acquired,intrinsic,species_intrinsic}_genes_bin_509: the same rows, bin_list_bacteria_only restricted to the 509
  bins of results/bin_function_table/bin_function_table.tsv (gtdb_domain Bacteria);
- biocide_metal_genes_contig: results/resistome_curated/hits.tsv contig route, curated_category biocide_metal,
  bacteria_only 1 (level_comparison does not carry that category);
- biocide_metal_genes_bin_509: those hits on a contig of one of the 509 bins (analysis-set refined bin FASTAs).
The script checks that the hits.tsv bacteria-only contig calls of the three level_comparison categories give the same
genes per host group as contigs_bacteria_only, so both contig sources rest on one call set.

usage: make_table4_v2.py <level_comparison genes.tsv> <read_supported genes.tsv> <resistome_curated hits.tsv>
                         <bin_function_table.tsv> <binning analysis dir> <out tsv>
"""
import csv
import glob
import os
import sys
from collections import defaultdict

ANIMALS, LC_GENES, HITS, BIN_FUNCTION, BINA, OUT = sys.argv[1:7]  # 10e: <animals.tsv> first, no read_supported
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
ALL = "All animals"
LC_SET = {"resistome_acquired": "acquired", "resistome_intrinsic": "intrinsic",
          "resistome_species_intrinsic": "species_intrinsic"}
N_BINS = 509
N_ANIMALS = 60  # 10e: firstms.py {n_animals}


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


bins509 = set()  # bin_id = <run>__<bin>
for r in rd(BIN_FUNCTION):
    if r["gtdb_domain"] != "Bacteria":
        sys.exit(f"non-bacterial bin in the function table: {r['bin_id']}")
    bins509.add(r["bin_id"])
if len(bins509) != N_BINS:
    sys.exit(f"expected {N_BINS} bacterial analysis bins, found {len(bins509)}")

host_of = {}  # run -> host group, animals only
genes = defaultdict(set)  # (host, category, level) -> {gene}
carriers = defaultdict(set)  # host -> {run} with a curated acquired gene on a bacteria-only contig

for r in rd(ANIMALS):  # 10e: the sheet's analysed animals
    if r["host_group"] != "blank":
        host_of[r["run_accession"]] = r["host_group"]
for r in rd(LC_GENES):
    if r["host_group"] == "blank":
        continue
    run, host = r["run_accession"], r["host_group"]
    if host_of.get(run) != host:  # 10e
        sys.exit(f"{run} ({host}) of level_comparison/genes.tsv is not an animal of {ANIMALS} in that group")
    cat = LC_SET.get(r["gene_set"])
    if cat is None:
        continue
    if r["contigs_bacteria_only"] == "1":
        genes[(host, cat, "contigs")].add(r["gene"])
    if any(f"{run}__{b}" in bins509 for b in r["bin_list_bacteria_only"].split(";") if b):
        genes[(host, cat, "bins")].add(r["gene"])

bin_of = {}  # (run, contig) -> bin_id, the 509 bins only
for fa in sorted(glob.glob(f"{BINA}/runs/*/refined_bins/*.fa")):
    run = fa.split("/")[-3]
    bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
    if bin_id not in bins509:
        continue
    with open(fa) as h:
        for line in h:
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = bin_id
if len(set(bin_of.values())) != N_BINS:
    sys.exit(f"found FASTAs for {len(set(bin_of.values()))} of the {N_BINS} bins")

check = defaultdict(set)
for r in rd(HITS):
    if r["route"] != "contigs" or r["host_group"] == "blank" or r["bacteria_only"] != "1":
        continue
    host, cat = r["host_group"], r["curated_category"]
    if cat == "acquired":
        if r["curated_headline"] != "1":
            continue
        carriers[host].add(r["run_accession"])
    if cat == "biocide_metal":
        genes[(host, cat, "contigs")].add(r["gene_unit"])
        if (r["run_accession"], r["contig"]) in bin_of:
            genes[(host, cat, "bins")].add(r["gene_unit"])
    elif cat in LC_SET.values():
        check[(host, cat)].add(r["gene_unit"])
for host, _ in HOSTS:
    for cat in LC_SET.values():
        if check[(host, cat)] != genes[(host, cat, "contigs")]:
            sys.exit(f"{host} {cat}: resistome_curated bacteria-only contig genes differ from level_comparison")

n_animals = {h: sum(1 for v in host_of.values() if v == h) for h, _ in HOSTS}
if sum(n_animals.values()) != N_ANIMALS:  # 10e
    sys.exit(f"expected {N_ANIMALS} animals, found {sum(n_animals.values())}")

cols = [
    ("acquired_genes_contig", "acquired", "contigs"),
    ("acquired_genes_bin_509", "acquired", "bins"),
    ("intrinsic_genes_contig", "intrinsic", "contigs"),
    ("intrinsic_genes_bin_509", "intrinsic", "bins"),
    ("species_intrinsic_genes_contig", "species_intrinsic", "contigs"),
    ("species_intrinsic_genes_bin_509", "species_intrinsic", "bins"),
    ("biocide_metal_genes_contig", "biocide_metal", "contigs"),
    ("biocide_metal_genes_bin_509", "biocide_metal", "bins"),
]

with open(OUT, "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["host_group", "animals_n", "animals_with_acquired_gene_curated_contig_of_n"] + [c[0] for c in cols])
    for key, label in HOSTS + [(None, ALL)]:
        keys = [key] if key else [k for k, _ in HOSTS]
        n = sum(n_animals[k] for k in keys)
        row = [label, n, f"{sum(len(carriers[k]) for k in keys)}/{n}"]
        for _, cat, level in cols:
            row.append(len(set().union(*(genes[(k, cat, level)] for k in keys))))
        w.writerow(row)
print(f"animals {n_animals}, bins {N_BINS}")
