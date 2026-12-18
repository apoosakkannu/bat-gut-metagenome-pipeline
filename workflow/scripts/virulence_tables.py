"""Stage 3f tables: virulence genes on the host-free reads and on the Stage 3c contigs.

Reads route: KMA template identity >= 90 % and template coverage >= 60 % (the Stage 2 / 3b strict_v1 rule).
Assembly route: blastn on the contigs, identity >= 90 % and reference coverage >= 80 % (the Stage 3c main rule).
PHI-base: blastp of the Stage 3c gene calls, identity >= 80 % over >= 60 aa, counted per host type (plant / animal)
from the protein metadata. The reads blastx of PHI-base is kept out of the species counts: ~40 aa matches are not
species evidence (see docs/plant_pathogens).

usage: virulence_tables.py <stage3f dir> <sample sheet> <phibase metadata> <runs file> <out dir>
"""
import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

work, sheet, phimeta, runs_file, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
DBS = ("vfdb", "victors", "ecoli_vf")
samples = {r["run_accession"]: r for r in csv.DictReader(open(sheet), delimiter="\t")}
runs = [l.strip() for l in open(runs_file) if l.strip()]
meta = {r["protein_id"]: r for r in csv.DictReader(open(phimeta), delimiter="\t")}


def gene_name(template):
    template = template.strip()
    return template.split("~~~")[1] if "~~~" in template else template.split()[0]


reads, contigs, phi = defaultdict(set), defaultdict(set), defaultdict(Counter)
for run in runs:
    for db in DBS:
        res = f"{work}/runs/{run}/kma_{db}/{run}.kma_{db}.res"
        if os.path.exists(res):
            for row in csv.DictReader(open(res), delimiter="\t"):
                try:
                    if float(row["Template_Identity"]) >= 90 and float(row["Template_Coverage"]) >= 60:
                        reads[(run, db)].add(gene_name(row["#Template"]))
                except ValueError:
                    pass
        hits = f"{work}/runs/{run}/blastn_{db}/hits.tsv.gz"
        if os.path.exists(hits):
            with gzip.open(hits, "rt") as handle:
                for line in handle:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    length, slen = int(f[3]), int(f[5])
                    if float(f[2]) >= 90 and slen and length / slen >= 0.80:
                        contigs[(run, db)].add(gene_name(f[12] if len(f) > 12 else f[1]))
    genes = f"{work}/runs/{run}/phibase_genes/hits.tsv.gz"
    if os.path.exists(genes):
        with gzip.open(genes, "rt") as handle:
            for line in handle:
                f = line.split("\t")
                if len(f) < 12 or float(f[2]) < 80 or int(f[3]) < 60:
                    continue
                phi[run][meta.get(f[1].split("#")[0], {}).get("host_type", "unknown")] += 1

cols = ["run_accession", "sample_id", "batch", "host", "country"]
for db in DBS:
    cols += [f"{db}_reads_genes", f"{db}_contig_genes"]
cols += ["phibase_animal_hits", "phibase_plant_hits", "phibase_both_hits"]
rows = []
for run in runs:
    s = samples.get(run, {})
    row = {"run_accession": run, "sample_id": s.get("sample_id", ""), "batch": s.get("batch", ""),
           "host": s.get("host", ""), "country": s.get("country", "")}
    for db in DBS:
        row[f"{db}_reads_genes"] = len(reads[(run, db)])
        row[f"{db}_contig_genes"] = len(contigs[(run, db)])
    for kind in ("animal", "plant", "both"):
        row[f"phibase_{kind}_hits"] = phi[run][kind]
    rows.append(row)
with open(f"{out}/virulence_samples.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

all_genes = sorted({g for key in reads for g in reads[key]} | {g for key in contigs for g in contigs[key]})
with open(f"{out}/virulence_gene_by_sample.tsv", "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["gene", "databases", "n_samples_reads", "n_samples_contigs"]
                    + [samples.get(r, {}).get("sample_id", r) for r in runs])
    for gene in all_genes:
        dbs = sorted({db for (r, db) in reads if gene in reads[(r, db)]}
                     | {db for (r, db) in contigs if gene in contigs[(r, db)]})
        cells, n_reads, n_contigs = [], 0, 0
        for run in runs:
            in_reads = any(gene in reads[(run, db)] for db in dbs)
            in_contigs = any(gene in contigs[(run, db)] for db in dbs)
            n_reads += in_reads
            n_contigs += in_contigs
            cells.append("reads+contigs" if in_reads and in_contigs else
                         "reads" if in_reads else "contigs" if in_contigs else "")
        writer.writerow([gene, ",".join(dbs), n_reads, n_contigs] + cells)
print(f"{len(rows)} samples; {len(all_genes)} genes -> {out}")
