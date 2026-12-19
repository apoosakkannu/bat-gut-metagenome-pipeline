#!/usr/bin/env python3
"""Item 1b: Kraken2 + Bracken clade reads and shares of bacterial reads,
family Erwiniaceae and eight named species, per animal, cleaned (blank-removed) data."""
import csv, os, sys

SAFE = "/home/resi/workspace/.resi/work/readblank-1126/repo/results/blank_read_removal/work/runs/safe"
EXPORT = sys.argv[1]
OUT = sys.argv[2]

FAMILY = ("Erwiniaceae", "F")
SPECIES = ["Erwinia persicina", "Erwinia rhapontici", "Erwinia aphidicola",
           "Erwinia tasmaniensis", "Pantoea agglomerans", "Pantoea ananatis",
           "Pseudomonas syringae", "Clavibacter michiganensis"]

def read_report(path):
    """-> {(name, rank): (clade_reads, direct_reads, taxid)}, bacteria clade reads, total reads"""
    d, bact, total = {}, 0, 0
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            clade, direct, rank, taxid, name = int(p[1]), int(p[2]), p[3], p[4], p[5].strip()
            d.setdefault((name, rank), (clade, direct, taxid))
            if taxid == "2":
                bact = clade
            if rank in ("U", "R") and taxid in ("0", "1"):
                total += clade
    return d, bact, total

def read_bracken(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["name"]] = int(r["new_est_reads"])
    return out

samples = list(csv.DictReader(open(os.path.join(EXPORT, "supplement/S1_samples_508_cleaned_v2.tsv")), delimiter="\t"))
rows = []
for s in samples:
    run = s["run_accession"]
    rep = os.path.join(SAFE, run, "kraken2_kept.report")
    if not os.path.exists(rep):
        continue
    d, bact, total = read_report(rep)
    br = read_bracken(os.path.join(SAFE, run, "bracken_kept_S.tsv"))
    br_total = sum(br.values())

    def emit(name, rank, level):
        k = d.get((name, rank))
        kr_clade = k[0] if k else 0
        taxid = k[2] if k else ""
        b = br.get(name)
        rows.append(dict(
            run_accession=run, sample_id=s["sample_id"], host=s["host"], host_group=s["group"],
            load_tier=s["load_tier"], taxon=name, level=level, ncbi_taxid=taxid,
            kraken2_bacterial_clade_reads=bact,
            kraken2_clade_reads=kr_clade,
            kraken2_share_of_bacterial=round(kr_clade / bact, 8) if bact else "",
            bracken_est_reads=("" if b is None else b),
            bracken_share_of_bacterial=(round(b / bact, 8) if (b is not None and bact) else ""),
            bracken_species_total_reads=br_total,
        ))

    emit(FAMILY[0], FAMILY[1], "family")
    for sp in SPECIES:
        emit(sp, "S", "species")

cols = ["run_accession", "sample_id", "host", "host_group", "load_tier", "taxon", "level",
        "ncbi_taxid", "kraken2_bacterial_clade_reads", "kraken2_clade_reads",
        "kraken2_share_of_bacterial", "bracken_est_reads", "bracken_share_of_bacterial",
        "bracken_species_total_reads"]
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("rows", len(rows), "animals", len({r['run_accession'] for r in rows}))
