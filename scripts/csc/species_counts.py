"""Bats per species label (diet, batches, NCBI name) and species labels per diet group, from config/csc/samples.tsv.
Writes docs/csc/species_counts.tsv and prints the diet-group counts. Python 3.8+, no extra packages.
usage: python3 -I scripts/csc/species_counts.py
"""
import csv
from collections import Counter

BATCHES = ["old23", "A", "B", "C", "N", "F", "G", "H", "J"]
DIETS = ["insect", "fruit", "meat", "blood", "fish", "nectar"]
rows = list(csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t"))
sp = {}
for r in rows:
    s = sp.setdefault(r["species"], {"bats": 0, "diet": set(), "batches": Counter(), "ncbi": set()})
    s["bats"] += 1
    s["diet"].add(r["diet"])
    s["batches"][r["batch"]] += 1
    s["ncbi"].add(r["ncbi_species"])
assert all(len(s["diet"]) == 1 and len(s["ncbi"]) == 1 for s in sp.values()), "one diet and one NCBI name per label"
order = sorted(sp, key=lambda k: (DIETS.index(min(sp[k]["diet"])), -sp[k]["bats"], k))
with open("docs/csc/species_counts.tsv", "w", newline="") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["species", "ncbi_species", "diet", "bats", "batches"])
    for k in order:
        s = sp[k]
        w.writerow([k, min(s["ncbi"]), min(s["diet"]), s["bats"],
                    ", ".join(f"{b} {s['batches'][b]}" for b in BATCHES if s["batches"][b])])
per = Counter(min(s["diet"]) for s in sp.values())
bats = Counter(r["diet"] for r in rows)
print(f"{len(sp)} species labels, {len(rows)} bats")
for d in DIETS:
    print(f"{d}\t{per[d]} species labels\t{bats[d]} bats")
