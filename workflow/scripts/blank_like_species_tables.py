"""New versions of the lens and function tables that report the blank-like flag, species-level rule.

The flag enters these tables only as a per-animal `blank_like` column, the per-host count of blank-like animals and,
in the plant-association by-host tables, the `unflagged_*` medians over the animals that are neither blank-like nor
below the load threshold (plant_association.py lines on `flags`; plant_association_markers.py and
blank_filtered_plant_markers.py write the column only). So each table is rewritten from its committed version with
the species flag, and nothing is searched or counted again:
  plant_association_{per_animal,by_host,unclassified_per_animal,unclassified_by_host}  (results/plant_association)
  plant_association_markers markers_by_animal, blank_filtered_plant_markers markers_by_animal (rows of our animals
    only; public bats and Blank2 keep `NA`)
  taxonomy_b_clean_density blank_like_by_animal (species columns added beside the genus flag)
  blank_audit_part2_bins_508 (species columns added; `flag` is the bin rule of that table and is left as it is)
If the unflagged set of a host changes, the unflagged medians are recomputed from the per-animal values of the
same table (rounded to 3 decimals as written); otherwise they are kept as they are.

usage: blank_like_species_tables.py <settings json> <manifest out tsv>
settings: s1, blank_like (species table), load_low, pairs: list of [kind, old path, new path] (+ by_host's per_animal)
"""
import csv
import json
import statistics
import sys

if len(sys.argv) != 3:
    sys.exit(__doc__)
S = json.loads(sys.argv[1])
MANIFEST = sys.argv[2]
LOW = float(S["load_low"])


def rd(path):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames, list(r)


def write(path, fields, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


_, s1 = rd(S["s1"])
animals = {r["run_accession"]: r for r in s1 if r["group"] == "sample"}
_, bl_rows = rd(S["blank_like"])
species = {r["run_accession"]: r for r in bl_rows}
_, s1_new = rd(S["s1_species"])
share = {r["run_accession"]: r["flagged_species_share"] for r in s1_new if r["group"] == "sample"}
blank_like = {run: run in species for run in animals}
low = {run: float(a["cell_equivalents"]) < LOW for run, a in animals.items()}
yn = {True: "yes", False: "no"}
log = []


def per_animal(old, new):
    fields, rows = rd(old)
    for r in rows:
        if r["run_accession"] in animals:
            r["blank_like"] = yn[blank_like[r["run_accession"]]]
    write(new, fields, rows)
    return rows


def by_host(old, new, per_animal_new):
    fields, rows = rd(old)
    _, pa = rd(per_animal_new)
    for r in rows:
        runs = [x for x, a in animals.items() if a["host"] == r["host"]]
        r["blank_like_animals"] = str(sum(blank_like[x] for x in runs))
        unfl = [x for x in runs if not blank_like[x] and not low[x]]
        if len(unfl) != int(r["unflagged_animals"]):
            vals = [x for x in pa if x["function_id"] == r["function_id"] and x["run_accession"] in unfl]
            g = [float(x["genes_per_mb"]) for x in vals if x["genes_per_mb"] != "NA"]
            r["unflagged_animals"] = str(len(unfl))
            r["unflagged_median_genes_per_mb"] = f"{statistics.median(g):.3f}" if g else "NA"
            r["unflagged_median_contigs"] = (f"{statistics.median([int(x['contigs']) for x in vals]):g}"
                                             if vals else "NA")
            log.append(f"{new}: {r['host']} {r['function_id']} unflagged set changed, medians recomputed")
    write(new, fields, rows)


def markers(old, new):
    fields, rows = rd(old)
    for r in rows:
        if r["unit"] in animals:
            r["blank_like"] = yn[blank_like[r["unit"]]]
    write(new, fields, rows)


def taxonomy(old, new):
    fields, rows = rd(old)
    for r in rows:
        r["blank_like_species"] = yn[blank_like[r["run_accession"]]]
        r["flagged_species_share"] = share[r["run_accession"]]
    write(new, fields + ["blank_like_species", "flagged_species_share"], rows)


def part2_bins(old, new):
    fields, rows = rd(old)
    for r in rows:
        r["animal_flagged_species_share"] = share[r["run_accession"]]
        r["blank_like_species"] = yn[blank_like[r["run_accession"]]]
    i = fields.index("blank_like_profile") + 1
    write(new, fields[:i] + ["animal_flagged_species_share", "blank_like_species"] + fields[i:], rows)


done = []
for p in S["pairs"]:
    kind, old, new = p[0], p[1], p[2]
    if kind == "per_animal":
        per_animal(old, new)
    elif kind == "by_host":
        by_host(old, new, p[3])
    elif kind == "markers":
        markers(old, new)
    elif kind == "taxonomy":
        taxonomy(old, new)
    elif kind == "part2_bins":
        part2_bins(old, new)
    else:
        sys.exit(f"unknown kind {kind}")
    done.append({"kind": kind, "old": old, "new": new})
write(MANIFEST, ["kind", "old", "new"], done)
for line in log:
    print(line)
print(f"{len(done)} tables rewritten; blank-like {sum(blank_like.values())}; unflagged sets changed: {len(log)}")
