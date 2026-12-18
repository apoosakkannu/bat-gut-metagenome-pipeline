"""Table 7 v2: the Erwinia, Pantoea and Lonsdalea bins of the analysis set, on one fixed ANI panel.

A bin belongs to the table when its GTDB genus (supplement S4) is one of the genera passed in. GTDB r220 has no
family Erwiniaceae - it places these genera in Enterobacteriaceae - so the genus is read off `gtdb_genus`, never
off `gtdb_family`.

One row per bin, with
- identity and quality: sample, host, CheckM2 class, completeness and contamination (S4);
- the GTDB species call and the ANI to its closest GTDB reference (S4);
- three ANIb figures from the Stage 3n reference panel (results/frugivore_bins): the best of the two
  E. amylovora genomes, P. ananatis PA13 alone, and the best of the rhapontici/persicina/stewartii group. ANIb is
  directional and the bin is always the query. Unlike Table 7 these are fixed references, so the bins are
  comparable to each other; the closest-reference view stays in Table 7;
- amylovoran: how many of the twelve ams genes of the E. amylovora operon the bin carries, with amsD and amsE
  separately - the two the fire blight operon needs and the two that separate E. amylovora from its relatives;
- plant cell wall degradation: the cellulose + hemicellulose + pectin CAZyme gene count of the per-bin function
  table, and which secretion systems reach the minimum gene count. Gene counts from eggNOG KOs, not module
  completeness.

Every ANI reference named for a column must exist in the ANI table; a missing one is a panel gap and stops the
script, because a maximum over the references that happen to be there would be reported under a column name that
promises more. See the open point in table7_v2.smk.

usage: make_table7_v2.py <S4_bins.tsv> <bin_function_table.tsv> <bat_erwiniaceae_bins_ani.tsv>
                         <genera csv> <amylovora refs csv> <rhapontici group refs csv>
                         <secretion name:column csv> <secretion min genes> <out tsv>
"""
import csv
import sys

S4, FUNCTION, ERWANI, GENERA, AMYLOVORA, RHAPONTICI, SECRETION, MIN_GENES, OUT = sys.argv[1:10]

genera = set(GENERA.split(","))
amylovora_refs = AMYLOVORA.split(",")
rhapontici_refs = RHAPONTICI.split(",")
secretion = [pair.split(":", 1) for pair in SECRETION.split(",")]
min_genes = int(MIN_GENES)
AMS_N = 12


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def same(a, b):
    return abs(float(a) - float(b)) < 0.005


def best_ani(row, refs, label):
    """Highest ANIb of `refs`, with the reference that gives it. Every reference must be a column."""
    missing = [r for r in refs if f"ani_{r}" not in row]
    if missing:
        sys.exit(f"{label}: no ANI column for {missing} in {ERWANI} - the reference panel of "
                 "frugivore_bins.ani_references does not cover this column")
    values = [(float(row[f"ani_{r}"]), r) for r in refs if row[f"ani_{r}"]]
    if not values:
        sys.exit(f"{label}: every ANI value of {refs} is blank")
    return max(values)


s4 = {r["bin_id"]: r for r in rd(S4)}
function = {r["bin_id"]: r for r in rd(FUNCTION)}
erwani = {f'{r["run_accession"]}__{r["bin"]}': r for r in rd(ERWANI)}

analysis = {b for b, r in s4.items() if r["analysis_set"] == "yes"}
bins = sorted(b for b in analysis if s4[b]["gtdb_genus"] in genera)
if not bins:
    sys.exit(f"no analysis-set bin of genus {sorted(genera)}")
# The ANI table selects on the Kraken2 majority genus and the same quality classes, and covers the genera of
# `frugivore_bins.genera` - a superset of these three. Every bin of the table must have an ANI row; a bin the ANI
# table has and this table does not is a genus the two calls disagree on, and is only reported.
no_ani = [b for b in bins if b not in erwani]
if no_ani:
    sys.exit(f"no row in {ERWANI} for {no_ani} - the ANIb panel has not been run on them")

rows = []
for b in bins:
    s, f, e = s4[b], function.get(b), erwani[b]
    if f is None:
        sys.exit(f"{b}: no row in the per-bin function table")
    for k in ("checkm2_completeness", "checkm2_contamination"):
        if not (same(s[k], f[k]) and same(s[k], e[k])):
            sys.exit(f"{b}: {k} disagrees between S4, function table and ANI table")

    amylovora_ani, amylovora_ref = best_ani(e, amylovora_refs, b)
    # The ANI table already carries this maximum; the two must agree or the panel grouping has drifted.
    if e["ani_to_amylovora_best"] and not same(e["ani_to_amylovora_best"], amylovora_ani):
        sys.exit(f"{b}: best E. amylovora ANI {amylovora_ani} != ani_to_amylovora_best "
                 f'{e["ani_to_amylovora_best"]}')
    rhapontici_ani, rhapontici_ref = best_ani(e, rhapontici_refs, b)

    if int(e["ams_genes_present_n"]) != len([g for g in e["ams_genes_present"].split(",") if g]):
        sys.exit(f"{b}: ams_genes_present does not match ams_genes_present_n")
    called = [name for name, col in secretion if int(f[col]) >= min_genes]

    rows.append({
        "bin": b,
        "sample": s["sample_id"],
        "host": s["host"],
        "quality": s["quality"],
        "completeness_pct": s["checkm2_completeness"],
        "contamination_pct": s["checkm2_contamination"],
        "gtdb_species": s["gtdb_species"],
        "gtdb_ani_pct": s["gtdb_closest_ani"],
        "best_ani_erwinia_amylovora_references": f"{amylovora_ani:.2f}",
        "ani_pantoea_ananatis_PA13": f'{float(e["ani_pantoea_ananatis_PA13"]):.2f}',
        "best_ani_erwinia_rhapontici_persicina_pantoea_stewartii_references": f"{rhapontici_ani:.2f}",
        "ams_genes_present_of_12": f'{e["ams_genes_present_n"]}/{AMS_N}',
        "amsD_present": e["amsD_present"],
        "amsE_present": e["amsE_present"],
        "plant_cell_wall_cazyme_genes": f["plant_polymer_genes"],
        "secretion_systems_present": ";".join(called) or "none",
    })
    print(f'  {b} {s["host"]} {s["gtdb_species"]}: amylovora {amylovora_ani:.2f}% ({amylovora_ref}), '
          f'PA13 {e["ani_pantoea_ananatis_PA13"]}%, rhapontici group {rhapontici_ani:.2f}% '
          f'({rhapontici_ref}), ams {e["ams_genes_present_n"]}/{AMS_N} '
          f'amsD {e["amsD_present"]} amsE {e["amsE_present"]}, '
          f'plant cell wall {f["plant_polymer_genes"]}, secretion {rows[-1]["secretion_systems_present"]}')

rows.sort(key=lambda r: (r["host"], r["sample"], int(r["bin"].split("bin.")[1])))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print(f"{len(rows)} {sorted(genera)} bins of {len(analysis)} analysis bins")
print(f'amsD or amsE present: {sum(1 for r in rows if "yes" in (r["amsD_present"], r["amsE_present"]))}')
