"""Table 7: the Erwiniaceae bins of the analysis set (517 high- and medium-quality bins).

A bin belongs to the table when its GTDB genus is one of ERWINIACEAE_GENERA. GTDB r220 has no family
Erwiniaceae - it places these genera in Enterobacteriaceae - so the family is read off the genus, as the
NCBI taxonomy and the Stage 3n reference panel use it, and never off `gtdb_family`.

One row per bin, with
- identity and quality: sample, run, host, CheckM2 completeness and contamination (supplement S4);
- the GTDB species call and the ANI to its closest GTDB reference (supplement S4);
- the closest plant-pathogen panel reference and its ANI, from the plant taxa bin screen: the ANIb value
  when the screen re-measured the bin's best genus, else the skani value, with the method named in its own
  column, plus the reference's reported plant role and the screen flag (best ANI >= the screen's flag
  threshold). A sequence identity screen, not a pathogen call;
- amylovoran: how many of the twelve ams genes of the E. amylovora operon the bin carries, which ones, and
  amsD and amsE separately - they are the two the fire blight operon needs and the two that separate
  E. amylovora from its relatives (results/frugivore_bins, ANIb/ams table);
- plant cell wall degradation: the cellulose, hemicellulose and pectin CAZyme gene counts and the
  plant-polymer specialist call of the per-bin function table;
- secretion systems: the T2SS, T3SS, T4SS and T6SS gene counts of the same table, and which of them reach
  SECRETION_MIN_GENES. Gene counts from eggNOG KOs, not module completeness.

usage: make_table7.py <S4_bins.tsv> <plant_taxa_bin_screen.tsv> <bin_function_table.tsv>
                      <bat_erwiniaceae_bins_ani.tsv> <out tsv>
"""
import csv
import sys

S4, SCREEN, FUNCTION, ERWANI, OUT = sys.argv[1:6]

# Erwiniaceae genera (NCBI taxonomy). GTDB r220 writes them under Enterobacteriaceae.
ERWINIACEAE_GENERA = {
    "Erwinia", "Pantoea", "Lonsdalea", "Duffyella", "Mixta", "Tatumella", "Rouxiella", "Phaseolibacter",
    "Winslowiella", "Izhakiella", "Kalamiella", "Buchnera", "Wigglesworthia",
}
# The twelve amylovoran biosynthesis genes of the pinned operon.
AMS_GENES = ["amsG", "amsH", "amsI", "amsA", "amsB", "amsC", "amsD", "amsE", "amsF", "amsJ", "amsK", "amsL"]
CELL_WALL = [("cellulose", "fn_cellulose_cazy_count"), ("hemicellulose", "fn_hemicellulose_cazy_count"),
             ("pectin", "fn_pectin_cazy_count")]
SECRETION = [("T2SS", "fn_t2ss_general_secretion_count"), ("T3SS", "fn_t3ss_injectisome_count"),
             ("T4SS", "fn_t4ss_virb_vird4_count"), ("T6SS", "fn_t6ss_secretion_count")]
# Genes a system needs before the summary column names it. Counts stay in the table either way.
SECRETION_MIN_GENES = 3
HOST_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def same(a, b):
    return abs(float(a) - float(b)) < 0.005


s4 = {r["bin_id"]: r for r in rd(S4)}
screen = {f'{r["run_accession"]}__{r["bin"]}': r for r in rd(SCREEN)}
function = {r["bin_id"]: r for r in rd(FUNCTION)}
erwani = {f'{r["run_accession"]}__{r["bin"]}': r for r in rd(ERWANI)}

analysis = {b for b, r in s4.items() if r["analysis_set"] == "yes"}
bins = sorted(b for b in analysis if s4[b]["gtdb_genus"] in ERWINIACEAE_GENERA)
if not bins:
    sys.exit("no Erwiniaceae bin in the analysis set")
# The ANIb/ams table selects on the Kraken2 majority genus and the same quality classes. Its analysis-set
# rows and the GTDB genus set must be the same bins, or one of the two selections has drifted.
if set(bins) != set(erwani) & analysis:
    sys.exit(f"GTDB Erwiniaceae bins {sorted(set(bins) - set(erwani))} / ams table "
             f"{sorted((set(erwani) & analysis) - set(bins))} disagree")

rows = []
for b in bins:
    s, f, e = s4[b], function.get(b), erwani[b]
    if f is None:
        sys.exit(f"{b}: no row in the per-bin function table")
    for k in ("checkm2_completeness", "checkm2_contamination"):
        if not (same(s[k], f[k]) and same(s[k], e[k])):
            sys.exit(f"{b}: {k} disagrees between S4, function table and ams table")
    sc = screen.get(b)
    if sc is None:
        sys.exit(f"{b}: no row in the plant taxa bin screen")

    # Closest plant-pathogen panel reference: ANIb when the screen re-measured this bin, else skani.
    anib = sc["anib_species_ani"] and sc["anib_species_accession"] == sc["skani_best_accession"]
    ref_species = " ".join(x for x in (sc["skani_best_genus"], sc["skani_best_species"],
                                       sc["skani_best_pathovar"]) if x)
    plant = {
        "plant_reference_species": ref_species or "none above the screen threshold",
        "plant_reference_accession": sc["skani_best_accession"],
        "plant_reference_reported_role": sc["skani_best_reported_plant_role"],
        "plant_reference_ani_pct": sc["anib_species_ani"] if anib else sc["skani_best_ani"],
        "plant_reference_ani_method": "ANIb" if anib else ("skani" if sc["skani_best_ani"] else ""),
        "plant_reference_aligned_fraction": (f'{float(sc["anib_species_af"]) * 100:.2f}' if anib
                                             else sc["skani_best_af_query"]),
    }

    present = [g for g in AMS_GENES if g in e["ams_genes_present"].split(",")]
    if len(present) != int(e["ams_genes_present_n"]):
        sys.exit(f"{b}: ams_genes_present does not match ams_genes_present_n")

    cell_wall = {f"{name}_cazy_genes": f[col] for name, col in CELL_WALL}
    if sum(int(f[col]) for _, col in CELL_WALL) != int(f["plant_polymer_genes"]):
        sys.exit(f"{b}: cellulose + hemicellulose + pectin != plant_polymer_genes")
    secretion = {f"{name.lower()}_genes": f[col] for name, col in SECRETION}
    called = [name for name, col in SECRETION if int(f[col]) >= SECRETION_MIN_GENES]

    rows.append({
        "bin": b,
        "sample": s["sample_id"],
        "run_accession": s["run_accession"],
        "host": s["host"],
        "host_group": s["host_group"],
        "quality": s["quality"],
        "completeness_pct": s["checkm2_completeness"],
        "contamination_pct": s["checkm2_contamination"],
        "gtdb_species": s["gtdb_species"],
        "gtdb_ani_pct": s["gtdb_closest_ani"],
        "gtdb_ani_reference": s["gtdb_closest_reference"],
        "gtdb_ani_source": s["gtdb_ani_source"],
        **plant,
        "plant_screen_flag": sc["skani_flag_ge88"],
        "plant_screen_species_level_match": sc["species_level_match_ge95"],
        "ams_genes_present": len(present),
        "ams_gene_list": ";".join(present),
        "amsD_present": e["amsD_present"],
        "amsE_present": e["amsE_present"],
        **cell_wall,
        "plant_cell_wall_cazy_genes": f["plant_polymer_genes"],
        "plant_polymer_specialist": "yes" if f["plant_polymer_specialist"] == "1" else "no",
        **secretion,
        "secretion_systems_present": ";".join(called) or "none",
    })

rows.sort(key=lambda r: (HOST_ORDER.index(r["host_group"]), r["sample"], int(r["bin"].split("bin.")[1])))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print(f"{len(rows)} Erwiniaceae bins of {len(analysis)} analysis bins")
for r in rows:
    print(f'  {r["bin"]} {r["host"]} {r["gtdb_species"]}: closest panel reference '
          f'{r["plant_reference_species"]} {r["plant_reference_ani_pct"]}% ({r["plant_reference_ani_method"]}), '
          f'ams {r["ams_genes_present"]}/12 amsD {r["amsD_present"]} amsE {r["amsE_present"]}, '
          f'plant cell wall {r["plant_cell_wall_cazy_genes"]}, secretion {r["secretion_systems_present"]}')
print(f'amsD or amsE present: {sum(1 for r in rows if "yes" in (r["amsD_present"], r["amsE_present"]))}')
print(f'plant screen flagged: {sum(1 for r in rows if r["plant_screen_flag"] == "yes")}')
