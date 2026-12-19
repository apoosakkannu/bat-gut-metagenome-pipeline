"""Patch 15: S15j again, version 3, per diet (Anbu, 2026-12-14; scripts/csc/post/rules/p15_paper_text.smk).

usage:
  resistance_by_diet_15.py SHEET ANIMALS BY_ANIMAL_V3 ANIMAL_GENES_V3 LEVEL_GENES HITS BIN_FUNCTION BINNING_DIR
                           CURATION TABLE4_V2 OUT_TSV

Patch 10e's Table 4 v2 (table4_v2.tsv, S15j until now) counts the carriers with the version 2 rule and gives one row per
sheet diet. This table is the same layout with version 3 (the paper's version) and the five diets (fruit and nectar as
plant), one row per diet and `All animals` (distinct genes over the diets). Nothing is called again; the inputs are
patch 10e's tables, read only.

Animals: the analysed animals of patch 10e (ANIMALS = view_10e animals.tsv, blanks left out), diet from the sample sheet.

Columns
  animals_n                                   analysed animals of the diet (0 calls included)
  animals_with_acquired_gene_of_n             carrier_v3 = 1 of acquired_v3_by_animal.tsv (S15g), "<carriers>/<n>"
  acquired_genes_contig / _bin                distinct version 3 acquired gene units (acquired_v3_animal_genes.tsv,
                                              acquired_v3 = 1; the calls of resistance_v3_tables.py); _bin: with a
                                              supporting call on a contig of a bin of BIN_FUNCTION (bins_509)
  acquired_native_on_mobile_genes_contig      of these, the units whose curation row (CURATION gene_key) has
                                              native_on_mobile_element = 1: a native gene counted acquired because its
                                              own contig carries replication or mobilisation genes
  acquired_biocide_class_genes_contig         of these, the units with `biocide` among their drug classes (the class
                                              rows of S15m: these are the acquired biocide genes S15m counts)
  requires_mutation_genes_contig / _bin       distinct gene units of the bacteria-only contig hits (HITS, route contigs)
                                              whose MEGARes accession needs a mutation that is not confirmed
                                              (curated_category requires_mutation): never counted acquired
  intrinsic_genes_*, species_intrinsic_genes_*  as table4_v2 (LEVEL_GENES contigs_bacteria_only and bin_list_bacteria_only)
  biocide_metal_genes_contig / _bin           as table4_v2: curated_category biocide_metal of the bacteria-only contig hits
                                              (MEGARes biocide and metal groups, a category of its own, never acquired)
_bin columns: the bins of BIN_FUNCTION (gtdb_domain Bacteria: the set's bacterial analysis bins, patch 10's left-out bins
removed by the view; refined bin FASTAs of BINNING_DIR). table4_v2 names them _bin_509 after the first manuscript.

Checks: the `All animals` intrinsic, species-intrinsic and biocide-metal counts equal table4_v2's (the same sources);
the carriers equal the animals with an acquired_v3 = 1 row. Standard library only.
"""
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pathogen_contigs_12 import DIET5, DIET_ORDER, sheet_index  # noqa: E402

ALL = "All animals"
LC_SET = {"resistome_intrinsic": "intrinsic", "resistome_species_intrinsic": "species_intrinsic"}
COLS = ["acquired_genes_contig", "acquired_genes_bin", "acquired_native_on_mobile_genes_contig",
        "acquired_biocide_class_genes_contig", "requires_mutation_genes_contig", "requires_mutation_genes_bin",
        "intrinsic_genes_contig", "intrinsic_genes_bin", "species_intrinsic_genes_contig",
        "species_intrinsic_genes_bin", "biocide_metal_genes_contig", "biocide_metal_genes_bin"]
CHECKED = {"intrinsic_genes_contig": "intrinsic_genes_contig", "intrinsic_genes_bin": "intrinsic_genes_bin_509",
           "species_intrinsic_genes_contig": "species_intrinsic_genes_contig",
           "species_intrinsic_genes_bin": "species_intrinsic_genes_bin_509",
           "biocide_metal_genes_contig": "biocide_metal_genes_contig",
           "biocide_metal_genes_bin": "biocide_metal_genes_bin_509"}


def die(msg):
    sys.exit(f"resistance_by_diet_15: {msg}")


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def main(sheet_p, animals_p, by_animal_p, genes_p, level_p, hits_p, bft_p, bina, curation_p, t4_p, out):
    sheet = sheet_index(rd(sheet_p))
    diet_of = {}
    for r in rd(animals_p):
        if r["host_group"] == "blank":
            continue
        sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
        if sr is None:
            die(f"{r['run_accession']} of {animals_p} is not in {sheet_p}")
        if sr["diet"] not in DIET5:
            die(f"{r['run_accession']}: diet '{sr['diet']}' is not one of {sorted(DIET5)}")
        diet_of[r["run_accession"]] = DIET5[sr["diet"]]

    bins = {r["bin_id"] for r in rd(bft_p) if r["gtdb_domain"] == "Bacteria"}
    bin_of = {}
    for fa in sorted(glob.glob(f"{bina}/runs/*/refined_bins/*.fa")):
        run = fa.split("/")[-3]
        b = f"{run}__{os.path.basename(fa)[:-3]}"
        if b in bins:
            with open(fa) as h:
                for line in h:
                    if line.startswith(">"):
                        bin_of[(run, line[1:].split()[0])] = b
    if len(set(bin_of.values())) != len(bins):
        die(f"found FASTAs for {len(set(bin_of.values()))} of the {len(bins)} bins of {bft_p}")

    nom = {r["gene_key"] for r in rd(curation_p) if r.get("native_on_mobile_element") == "1"}
    genes = {}                                                  # (run, column) -> {unit}

    def add(run, col, unit):
        if run in diet_of and unit:
            genes.setdefault((run, col), set()).add(unit)

    carriers, with_row = set(), set()
    for r in rd(by_animal_p):
        if r["run_accession"] in diet_of and r["carrier_v3"] == "1":
            carriers.add(r["run_accession"])
    for r in rd(genes_p):
        if r["acquired_v3"] != "1":
            continue
        run, u = r["run_accession"], r["gene_unit"]
        if run not in diet_of:
            die(f"{run} has an acquired_v3 row in {genes_p} but is not an analysed animal of {animals_p}")
        with_row.add(run)
        add(run, "acquired_genes_contig", u)
        if any(b for b in r["bins_509"].split(";")):
            add(run, "acquired_genes_bin", u)
        if u in nom:
            add(run, "acquired_native_on_mobile_genes_contig", u)
        if "biocide" in {c.strip() for c in r["class"].split(";")}:
            add(run, "acquired_biocide_class_genes_contig", u)
    if carriers != with_row:
        die(f"carrier_v3 of {by_animal_p} and the acquired_v3 rows of {genes_p} name different animals: "
            f"{sorted(carriers ^ with_row)[:5]}")
    for r in rd(level_p):
        cat = LC_SET.get(r["gene_set"])
        if cat is None or r["host_group"] == "blank":
            continue
        run = r["run_accession"]
        if r["contigs_bacteria_only"] == "1":
            add(run, f"{cat}_genes_contig", r["gene"])
        if any(f"{run}__{b}" in bins for b in r["bin_list_bacteria_only"].split(";") if b):
            add(run, f"{cat}_genes_bin", r["gene"])
    for r in rd(hits_p):
        if r["route"] != "contigs" or r["bacteria_only"] != "1" or r["host_group"] == "blank":
            continue
        cat = {"biocide_metal": "biocide_metal", "requires_mutation": "requires_mutation"}.get(r["curated_category"])
        if cat is None:
            continue
        add(r["run_accession"], f"{cat}_genes_contig", r["gene_unit"])
        if (r["run_accession"], r["contig"]) in bin_of:
            add(r["run_accession"], f"{cat}_genes_bin", r["gene_unit"])

    rows = []
    for d in DIET_ORDER + [ALL]:
        runs = [x for x in diet_of if d == ALL or diet_of[x] == d]
        if not runs:
            continue
        row = {"diet": d, "animals_n": len(runs),
               "animals_with_acquired_gene_of_n": f"{sum(1 for x in runs if x in carriers)}/{len(runs)}"}
        for c in COLS:
            row[c] = len(set().union(*(genes.get((x, c), set()) for x in runs)))
        rows.append(row)

    t4 = {r["host_group"]: r for r in rd(t4_p)}
    if ALL in t4:
        bad = [f"{c} {rows[-1][c]} vs {t4[ALL][o]}" for c, o in CHECKED.items()
               if o in t4[ALL] and str(rows[-1][c]) != t4[ALL][o]]
        if bad:
            die(f"All animals differs from {t4_p}: {bad}")
        if str(rows[-1]["animals_n"]) != t4[ALL]["animals_n"]:
            die(f"animals {rows[-1]['animals_n']} here, {t4[ALL]['animals_n']} in {t4_p}")
    else:
        die(f"{t4_p} has no '{ALL}' row")
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, ["diet", "animals_n", "animals_with_acquired_gene_of_n"] + COLS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(out + ".part", out)
    a = rows[-1]
    print(f"S15j version 3: {a['animals_with_acquired_gene_of_n']} animals with an acquired gene; "
          + "; ".join(f"{r['diet']} {r['animals_with_acquired_gene_of_n']}" for r in rows[:-1])
          + f"; acquired {a['acquired_genes_contig']} (bins {a['acquired_genes_bin']}), native on mobile "
          f"{a['acquired_native_on_mobile_genes_contig']}, acquired with biocide class "
          f"{a['acquired_biocide_class_genes_contig']}, needs a mutation {a['requires_mutation_genes_contig']}, "
          f"biocide-metal {a['biocide_metal_genes_contig']}; {len(bins)} bins -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 12:
        sys.exit(__doc__)
    main(*sys.argv[1:])
