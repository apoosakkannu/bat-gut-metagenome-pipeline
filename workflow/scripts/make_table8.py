"""Table 8: selected bins of the analysis set (517 high- and medium-quality bins).

A bin is selected when
- its GTDB species is Lonsdalea populi, Erwinia aphidicola, Erwinia tasmaniensis, Pantoea agglomerans,
  Vibrio cholerae, Campylobacter_D jejuni, Campylobacter_D novaezeelandiae or Streptococcus faecavium, or its GTDB
  genus is Pseudomonas_E (any species, or none);
- its GTDB species is Escherichia coli and it carries at least one LEE gene (VFDB gene names, LEE_GENES below);
- or it carries a headline acquired resistance gene (bin_omes `acquired_genes` > 0: category acquired, headline 1,
  contig route of results/resistome_curated).
GTDB writes the Campylobacter species under the genus Campylobacter_D; the names are matched as GTDB writes them.

One row per bin, sorted by host group, sample and bin. Columns: bin, sample, run, host, quality, CheckM2 completeness
and contamination, GTDB genus and species, GTDB ANI with its reference and source (closest_genome, else
closest_placement; supplement S4), then the flags: why the bin was selected, LEE genes, headline acquired resistance
genes, and the bin virulence-lens flag (bin_omes `bacterial_lens_flag`: >= 3 diagnostic PHI-base hits of a lens and a
Kraken2 genus that fits it; a shortlist, not a pathogen call).

usage: make_table8.py <supplement S4_bins.tsv> <bin_omes.tsv> <out tsv>
"""
import csv
import sys

S4, BIN_OMES, OUT = sys.argv[1:4]

SPECIES = ["Lonsdalea populi", "Erwinia aphidicola", "Erwinia tasmaniensis", "Pantoea agglomerans",
           "Vibrio cholerae", "Campylobacter_D jejuni", "Campylobacter_D novaezeelandiae", "Streptococcus faecavium"]
GENERA = ["Pseudomonas_E"]
LEE_SPECIES = "Escherichia coli"
# Genes of the locus of enterocyte effacement (E2348/69 LEE), as VFDB names them.
LEE_GENES = {
    "ler", "grlA", "grlR", "eae", "tir", "map", "etgA", "cesAB", "cesD", "cesD2", "cesF", "cesL", "cesT",
    "escC", "escD", "escE", "escF", "escG", "escI", "escJ", "escK", "escL", "escN", "escO", "escP", "escQ", "escR",
    "escS", "escT", "escU", "escV", "espA", "espB", "espD", "espF", "espG", "espH", "espZ", "sepD", "sepL", "sepQ",
    "sepZ",
}
HOST_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
ACQ = "acquired resistance gene"


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


s4 = {r["bin_id"]: r for r in rd(S4)}
omes = {f'{r["run_accession"]}__{r["bin"]}': r for r in rd(BIN_OMES)}
analysis = {b for b, r in s4.items() if r["analysis_set"] == "yes"}
if set(omes) != analysis:
    sys.exit(f"bin_omes bins ({len(omes)}) != S4 analysis set ({len(analysis)})")

rows = []
seen = {t: 0 for t in SPECIES + GENERA + [LEE_SPECIES + " with LEE", ACQ]}
ecoli_without_lee = []
for b in sorted(analysis):
    s, o = s4[b], omes[b]
    for k in ("checkm2_completeness", "checkm2_contamination"):
        if float(s[k]) != float(o[k]):
            sys.exit(f"{b}: {k} S4 {s[k]} != bin_omes {o[k]}")
    sp, genus = s["gtdb_species"], s["gtdb_genus"]
    lee = sorted(g for g in o["vfdb_gene_list"].split(";") if g in LEE_GENES)
    acquired = [g for g in o["acquired_gene_list"].split(";") if g]
    if len(acquired) != int(o["acquired_genes"]):
        sys.exit(f"{b}: acquired_gene_list does not match acquired_genes")
    why = []
    if sp in SPECIES:
        why.append(sp)
    if genus in GENERA:
        why.append(genus)
    if sp == LEE_SPECIES:
        if lee:
            why.append(LEE_SPECIES + " with LEE")
        else:
            ecoli_without_lee.append(b)
    if acquired:
        why.append(ACQ)
    if not why:
        continue
    for w in why:
        seen[w] += 1
    rows.append({
        "bin": b,
        "sample": s["sample_id"],
        "run_accession": s["run_accession"],
        "host": s["host"],
        "host_group": s["host_group"],
        "quality": s["quality"],
        "completeness_pct": s["checkm2_completeness"],
        "contamination_pct": s["checkm2_contamination"],
        "gtdb_genus": genus,
        "gtdb_species": sp,
        "gtdb_ani_pct": s["gtdb_closest_ani"],
        "gtdb_ani_reference": s["gtdb_closest_reference"],
        "gtdb_ani_source": s["gtdb_ani_source"],
        "selected_as": "; ".join(why),
        "lee_genes": len(lee),
        "lee_gene_list": ";".join(lee),
        "acquired_resistance_genes": len(acquired),
        "acquired_resistance_gene_list": ";".join(acquired),
        "virulence_lens_flag": o["bacterial_lens_flag"],
    })

missing = [t for t, n in seen.items() if n == 0]
if missing:
    sys.exit(f"no analysis bin for: {missing}")
rows.sort(key=lambda r: (HOST_ORDER.index(r["host_group"]), r["sample"], int(r["bin"].split("bin.")[1])))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"{len(rows)} bins selected of {len(analysis)}")
for t, n in seen.items():
    print(f"  {t}: {n}")
print(f"  Escherichia coli without LEE genes, left out: {len(ecoli_without_lee)} {ecoli_without_lee}")
