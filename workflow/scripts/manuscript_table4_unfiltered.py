"""The unfiltered twin of the cleaned Table 4 (released as Table 1): the same layout, columns and rows, version B.

Both tables come from docs/resistome_b_clean_density/table4_b_clean_density.tsv (step resistome_b_clean_density),
primary tier (contigs >= 1.5 kb), contig set B. The cleaned table (supplement/Table4_resistance_genes_final.tsv, step
audit_followup_final_tables) takes the `_B_clean_density` columns; this twin takes the `_B` columns, i.e. the same
contigs without blank cleaning. Before writing, the script rebuilds the cleaned table from the `_B_clean_density`
columns with the same column map and stops unless it is byte-identical to the committed one, so the two tables can
only differ by the cleaning step.

The bin columns keep the `_bin_508` names of the cleaned table: the source labels them 509, and the only bin version
B keeps on top of the 508 (SRR31861027__bin.2) carries no resistance call, so the counts are the same over 508 or 509.

usage: manuscript_table4_unfiltered.py <table4_b_clean_density.tsv> <Table4_resistance_genes_final.tsv> <length tier>
       <out tsv>
"""
import csv
import io
import sys

source, cleaned, tier, out = sys.argv[1:5]
HOST_ORDER = ["Mallard", "Nathusius' bat", "Blackbird", "Wood pigeon", "All animals"]
# printed column -> source column stem (version suffix added below); None = not versioned
COLUMNS = [
    ("host_group", None), ("animals_n", None),
    ("carriers_acquired_v5", "acquired_v5_carriers"),
    ("carriers_acquired_headline", "animals_with_acquired_gene_curated_contig"),
    ("acquired_genes_read_supported", None),
    ("acquired_v5_genes_contig", "acquired_v5_genes_contig"),
    ("acquired_v5_genes_bin_508", "acquired_v5_genes_bin_509"),
    ("acquired_headline_genes_contig", "acquired_genes_contig"),
    ("acquired_headline_genes_bin_508", "acquired_genes_bin_509"),
    ("intrinsic_genes_contig", "intrinsic_genes_contig"),
    ("intrinsic_genes_bin_508", "intrinsic_genes_bin_509"),
    ("species_intrinsic_genes_contig", "species_intrinsic_genes_contig"),
    ("species_intrinsic_genes_bin_508", "species_intrinsic_genes_bin_509"),
    ("biocide_metal_genes_contig", "biocide_metal_genes_contig"),
    ("biocide_metal_genes_bin_508", "biocide_metal_genes_bin_509"),
]


def build(rows, version):
    out_rows = []
    for hg in HOST_ORDER:
        r = rows[hg]
        out_rows.append({col: r[col] if stem is None else r[f"{stem}_{version}"] for col, stem in COLUMNS})
    buf = io.StringIO()
    w = csv.DictWriter(buf, [c for c, _ in COLUMNS], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out_rows)
    return buf.getvalue()


with open(source, newline="") as fh:
    rows = {r["host_group"]: r for r in csv.DictReader(fh, delimiter="\t") if r["length_tier"] == tier}
missing = [hg for hg in HOST_ORDER if hg not in rows]
if missing:
    sys.exit(f"{source}: no {tier} row for {missing}")

with open(cleaned, newline="") as fh:
    committed = fh.read()
if build(rows, "B_clean_density") != committed:
    sys.exit(f"the B_clean_density columns of {source} do not rebuild {cleaned}; the twin would not be comparable")

text = build(rows, "B")
with open(out, "w", newline="") as fh:
    fh.write(text)

# report every cell that differs from the cleaned table
clean = list(csv.reader(io.StringIO(committed), delimiter="\t"))
unf = list(csv.reader(io.StringIO(text), delimiter="\t"))
diffs = [(unf[i][0], clean[0][j], unf[i][j], clean[i][j]) for i in range(1, len(unf)) for j in range(len(unf[0]))
         if unf[i][j] != clean[i][j]]
print(f"wrote {out}; {len(diffs)} cell(s) differ from {cleaned}")
for hg, col, u, c in diffs:
    print(f"  {hg}\t{col}\tunfiltered {u}\tcleaned {c}")
