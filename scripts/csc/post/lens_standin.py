"""Zero-hit stand-ins of the two virulence_lens.py tables bin_omes.py reads, in their columns, so patch 1 can build
bin_omes (resistance columns) before patch 2 adds the PHI-base host lens. Every lens-derived column that comes out of
bin_omes / bin_function_table on these stand-ins is set to NA afterwards (bins_na.py); nothing reads them as zeros.

usage: python -I lens_standin.py <analysis bins.tsv> <out dir> <lens names...>
       writes <out dir>/{all,bacteria_only}/virulence_lens_by_bin.tsv (one zero row per analysis bin) and
       virulence_lens_contigs.tsv (header only)
"""
import csv
import os
import sys

bins_tsv, out, lenses = sys.argv[1], sys.argv[2], sys.argv[3:]
with open(bins_tsv, newline="") as h:
    bins = [(r["run_accession"], r["bin"]) for r in csv.DictReader(h, delimiter="\t")]
cols = ["run_accession", "bin", "phibase_hits"]
for sc in ("", "bacterial_"):
    for lens in lenses:
        cols += [f"{sc}{lens}_diagnostic_hits", f"{sc}{lens}_commensal_diagnostic_hits"]
cols += ["vfdb_hits", "victors_hits", "ecoli_vf_hits", "lens_flag", "lens_flag_hits", "bacterial_lens_flag",
         "bacterial_lens_flag_hits"]
ccols = ["run_accession", "contig", "bin", "phibase_hits", "phibase_lens_diagnostic_hits", "phibase_bacterial_gene_names",
         "phibase_bacterial_diagnostic_gene_names", "vfdb_genes", "victors_genes", "ecoli_vf_genes"]
text = {"lens_flag", "lens_flag_hits", "bacterial_lens_flag", "bacterial_lens_flag_hits"}
for layer in ("all", "bacteria_only"):
    os.makedirs(f"{out}/{layer}", exist_ok=True)
    with open(f"{out}/{layer}/virulence_lens_by_bin.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for run, b in bins:
            w.writerow([run, b] + ["" if c in text else 0 for c in cols[2:]])
    with open(f"{out}/{layer}/virulence_lens_contigs.tsv", "w", newline="") as h:
        csv.writer(h, delimiter="\t", lineterminator="\n").writerow(ccols)
print(f"{len(bins)} bins, zero-hit lens stand-ins -> {out}")
