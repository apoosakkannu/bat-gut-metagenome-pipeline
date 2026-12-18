"""bin_omes / bin_function_table of a CSC set as the tables read them.

With the real PHI-base host lens (patch 2; first argument 1) the tables are copied unchanged. With the zero-hit lens
stand-ins of patch 1 (first argument 0) every column that depends on the lens is set to NA (not 0), as
scripts/csc/function_screens.py does for the columns the function job cannot compute, and listed with its reason:
  bin_omes: per-lens diagnostic hits, VFDB / Victors / E. coli set hits and genes, PHI-base gene names, lens flags,
            virulence contigs, acquired_and_flagged_virulence (and their _bacteria_only twins);
  bin_function_table: the `virulence_related` group (its four lens functions, count / evidence / group columns),
            lens_flag, lens_flag_hits; the group drops out of the *_groups_present lists and valence_labels, and
            `flags` cannot carry `lens_flagged` (column groups_not_computed says so).
The resistance columns (acquired_resistance, acquired_gene_list, acquired_genes, ...) are never touched.

usage: python -I bins_na.py <0|1> <bin_omes.tsv> <bin_function_table.tsv> <bft by host group> <out omes> <out bft>
                            <out bft by host group> <out not-computed list>
"""
import csv
import shutil
import sys

csv.field_size_limit(10**9)
real, omes, bft, groups, o_omes, o_bft, o_groups, o_na = sys.argv[1:9]
NA, SUF = "NA", "_bacteria_only"
LENSES = ("human", "animal", "plant", "shared")
OMES_LENS = ([f"{l}_lens_diagnostic_hits" for l in LENSES] + [f"bacterial_{l}_lens_diagnostic_hits" for l in LENSES]
             + ["vfdb_hits", "victors_hits", "ecoli_vf_hits", "vfdb_genes", "victors_genes", "ecoli_vf_genes",
                "phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names", "vfdb_gene_list",
                "phibase_bacterial_diagnostic_gene_list", "lens_flag", "lens_flag_hits", "bacterial_lens_flag",
                "bacterial_lens_flag_hits", "virulence_contigs", "virulence_contigs_plasmid", "virulence_contigs_virus",
                "acquired_and_flagged_virulence"])
GROUP = "virulence_related"
LISTS = ["groups_present", "beneficial_groups_present", "neutral_groups_present", "concerning_groups_present",
         "context_groups_present"]


def rd(path):
    with open(path, newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return list(r.fieldnames), list(r)


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if real == "1":
    for a, b in ((omes, o_omes), (bft, o_bft), (groups, o_groups)):
        shutil.copyfile(a, b)
    write(o_na, ["table", "column", "reason"], [])
    print("real PHI-base host lens (patch 2): tables copied unchanged")
    sys.exit(0)

na = []
reason = "needs the PHI-base host lens (virulence_lens, patch 2); patch 1 built bin_omes on zero-hit stand-ins"
cols, rows = rd(omes)
hit = [c for c in cols if c in OMES_LENS or (c.endswith(SUF) and c[:-len(SUF)] in OMES_LENS)]
for r in rows:
    r.update({c: NA for c in hit})
write(o_omes, cols, rows)
na += [{"table": "bin_omes", "column": c, "reason": reason} for c in hit]

for path, out, name in ((bft, o_bft, "bin_function_table"), (groups, o_groups, "bin_function_table_by_host_group")):
    cols, rows = rd(path)
    base = lambda c: c[:-len(SUF)] if c.endswith(SUF) else c  # noqa: E731
    hit = [c for c in cols if base(c).startswith(("fn_lens_", f"{GROUP}_")) and not base(c).endswith("_valence")
           or base(c) in ("lens_flag", "lens_flag_hits")]
    for r in rows:
        r.update({c: NA for c in hit})
        for c in cols:
            if base(c) in LISTS:
                r[c] = ";".join(x for x in r[c].split(";") if x and x != GROUP)
            elif base(c) == "valence_labels":
                parts = []
                for part in (p for p in r[c].split(" | ") if p):
                    v, gs = part.split(": ", 1)
                    keep = [g for g in gs.split(", ") if g != GROUP]
                    if keep:
                        parts.append(f"{v}: {', '.join(keep)}")
                r[c] = " | ".join(parts)
        r["groups_not_computed"] = GROUP
    write(out, cols + ["groups_not_computed"], rows)
    na += [{"table": name, "column": c, "reason": reason} for c in hit]
    if name == "bin_function_table":
        na.append({"table": name, "column": "flags", "reason": "cannot carry lens_flagged until patch 2; other flags are set"})
write(o_na, ["table", "column", "reason"], na)
print(f"{len(na)} lens-derived columns set to NA (no PHI-base host lens yet)")
