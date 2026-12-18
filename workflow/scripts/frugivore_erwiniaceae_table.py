"""bat_erwiniaceae_bins_ani.tsv: one row per selected bin.

ANIb to each reference of the panel, the nearest reference and its band, the
ANI to the nearer of the two E. amylovora references with the species verdict,
and the twelve ams genes with the identity and query coverage of the best
tblastn hit, so a weak homolog can be told from a real allele.

`verdict` is the fixed species rule: "same species as E. amylovora" only when
ANI to either E. amylovora reference reaches 95%.
"""

import collections
import csv
from pathlib import Path

params = snakemake.params
refs = list(params.references)
amylovora = list(params.amylovora_references)
ams_genes = list(params.ams_genes)
min_identity = float(params.ams_min_identity)
min_coverage = float(params.ams_min_coverage)


def band(value):
    if value >= 95:
        return ">=95 (same species)"
    return "90-95" if value >= 90 else "<90"


ani = {}
with open(snakemake.input.anib, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        ani[(row["query"], row["subject"])] = (
            float(row["anib_percent"]),
            float(row["aligned_fraction"]),
        )

ams = collections.defaultdict(dict)
for path in snakemake.input.ams:
    key = Path(path).name[: -len(".tsv")]
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            gene = f[0].split("|")[0]
            pid, alen, qlen, bits = float(f[2]), int(f[3]), int(f[4]), float(f[10])
            if pid < min_identity or alen < min_coverage * qlen:
                continue
            cur = ams[key].get(gene)
            if cur is None or bits > cur[0]:
                ams[key][gene] = (bits, pid, alen / qlen)

rows = []
with open(snakemake.input.bins, newline="") as handle:
    for bin_row in csv.DictReader(handle, delimiter="\t"):
        run, name = bin_row["run_accession"], bin_row["bin"]
        key = f"{run}__{name}"
        row = collections.OrderedDict()
        row["run_accession"] = run
        row["sample_id"] = bin_row["sample_id"]
        row["host"] = bin_row["host"]
        row["bin"] = name
        row["kraken2_majority_genus"] = bin_row["kraken2_majority_genus"]
        row["contigs"] = bin_row["contigs"]
        row["size_bp"] = bin_row["size_bp"]
        row["mean_depth"] = bin_row["mean_depth"]
        row["checkm2_completeness"] = bin_row["checkm2_completeness"]
        row["checkm2_contamination"] = bin_row["checkm2_contamination"]
        row["quality"] = bin_row["quality"]
        for ref in refs:
            value, fraction = ani[(key, ref)]
            row[f"ani_{ref}"] = f"{value:.2f}"
            row[f"af_{ref}"] = f"{fraction:.3f}"
        nearest = max(refs, key=lambda r: ani[(key, r)][0])
        row["nearest_reference"] = nearest
        row["nearest_ani"] = f"{ani[(key, nearest)][0]:.2f}"
        row["nearest_aligned_fraction"] = f"{ani[(key, nearest)][1]:.3f}"
        row["nearest_ani_band"] = band(ani[(key, nearest)][0])
        best_amylovora = max(ani[(key, r)][0] for r in amylovora)
        row["ani_to_amylovora_best"] = f"{best_amylovora:.2f}"
        row["amylovora_band"] = band(best_amylovora)
        row["verdict"] = (
            "same species as E. amylovora"
            if best_amylovora >= 95
            else "relative only"
        )
        present = []
        for gene in ams_genes:
            hit = ams[key].get(gene)
            row[f"ams_{gene}_identity"] = f"{hit[1]:.1f}" if hit else "NA"
            row[f"ams_{gene}_coverage"] = f"{hit[2]:.2f}" if hit else "NA"
            if hit:
                present.append(gene)
        row["ams_genes_present_n"] = str(len(present))
        row["ams_genes_present"] = ",".join(present) if present else "none"
        row["amsD_present"] = "yes" if "amsD" in ams[key] else "no"
        row["amsE_present"] = "yes" if "amsE" in ams[key] else "no"
        rows.append(row)

rows.sort(key=lambda r: (r["run_accession"], int(r["bin"].split(".")[1])))
with open(snakemake.output.table, "w", newline="") as out:
    writer = csv.DictWriter(
        out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

with open(snakemake.log[0], "w") as out:
    out.write(f"rows {len(rows)} columns {len(rows[0])}\n")
