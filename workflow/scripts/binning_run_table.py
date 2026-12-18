"""Stage 3m: one row per metaWRAP-refined bin of one run.

Columns: sample, size, contigs, mean depth (length-weighted jgi depth), CheckM2 and CheckM1 (metaWRAP) quality, source
bin set, quality class, Kraken2 (Stage 3c contig labels) majority genus and its share of the bin, input checksums.
"""

import csv
import gzip
import os
import re
from collections import defaultdict

run = snakemake.wildcards.run
sample = next(r for r in snakemake.params.samples if r["run_accession"] == run)
high, medium = snakemake.params.high, snakemake.params.medium


def quality(comp, cont):
    if comp >= high["completeness"] and cont <= high["contamination"]:
        return "high"
    if comp >= medium["completeness"] and cont <= medium["contamination"]:
        return "medium"
    return "low"


depth = {}
with open(snakemake.input.depth) as handle:
    next(handle)
    for line in handle:
        f = line.split("\t")
        depth[f[0]] = (int(f[1]), float(f[2]))

# Kraken2 genus per contig: walk the report tree for the genus above each taxid.
lineage, stack = {}, []
with open(snakemake.input.kraken_report) as handle:
    for line in handle:
        f = line.rstrip("\n").split("\t")
        name = f[5]
        level = (len(name) - len(name.lstrip(" "))) // 2
        stack = stack[:level] + [(f[3], name.strip())]
        genera = [n for rank, n in stack if rank == "G"]
        lineage[f[4]] = genera[-1] if genera else ""
genus = {}
with gzip.open(snakemake.input.kraken_contigs, "rt") as handle:
    for line in handle:
        f = line.split("\t")
        m = re.search(r"taxid (\d+)\)", f[2])
        genus[f[1]] = lineage.get(m.group(1), "") if m else ""

checkm2 = {r["Name"]: r for r in csv.DictReader(open(snakemake.input.checkm2), delimiter="\t")}
checkm1 = {r["bin"]: r for r in csv.DictReader(open(snakemake.input.checkm1), delimiter="\t")}
inputs = {os.path.basename(r["file"]): r["md5"] for r in csv.DictReader(open(snakemake.input.inputs), delimiter="\t")}

tree_file = os.path.join(snakemake.input.bins, "checkm1_tree.txt")
checkm1_tree = open(tree_file).read().strip() if os.path.exists(tree_file) else "reduced"
rows = []
fastas = sorted(f for f in os.listdir(snakemake.input.bins) if f.endswith(".fa"))
for fa in sorted(fastas, key=lambda x: int(re.sub(r"\D", "", x) or 0)):
    b = fa[:-3]
    contigs = [l[1:].split()[0] for l in open(os.path.join(snakemake.input.bins, fa)) if l.startswith(">")]
    size = sum(depth[c][0] for c in contigs)
    by_genus = defaultdict(int)
    for c in contigs:
        by_genus[genus.get(c, "") or "(no genus call)"] += depth[c][0]
    g, gbp = max(by_genus.items(), key=lambda kv: kv[1])
    q2, q1 = checkm2[b], checkm1.get(b, {})
    comp, cont = float(q2["Completeness"]), float(q2["Contamination"])
    rows.append({
        "run_accession": run, "sample_id": sample["sample_id"], "host": sample["host"], "batch": sample["batch"],
        "bin": b, "contigs": len(contigs), "size_bp": size,
        "mean_depth": f"{sum(depth[c][0] * depth[c][1] for c in contigs) / size:.2f}",
        "checkm2_completeness": q2["Completeness"], "checkm2_contamination": q2["Contamination"],
        "quality": quality(comp, cont),
        "checkm1_completeness": q1.get("completeness", ""), "checkm1_contamination": q1.get("contamination", ""),
        "metawrap_source": q1.get("binner", ""), "checkm1_tree": checkm1_tree,
        "kraken2_majority_genus": g, "kraken2_majority_genus_bp_share": f"{gbp / size:.3f}",
        "contigs_md5": next((v for k, v in inputs.items() if k.endswith(".contigs.fa")), ""),
        "bam_md5": next((v for k, v in inputs.items() if k.endswith(".bam")), ""),
    })

cols = ["run_accession", "sample_id", "host", "batch", "bin", "contigs", "size_bp", "mean_depth", "checkm2_completeness",
        "checkm2_contamination", "quality", "checkm1_completeness", "checkm1_contamination", "metawrap_source", "checkm1_tree",
        "kraken2_majority_genus", "kraken2_majority_genus_bp_share", "contigs_md5", "bam_md5"]
with open(snakemake.output[0], "w", newline="") as out:
    w = csv.DictWriter(out, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
