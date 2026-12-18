"""Per sample: which ams genes occur anywhere in the assembly.

The 39 contigs of the call cover a small part of any one genome, so their lack
of ams genes is weak on its own. This table asks the stronger question of the
whole Stage 3c gene set of each sample that carries them, and separates the
two things that matter:

* the conserved backbone of the cluster (amsG H I A B C F J K L), which the
  reference table shows is shared across the Erwiniaceae at 64-86% identity
  and so says nothing about fire blight;
* amsD and amsE, which in this reference set are found only in the two
  E. amylovora genomes, and are therefore the pair that would have to be
  present and close to E. amylovora for the call to stand.
"""

import csv
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


def rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


params = snakemake.params
min_coverage = float(params.min_coverage)

order = rows(snakemake.input.order)
gene_order = [r["gene"] for r in order]

# Genes that only the E. amylovora references carry: the diagnostic ones.
reference_ams = rows(snakemake.input.reference_ams)
carriers = {g: set() for g in gene_order}
for row in reference_ams:
    for gene in filter(None, row["ams_genes"].split(";")):
        carriers[gene].add(row["reference"])
diagnostic = sorted(
    (g for g in gene_order if carriers[g] and all("amylovora" in r for r in carriers[g])),
    key=gene_order.index,
)
log(f"ams genes found only in E. amylovora references: {diagnostic or '(none)'}")

contigs = rows(snakemake.input.contigs)
contigs_per_run = {}
for row in contigs:
    contigs_per_run[row["sample_run"]] = contigs_per_run.get(row["sample_run"], 0) + 1

out_rows = []
for path in sorted(snakemake.input.hits):
    run = Path(path).name[: -len(".tsv")]
    best = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            gene = f[0].split("|")[0]
            alen, qlen = int(f[3]), int(f[4])
            coverage = alen / qlen if qlen else 0.0
            if coverage < min_coverage:
                continue
            bitscore = float(f[11])
            if gene not in best or bitscore > best[gene]["bitscore"]:
                best[gene] = {
                    "subject": f[1],
                    "pident": float(f[2]),
                    "coverage": coverage,
                    "bitscore": bitscore,
                }
    present = [g for g in gene_order if g in best]
    diag_present = [g for g in diagnostic if g in best]
    out_rows.append(
        {
            "sample_run": run,
            "contigs_in_call": contigs_per_run.get(run, 0),
            "ams_genes_present": len(present),
            "ams_genes": ";".join(present),
            "ams_genes_absent": ";".join(g for g in gene_order if g not in best),
            "diagnostic_genes": ";".join(diagnostic),
            "diagnostic_genes_present": ";".join(diag_present) or "none",
            "diagnostic_identity_pct": ";".join(
                f"{g}={best[g]['pident']:.1f}" for g in diag_present
            ) or "",
            "max_diagnostic_identity_pct": (
                f"{max(best[g]['pident'] for g in diag_present):.1f}"
                if diag_present else ""
            ),
            "identity_pct": ";".join(f"{g}={best[g]['pident']:.1f}" for g in present),
            "max_identity_pct": (
                f"{max(best[g]['pident'] for g in present):.1f}" if present else ""
            ),
            "best_hit_gene_calls": ";".join(f"{g}={best[g]['subject']}" for g in present),
        }
    )

out_rows.sort(key=lambda r: r["sample_run"])
with open(snakemake.output.table, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(out_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(out_rows)

with_diag = [r for r in out_rows if r["diagnostic_genes_present"] != "none"]
log(f"samples scanned: {len(out_rows)}")
for row in out_rows:
    log(
        f"  {row['sample_run']}: {row['ams_genes_present']}/{len(gene_order)} ams genes, "
        f"diagnostic {row['diagnostic_genes_present']} at "
        f"{row['diagnostic_identity_pct'] or 'n/a'}, max identity over all ams genes "
        f"{row['max_identity_pct'] or 'n/a'}%"
    )
log(f"samples carrying an E. amylovora-diagnostic ams gene: {len(with_diag)}")
LOG.close()
