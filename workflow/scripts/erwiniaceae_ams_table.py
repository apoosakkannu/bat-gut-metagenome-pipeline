"""Which ams genes each contig and each reference carries, and in what order.

Order is read off the coordinates, not off the operon: for a contig, the ams
genes it carries are listed by the start coordinate of the gene call on that
contig, with the strand, so a rearranged or partial cluster shows up as a
different order rather than as a shorter list. `order_matches_reference` says
whether that observed order is the reference order (forwards or, for a minus
strand contig, backwards) restricted to the genes present.
"""

import csv
import gzip
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


params = snakemake.params
labels = list(params.labels)
references = params.references
min_coverage = float(params.min_coverage)

order = []
with open(snakemake.input.order, newline="") as handle:
    order = list(csv.DictReader(handle, delimiter="\t"))
gene_order = [row["gene"] for row in order]
gene_len = {row["gene"]: int(row["aa_length"]) for row in order}
log(f"ams genes: {' '.join(gene_order)}")

contigs = {}
with open(snakemake.input.contigs, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        contigs[row["taxon"]] = row

genes = {}
with open(snakemake.input.genes, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        genes[row["protein_id"]] = row


def best_hits(path, subject_key):
    """Best ams hit per (subject, gene), keyed back to the gene name."""
    out = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            gene = f[0].split("|")[0]
            subject = f[1]
            pident, alen, qlen = float(f[2]), int(f[3]), int(f[4])
            coverage = alen / qlen if qlen else 0.0
            if coverage < min_coverage:
                continue
            bitscore = float(f[11])
            key = (subject, gene) if subject_key else gene
            if key not in out or bitscore > out[key]["bitscore"]:
                out[key] = {
                    "gene": gene,
                    "subject": subject,
                    "pident": pident,
                    "coverage": coverage,
                    "bitscore": bitscore,
                }
    return out


def matches_reference(observed):
    """Is `observed` the reference order (either direction), genes present?"""
    present = [g for g in gene_order if g in observed]
    return observed == present or observed == present[::-1]


# --- contigs ------------------------------------------------------------------
contig_hits = best_hits(snakemake.input.contig_hits, subject_key=True)
by_contig = {}
for (protein_id, gene), hit in contig_hits.items():
    gene_row = genes.get(protein_id)
    if gene_row is None:
        continue
    taxon = gene_row["taxon"]
    # One gene call stands for one ams gene: keep its best.
    slot = by_contig.setdefault(taxon, {})
    if gene not in slot or hit["bitscore"] > slot[gene]["bitscore"]:
        slot[gene] = {**hit, "row": gene_row}

contig_rows = []
for taxon, contig in sorted(contigs.items()):
    hits = by_contig.get(taxon, {})
    placed = sorted(hits.values(), key=lambda h: int(h["row"]["start"] or 0))
    observed = [h["gene"] for h in placed]
    contig_rows.append(
        {
            "taxon": taxon,
            "sample_run": contig["sample_run"],
            "contig": contig["contig"],
            "contig_length": contig["contig_length"],
            "kraken2_contig_taxon": contig["contig_taxon"],
            "bin": contig["bin"],
            "ams_genes_present": len(observed),
            "ams_genes": ";".join(observed),
            "ams_gene_order": " ".join(
                f"{h['gene']}({h['row']['strand']}{h['row']['start']})" for h in placed
            ),
            "order_matches_reference": (
                "" if len(observed) < 2 else ("yes" if matches_reference(observed) else "no")
            ),
            "identity_pct": ";".join(f"{h['gene']}={h['pident']:.1f}" for h in placed),
            "coverage": ";".join(f"{h['gene']}={h['coverage']:.2f}" for h in placed),
        }
    )

# --- references ----------------------------------------------------------------
reference_rows = []
gff_by_label = {
    Path(p).name[: -len(".gff.gz")]: p for p in snakemake.input.reference_gffs
}
for path in sorted(snakemake.input.reference_hits):
    label = Path(path).name[: -len(".tsv")]
    hits = best_hits(path, subject_key=False)
    wanted = {h["subject"]: h["gene"] for h in hits.values()}
    coords = {}
    if wanted:
        with gzip.open(gff_by_label[label], "rt") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "CDS":
                    continue
                attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
                protein = attrs.get("protein_id", "")
                if protein in wanted:
                    coords[protein] = (f[0], int(f[3]), int(f[4]), f[6])
    placed = []
    for gene in gene_order:
        hit = hits.get(gene)
        if not hit:
            continue
        seqid, start, end, strand = coords.get(hit["subject"], ("", 0, 0, ""))
        placed.append((seqid, start, strand, gene, hit))
    placed.sort(key=lambda p: (p[0], p[1]))
    observed = [p[3] for p in placed]
    seqids = {p[0] for p in placed}
    reference_rows.append(
        {
            "reference": label,
            "organism": references[label]["organism"],
            "accession": references[label]["accession"],
            "assembly_level": references[label]["assembly_level"],
            "ams_genes_present": len(observed),
            "ams_genes": ";".join(observed),
            "ams_genes_absent": ";".join(g for g in gene_order if g not in observed),
            "ams_gene_order": " ".join(f"{p[3]}({p[2]}{p[1]})" for p in placed),
            "one_locus": "yes" if len(seqids) == 1 else "no",
            "order_matches_reference": (
                "" if len(observed) < 2 else ("yes" if matches_reference(observed) else "no")
            ),
            "identity_pct": ";".join(f"{p[3]}={p[4]['pident']:.1f}" for p in placed),
            "mean_identity_pct": (
                f"{sum(p[4]['pident'] for p in placed) / len(placed):.1f}" if placed else ""
            ),
        }
    )
reference_rows.sort(key=lambda r: (-r["ams_genes_present"], r["reference"]))

with open(snakemake.output.contig_ams, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(contig_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(contig_rows)

with open(snakemake.output.reference_ams, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(reference_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(reference_rows)

carriers = [r for r in contig_rows if r["ams_genes_present"]]
log(f"contigs with any ams gene: {len(carriers)} of {len(contig_rows)}")
for row in carriers:
    log(f"  {row['taxon']}: {row['ams_genes']} ({row['kraken2_contig_taxon']})")
for row in reference_rows:
    log(f"  {row['reference']}: {row['ams_genes_present']}/{len(gene_order)} ams genes")
LOG.close()
