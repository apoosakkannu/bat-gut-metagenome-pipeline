"""One unaligned FASTA per shared gene, with every taxon that carries it.

A reference carries a gene when its best blastp hit to that gene's PHI-base
E. amylovora protein passes identity and query coverage. A contig carries it
when Stage 3f already put one of its gene calls on that protein. The PHI-base
protein itself is not a taxon in the alignment: it is the anchor that decides
which sequences are the same gene.

Genes carried by fewer than erwiniaceae.tree.min_taxa_per_gene taxa are still
written out and listed, but marked `in_supermatrix=no` so the concatenation
step can leave them out without losing the record that they were found.
"""

import csv
import gzip
import os
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    name, chunks = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(handle, name, sequence, width=60):
    handle.write(f">{name}\n")
    for i in range(0, len(sequence), width):
        handle.write(sequence[i : i + width] + "\n")


params = snakemake.params
labels = list(params.labels)
min_identity = float(params.min_identity)
min_coverage = float(params.min_coverage)
min_taxa = int(params.min_taxa)

shared = []
with open(snakemake.input.shared, newline="") as handle:
    shared = list(csv.DictReader(handle, delimiter="\t"))
proteins = sorted({row["phibase_protein"] for row in shared})
gene_name = {}
for row in shared:
    gene_name.setdefault(row["phibase_protein"], row["phibase_gene"])
log(f"shared genes: {len(proteins)}, contig/gene pairs: {len(shared)}")

contig_seq = {name.split()[0]: seq for name, seq in read_fasta(snakemake.input.contig_proteins)}
query_len = {name.split()[0]: len(seq) for name, seq in read_fasta(snakemake.input.queries)}

# --- best reference hit per (gene, reference) --------------------------------
best = {}  # (protein, label) -> dict
for path in snakemake.input.hits:
    label = Path(path).name[: -len(".tsv")]
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 10:
                continue
            protein, subject = f[0], f[1]
            if protein not in query_len:
                continue
            pident, alen = float(f[2]), int(f[3])
            qlen = int(f[4])
            coverage = alen / qlen if qlen else 0.0
            bitscore = float(f[9])
            if pident < min_identity or coverage < min_coverage:
                continue
            key = (protein, label)
            if key not in best or bitscore > best[key]["bitscore"]:
                best[key] = {
                    "subject": subject,
                    "pident": pident,
                    "coverage": coverage,
                    "bitscore": bitscore,
                }
log(f"reference ortholog calls: {len(best)}")

# --- the reference sequences we need -----------------------------------------
needed = {}
for (protein, label), hit in best.items():
    needed.setdefault(label, {})[hit["subject"]] = protein
ref_seq = {}
for path in snakemake.input.proteomes:
    label = Path(path).name[: -len(".protein.gz")]
    want = needed.get(label, {})
    if not want:
        continue
    for header, sequence in read_fasta(path):
        name = header.split()[0]
        if name in want:
            ref_seq[(label, name)] = sequence.rstrip("*")
log(f"reference sequences pulled: {len(ref_seq)}")

# --- write one FASTA per gene -------------------------------------------------
out_dir = Path(snakemake.output.genes)
out_dir.mkdir(parents=True, exist_ok=True)

ortholog_rows = []
occupancy_rows = []
for protein in proteins:
    members = []
    for row in shared:
        if row["phibase_protein"] != protein:
            continue
        sequence = contig_seq.get(row["protein_id"])
        if not sequence:
            continue
        members.append((row["taxon"], sequence))
        ortholog_rows.append(
            {
                "phibase_protein": protein,
                "phibase_gene": gene_name[protein],
                "taxon": row["taxon"],
                "taxon_type": "contig",
                "sequence_id": row["protein_id"],
                "identity_pct": row["phibase_identity_pct"],
                "query_coverage": "",
                "aa_length": len(sequence),
            }
        )
    for label in labels:
        hit = best.get((protein, label))
        if not hit:
            continue
        sequence = ref_seq.get((label, hit["subject"]))
        if not sequence:
            continue
        members.append((label, sequence))
        ortholog_rows.append(
            {
                "phibase_protein": protein,
                "phibase_gene": gene_name[protein],
                "taxon": label,
                "taxon_type": "reference",
                "sequence_id": hit["subject"],
                "identity_pct": f"{hit['pident']:.1f}",
                "query_coverage": f"{hit['coverage']:.2f}",
                "aa_length": len(sequence),
            }
        )

    n_contigs = sum(1 for t, _ in members if "|" in t)
    n_refs = len(members) - n_contigs
    keep = len(members) >= min_taxa
    occupancy_rows.append(
        {
            "phibase_protein": protein,
            "phibase_gene": gene_name[protein],
            "taxa": len(members),
            "contigs": n_contigs,
            "references": n_refs,
            "in_supermatrix": "yes" if keep else "no",
        }
    )
    with open(out_dir / f"{protein}.faa", "w") as handle:
        for taxon, sequence in members:
            write_fasta(handle, taxon, sequence)

with open(snakemake.output.table, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(ortholog_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(ortholog_rows)

occupancy_rows.sort(key=lambda r: (-r["taxa"], r["phibase_protein"]))
with open(snakemake.output.occupancy, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(occupancy_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(occupancy_rows)

kept = sum(1 for r in occupancy_rows if r["in_supermatrix"] == "yes")
log(f"genes written: {len(proteins)}, in the supermatrix: {kept} (min_taxa={min_taxa})")
LOG.close()
