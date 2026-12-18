"""Concatenate the per-gene alignments into a partitioned supermatrix.

Two matrices are written. `all` keeps every taxon that has at least one gene,
so nothing is hidden; `core` keeps only the contigs with at least
erwiniaceae.tree.min_shared_genes genes, which is the matrix to read when the
question is where the contigs sit relative to the references. Taxa missing a
gene are padded with gaps, and the occupancy table records exactly how much of
each taxon's row is real sequence.
"""

import csv
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n").split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


params = snakemake.params
labels = list(params.labels)
references = params.references
min_shared = int(params.min_shared_genes)

keep = set()
with open(snakemake.input.occupancy, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["in_supermatrix"] == "yes":
            keep.add(row["phibase_protein"])
log(f"genes eligible for the supermatrix: {len(keep)}")

alignments = {}
for path in sorted(Path(snakemake.input.alignments).glob("*.aln.faa")):
    protein = path.name[: -len(".aln.faa")]
    if protein not in keep:
        continue
    seqs = dict(read_fasta(path))
    lengths = {len(s) for s in seqs.values()}
    if len(lengths) != 1:
        raise SystemExit(f"{path}: alignment rows differ in length: {sorted(lengths)}")
    alignments[protein] = seqs
log(f"alignments read: {len(alignments)}")
if not alignments:
    raise SystemExit("no alignment survived the occupancy filter")

genes = sorted(alignments)
taxa = sorted({t for seqs in alignments.values() for t in seqs})
contigs = [t for t in taxa if "|" in t]
refs = [t for t in taxa if "|" not in t]
log(f"taxa: {len(taxa)} ({len(contigs)} contigs, {len(refs)} references)")

per_taxon_genes = {t: sum(1 for g in genes if t in alignments[g]) for t in taxa}
core_contigs = [t for t in contigs if per_taxon_genes[t] >= min_shared]
log(f"contigs with >= {min_shared} genes: {len(core_contigs)}")


def write_matrix(fasta_path, partition_path, members):
    offset = 0
    blocks = []
    rows = {t: [] for t in members}
    for gene in genes:
        seqs = alignments[gene]
        width = len(next(iter(seqs.values())))
        present = [t for t in members if t in seqs]
        if not present:
            continue
        for taxon in members:
            rows[taxon].append(seqs.get(taxon, "-" * width))
        blocks.append((gene, offset + 1, offset + width))
        offset += width
    with open(fasta_path, "w") as handle:
        for taxon in members:
            sequence = "".join(rows[taxon])
            handle.write(f">{taxon}\n")
            for i in range(0, len(sequence), 60):
                handle.write(sequence[i : i + 60] + "\n")
    with open(partition_path, "w") as handle:
        handle.write("#nexus\nbegin sets;\n")
        for n, (gene, start, end) in enumerate(blocks, start=1):
            handle.write(f"  charset part{n} = {start}-{end}; [{gene}]\n")
        handle.write("end;\n")
    return offset, len(blocks)


all_members = refs + contigs
width_all, n_all = write_matrix(
    snakemake.output.all_fasta, snakemake.output.all_partitions, all_members
)
log(f"all matrix: {len(all_members)} taxa x {width_all} columns, {n_all} partitions")

core_members = refs + core_contigs
width_core, n_core = write_matrix(
    snakemake.output.core_fasta, snakemake.output.core_partitions, core_members
)
log(f"core matrix: {len(core_members)} taxa x {width_core} columns, {n_core} partitions")

nearest = {}
with open(snakemake.input.nearest, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        nearest[row["taxon"]] = row

rows = []
for taxon in all_members:
    sequence_len = 0
    for gene in genes:
        seqs = alignments[gene]
        if taxon in seqs:
            sequence_len += sum(1 for c in seqs[taxon] if c not in "-?X")
    near = nearest.get(taxon, {})
    rows.append(
        {
            "taxon": taxon,
            "taxon_type": "contig" if "|" in taxon else "reference",
            "organism": (
                references[taxon]["organism"] if taxon in references
                else near.get("kraken2_contig_taxon", "")
            ),
            "genes": per_taxon_genes[taxon],
            "gene_occupancy_pct": f"{100.0 * per_taxon_genes[taxon] / len(genes):.1f}",
            "residues": sequence_len,
            "matrix_occupancy_pct": f"{100.0 * sequence_len / width_all:.1f}",
            "in_core_matrix": "yes" if taxon in core_members else "no",
            "nearest_reference": near.get("nearest_reference", ""),
            "nearest_identity_pct": near.get("identity_pct", ""),
        }
    )
rows.sort(key=lambda r: (r["taxon_type"], -r["genes"], r["taxon"]))
with open(snakemake.output.occupancy, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
log(f"wrote occupancy for {len(rows)} taxa")
LOG.close()
