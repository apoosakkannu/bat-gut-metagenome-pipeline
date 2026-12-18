"""The genes our contigs share with E. amylovora through PHI-base.

Stage 3f blastp'd every Stage 3c gene call against the PHI-base virulence set.
A contig gene is taken here when its best PHI-base hit on an Erwinia amylovora
protein reaches erwiniaceae.thresholds.phibase_min_identity. That PHI-base
protein is the label of the orthogroup: the references contribute their best
blastp hit to the same protein, so every taxon in a gene's alignment is
anchored on the same E. amylovora sequence rather than on each other.

The PHI-base FASTA header is `protein#PHI_ids#gene#taxid#species#phenotype`,
and gene/species/phenotype are `__`-joined when one protein carries several
PHI-base entries, so the species field has to be split before it is compared.
"""

import csv
import gzip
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


SPECIES = "Erwinia_amylovora"
params = snakemake.params
stage3f = Path(params.stage3f_dir)
min_identity = float(params.min_identity)

contigs = {}
with open(snakemake.input.contigs, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        contigs[row["taxon"]] = row
runs = sorted({row["sample_run"] for row in contigs.values()})
by_run = {run: {row["contig"] for row in contigs.values() if row["sample_run"] == run}
          for run in runs}

genes = {}
with open(snakemake.input.genes, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        genes[row["protein_id"]] = row
log(f"contigs: {len(contigs)}, gene calls: {len(genes)}")


def phibase_fields(subject):
    """protein id, gene names, species names from a PHI-base FASTA header."""
    parts = subject.split("#")
    protein = parts[0]
    gene = parts[2] if len(parts) > 2 else ""
    species = parts[4] if len(parts) > 4 else ""
    phenotype = parts[5] if len(parts) > 5 else ""
    return protein, gene.split("__"), species.split("__"), phenotype.split("__")


# --- best E. amylovora PHI-base hit per contig gene ---------------------------
best = {}  # protein_id -> (bitscore, protein, gene, pident, phenotype)
rows_seen = 0
for run in runs:
    hits = stage3f / "out" / run / "phibase_genes" / "hits.tsv.gz"
    if not hits.exists():
        raise SystemExit(f"Stage 3f PHI-base gene hits missing for {run}: {hits}")
    kept = 0
    with gzip.open(hits, "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            gene_id = f[0]
            contig = gene_id.rsplit("_", 1)[0]
            if contig not in by_run[run]:
                continue
            rows_seen += 1
            pident = float(f[2])
            if pident < min_identity:
                continue
            protein, gene_names, species_names, phenotypes = phibase_fields(f[1])
            if SPECIES not in species_names:
                continue
            bitscore = float(f[11])
            key = f"{run}|{gene_id}"
            if key not in best or bitscore > best[key][0]:
                best[key] = (
                    bitscore,
                    protein,
                    ";".join(sorted(set(gene_names))),
                    pident,
                    ";".join(sorted(set(phenotypes))),
                )
            kept += 1
    log(f"{run}: {kept} E. amylovora PHI-base hits at >= {min_identity}%")
log(f"PHI-base rows on our contigs: {rows_seen}")
log(f"contig genes with an E. amylovora hit: {len(best)}")

# --- one contig gene per (contig, PHI-base protein) ---------------------------
chosen = {}  # (taxon, protein) -> row
for protein_id, (bitscore, protein, gene_names, pident, phenotypes) in best.items():
    gene = genes[protein_id]
    key = (gene["taxon"], protein)
    if key not in chosen or bitscore > chosen[key]["bitscore"]:
        chosen[key] = {
            "taxon": gene["taxon"],
            "sample_run": gene["sample_run"],
            "contig": gene["contig"],
            "gene_id": gene["gene_id"],
            "protein_id": protein_id,
            "start": gene["start"],
            "end": gene["end"],
            "strand": gene["strand"],
            "aa_length": gene["aa_length"],
            "phibase_protein": protein,
            "phibase_gene": gene_names,
            "phibase_identity_pct": f"{pident:.1f}",
            "phibase_phenotype": phenotypes,
            "bitscore": bitscore,
        }
dropped = len(best) - len(chosen)
if dropped:
    log(f"{dropped} gene calls dropped as a duplicate hit on the same contig")

shared_rows = sorted(
    chosen.values(), key=lambda r: (r["sample_run"], r["contig"], r["phibase_protein"])
)
proteins = sorted({r["phibase_protein"] for r in shared_rows})
log(f"shared genes (PHI-base proteins): {len(proteins)}")
log(f"contig/gene pairs: {len(shared_rows)}")
log(f"contigs with at least one shared gene: {len({r['taxon'] for r in shared_rows})}")

fields = [f for f in shared_rows[0] if f != "bitscore"]
with open(snakemake.output.shared, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(shared_rows)

# --- query FASTA: the PHI-base E. amylovora proteins themselves ---------------
phibase_fasta = snakemake.input.phibase_fasta
wanted = set(proteins)
written = set()
with open(snakemake.output.queries, "w") as handle:
    for header, sequence in read_fasta(phibase_fasta):
        protein = header.split("#")[0].strip()
        if protein in wanted and protein not in written:
            write_fasta(handle, protein, sequence)
            written.add(protein)
missing = wanted - written
if missing:
    raise SystemExit(f"PHI-base proteins not in {phibase_fasta}: {sorted(missing)}")
log(f"wrote {len(written)} PHI-base query proteins")

# --- the contig protein sequences for those genes -----------------------------
needed = {r["protein_id"] for r in shared_rows}
count = 0
with open(snakemake.output.contig_proteins, "w") as handle:
    for header, sequence in read_fasta(snakemake.input.faa):
        name = header.split()[0]
        if name in needed:
            write_fasta(handle, name, sequence)
            count += 1
if count != len(needed):
    raise SystemExit(f"contig proteins written {count}, expected {len(needed)}")
log(f"wrote {count} contig proteins")
LOG.close()
