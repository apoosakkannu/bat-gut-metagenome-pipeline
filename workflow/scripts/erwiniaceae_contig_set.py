"""Collect the contigs of the high-confidence plant pathogen call.

Writes the contig table (with any bin that carries the contig), the contig
nucleotide sequences, the protein sequences of their gene calls, and one row
per gene call with its coordinates so gene order can be reported later.

Stage 3c gene calls are Pyrodigal, whose protein ids are `<contig>_<n>` in
contig order, and whose FASTA description carries the coordinates. The GFF is
read instead when it exists, because it is the authoritative coordinate source.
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
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def read_fasta(path):
    name = None
    chunks = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].rstrip("\n")
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(handle, name, sequence, width=60):
    handle.write(f">{name}\n")
    for i in range(0, len(sequence), width):
        handle.write(sequence[i : i + width] + "\n")


params = snakemake.params
stage3c = Path(params.stage3c_dir)

# --- the contigs of the call -------------------------------------------------
wanted = {}
with open(snakemake.input.per_sample, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["pathogen_species"] != params.pathogen_species:
            continue
        key = (row["sample_run"], row["contig"])
        wanted[key] = row
log(f"contigs in the call: {len(wanted)}")
runs = sorted({run for run, _ in wanted})
log(f"runs: {' '.join(runs)}")

# --- bins ---------------------------------------------------------------------
# Either layout: <dir>/<run>/refined_bins/*.fa or <dir>/<run>_bin.<n>.fa.
contig_bin = {}
for bin_dir in params.bin_dirs:
    base = Path(bin_dir)
    if not base.is_dir():
        log(f"bin dir absent, skipped: {base}")
        continue
    found = 0
    fastas = []
    for run in runs:
        nested = base / run / "refined_bins"
        if nested.is_dir():
            fastas += [(run, p) for p in sorted(nested.glob("*.fa"))]
        fastas += [(run, p) for p in sorted(base.glob(f"{run}_bin.*.fa"))]
    for run, path in fastas:
        bin_name = path.name[: -len(path.suffix)]
        for header, _ in read_fasta(path):
            contig = header.split()[0]
            if (run, contig) in wanted:
                contig_bin[(run, contig)] = bin_name
                found += 1
    log(f"bin dir {base}: {len(fastas)} bin files, {found} of our contigs binned")
log(f"contigs with a bin: {len(contig_bin)}")

# --- contig sequences and gene calls -----------------------------------------
contig_rows = []
gene_rows = []
with open(snakemake.output.fna, "w") as fna, open(snakemake.output.faa, "w") as faa:
    for run in runs:
        run_contigs = {c for r, c in wanted if r == run}

        asm = stage3c / "out" / run / "megahit" / "asm" / f"{run}.contigs.fa"
        if not asm.exists():
            raise SystemExit(f"assembly missing for {run}: {asm}")
        seen = set()
        for header, sequence in read_fasta(asm):
            contig = header.split()[0]
            if contig not in run_contigs:
                continue
            seen.add(contig)
            write_fasta(fna, f"{run}|{contig}", sequence)
            row = wanted[(run, contig)]
            contig_rows.append(
                {
                    "taxon": f"{run}|{contig}",
                    "sample_run": run,
                    "sample_name": row["sample_name"],
                    "contig": contig,
                    "contig_length": len(sequence),
                    "contig_taxon": row["contig_taxon"],
                    "contig_taxid": row["contig_taxid"],
                    "bin": contig_bin.get((run, contig), ""),
                    "diagnostic_genes_on_contig": row["diagnostic_genes_on_contig"],
                    "phibase_strong_hits": row["strong_hits"],
                    "phibase_genes": row["genes"],
                }
            )
        missing = sorted(run_contigs - seen)
        if missing:
            raise SystemExit(f"{run}: contigs not in the assembly: {missing}")

        # Gene coordinates: GFF when present, else the Pyrodigal FASTA header.
        genes_dir = stage3c / "out" / run / "genes"
        coords = {}
        gff = genes_dir / f"{run}.gff"
        if gff.exists():
            with open_text(gff) as handle:
                for line in handle:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 9 or f[0] not in run_contigs:
                        continue
                    attrs = dict(
                        kv.split("=", 1) for kv in f[8].split(";") if "=" in kv
                    )
                    gene_id = attrs.get("ID", "")
                    # Pyrodigal writes ID=<contig index>_<gene index>; the
                    # protein FASTA uses <contig>_<gene index>.
                    index = gene_id.rsplit("_", 1)[-1]
                    coords[f"{f[0]}_{index}"] = (int(f[3]), int(f[4]), f[6])

        protein_faa = genes_dir / f"{run}.faa"
        if not protein_faa.exists():
            raise SystemExit(f"gene calls missing for {run}: {protein_faa}")
        for header, sequence in read_fasta(protein_faa):
            gene_id = header.split()[0]
            contig = gene_id.rsplit("_", 1)[0]
            if contig not in run_contigs:
                continue
            start = end = strand = ""
            if gene_id in coords:
                start, end, strand = coords[gene_id]
            elif " # " in header:
                parts = header.split(" # ")
                start, end = int(parts[1]), int(parts[2])
                strand = "+" if parts[3].strip() == "1" else "-"
            write_fasta(faa, f"{run}|{gene_id}", sequence.rstrip("*"))
            gene_rows.append(
                {
                    "taxon": f"{run}|{contig}",
                    "sample_run": run,
                    "contig": contig,
                    "gene_id": gene_id,
                    "protein_id": f"{run}|{gene_id}",
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "aa_length": len(sequence.rstrip("*")),
                }
            )
        log(f"{run}: {len(seen)} contigs, {sum(1 for g in gene_rows if g['sample_run'] == run)} gene calls")

contig_rows.sort(key=lambda r: (r["sample_run"], r["contig"]))
gene_rows.sort(key=lambda r: (r["sample_run"], r["contig"], int(r["start"] or 0)))

with open(snakemake.output.contigs, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(contig_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(contig_rows)

with open(snakemake.output.genes, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(gene_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(gene_rows)

log(f"wrote {len(contig_rows)} contigs and {len(gene_rows)} gene calls")
LOG.close()
