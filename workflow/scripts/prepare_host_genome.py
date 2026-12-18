"""Rename every sequence of one host to <prefix>__<original id>, append the
mitogenome when it was fetched separately, and list sequence lengths.
Called by prepare_host_genome.
"""

import csv
import gzip
import os
import sys

sys.path.insert(0, "workflow/scripts")
from reference_common import Log, load_databases  # noqa: E402

genome = snakemake.wildcards.genome
log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["host_genomes"][genome]
prefix = entry["prefix"]
mito = entry.get("mitochondrion") or {}
mito_id = mito.get("accession", "")

records = []


def copy(handle, out, source):
    name = None
    length = 0
    for line in handle:
        if line.startswith(">"):
            if name is not None:
                records.append((name, length, source, description))
            fields = line[1:].rstrip("\n").split(maxsplit=1)
            name = fields[0]
            description = fields[1] if len(fields) > 1 else ""
            length = 0
            out.write(f">{prefix}__{name}\n")
        else:
            length += len(line.rstrip("\n"))
            out.write(line if line.endswith("\n") else line + "\n")
    if name is not None:
        records.append((name, length, source, description))


with open(snakemake.output.fasta, "w") as out:
    with gzip.open(snakemake.input.fna, "rt") as handle:
        copy(handle, out, "assembly")
    if os.path.getsize(snakemake.input.mito) > 0:
        with open(snakemake.input.mito) as handle:
            copy(handle, out, "nuccore (added mitogenome)")

names = [r[0] for r in records]
if len(set(names)) != len(names):
    sys.exit(f"{genome}: duplicate sequence ids")
if mito_id and mito_id not in names:
    sys.exit(f"{genome}: mitogenome {mito_id} is neither in the assembly nor added")

with open(snakemake.output.sequences, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["genome", "sequence", "original_id", "length_bp", "molecule", "source",
                     "description"])
    for name, length, source, description in records:
        molecule = "mitochondrion" if name == mito_id else "nuclear or unplaced"
        writer.writerow([genome, f"{prefix}__{name}", name, length, molecule, source, description])

log(f"{genome}: {len(records)} sequences, {sum(r[1] for r in records)} bp, mitogenome {mito_id}")
