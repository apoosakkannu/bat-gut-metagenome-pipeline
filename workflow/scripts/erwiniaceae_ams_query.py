"""The twelve amylovoran (ams) proteins, checked against the annotation.

RefSeq does not carry the ams gene names, so config pins each gene to a
protein accession in the reference proteome. This script refuses to go on
unless all twelve accessions are in the checksummed proteome and their CDS
are still one contiguous block on one strand of one sequence in the GFF -
the two things that make the pinned order mean anything. The table it writes
is the reference gene order every later comparison is read against.
"""

import csv
import gzip

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


def read_fasta(path):
    name, chunks = None, []
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


params = snakemake.params
genes = [dict(g) for g in params.genes]
wanted = {g["protein"]: g for g in genes}
if len(wanted) != len(genes):
    raise SystemExit("erwiniaceae.ams_operon.genes repeats a protein accession")
log(f"reference: {params.reference}, pinned ams genes: {len(genes)}")

# --- sequences ---------------------------------------------------------------
sequences = {}
for header, sequence in read_fasta(snakemake.input.proteome):
    name = header.split()[0]
    if name in wanted:
        sequences[name] = sequence.rstrip("*")
missing = sorted(set(wanted) - set(sequences))
if missing:
    raise SystemExit(f"ams proteins not in the {params.reference} proteome: {missing}")

# --- coordinates --------------------------------------------------------------
found = {}
with gzip.open(snakemake.input.gff, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        protein = attrs.get("protein_id", "")
        if protein in wanted:
            found[protein] = {
                "seqid": f[0],
                "start": int(f[3]),
                "end": int(f[4]),
                "strand": f[6],
                "locus_tag": attrs.get("locus_tag", ""),
                "product": attrs.get("product", "").replace("%2C", ","),
            }
missing = sorted(set(wanted) - set(found))
if missing:
    raise SystemExit(f"ams proteins not in the {params.reference} GFF: {missing}")

for protein, gene in wanted.items():
    got = found[protein]["locus_tag"]
    if got != gene["locus_tag"]:
        raise SystemExit(
            f"{protein}: GFF locus_tag {got!r}, config says {gene['locus_tag']!r}"
        )

seqids = {found[p]["seqid"] for p in wanted}
strands = {found[p]["strand"] for p in wanted}
if len(seqids) != 1 or len(strands) != 1:
    raise SystemExit(
        f"ams operon is not one block: sequences {sorted(seqids)}, strands {sorted(strands)}"
    )
seqid, strand = seqids.pop(), strands.pop()

# Transcription order: increasing coordinate on +, decreasing on -.
ordered = sorted(
    wanted, key=lambda p: found[p]["start"], reverse=(strand == "-")
)
pinned = [g["protein"] for g in genes]
if ordered != pinned:
    raise SystemExit(
        "ams operon order in the GFF does not match the pinned order.\n"
        f"  GFF:    {[wanted[p]['gene'] for p in ordered]}\n"
        f"  config: {[wanted[p]['gene'] for p in pinned]}"
    )

# Contiguity: no annotated CDS of this sequence may sit inside the span.
lo = min(found[p]["start"] for p in wanted)
hi = max(found[p]["end"] for p in wanted)
inside = 0
with gzip.open(snakemake.input.gff, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS" or f[0] != seqid:
            continue
        if int(f[3]) >= lo and int(f[4]) <= hi:
            inside += 1
if inside != len(genes):
    raise SystemExit(
        f"ams span {seqid}:{lo}..{hi} holds {inside} CDS, expected {len(genes)}"
    )
log(f"ams operon verified: {seqid}:{lo}..{hi} ({strand}), {hi - lo + 1} bp, {len(genes)} CDS")

# --- outputs -------------------------------------------------------------------
with open(snakemake.output.faa, "w") as handle:
    for gene in genes:
        sequence = sequences[gene["protein"]]
        handle.write(f">{gene['gene']}|{gene['protein']}\n")
        for i in range(0, len(sequence), 60):
            handle.write(sequence[i : i + 60] + "\n")

rows = []
for position, gene in enumerate(genes, start=1):
    info = found[gene["protein"]]
    rows.append(
        {
            "operon_position": position,
            "gene": gene["gene"],
            "protein": gene["protein"],
            "locus_tag": info["locus_tag"],
            "seqid": info["seqid"],
            "start": info["start"],
            "end": info["end"],
            "strand": info["strand"],
            "aa_length": len(sequences[gene["protein"]]),
            "refseq_product": info["product"],
        }
    )
with open(snakemake.output.order, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
log(f"wrote {len(rows)} ams genes")
LOG.close()
