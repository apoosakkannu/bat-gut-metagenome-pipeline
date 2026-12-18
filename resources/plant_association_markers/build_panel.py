#!/usr/bin/env python3
"""Build the plant-association marker panel from its spec.

Reads panel_spec.tsv (family, role, marker, accession, reason, guards), fetches every accession
from UniProt REST one by one, and writes plant_association_panel.tsv and
plant_association_panel.faa. Organism, protein name and length are taken from the fetched record,
never from the spec, and every sequence is pinned by the sha256 of its uppercase one-line form.

No sequence similarity search is run here and none is needed: the panel is a definition.
"""
import csv
import hashlib
import pathlib
import sys
import time
import urllib.request

HERE = pathlib.Path(__file__).resolve().parent
SPEC = HERE / "panel_spec.tsv"
TSV = HERE / "plant_association_panel.tsv"
FAA = HERE / "plant_association_panel.faa"
URL = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"

COLUMNS = [
    "panel_order", "family_id", "family_name", "specific", "role", "marker",
    "protein_name", "organism", "source", "accession", "entry_name", "reviewed",
    "length_aa", "sha256", "reason", "guards",
]


def fetch(accession):
    with urllib.request.urlopen(URL.format(accession=accession), timeout=120) as handle:
        text = handle.read().decode()
    header, *seq_lines = text.strip().splitlines()
    if not header.startswith(">"):
        raise SystemExit("no FASTA for %s" % accession)
    db, acc, entry_name = header[1:].split("|", 2)[0], None, None
    fields = header[1:].split("|")
    acc, entry_rest = fields[1], fields[2]
    if acc != accession:
        raise SystemExit("UniProt returned %s for %s" % (acc, accession))
    entry_name = entry_rest.split(None, 1)[0]
    description = entry_rest.split(None, 1)[1] if " " in entry_rest else ""
    protein_name = description.split(" OS=")[0]
    organism = description.split(" OS=")[1].split(" OX=")[0] if " OS=" in description else ""
    sequence = "".join(seq_lines).upper()
    return {
        "source": "uniprot",
        "reviewed": "reviewed" if db == "sp" else "unreviewed",
        "entry_name": entry_name,
        "protein_name": protein_name,
        "organism": organism,
        "length_aa": str(len(sequence)),
        "sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        "sequence": sequence,
    }


def main():
    rows = list(csv.DictReader(SPEC.open(), delimiter="\t"))
    out, fasta = [], []
    for order, row in enumerate(rows, start=1):
        record = fetch(row["accession"])
        entry = {
            "panel_order": str(order),
            "family_id": row["family_id"],
            "family_name": row["family_name"],
            "specific": row["specific"],
            "role": row["role"],
            "marker": row["marker"],
            "accession": row["accession"],
            "reason": row["reason"],
            "guards": row["guards"],
        }
        entry.update({k: v for k, v in record.items() if k != "sequence"})
        out.append(entry)
        fasta.append(">%s|%s %s [%s]\n%s" % (
            row["marker"], row["accession"], record["protein_name"], record["organism"],
            "\n".join(record["sequence"][i:i + 60] for i in range(0, len(record["sequence"]), 60)),
        ))
        print("%3d %-10s %-12s %-8s %5s aa  %s" % (
            order, row["marker"], row["accession"], record["reviewed"],
            record["length_aa"], record["organism"]), file=sys.stderr)
        time.sleep(0.2)

    with TSV.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    FAA.write_text("\n".join(fasta) + "\n")
    print("%d proteins, %d markers, %d decoys" % (
        len(out),
        len({r["marker"] for r in out if r["role"] == "marker"}),
        sum(1 for r in out if r["role"] == "decoy")), file=sys.stderr)


if __name__ == "__main__":
    main()
