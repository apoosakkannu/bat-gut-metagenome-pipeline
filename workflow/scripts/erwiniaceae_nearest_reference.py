"""Per contig: the nearest Erwiniaceae reference genome and its identity.

For one contig against one reference, the blastn HSPs are laid down on the
contig best-bitscore first and a position is only ever claimed once, so a
repeated region cannot be counted twice. Identity is then the identical bases
over the claimed length, and coverage is the claimed length over the contig
length. The nearest reference is the one with the most identical bases, which
does not let a short, perfect HSP outrank a long, nearly perfect one.
"""

import csv
import json
from pathlib import Path

LOG = open(snakemake.log[0], "w")


def log(message):
    LOG.write(f"{message}\n")
    LOG.flush()


params = snakemake.params
labels = list(params.labels)
references = params.references
min_aligned = params.min_aligned_bp

contigs = {}
with open(snakemake.input.contigs, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        contigs[row["taxon"]] = row
log(f"contigs: {len(contigs)}")

# taxon -> label -> list of (bitscore, qstart, qend, pident)
hsps = {taxon: {label: [] for label in labels} for taxon in contigs}
for path in snakemake.input.hits:
    label = Path(path).name[: -len(".tsv")]
    n = 0
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13:
                continue
            taxon = f[0]
            if taxon not in hsps:
                continue
            qs, qe = int(f[6]), int(f[7])
            if qs > qe:
                qs, qe = qe, qs
            hsps[taxon][label].append((float(f[11]), qs, qe, float(f[2])))
            n += 1
    log(f"{label}: {n} HSPs on our contigs")


def claim(intervals, length):
    """Lay HSPs down best first; return (aligned_bp, identical_bp).

    `taken` stays a sorted list of disjoint half-open intervals, so the cost
    is in the number of HSPs rather than in the length of the contig.
    """
    taken = []
    aligned = 0
    identical = 0.0
    for _bits, qs, qe, pident in sorted(intervals, key=lambda h: (-h[0], h[1], h[2])):
        start, end = qs - 1, qe  # half-open, 0-based
        overlap = sum(
            max(0, min(b, end) - max(a, start)) for a, b in taken
        )
        free = (end - start) - overlap
        if free <= 0:
            continue
        aligned += free
        identical += free * pident / 100.0
        # Union the new interval into the sorted disjoint list.
        merged = []
        lo, hi = start, end
        for a, b in taken:
            if b < lo or a > hi:
                merged.append((a, b))
            else:
                lo, hi = min(a, lo), max(b, hi)
        merged.append((lo, hi))
        taken = sorted(merged)
    return aligned, identical


matrix_rows = []
nearest_rows = []
for taxon, contig in sorted(contigs.items()):
    length = int(contig["contig_length"])
    per_label = {}
    for label in labels:
        aligned, identical = claim(hsps[taxon][label], length)
        per_label[label] = {
            "aligned_bp": aligned,
            "identical_bp": identical,
            "identity_pct": (100.0 * identical / aligned) if aligned else 0.0,
            "coverage_pct": 100.0 * aligned / length,
        }
        matrix_rows.append(
            {
                "taxon": taxon,
                "sample_run": contig["sample_run"],
                "contig": contig["contig"],
                "contig_length": length,
                "reference": label,
                "organism": references[label]["organism"],
                "accession": references[label]["accession"],
                "aligned_bp": aligned,
                "identity_pct": f"{per_label[label]['identity_pct']:.2f}",
                "coverage_pct": f"{per_label[label]['coverage_pct']:.2f}",
            }
        )

    ranked = sorted(
        per_label.items(),
        key=lambda kv: (-kv[1]["identical_bp"], kv[0]),
    )
    best_label, best = ranked[0]
    second_label, second = ranked[1] if len(ranked) > 1 else ("", {})
    enough = best["aligned_bp"] >= min_aligned
    nearest_rows.append(
        {
            "taxon": taxon,
            "sample_run": contig["sample_run"],
            "sample_name": contig["sample_name"],
            "contig": contig["contig"],
            "contig_length": length,
            "kraken2_contig_taxon": contig["contig_taxon"],
            "bin": contig["bin"],
            "nearest_reference": best_label if enough else "",
            "nearest_organism": references[best_label]["organism"] if enough else "",
            "nearest_accession": references[best_label]["accession"] if enough else "",
            "identity_pct": f"{best['identity_pct']:.2f}" if enough else "",
            "aligned_bp": best["aligned_bp"],
            "coverage_pct": f"{best['coverage_pct']:.2f}",
            "second_reference": second_label if enough else "",
            "second_identity_pct": (
                f"{second['identity_pct']:.2f}" if enough and second else ""
            ),
            "amylovora_identity_pct": "; ".join(
                f"{label}={per_label[label]['identity_pct']:.2f}"
                f"/{per_label[label]['coverage_pct']:.1f}"
                for label in labels
                if "amylovora" in label
            ),
            "note": "" if enough else f"aligned_bp<{min_aligned}, no nearest reference",
        }
    )

with open(snakemake.output.nearest, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(nearest_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(nearest_rows)

with open(snakemake.output.matrix, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(matrix_rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(matrix_rows)

counts = {}
for row in nearest_rows:
    counts[row["nearest_reference"] or "(none)"] = (
        counts.get(row["nearest_reference"] or "(none)", 0) + 1
    )
log("nearest reference counts: " + json.dumps(counts, sort_keys=True))
LOG.close()
