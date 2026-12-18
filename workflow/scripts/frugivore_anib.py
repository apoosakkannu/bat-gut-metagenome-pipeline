"""ANIb from the per-fragment blastn hits of one query genome.

One best HSP per query fragment by bitscore, kept only when it passes the two
pyani ANIb filters (identity >= min_identity, alignment length >=
min_coverage * fragment length). ANI is the mean of
(alignment length - mismatches) / alignment length over the kept fragments -
pyani's identity, which counts gap columns against the alignment. The aligned
fraction is the summed kept alignment length over the total bp of the query
genome.

One row per (query, subject) pair. Directional: the query genome is the bin.
"""

import csv
import gzip
from pathlib import Path

params = snakemake.params
min_identity = float(params.min_identity)
min_coverage = float(params.min_coverage)

stats = {}
stats_files = snakemake.input.stats
if isinstance(stats_files, str):
    stats_files = [stats_files]
for path in stats_files:
    key = Path(path).name[: -len(".frag_stats.tsv")]
    with open(path, newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    stats[key] = (int(row["fragments"]), int(row["total_bp"]), int(row["fragment_bp"]))

rows = []
for path in snakemake.input.hits:
    # <query>__vs__<subject>.tsv.gz
    stem = Path(path).name[: -len(".tsv.gz")]
    query, subject = stem.split("__vs__", 1)
    n_frag, total_bp, fragment_bp = stats[query]
    best = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            pid, alen, mism, bits = float(f[2]), int(f[3]), int(f[4]), float(f[11])
            if pid < min_identity or alen < min_coverage * fragment_bp:
                continue
            cur = best.get(f[0])
            if cur is None or bits > cur[0]:
                best[f[0]] = (bits, (alen - mism) / alen * 100.0, alen)
    kept = len(best)
    ani = sum(v[1] for v in best.values()) / kept if kept else 0.0
    aligned = sum(v[2] for v in best.values())
    rows.append(
        {
            "query": query,
            "subject": subject,
            "fragments_total": n_frag,
            "fragments_aligned": kept,
            "anib_percent": f"{ani:.4f}",
            "aligned_bp": aligned,
            "aligned_fraction": f"{aligned / total_bp:.6f}" if total_bp else "0.000000",
            "query_total_bp": total_bp,
        }
    )

rows.sort(key=lambda r: (r["query"], r["subject"]))
with open(snakemake.output.table, "w", newline="") as out:
    writer = csv.DictWriter(
        out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

with open(snakemake.log[0], "w") as out:
    out.write(f"comparisons {len(rows)}\n")
