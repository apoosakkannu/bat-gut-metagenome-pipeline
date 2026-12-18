"""The Stage 3m bins this stage is allowed to use.

Two filters, both from config: the CheckM2 quality class must be one of
`frugivore_bins.bin_qualities` (high or medium - a low-quality bin never
reaches a table) and the Kraken2 majority genus must be one of
`frugivore_bins.genera`. The excluded genus matches are written to the log, so
the gap between "genus matches" and "used" is visible.
"""

import csv

qualities = set(snakemake.params.qualities)
genera = set(snakemake.params.genera)

with open(snakemake.input.bins, newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    fieldnames = reader.fieldnames
    rows = list(reader)

genus_match = [r for r in rows if r["kraken2_majority_genus"] in genera]
kept = [r for r in genus_match if r["quality"] in qualities]
kept.sort(key=lambda r: (r["run_accession"], int(r["bin"].split(".")[1])))

with open(snakemake.output.table, "w", newline="") as out:
    writer = csv.DictWriter(
        out, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(kept)

with open(snakemake.log[0], "w") as out:
    out.write(f"bins in table: {len(rows)}\n")
    out.write(f"genus matches: {len(genus_match)}\n")
    out.write(f"kept (quality in {sorted(qualities)}): {len(kept)}\n")
    for r in genus_match:
        if r["quality"] not in qualities:
            out.write(
                f"excluded {r['run_accession']} {r['bin']} "
                f"{r['kraken2_majority_genus']} quality={r['quality']}\n"
            )
