"""Join the masked host genomes in config order into one FASTA and write the
masked-region table, a per-genome summary and the sequence list.
Called by combine_host_reference.
"""

import csv
import shutil
import sys
from collections import defaultdict

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

log = Log(snakemake.log[0])
genomes = snakemake.params.genomes
inp, out = snakemake.input, snakemake.output

with open(out.fasta, "wb") as handle:
    for path in inp.fastas:
        with open(path, "rb") as part:
            shutil.copyfileobj(part, handle, 1 << 24)
        log(f"added {path}")


def rows(paths):
    for path in paths:
        with open(path, newline="") as handle:
            yield from csv.DictReader(handle, delimiter="\t")


def write(path, columns, records):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


sequences = list(rows(inp.sequences))
write(out.sequences, list(sequences[0].keys()), sequences)

regions = list(rows(inp.regions))
with open(inp.regions[0], newline="") as handle:
    region_columns = next(csv.reader(handle, delimiter="\t"))
write(out.regions, region_columns, regions)

stats = defaultdict(lambda: defaultdict(int))
for row in sequences:
    stats[row["genome"]]["sequences"] += 1
    stats[row["genome"]]["genome_bp"] += int(row["length_bp"])
for row in regions:
    s = stats[row["genome"]]
    s["regions"] += 1
    s["masked_bp"] += int(row["length_bp"])
    for source in row["sources"].split(";"):
        s[f"regions_{source}"] += 1
summary = []
for genome in genomes:
    s = stats[genome]
    summary.append({
        "genome": genome, "sequences": s["sequences"], "genome_bp": s["genome_bp"],
        "masked_regions": s["regions"], "regions_resfinder": s["regions_resfinder"],
        "regions_markers": s["regions_markers"], "masked_bp": s["masked_bp"],
        "masked_fraction": f"{s['masked_bp'] / s['genome_bp']:.3e}" if s["genome_bp"] else "",
    })
write(out.summary, list(summary[0].keys()), summary)
for row in summary:
    log("\t".join(str(v) for v in row.values()))
