"""Cell number from the ko30 marker genes, as ARGs-OAP 3.2.4 count_cells.

Called by cell_count. For each read file (R1, R2): DIAMOND best hit per read,
duplicate read ids dropped (first kept), hits joined to their KEGG orthologue
by ko30_structure.txt; cells = sum over KOs of sum(aligned length / protein
length) / 30. The run's cells are the sum over both files (ARGs-OAP sums the
files of a sample). `marker_reads` counts reads with a hit to a KO protein.
"""

import csv
import sys
from collections import defaultdict

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

COLUMNS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]
log = Log(snakemake.log[0])

with open(snakemake.input.structure) as handle:
    ko_of = dict(line.rstrip("\n").split("\t")[:2] for line in handle if line.strip())
kos = sorted(set(ko_of.values()))

per_file = []
per_ko = defaultdict(lambda: [0, 0.0])
for path in snakemake.input.hits:
    seen, reads, unassigned = set(), 0, 0
    coverage = defaultdict(float)
    with open(path) as handle:
        for line in handle:
            row = dict(zip(COLUMNS, line.rstrip("\n").split("\t")))
            if row["qseqid"] in seen:
                continue
            seen.add(row["qseqid"])
            ko = ko_of.get(row["sseqid"])
            if ko is None:
                unassigned += 1
                continue
            reads += 1
            share = int(row["length"]) / int(row["slen"])
            coverage[ko] += share
            per_ko[ko][0] += 1
            per_ko[ko][1] += share
    cells = sum(coverage.values()) / 30
    per_file.append((reads, cells, unassigned))
    log(f"{path}: {reads} marker reads, {cells:.3f} cells, {unassigned} hits without a KO")

run = snakemake.wildcards.run
with open(snakemake.output.cells, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["run_accession", "marker_reads", "marker_reads_r1", "marker_reads_r2",
                     "cells", "cells_r1", "cells_r2", "kos_detected"])
    writer.writerow([run, per_file[0][0] + per_file[1][0], per_file[0][0], per_file[1][0],
                     f"{per_file[0][1] + per_file[1][1]:.6f}", f"{per_file[0][1]:.6f}",
                     f"{per_file[1][1]:.6f}", sum(1 for ko in kos if per_ko[ko][0])])
with open(snakemake.output.per_ko, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["run_accession", "ko", "reads", "coverage"])
    for ko in kos:
        writer.writerow([run, ko, per_ko[ko][0], f"{per_ko[ko][1]:.6f}"])
