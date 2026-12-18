"""Count the test reads per genome from the bowtie2 SAM (primary alignment of
each read; a read's genome is the prefix of its reference sequence name) and
add the mapping time. Called by summarise_host_index_test.
"""

import csv
import glob
import os
import sys
from collections import Counter

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

log = Log(snakemake.log[0])
genomes = snakemake.params.genomes
min_mapq = snakemake.params.min_mapq
primary, confident = Counter(), Counter()
reads = 0
with open(snakemake.input.sam) as handle:
    for line in handle:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 5)
        flag = int(fields[1])
        if flag & 0x900:
            continue
        reads += 1
        if flag & 0x4:
            primary["unmapped"] += 1
            continue
        genome = fields[2].split("__", 1)[0]
        primary[genome] += 1
        if int(fields[4]) >= min_mapq:
            confident[genome] += 1
if reads != snakemake.params.reads:
    sys.exit(f"expected {snakemake.params.reads} reads in the SAM, found {reads}")
unknown = set(primary) - set(genomes) - {"unmapped"}
if unknown:
    sys.exit(f"reference names without a known genome prefix: {sorted(unknown)}")

with open(snakemake.input.seconds) as handle:
    seconds = handle.read().strip()
index_bytes = sum(os.path.getsize(p) for p in snakemake.input.index)

with open(snakemake.output.summary, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["genome", "reads", "share", f"reads_mapq_ge_{min_mapq}",
                     f"share_mapq_ge_{min_mapq}"])
    for genome in genomes + ["unmapped"]:
        writer.writerow([genome, primary[genome], f"{primary[genome] / reads:.5f}",
                         confident[genome] if genome != "unmapped" else "",
                         f"{confident[genome] / reads:.5f}" if genome != "unmapped" else ""])
    writer.writerow(["# total_reads", reads, "", "", ""])
    writer.writerow(["# bowtie2_seconds", seconds, "", "", ""])
    writer.writerow(["# index_bytes", index_bytes, "", "", ""])
log(f"{reads} reads in {seconds} s; " + ", ".join(f"{g} {primary[g]}" for g in genomes + ["unmapped"]))
