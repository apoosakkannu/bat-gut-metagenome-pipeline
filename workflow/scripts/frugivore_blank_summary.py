"""Read counts of one blank extraction control mapped against the bin.

`reads_mapped` is the samtools flagstat mapped count (individual reads, not
pairs). `reads_mapped_mapq_ge10` applies a mapping-quality filter, since a
handful of reads from a blank will align to any 3.8 Mb reference by chance or
through low-complexity sequence.
"""

import re

log_text = open(snakemake.input.bowtie2_log).read()
pairs = int(re.search(r"^(\d+) reads; of these", log_text, re.M).group(1))
rate = re.search(r"([\d.]+)% overall alignment rate", log_text).group(1)

flagstat = open(snakemake.input.flagstat).read()
mapped = int(re.search(r"^(\d+) \+ \d+ mapped", flagstat, re.M).group(1))

mapq10 = int(open(snakemake.input.mapq10).read().strip())

contigs = []
for line in open(snakemake.input.idxstats).read().splitlines():
    f = line.split("\t")
    if len(f) >= 3 and f[0] != "*" and int(f[2]) > 0:
        contigs.append((f[0], int(f[2])))

with open(snakemake.output.summary, "w") as out:
    out.write(
        "read_pairs_screened\treads_mapped\treads_mapped_mapq_ge10\t"
        "overall_alignment_rate_pct\tbin_contigs_with_reads\t"
        "bin_contigs_with_reads_list\n"
    )
    out.write(
        "\t".join(
            [
                str(pairs),
                str(mapped),
                str(mapq10),
                rate,
                str(len(contigs)),
                ";".join(f"{c}:{n}" for c, n in sorted(contigs)),
            ]
        )
        + "\n"
    )
