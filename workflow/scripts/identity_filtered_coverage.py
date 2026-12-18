#!/usr/bin/env python3
"""Breadth and mean depth of a BAM using only reads at or above an identity cut-off.

Usage:  python3 identity_filtered_coverage.py mapped.bam 0.97 > identity_coverage.tsv

Identity of a read = 1 - NM / (M + I + D), where NM is the edit distance stored by
the aligner and M, I, D are the aligned, inserted and deleted bases of the CIGAR
(soft-clipped bases are not counted). Only primary alignments are used. Depth is
computed from reads with MAPQ >= 10, as in the unfiltered table.
"""
import sys
import numpy as np
import pysam

bam_path = sys.argv[1]
min_id = float(sys.argv[2]) if len(sys.argv) > 2 else 0.97
MAPQ = 10

bam = pysam.AlignmentFile(bam_path)
length = dict(zip(bam.references, bam.lengths))
diff = {r: np.zeros(n + 1, dtype=np.int64) for r, n in length.items()}
n_primary = dict.fromkeys(length, 0)
n_mapq = dict.fromkeys(length, 0)
n_pass = dict.fromkeys(length, 0)

for rd in bam.fetch(until_eof=True):
    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary:
        continue
    ref = rd.reference_name
    n_primary[ref] += 1
    if rd.mapping_quality < MAPQ:
        continue
    n_mapq[ref] += 1
    span = sum(n for op, n in rd.cigartuples if op in (0, 1, 2, 7, 8))
    if span == 0 or 1.0 - rd.get_tag("NM") / span < min_id:
        continue
    n_pass[ref] += 1
    for start, end in rd.get_blocks():
        diff[ref][start] += 1
        diff[ref][end] -= 1

cols = ["sequence", "length_bp", "primary_mapped_reads", "reads_mapq10",
        "reads_identity_pass", "share_pass_of_mapq10", "breadth_pct", "mean_depth"]
print("\t".join(cols))
tot = dict(length=0, p=0, q=0, k=0, covered=0, depth=0)
for ref, n in length.items():
    depth = np.cumsum(diff[ref][:n])
    covered = int((depth > 0).sum())
    mean = float(depth.sum()) / n
    share = n_pass[ref] / n_mapq[ref] if n_mapq[ref] else 0.0
    print("\t".join(str(x) for x in [ref, n, n_primary[ref], n_mapq[ref], n_pass[ref],
                                      f"{share:.4f}", f"{100 * covered / n:.2f}", f"{mean:.2f}"]))
    tot["length"] += n; tot["p"] += n_primary[ref]; tot["q"] += n_mapq[ref]
    tot["k"] += n_pass[ref]; tot["covered"] += covered; tot["depth"] += float(depth.sum())
share = tot["k"] / tot["q"] if tot["q"] else 0.0
print("\t".join(str(x) for x in ["ALL", tot["length"], tot["p"], tot["q"], tot["k"],
                                  f"{share:.4f}", f"{100 * tot['covered'] / tot['length']:.2f}",
                                  f"{tot['depth'] / tot['length']:.2f}"]))
