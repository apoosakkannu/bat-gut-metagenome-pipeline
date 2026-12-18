"""Turn the ResFinder (minimap2) and marker (miniprot) alignments of one host
into merged regions to hard-mask. Called by host_mask_regions.

A hit is kept when identity >= min_identity and the aligned genome span >=
min_aligned_bp (cut-offs per source in config host_reference.masking).
Identity is PAF column 10 / column 11 for both tools: matching bases over
alignment block length for minimap2, and the same ratio over the translated
alignment for miniprot (amino acid identity). Overlapping or touching hits
are merged; coordinates are 0-based, end-exclusive, as in BED.
"""

import csv
import sys
from collections import defaultdict

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402

REGION_COLUMNS = ["genome", "sequence", "start", "end", "length_bp", "sources", "hits",
                  "best_identity", "queries", "n_queries"]


def read_hits(path, source, min_identity, min_aligned_bp):
    hits, total = [], 0
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            total += 1
            matches, block = int(fields[9]), int(fields[10])
            identity = matches / block if block else 0.0
            if identity > 1.0:
                sys.exit(f"{path}: identity above 1 ({line[:200]!r}); PAF columns misread")
            start, end = int(fields[7]), int(fields[8])
            if identity >= min_identity and end - start >= min_aligned_bp:
                hits.append((fields[5], start, end, source, fields[0], identity))
    return hits, total


def merge(hits):
    by_sequence = defaultdict(list)
    for hit in hits:
        by_sequence[hit[0]].append(hit)
    regions = []
    for sequence in sorted(by_sequence):
        current = None
        for hit in sorted(by_sequence[sequence], key=lambda h: (h[1], h[2])):
            if current and hit[1] <= current["end"]:
                current["end"] = max(current["end"], hit[2])
                current["hits"].append(hit)
            else:
                current = {"sequence": sequence, "start": hit[1], "end": hit[2], "hits": [hit]}
                regions.append(current)
    return regions


def main():
    genome = snakemake.wildcards.genome
    log = Log(snakemake.log[0])
    cutoffs = snakemake.params.cutoffs
    hits = []
    for source, path in (("resfinder", snakemake.input.resfinder),
                         ("markers", snakemake.input.markers)):
        kept, total = read_hits(path, source, cutoffs[source]["min_identity"],
                                cutoffs[source]["min_aligned_bp"])
        log(f"{genome} {source}: {total} alignments, {len(kept)} pass "
            f"identity >= {cutoffs[source]['min_identity']} and "
            f">= {cutoffs[source]['min_aligned_bp']} bp")
        hits += kept

    regions = merge(hits)
    with open(snakemake.output.bed, "w") as bed, \
            open(snakemake.output.regions, "w", newline="") as tsv:
        writer = csv.writer(tsv, delimiter="\t", lineterminator="\n")
        writer.writerow(REGION_COLUMNS)
        for region in regions:
            bed.write(f"{region['sequence']}\t{region['start']}\t{region['end']}\n")
            ranked = sorted(region["hits"], key=lambda h: -h[5])
            queries = list(dict.fromkeys(h[4] for h in ranked))
            writer.writerow([
                genome, region["sequence"], region["start"], region["end"],
                region["end"] - region["start"],
                ";".join(sorted({h[3] for h in region["hits"]})),
                len(region["hits"]), f"{ranked[0][5]:.4f}",
                ";".join(queries[:5]), len(queries),
            ])
    log(f"{genome}: {len(regions)} regions, "
        f"{sum(r['end'] - r['start'] for r in regions)} bp to mask")


if __name__ == "__main__":
    main()
