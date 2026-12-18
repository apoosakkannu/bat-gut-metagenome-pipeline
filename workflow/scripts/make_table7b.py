"""Table 7b: the Pantoea ananatis result of bat 13_1, against the P. ananatis reference GCF_000233595.1 (PA13).

Five rows, one per line of evidence:
- `contigs_ani95`: the 13_1 contigs whose ANIb to the reference is at or above the floor, with their read-depth
  range (contig mean depth from the Stage 3c mapping) and their ANIb range in the note. From
  docs/pananatis_contigs.tsv (target `pananatis_contigs`).
- `reads_all`: breadth and mean depth of the reference from the host-free reads, primary alignments at the MAPQ
  floor, the ALL row of docs/pananatis_genome_coverage.tsv (target `pananatis_mapping`). `n` is the primary mapped
  reads of the BAM, any MAPQ.
- `reads_identity`: the same, counting only reads at or above the identity cut-off, the ALL row of
  docs/pananatis_identity_coverage.tsv (target `pananatis_identity_coverage`). `n` is the reads that pass.
- one row per phosphonate cluster: its breadth and mean depth from docs/pananatis_cluster_coverage.tsv, `n` its
  annotated genes.

Nothing is recomputed except the contig count and the two ranges; every other value is copied as written.

usage: make_table7b.py <contigs.tsv> <genome_cov.tsv> <identity_cov.tsv> <cluster_cov.tsv> <run> <min_ani>
                       <clusters,comma,separated> <min_identity> <mapq> <out tsv>
"""
import csv
import sys

CONTIGS, GENOME, IDENTITY, CLUSTERS, RUN, MIN_ANI, CLUSTER_NAMES, MIN_IDENTITY, MAPQ, OUT = sys.argv[1:11]
MIN_ANI = float(MIN_ANI)
MIN_IDENTITY_PCT = round(100 * float(MIN_IDENTITY))
REF = "GCF_000233595.1"
ANI_COL = f"ani_ananatis_{REF}"
COLUMNS = ["row", "evidence", "n", "n_unit", "breadth_pct", "mean_depth", "depth_range", "note"]


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def one(rows, what, **match):
    hit = [r for r in rows if all(r[k] == v for k, v in match.items())]
    if len(hit) != 1:
        sys.exit(f"{what}: expected one row for {match}, found {len(hit)}")
    return hit[0]


def fmt(x, nd):
    return f"{float(x):.{nd}f}"


rows = []

# Contigs at ANIb >= the floor. A blank ANI (no candidate pair) never passes.
contigs = [r for r in rd(CONTIGS) if r["run_accession"] == RUN and r[ANI_COL] and float(r[ANI_COL]) >= MIN_ANI]
if not contigs:
    sys.exit(f"no {RUN} contig at ANIb >= {MIN_ANI:g} to {REF}")
sample = contigs[0]["sample_id"]
depth = [float(r["mean_depth"]) for r in contigs]
ani = [float(r[ANI_COL]) for r in contigs]
af = [float(r[f"aligned_fraction_ananatis_{REF}"]) for r in contigs]
af_text = f"{min(af):.2f}" if min(af) == max(af) else f"{min(af):.2f}-{max(af):.2f}"
length = sum(int(r["length_bp"]) for r in contigs)
rows.append({
    "row": "contigs_ani95",
    "evidence": f"Stage 3c contigs at ANIb >= {MIN_ANI:g}% to {REF}",
    "n": len(contigs), "n_unit": "contigs",
    "breadth_pct": "", "mean_depth": "",
    "depth_range": f"{min(depth):.2f}-{max(depth):.2f}",
    "note": (f"ANIb {min(ani):.2f}-{max(ani):.2f}%, aligned fraction {af_text}; "
             f"{len(contigs)} contigs, {length:,} bp in total ({length / 1e3:.1f} kb); depth = contig mean read "
             f"depth from the Stage 3c mapping"),
})

# Read mapping, all reads (the identity table holds the one configured run only).
i = one(rd(IDENTITY), IDENTITY, sequence="ALL")
genome = rd(GENOME)
g = one(genome, GENOME, run_accession=RUN, sequence="ALL")
if g["accession"] != REF:
    sys.exit(f"{GENOME}: reference {g['accession']} is not {REF}")
rows.append({
    "row": "reads_all",
    "evidence": f"host-free reads mapped to {REF}, all reads (depth from primary alignments at MAPQ >= {MAPQ})",
    "n": g["primary_mapped_reads"], "n_unit": "primary mapped reads",
    "breadth_pct": fmt(g["breadth_pct"], 2), "mean_depth": fmt(g["mean_depth"], 2),
    "depth_range": "",
    "note": (f"n = every primary mapped read, any MAPQ ({int(i['reads_mapq10']):,} at MAPQ >= {MAPQ}); breadth = "
             f"share of the {int(g['length_bp']):,} bp reference at depth >= {g['min_depth']}; bowtie2 end-to-end "
             f"very-sensitive"),
})

# Read mapping, identity-filtered.
if i["length_bp"] != g["length_bp"]:
    sys.exit(f"{IDENTITY}: reference length {i['length_bp']} differs from {g['length_bp']}")
rows.append({
    "row": "reads_identity",
    "evidence": f"the same reads at >= {MIN_IDENTITY_PCT}% identity to {REF} (MAPQ >= {MAPQ})",
    "n": i["reads_identity_pass"], "n_unit": "reads passing",
    "breadth_pct": fmt(i["breadth_pct"], 2), "mean_depth": fmt(i["mean_depth"], 2),
    "depth_range": "",
    "note": (f"{int(i['reads_identity_pass']):,} of {int(i['reads_mapq10']):,} MAPQ >= {MAPQ} reads pass "
             f"({100 * float(i['share_pass_of_mapq10']):.1f}%); identity = 1 - NM / aligned columns"),
})

# Phosphonate clusters.
clusters = rd(CLUSTERS)
for name in CLUSTER_NAMES.split(","):
    c = one(clusters, CLUSTERS, run_accession=RUN, cluster=name)
    if c["status"] != "annotated":
        sys.exit(f"{CLUSTERS}: cluster {name} has status {c['status']}, no coverage to report")
    rows.append({
        "row": name,
        "evidence": f"phosphonate cluster on {c['sequence']}:{int(c['start']):,}-{int(c['end']):,}, all reads",
        "n": c["genes_n"], "n_unit": "genes",
        "breadth_pct": fmt(c["breadth_pct"], 2), "mean_depth": fmt(c["mean_depth"], 2),
        "depth_range": "",
        "note": f"{int(c['length_bp']):,} bp of gene sequence; " + c["note"],
    })

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"{sample} ({RUN}): {len(rows)} rows -> {OUT}")
