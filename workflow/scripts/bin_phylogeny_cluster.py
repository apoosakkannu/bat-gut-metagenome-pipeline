"""Bin phylogeny, step 2: cluster the selected bins at species-level ANI and choose the tips.

skani's sparse all-against-all output is read as an edge list: two bins are joined when their ANI is at least
`cluster_ani` and both aligned fractions reach `cluster_min_af`. Clusters are the connected components of those
edges (single linkage), so a cluster is a set of bins no one of which is separated from the rest at the threshold.

Tips: the most complete bin of every cluster, plus every bin without a GTDB species match, whether or not it was
clustered. A bin GTDB-Tk could not place to a species is kept on its own because the clustering cannot be checked
against a named genome, and collapsing it would hide an unplaced lineage.

usage: bin_phylogeny_cluster.py <selected.tsv> <skani.tsv> <settings json> <out clusters.tsv> <out tips.tsv>
"""
import csv
import json
import os
import sys

sel_path, skani_path, settings_json, out_clusters, out_tips = sys.argv[1:6]
S = json.loads(settings_json)
ANI = float(S["cluster_ani"])
MIN_AF = float(S["cluster_min_af"])


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


selected = rd(sel_path)
by_fasta = {os.path.abspath(r["fasta"]): r["bin_id"] for r in selected}
rows = {r["bin_id"]: r for r in selected}

# --- single linkage over the skani edges ------------------------------------------
parent = {b: b for b in rows}


def find(a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a


def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb:
        parent[rb] = ra


edges = 0
with open(skani_path) as handle:
    for rec in csv.DictReader(handle, delimiter="\t"):
        ref, qry = by_fasta.get(os.path.abspath(rec["Ref_file"])), by_fasta.get(os.path.abspath(rec["Query_file"]))
        if ref is None or qry is None or ref == qry:
            continue
        if float(rec["ANI"]) < ANI:
            continue
        if min(float(rec["Align_fraction_ref"]), float(rec["Align_fraction_query"])) < MIN_AF:
            continue
        union(ref, qry)
        edges += 1

members = {}
for bin_id in rows:
    members.setdefault(find(bin_id), []).append(bin_id)


def rank(bin_id):
    """Most complete first; ties by the larger assembly, then the bin id, so the choice is deterministic."""
    r = rows[bin_id]
    return (-float(r["checkm2_completeness"]), -int(r["size_bp"]), r["bin_id"])


cluster_of, cluster_rows = {}, []
for n, root in enumerate(sorted(members, key=lambda r: (-len(members[r]), r)), start=1):
    bins = sorted(members[root], key=rank)
    cluster = f"c{n:04d}"
    representative = bins[0]
    for bin_id in bins:
        cluster_of[bin_id] = cluster
        cluster_rows.append({
            "cluster": cluster,
            "cluster_size": len(bins),
            "bin_id": bin_id,
            "is_representative": "yes" if bin_id == representative else "no",
            "checkm2_completeness": rows[bin_id]["checkm2_completeness"],
            "size_bp": rows[bin_id]["size_bp"],
            "has_species_match": rows[bin_id]["has_species_match"],
            "gtdb_classification": rows[bin_id]["gtdb_classification"],
        })

tips = []
for row in cluster_rows:
    keep_reason = []
    if row["is_representative"] == "yes":
        keep_reason.append("cluster_representative")
    if row["has_species_match"] == "no":
        keep_reason.append("no_species_match")
    if not keep_reason:
        continue
    src = rows[row["bin_id"]]
    tips.append({**src, "cluster": row["cluster"], "cluster_size": row["cluster_size"],
                 "tip_reason": ";".join(keep_reason)})

write(out_clusters, cluster_rows,
      ["cluster", "cluster_size", "bin_id", "is_representative", "checkm2_completeness", "size_bp",
       "has_species_match", "gtdb_classification"])
write(out_tips, sorted(tips, key=lambda r: r["bin_id"]),
      list(selected[0].keys()) + ["cluster", "cluster_size", "tip_reason"])

multi = sum(1 for c in members.values() if len(c) > 1)
print(f"bins: {len(rows)}; skani edges at ANI >= {ANI:g} and AF >= {MIN_AF:g}: {edges}")
print(f"clusters: {len(members)} ({multi} with more than one bin)")
print(f"bin tips: {len(tips)}")
