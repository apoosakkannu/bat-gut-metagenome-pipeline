"""Patch 10d: the bins patch 10 leaves out (Additional file 13: Table S13a) removed from patch 3's existing bin tree
and from its tip and cluster tables, without building the tree again (docs/csc/post/p10d_bin_tree_prune.md).

usage: bin_tree_prune.py <excluded dir> <samples sheet> <bin_phylogeny dir> <settings json> <out dir> <tree> [<tree> ...]
       bin_tree_prune.py callouts <pruned annotation.tsv> <figure settings json> <out json> <out dropped.tsv>

  <excluded dir>       patch 10's excluded_bins/ (excluded_bins.tsv, excluded_contigs.tsv.gz, excluded_taxa.tsv)
  <bin_phylogeny dir>  patch 3's bin_phylogeny/ (selected_bins.tsv, clusters.tsv, bin_tips.tsv, tip_sources.tsv)
  <tree>               a rooted Newick tree of that folder (bin_phylogeny.rooted.nwk; the IQ-TREE one when present);
                       each is written as <out dir>/<same file name>

The rules, in this order:
  1. selected_bins.tsv and clusters.tsv lose the rows of the left-out bins. A cluster keeps its id; its size is the
     number of bins it still holds. A cluster whose representative is left out takes as representative its most
     complete remaining bin (ties: larger assembly, then bin id: the rule of bin_phylogeny_cluster.py). A cluster
     with no bin left is gone.
  2. Tips. A left-out bin's tip leaves the tree, except when it was its cluster's representative, the cluster keeps
     a bin and the new representative is not a tip already (a bin without a GTDB species match is always a tip):
     then the tip stays and is renamed to the new representative (`keep_cluster_tip`, on), so the tips are those
     bin_phylogeny_cluster.py would choose from the remaining bins of the same clusters. The tip's position is the left-out bin's (same 95 % ANI cluster), so the tree keeps
     one tip per species cluster, as it was built. With `keep_cluster_tip` off such tips are removed too.
  3. A GTDB reference tip whose lineage (`reference_rank`) no longer has a bin tip leaves the tree
     (`drop_orphan_references`, on): bin_phylogeny_msa.py adds a reference only for a lineage that has bin tips.
     The outgroup is never touched.
  4. The trees: the removed tips are pruned (Bio.Phylo prune: a node left with one child is merged into it, the two
     branch lengths added; the support values of the remaining nodes are kept as they are), the renamed tips
     renamed, then the tree is ladderised as bin_phylogeny_root.py does. No inference is run: the topology and
     branch lengths of the remaining tips are those of the original tree.

Outputs in <out dir>: selected_bins.tsv, clusters.tsv, bin_tips.tsv, tip_sources.tsv (same columns as patch 3's),
the trees, tip_changes.tsv (one row per tip removed or renamed, and per left-out bin that was not in the tree) and
tip_counts.tsv (before / after per tip kind, per tree, bins and clusters).
"""
import csv
import json
import os
import sys

from Bio import Phylo

csv.field_size_limit(1 << 30)


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def header(path):
    with open(path, newline="") as h:
        for line in h:
            if not line.startswith("#"):
                return line.rstrip("\r\n").split("\t")
    return []


def line_end(path):
    """The source table's line ending (the first manuscript's scripts write csv's default CRLF), so a table with
    nothing removed is byte-identical to its source."""
    with open(path, "rb") as h:
        return "\r\n" if h.readline().endswith(b"\r\n") else "\n"


def write(path, cols, rows, like=None):
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols, delimiter="\t", extrasaction="ignore",
                           lineterminator=line_end(like) if like else "\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def taxon(classification, rank):
    prefix = rank[0] + "__"
    for field in classification.split(";"):
        if field.startswith(prefix):
            return field
    return ""


def rank(row):
    """bin_phylogeny_cluster.py's representative order: most complete, then the larger assembly, then the bin id."""
    return (-float(row["checkm2_completeness"]), -int(row["size_bp"]), row["bin_id"])


def sheet_names(path):
    """Every name an animal goes by in the samples sheet (its sample and its SRA runs) -> the sheet sample."""
    names = {}
    for r in rd(path):
        for key in [r["sample"]] + [x for x in r.get("runs", "").replace(",", ";").split(";") if x.strip()]:
            names[key.strip()] = r["sample"]
    return names


def main(xdir, sheet, bph, settings, out, trees):
    S = json.loads(settings)
    keep_cluster_tip = bool(S.get("keep_cluster_tip", True))
    drop_orphans = bool(S.get("drop_orphan_references", True))
    ref_rank = S["reference_rank"]
    names = sheet_names(sheet)

    excluded = rd(f"{xdir}/excluded_bins.tsv")
    left = {(r["sample"], r["bin"]): r for r in excluded}
    selected = rd(f"{bph}/selected_bins.tsv")
    clusters = rd(f"{bph}/clusters.tsv")
    tips = rd(f"{bph}/bin_tips.tsv")
    sources = rd(f"{bph}/tip_sources.tsv")
    by_id = {r["bin_id"]: r for r in selected}

    def is_left(bin_id):
        r = by_id.get(bin_id)
        if r is None:
            return False
        sample = names.get(r["run_accession"]) or names.get(r["sample_id"]) or r["run_accession"]
        return (sample, r["bin"]) in left

    left_ids = {b for b in by_id if is_left(b)}
    changes = []

    # 1. selected bins and clusters
    selected_after = [r for r in selected if r["bin_id"] not in left_ids]
    members = {}
    for r in clusters:
        members.setdefault(r["cluster"], []).append(r)
    clusters_after, new_rep, cluster_size = [], {}, {}
    for c, rows in members.items():
        kept = [r for r in rows if r["bin_id"] not in left_ids]
        cluster_size[c] = len(kept)
        if not kept:
            continue
        rep = min((by_id[r["bin_id"]] for r in kept), key=rank)["bin_id"]
        new_rep[c] = rep
        for r in kept:
            clusters_after.append({**r, "cluster_size": len(kept), "is_representative": "yes" if r["bin_id"] == rep else "no"})

    # single-linkage check: would a cluster split without its left-out bins? Patch 3's skani table with its settings;
    # bins are matched by the last three parts of the FASTA path (runs/<run>/refined_bins/<bin>.fa), and the check
    # first rebuilds the clusters of clusters.tsv from all selected bins, so a table that does not match is reported.
    splits = "not checked: no skani table"

    def tail(path):
        return "/".join(os.path.abspath(path).split("/")[-3:])

    def components(rows, edges):
        parent = {r["bin_id"]: r["bin_id"] for r in rows}

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a
        for a, b in edges:
            if a in parent and b in parent:
                parent[find(b)] = find(a)
        return find

    if S.get("skani") and os.path.exists(S["skani"]):
        by_fasta = {tail(r["fasta"]): r["bin_id"] for r in selected}
        edges = []
        for e in rd(S["skani"]):
            a, b = by_fasta.get(tail(e["Ref_file"])), by_fasta.get(tail(e["Query_file"]))
            if a is None or b is None or a == b or float(e["ANI"]) < float(S["cluster_ani"]):
                continue
            if min(float(e["Align_fraction_ref"]), float(e["Align_fraction_query"])) < float(S["cluster_min_af"]):
                continue
            edges.append((a, b))
        find0 = components(selected, edges)
        rebuilt = {}
        for r in clusters:
            rebuilt.setdefault(r["cluster"], set()).add(find0(r["bin_id"]))
        if any(len(v) != 1 for v in rebuilt.values()) or len({next(iter(v)) for v in rebuilt.values()}) != len(rebuilt):
            splits = "not checked: the skani table does not rebuild clusters.tsv"
        else:
            find = components(selected_after, edges)
            comps = {}
            for r in clusters_after:
                comps.setdefault(r["cluster"], set()).add(find(r["bin_id"]))
            split = sorted(c for c, roots in comps.items() if len(roots) > 1)
            splits = len(split)
            for c in split:
                changes.append({"tip": new_rep[c], "tip_kind": "cluster", "action": "would_split", "new_tip": "",
                                "cluster": c, "cluster_size_before": len(members[c]),
                                "cluster_size_after": cluster_size[c],
                                "reason": f"without its left-out bins the cluster falls into {len(comps[c])} "
                                          "single-linkage parts at the tree's ANI / AF; kept as one cluster with one "
                                          "tip (another tip cannot be placed without inference)"})

    # 2. bin tips
    tip_ids = {r["bin_id"] for r in tips}
    remove, rename = set(), {}
    for t in tips:
        b, c = t["bin_id"], t["cluster"]
        if b not in left_ids:
            continue
        was_rep = "cluster_representative" in t["tip_reason"].split(";")
        if was_rep and c in new_rep and keep_cluster_tip and new_rep[c] not in tip_ids:
            rename[b] = new_rep[c]
            changes.append({"tip": b, "tip_kind": "bin", "action": "renamed", "new_tip": new_rep[c], "cluster": c,
                            "cluster_size_before": t["cluster_size"], "cluster_size_after": cluster_size[c],
                            "reason": "left-out representative; its cluster keeps bins, the most complete one names the tip"})
        else:
            remove.add(b)
            why = ("left out; its cluster has no bin left" if c not in new_rep else
                   "left out; a tip as a bin without a species match, not as its cluster's representative"
                   if not was_rep else
                   "left out; its cluster's new representative is a tip already" if new_rep[c] in tip_ids else
                   "left out (keep_cluster_tip off)")
            changes.append({"tip": b, "tip_kind": "bin", "action": "removed", "new_tip": "", "cluster": c,
                            "cluster_size_before": t["cluster_size"], "cluster_size_after": cluster_size.get(c, 0),
                            "reason": why})
    for b in sorted(left_ids - tip_ids):
        c = next((r["cluster"] for r in clusters if r["bin_id"] == b), "")
        changes.append({"tip": b, "tip_kind": "bin", "action": "not_a_tip", "new_tip": "", "cluster": c,
                        "cluster_size_before": next((r["cluster_size"] for r in clusters if r["bin_id"] == b), ""),
                        "cluster_size_after": cluster_size.get(c, 0),
                        "reason": "left out; in the tree's bin selection but represented by another bin of its cluster"})
    sel_ids = set(by_id)
    for r in excluded:
        ids = [b for b in sel_ids if b in left_ids and by_id[b]["bin"] == r["bin"]
               and (names.get(by_id[b]["run_accession"]) or by_id[b]["run_accession"]) == r["sample"]]
        if not ids:
            changes.append({"tip": r.get("bin_id", "") or f"{r['sample']}__{r['bin']}", "tip_kind": "bin",
                            "action": "not_in_tree", "new_tip": "", "cluster": "", "cluster_size_before": "",
                            "cluster_size_after": "", "reason": "left out; not among the tree's selected bins "
                            "(bin_phylogeny/excluded_bins.tsv: completeness floor, domain or quality)"})

    tips_after = []
    for t in tips:
        b = t["bin_id"]
        if b in remove:
            continue
        if b in rename:
            nb = rename[b]
            row = {**by_id[nb], "cluster": t["cluster"], "cluster_size": cluster_size[t["cluster"]]}
        else:
            row = {**t, "cluster_size": cluster_size[t["cluster"]]}
        reasons = []
        if new_rep.get(row["cluster"]) == row["bin_id"]:
            reasons.append("cluster_representative")
        if row["has_species_match"] == "no":
            reasons.append("no_species_match")
        row["tip_reason"] = ";".join(reasons)
        tips_after.append(row)
    tips_after.sort(key=lambda r: r["bin_id"])

    # 3. reference tips
    lineages = {taxon(r["gtdb_classification"], ref_rank) for r in tips_after}
    src_after = []
    for s in sources:
        t = s["tip"]
        if s["tip_kind"] == "bin":
            if t in remove:
                continue
            if t in rename:
                nb = by_id[rename[t]]
                s = {**s, "tip": nb["bin_id"], "gtdb_classification": nb["gtdb_classification"],
                     "gtdb_phylum": nb.get("gtdb_phylum", s["gtdb_phylum"])}
        elif s["tip_kind"] == "reference" and drop_orphans and s["lineage"] not in lineages:
            remove.add(t)
            changes.append({"tip": t, "tip_kind": "reference", "action": "removed", "new_tip": "", "cluster": "",
                            "cluster_size_before": "", "cluster_size_after": "",
                            "reason": f"GTDB reference of {s['lineage']}, which has no bin tip left"})
            continue
        src_after.append(s)

    # 4. trees
    os.makedirs(out, exist_ok=True)
    counts = []

    def kinds(rows):
        k = {"bin": 0, "reference": 0, "outgroup": 0}
        for r in rows:
            k[r["tip_kind"]] = k.get(r["tip_kind"], 0) + 1
        return k

    kb, ka = kinds(sources), kinds(src_after)
    for kind in ("bin", "reference", "outgroup"):
        counts.append({"item": f"{kind} tips", "source": "tip_sources.tsv", "before": kb.get(kind, 0),
                       "after": ka.get(kind, 0)})
    counts.append({"item": "all tips", "source": "tip_sources.tsv", "before": len(sources), "after": len(src_after)})
    counts.append({"item": "bins selected for the tree", "source": "selected_bins.tsv", "before": len(selected),
                   "after": len(selected_after)})
    counts.append({"item": "species clusters", "source": "clusters.tsv", "before": len(members),
                   "after": len(new_rep)})
    counts.append({"item": "clusters that would split without their left-out bins (skani, 95 % ANI)",
                   "source": "work/skani.tsv", "before": "", "after": splits})
    counts.append({"item": "left-out bins (S13a)", "source": "excluded_bins.tsv", "before": len(excluded), "after": ""})
    counts.append({"item": "left-out bins among the selected bins", "source": "selected_bins.tsv",
                   "before": len(left_ids), "after": 0})
    counts.append({"item": "tips renamed to a kept bin of their cluster", "source": "tip_changes.tsv", "before": "",
                   "after": len(rename)})
    want = {s["tip"] for s in src_after}
    for path in trees:
        tree = Phylo.read(path, "newick")
        before = {t.name for t in tree.get_terminals()}
        if before != {s["tip"] for s in sources}:
            sys.exit(f"{path}: its tips are not those of {bph}/tip_sources.tsv")
        for t in sorted(remove & before):
            tree.prune(t)
        for t in tree.get_terminals():
            if t.name in rename:
                t.name = rename[t.name]
        tree.ladderize(reverse=True)
        after = {t.name for t in tree.get_terminals()}
        if after != want:
            sys.exit(f"{path}: pruned tips differ from the pruned tip table: {sorted(after ^ want)[:10]}")
        name = os.path.basename(path)
        Phylo.write(tree, f"{out}/{name}", "newick", format_branch_length="%1.8f")
        counts.append({"item": "tree tips", "source": name, "before": len(before), "after": len(after)})

    write(f"{out}/selected_bins.tsv", header(f"{bph}/selected_bins.tsv"), selected_after, f"{bph}/selected_bins.tsv")
    write(f"{out}/clusters.tsv", header(f"{bph}/clusters.tsv"), clusters_after, f"{bph}/clusters.tsv")
    write(f"{out}/bin_tips.tsv", header(f"{bph}/bin_tips.tsv"), tips_after, f"{bph}/bin_tips.tsv")
    write(f"{out}/tip_sources.tsv", header(f"{bph}/tip_sources.tsv"), src_after, f"{bph}/tip_sources.tsv")
    write(f"{out}/tip_changes.tsv", ["tip", "tip_kind", "action", "new_tip", "cluster", "cluster_size_before",
                                     "cluster_size_after", "reason"], changes)
    write(f"{out}/tip_counts.tsv", ["item", "source", "before", "after"], counts)
    for c in counts:
        print(f"{c['item']} ({c['source']}): {c['before']} -> {c['after']}")


def callouts(annotation, settings, out_json, out_tsv):
    """The figure settings with only the call-outs that still match a bin tip of the pruned annotation, matched as
    bin_phylogeny_collapse.py matches them (it stops on a call-out with no tip), and without the first manuscript's
    hand layout by rim number. The dropped call-outs are listed."""
    S = json.loads(settings)
    rows = [r for r in rd(annotation) if r["tip_kind"] == "bin"]
    kept, dropped = [], []
    for n, spec in enumerate(S["circular"].get("callouts", []), start=1):
        hit = [r for r in rows
               if (not spec.get("species") or r["gtdb_species"].endswith(spec["species"]))
               and (not spec.get("genus") or r["gtdb_genus"] == spec["genus"])
               and (not spec.get("tip") or r["tip"] == spec["tip"])]
        (kept if hit else dropped).append(spec)
        if not hit:
            print(f"call-out {n} ({spec.get('label')}) has no bin tip in the pruned tree: dropped")
    S["circular"]["callouts"] = kept
    # Hand layout of the first manuscript's figure, by rim number (rim_range_labels: crowded runs labelled as one
    # range; callout_offset: call-outs moved off the rim). The numbers move when a call-out or a genus clade goes,
    # and the R script stops on a range that no longer fits, so the pruned figure starts without them.
    for key in ("rim_range_labels", "callout_offset"):
        if key in S["circular"]:
            print(f"{key} emptied (was {S['circular'][key]})")
            S["circular"][key] = []
    with open(out_json, "w") as h:
        json.dump(S, h, separators=(",", ":"))
    write(out_tsv, ["label", "species", "genus", "tip", "note"], dropped)


if __name__ == "__main__":
    if len(sys.argv) == 6 and sys.argv[1] == "callouts":
        callouts(*sys.argv[2:6])
    elif len(sys.argv) < 7:
        sys.exit(__doc__)
    else:
        main(*sys.argv[1:6], sys.argv[6:])
