"""Patch 18: Figure 1 (the circular bin tree) and Additional file 2: Tables S2b and S2c (docs/csc/post/p18_figure1.md).

  annotation <annotation.tsv> <settings json> <out.tsv>
      the pruned tree's annotation with the diets merged (`diet_merge`: fruit and nectar -> plant) in host_group
  callouts <circular_settings.json> <settings json> <out.json>
      the circular settings of patch 10d with only the call-outs named in `callouts` (in that order), the diet colours
      (`hosts`) and every call-out drawn off the rim with a leader line; stops when a named call-out is not there
  recount <clades.tsv> <callouts.tsv> <bin_tips.tsv> <clusters.tsv> <selected_bins.tsv> <circular.json> <settings json>
          <out clades.tsv> <out callouts.tsv> <out circular.json> <out threshold.tsv>
      n_bins of every clade and call-out = the selected bins the clade stands for: every bin tip counts itself, and
      every selected bin that is not a tip counts at its 95 % ANI cluster's representative tip. The clade totals
      must equal the selected bins (stops otherwise). The rim threshold N is the smallest bin count at which at most
      `label_genera.max` genus clades are named; threshold.tsv lists the named genus clades for every N.

The first manuscript's bin_phylogeny_collapse.py summed `cluster_size` over a clade's bin tips. A cluster with
several tips (a tip per bin without a GTDB species match) was then counted once per tip, so the counts added up to
more bins than the tree holds; `recount` replaces those counts and leaves every other column as it was.
"""
import csv
import json
import sys
from collections import Counter, defaultdict


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(path, rows, fields):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def annotation(src, settings, out):
    s = json.loads(settings)
    merge = s["diet_merge"]
    rows = rd(src)
    fields = list(rows[0].keys())
    if "host_group" not in fields:
        raise SystemExit(f"{src}: no host_group column")
    for r in rows:
        r["host_group"] = merge.get(r["host_group"], r["host_group"])
    known = {h["host"] for h in s["hosts"]}
    left = sorted({r["host_group"] for r in rows if r["tip_kind"] == "bin"} - known)
    if left:
        raise SystemExit(f"diets without a colour in the patch 18 settings: {', '.join(left)}")
    write(out, rows, fields)
    print(Counter(r["host_group"] for r in rows if r["tip_kind"] == "bin"))


def callouts(src, settings, out):
    s = json.loads(settings)
    with open(src) as h:
        full = json.load(h)
    c = full["circular"]
    have = {(co.get("species") or co.get("genus")): co for co in c["callouts"]}
    keep = []
    for want in s["callouts"]:
        if want not in have:
            raise SystemExit(f"call-out {want} is not among patch 10d's call-outs ({', '.join(have)})")
        keep.append(have[want])
    c["callouts"] = keep
    c["callout_offset"] = list(range(1, len(keep) + 1))   # all off the rim, with leader lines
    c["rim_range_labels"] = []
    c["hosts"] = s["hosts"]
    for k, v in s.get("circular", {}).items():
        c[k] = v
    with open(out, "w") as h:
        json.dump(full, h, indent=1)
        h.write("\n")


def recount(clades_f, callouts_f, tips_f, clusters_f, selected_f, circ_f, settings, out_clades, out_callouts,
            out_circ, out_threshold):
    s = json.loads(settings)
    clades, cos = rd(clades_f), rd(callouts_f)
    tips, clusters, selected = rd(tips_f), rd(clusters_f), rd(selected_f)
    sel = {r["bin_id"] for r in selected}
    tip_ids = {r["bin_id"] for r in tips}
    if tip_ids - sel:
        raise SystemExit(f"bin tips that are not selected bins: {sorted(tip_ids - sel)[:5]}")
    cluster_of = {r["bin_id"]: r["cluster"] for r in clusters}
    if set(cluster_of) != sel:
        raise SystemExit("clusters.tsv and selected_bins.tsv do not hold the same bins")
    rep = {r["cluster"]: r["bin_id"] for r in clusters if r["is_representative"] == "yes"}
    # Each selected bin is counted once, at one tip: itself, or its cluster's representative tip (else the
    # cluster's first tip by name, which bin_tree_prune.py's renaming can leave when the representative left).
    tips_of = defaultdict(list)
    for t in sorted(tip_ids):
        tips_of[cluster_of[t]].append(t)
    weight = Counter()
    for b in sel:
        if b in tip_ids:
            weight[b] += 1
            continue
        cl = cluster_of[b]
        if not tips_of[cl]:
            raise SystemExit(f"cluster {cl} of {b} has no tip in the tree")
        weight[rep[cl] if rep.get(cl) in tip_ids else tips_of[cl][0]] += 1
    if sum(weight.values()) != len(sel):
        raise SystemExit("internal: weights do not add up to the selected bins")
    seen = Counter()
    for r in clades:
        members = [m for m in r["members"].split(";") if m]
        seen.update(m for m in members if m in tip_ids)
        r["n_bins_cluster_sum"] = r["n_bins"]
        r["n_bins"] = str(sum(weight[m] for m in members))
    if set(seen) != tip_ids or max(seen.values()) != 1:
        raise SystemExit("bin tips are not each in exactly one clade of the collapsed tree")
    total = sum(int(r["n_bins"]) for r in clades)
    if total != len(sel):
        raise SystemExit(f"clade n_bins add up to {total}, not to the {len(sel)} selected bins")
    for r in cos:
        bt = [b for b in r["bin_tips"].split(";") if b]
        r["n_bins_cluster_sum"] = r["n_bins"]
        r["n_bins"] = str(sum(weight[b] for b in bt))
    # Rim threshold: the smallest N at which at most label_genera.max genus clades have >= N bins.
    genus = sorted((int(r["n_bins"]) for r in clades if r["clade_level"] == "genus"), reverse=True)
    lo, hi = s["label_genera"]["min"], s["label_genera"]["max"]
    rows, chosen = [], None
    for n in range(1, (genus[0] if genus else 1) + 1):
        k = sum(1 for g in genus if g >= n)
        rows.append({"min_bins": n, "genus_clades_named": k})
        if chosen is None and k <= hi:
            chosen = n
    if s.get("label_min_bins"):
        chosen = int(s["label_min_bins"])
    for r in rows:
        r["chosen"] = "yes" if r["min_bins"] == chosen else ""
    write(out_threshold, rows, ["min_bins", "genus_clades_named", "chosen"])
    named = sum(1 for g in genus if g >= chosen)
    with open(circ_f) as h:
        full = json.load(h)
    full["circular"]["label_min_bins"] = chosen
    with open(out_circ, "w") as h:
        json.dump(full, h, indent=1)
        h.write("\n")
    fields = list(clades[0].keys())
    write(out_clades, clades, fields)
    # S2c keeps its columns; the cluster-size sums stay in the log only.
    write(out_callouts, cos, ["number", "tip", "label", "note", "bin_tips", "n_bins"])
    for r in cos:
        print(f"call-out {r['number']} {r['label']}: n_bins {r['n_bins']} (cluster-size sum {r['n_bins_cluster_sum']})")
    print(f"selected bins {len(sel)}; bin tips {len(tip_ids)}; clusters {len(set(cluster_of.values()))}; "
          f"clade n_bins total {total} (cluster-size sum was "
          f"{sum(int(r['n_bins_cluster_sum']) for r in clades)})")
    print(f"rim threshold N = {chosen}: {named} genus clades named (asked {lo}-{hi})"
          + ("" if lo <= named <= hi else "  <- outside the asked range"))


if __name__ == "__main__":
    cmd, a = sys.argv[1], sys.argv[2:]
    {"annotation": annotation, "callouts": callouts, "recount": recount}[cmd](*a)
