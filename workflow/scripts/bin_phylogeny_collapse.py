"""Bin phylogeny v2: collapse the rooted tree to one tip per genus and write what the circular figure draws.

456 tips do not fit in 180 x 180 mm, so the figure is drawn on a collapsed tree. A genus is collapsed to one tip
only when its clade is **pure**: the common ancestor of every tip of that genus holds no tip of another genus. A
genus whose clade is interrupted by another genus is not collapsed at genus level; the script falls back to the
family, and collapses there if the family clade is pure. Anything still mixed is left as individual tips rather
than drawn as a clade it is not, and `clade_level` on every row says which of the three happened.

The collapsed rows carry aggregates, not single-bin values: `n_bins` is how many Stage 3m bins the clade stands
for (the 95 % ANI cluster sizes summed), and each specialist / flag column is the **share of the clade's bin tips**
carrying it, so a ring cell is a proportion, never a yes/no that a 40-bin clade would always win.

usage: bin_phylogeny_collapse.py <rooted.nwk> <annotation.tsv> <settings json>
                                 <out collapsed.nwk> <out clades.tsv> <out rings.tsv> <out callouts.tsv>
"""
import csv
import json
import os
import sys
from collections import Counter

from Bio import Phylo

tree_path, ann_path, settings_json, out_nwk, out_clades, out_rings, out_callouts = sys.argv[1:8]
S = json.loads(settings_json)
C = S["circular"]
RANK_ORDER = C["clade_ranks"]
DEEP_MIN_TIPS = int(C["support_min_tips"])
SUPPORT_MIN = float(C["support_min"])

SPECIALISTS = ["plant_polymer", "chitinase", "mucin"]
FLAGS = ["acquired_resistance", "lens_human", "lens_animal", "lens_plant", "plant_associated"]


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


rows = {r["tip"]: r for r in rd(ann_path)}
tree = Phylo.read(tree_path, "newick")
tips = [t.name for t in tree.get_terminals()]
if set(tips) != set(rows):
    sys.exit("the tree tips and the annotation table disagree")


def key_at(tip, rank):
    return rows[tip].get(f"gtdb_{rank}", "").strip()


def key_of(tip):
    """The finest rank that is actually named for this tip."""
    for rank in RANK_ORDER:
        value = key_at(tip, rank)
        if value and value != rank[0] + "__":
            return rank, value
    return RANK_ORDER[-1], key_at(tip, RANK_ORDER[-1]) or "unclassified"


tip_key = {t: key_of(t) for t in tips}

# --- which clades can be collapsed, finest pure rank first -------------------------
def pure_clade(rank, value):
    members = [t for t in tips if key_at(t, rank) == value]
    if not members:
        return None, []
    node = tree.common_ancestor(*members) if len(members) > 1 else tree.find_any(name=members[0])
    under = {t.name for t in node.get_terminals()}
    return (node, members) if under == set(members) else (None, members)


collapse = []          # (node, rank, value, members)
claimed = set()
candidates = []
for rank in RANK_ORDER:
    for value in sorted({key_at(t, rank) for t in tips if key_at(t, rank)}):
        candidates.append((rank, value))

for rank, value in candidates:
    node, members = pure_clade(rank, value)
    if node is None or not members:
        continue
    if claimed & set(members):
        continue
    if len(members) == 1 and rank != RANK_ORDER[0]:
        continue
    collapse.append((node, rank, value, members))
    claimed |= set(members)

lonely = [t for t in tips if t not in claimed]

# --- aggregate each collapsed clade -------------------------------------------------
def share(members, predicate):
    bins = [m for m in members if rows[m]["tip_kind"] == "bin"]
    if not bins:
        return ""
    return round(sum(1 for m in bins if predicate(rows[m])) / len(bins), 4)


def aggregate(name, rank, value, members, node, collapsed_clade):
    bins = [m for m in members if rows[m]["tip_kind"] == "bin"]
    hosts = Counter(rows[m]["host_group"] for m in bins if rows[m]["host_group"])
    phyla = Counter(rows[m]["gtdb_phylum"] for m in members if rows[m]["gtdb_phylum"])
    n_bins = sum(int(rows[m]["cluster_size"] or 0) for m in bins)
    support = ""
    if node is not None and not node.is_terminal() and node.confidence is not None:
        support = round(float(node.confidence), 3)
    row = {
        "tip": name,
        "clade_label": value.split("__", 1)[-1] if "__" in value else value,
        "clade_level": rank,
        "clade_key": value,
        # "no" = this row is a single tip that had no pure clade at any rank, not a collapsed group.
        "collapsed": "yes" if collapsed_clade else "no",
        "n_tips": len(members),
        "n_bin_tips": len(bins),
        "n_reference_tips": sum(1 for m in members if rows[m]["tip_kind"] == "reference"),
        "n_bins": n_bins,
        "host_group": hosts.most_common(1)[0][0] if len(hosts) == 1 else ("mixed" if hosts else ""),
        "host_dominant": hosts.most_common(1)[0][0] if hosts else "",
        "host_counts": ";".join(f"{h}={n}" for h, n in sorted(hosts.items())),
        "gtdb_phylum": phyla.most_common(1)[0][0] if phyla else "",
        "support": support,
        "members": ";".join(sorted(members)),
    }
    for call in SPECIALISTS:
        row[call] = share(members, lambda r, c=call: c in r["specialist_calls"].split(";"))
    row["acquired_resistance"] = share(members, lambda r: r["acquired_resistance"] == "1")
    for lens in ("human", "animal", "plant"):
        row[f"lens_{lens}"] = share(members, lambda r, l=lens: l in r["lens_flag"].split(";"))
    row["plant_associated"] = share(members, lambda r: r.get("plant_associated", "") == "1")
    return row


clades, rename = [], {}
for node, rank, value, members in collapse:
    name = f"{rank[0]}__{value.split('__', 1)[-1]}".replace(" ", "_")
    while name in rename.values():
        name += "_x"
    for m in members:
        rename[m] = name
    clades.append(aggregate(name, rank, value, members, node, len(members) > 1))
for tip in lonely:
    rank, value = tip_key[tip]
    rename[tip] = tip
    clades.append(aggregate(tip, rank, value, [tip], tree.find_any(name=tip), False))

# --- build the collapsed tree --------------------------------------------------------
for node, rank, value, members in collapse:
    name = rename[members[0]]
    node.clades = []
    node.name = name
    node.confidence = None
Phylo.write(tree, out_nwk, "newick", format_branch_length="%1.8f")

collapsed_tips = {t.name for t in Phylo.read(out_nwk, "newick").get_terminals()}
missing = {c["tip"] for c in clades} - collapsed_tips
if missing:
    sys.exit(f"collapsed tree is missing {len(missing)} clade tips, first: {sorted(missing)[0]}")

# --- the long ring table the figure draws --------------------------------------------
rings = []
for c in clades:
    for band, columns in (("specialist", SPECIALISTS), ("flag", FLAGS)):
        for column in columns:
            value = c[column]
            rings.append({"tip": c["tip"], "band": band, "item": column,
                          "value": "" if value == "" else value})

# --- call-outs -----------------------------------------------------------------------
callouts = []
for n, spec in enumerate(C["callouts"], start=1):
    matches = [t for t in tips
               if (not spec.get("species") or rows[t]["gtdb_species"].endswith(spec["species"]))
               and (not spec.get("genus") or rows[t]["gtdb_genus"] == spec["genus"])
               and (not spec.get("tip") or t == spec["tip"])
               and rows[t]["tip_kind"] == "bin"]
    if not matches:
        sys.exit(f"call-out {n} ({spec}) matches no bin tip")
    targets = sorted({rename[m] for m in matches})
    if len(targets) > 1:
        print(f"call-out {n} ({spec.get('label')}) spans {len(targets)} clades: {', '.join(targets)}")
    callouts.append({
        "number": n,
        "tip": targets[0],
        "label": spec["label"],
        "note": spec.get("note", ""),
        "bin_tips": ";".join(sorted(matches)),
        "n_bins": sum(int(rows[m]["cluster_size"] or 0) for m in matches),
    })

# --- deep-node support ----------------------------------------------------------------
collapsed = Phylo.read(out_nwk, "newick")
deep = []
for node in collapsed.get_nonterminals():
    n_tips = len(node.get_terminals())
    if n_tips >= DEEP_MIN_TIPS and node.confidence is not None and float(node.confidence) >= SUPPORT_MIN:
        deep.append(n_tips)

write(out_clades, sorted(clades, key=lambda r: r["tip"]),
      ["tip", "clade_label", "clade_level", "clade_key", "collapsed", "n_tips", "n_bin_tips",
       "n_reference_tips", "n_bins",
       "host_group", "host_dominant", "host_counts", "gtdb_phylum", "support", *SPECIALISTS, *FLAGS, "members"])
write(out_rings, rings, ["tip", "band", "item", "value"])
write(out_callouts, callouts, ["number", "tip", "label", "note", "bin_tips", "n_bins"])

levels = Counter(f'{c["clade_level"]}/{c["collapsed"]}' for c in clades)
print(f"tips in: {len(tips)}  ->  rows out: {len(clades)}")
print("rank/collapsed: " + ", ".join(f"{k} {v}" for k, v in sorted(levels.items())))
print(f"collapsed clades: {len(collapse)}; single tips left alone: {len(lonely)}")
print(f"deep nodes (>= {DEEP_MIN_TIPS} tips) with support >= {SUPPORT_MIN:g}: {len(deep)}")
print(f"call-outs: {len(callouts)}")
