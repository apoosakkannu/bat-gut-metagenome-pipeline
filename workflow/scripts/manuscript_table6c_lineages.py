"""The lineage grouping of the twelve Campylobacter bins (S7l part `lineages`).

Usage: manuscript_table6c_lineages.py <S7l source table> <bin_skani.tsv> <tree_summary.tsv> '<settings json>' <out.tsv>

Two bins belong to the same lineage when either
  * skani puts them at or above `lineage_min_ani` (the species line, 95 %) in either direction, or
  * each is the other's only sister tip in the core-gene tree, with branch support at or above
    `lineage_min_support`;
and lineages are the connected groups of that relation. Panel genomes never join a lineage, so a bin whose
tree sister is a reference stays on its own. The rule reproduces the manuscript's reading of S7l: four
mallard Campylobacter_E lineages (5 + 2 + 2 + 1 bins) and the two blackbird bins on their own.

Lineages are numbered L1, L2, ... by size (largest first) and then by their first bin id.
Standard library only.
"""

import csv
import json
import re
import sys


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def bin_id(path):
    m = re.search(r"runs/(SRR\d+)/refined_bins/(bin\.\d+)\.fa$", path)
    if not m:
        raise SystemExit(f"cannot read a bin id from {path}")
    return f"{m.group(1)}__{m.group(2)}"


def main(table_path, skani_path, tree_path, settings_json, out_path):
    settings = json.loads(settings_json)
    min_ani = float(settings["lineage_min_ani"])
    min_support = float(settings["lineage_min_support"])

    rows = read_tsv(table_path)
    bins = [r["bin_id"] for r in rows]
    if len(bins) != int(settings["expected_bins"]):
        raise SystemExit(f"{len(bins)} bins in {table_path}, expected {settings['expected_bins']}")
    parent = {b: b for b in bins}

    def find(b):
        while parent[b] != b:
            parent[b] = parent[parent[b]]
            b = parent[b]
        return b

    ani = {}
    for r in read_tsv(skani_path):
        a, b = bin_id(r["Ref_file"]), bin_id(r["Query_file"])
        if a == b or a not in parent or b not in parent:
            continue
        ani[(a, b)] = float(r["ANI"])

    basis = {b: set() for b in bins}
    for (a, b), value in ani.items():
        if value >= min_ani:
            parent[find(a)] = find(b)
            basis[a].add("ani")
            basis[b].add("ani")

    for r in read_tsv(tree_path):
        sisters = [t.split(" ")[0] for t in r["sister_tips"].split("; ") if t]
        support = float(r["sister_support"]) if r["sister_support"] else 0.0
        if len(sisters) == 1 and sisters[0] in parent and support >= min_support:
            parent[find(r["bin_id"])] = find(sisters[0])
            basis[r["bin_id"]].add("tree")

    groups = {}
    for b in bins:
        groups.setdefault(find(b), []).append(b)
    ordered = sorted(groups.values(), key=lambda g: (-len(g), sorted(g)[0]))
    lineage = {}
    for i, members in enumerate(ordered, start=1):
        for b in members:
            lineage[b] = (f"L{i}", sorted(members))

    words = {"ani": f"skani >= {min_ani:g} % to another bin of the lineage",
             "tree": f"core-gene tree sister of the other bin, support >= {min_support:g}"}
    header = ["bin_id", "target", "host", "sample_id", "lineage", "lineage_bins", "lineage_members",
              "lineage_basis", "lineage_min_bin_ani", "lineage_max_bin_ani", "best_ani", "best_ani_strain",
              "best_ani_species"]
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            b = r["bin_id"]
            name, members = lineage[b]
            pair = [ani[(x, y)] for x in members for y in members if x != y and (x, y) in ani]
            why = "; ".join(words[k] for k in ("ani", "tree") if k in basis[b]) or "single bin"
            w.writerow([b, r["target"], r["host"], r["sample_id"], name, len(members), ",".join(members), why,
                        f"{min(pair):.2f}" if pair else "", f"{max(pair):.2f}" if pair else "",
                        r["best_ani"], r["best_ani_strain"], r["best_ani_species"]])
    for members in ordered:
        print(lineage[members[0]][0], len(members), ",".join(sorted(members)))


if __name__ == "__main__":
    main(*sys.argv[1:])
