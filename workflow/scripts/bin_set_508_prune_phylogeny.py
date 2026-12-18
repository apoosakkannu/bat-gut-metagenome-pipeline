"""Prune tips from the existing bin phylogeny for the 508-bin rebuild, without inferring a new tree.

usage: bin_set_508_prune_phylogeny.py <bin_phylogeny dir> <report tsv> <tip> [<tip> ...]

In <bin_phylogeny dir> (results/bin_phylogeny of the private overlay) the listed tips are removed from
bin_phylogeny.rooted.nwk and work/fasttree.nwk (every other label, support and branch length is kept as written;
a node left with one child is removed and its branch length added to the child's, keeping the lower of the two
support values), and their rows from selected_bins.tsv, work/bins.list, clusters.tsv, bin_tips.tsv and
tip_sources.tsv. A tip may only be dropped when it is a singleton 95% ANI cluster (its own representative), so no
other cluster changes membership and no cluster is renumbered. Each rewritten file keeps the original's mtime.
"""
import csv
import os
import sys

bph, report, *tips = sys.argv[1:]
tips = set(tips)


def parse(s):
    """Newick -> nested [children, label, length] lists; label/length kept as strings."""
    pos = 0

    def node():
        nonlocal pos
        children = []
        if s[pos] == "(":
            pos += 1
            while True:
                children.append(node())
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"unexpected {s[pos]!r} at {pos}")
        start = pos
        while pos < len(s) and s[pos] not in ",():;":
            pos += 1
        label = s[start:pos]
        length = None
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in ",();":
                pos += 1
            length = s[start:pos]
        return [children, label, length]

    tree = node()
    if s[pos:].strip() != ";":
        raise ValueError("trailing text after the tree")
    return tree


def fmt_len(a, b):
    dec = max(len(x.split(".")[1]) if "." in x else 0 for x in (a, b))
    return f"{float(a) + float(b):.{dec}f}"


def lower(a, b):
    try:
        return a if float(a) <= float(b) else b
    except ValueError:
        return a or b


def prune(n, removed):
    children, label, length = n
    if not children:
        if label in tips:
            removed.append(label)
            return None
        return n
    kept = [c for c in (prune(c, removed) for c in children) if c is not None]
    if not kept:
        return None
    if len(kept) == 1:
        c = kept[0]
        if length is not None and c[2] is not None:
            c[2] = fmt_len(c[2], length)
        if c[0] and label:
            c[1] = lower(c[1], label)
        return c
    return [kept, label, length]


def write(n):
    children, label, length = n
    s = ("(" + ",".join(write(c) for c in children) + ")" if children else "") + label
    return s + (f":{length}" if length is not None else "")


def leaves(n):
    return [n[1]] if not n[0] else [x for c in n[0] for x in leaves(c)]


def keep_mtime(path, fn):
    st = os.stat(path)
    out = fn()
    if os.path.islink(path):
        os.remove(path)
    with open(path, "w", newline="") as fh:
        fh.write(out)
    os.utime(path, (st.st_atime, st.st_mtime))


lines = ["file\tbefore\tafter\tnote"]
clusters = list(csv.DictReader(open(os.path.join(bph, "clusters.tsv")), delimiter="\t"))
for t in tips:
    rows = [r for r in clusters if r["bin_id"] == t]
    if len(rows) != 1 or rows[0]["cluster_size"] != "1" or rows[0]["is_representative"] != "yes":
        sys.exit(f"{t} is not a singleton cluster representative; pruning would change cluster membership")

for name in ("bin_phylogeny.rooted.nwk", "work/fasttree.nwk"):
    path = os.path.join(bph, name)
    text = open(path).read().strip()
    tree = parse(text)
    n0 = len(leaves(tree))
    removed = []
    new = prune(tree, removed)
    if sorted(removed) != sorted(tips):
        sys.exit(f"{name}: removed {removed}, expected {sorted(tips)}")
    keep_mtime(path, lambda: write(new) + ";\n")
    lines.append(f"{name}\t{n0} tips\t{len(leaves(new))} tips\tpruned {';'.join(sorted(removed))}")

for name, key in (("selected_bins.tsv", "bin_id"), ("clusters.tsv", "bin_id"), ("bin_tips.tsv", "bin_id"),
                  ("tip_sources.tsv", "tip")):
    path = os.path.join(bph, name)
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    i = rows[0].index(key)
    kept = [rows[0]] + [r for r in rows[1:] if r[i] not in tips]

    def out(kept=kept):
        return "".join("\t".join(r) + "\n" for r in kept)

    keep_mtime(path, out)
    lines.append(f"{name}\t{len(rows) - 1} rows\t{len(kept) - 1} rows\t")
path = os.path.join(bph, "work", "bins.list")
old = open(path).read().splitlines()
new_list = [x for x in old if os.path.basename(x).rsplit(".", 1)[0] not in tips and x not in tips
            and not any(x.endswith(f"/{t.split('__')[0]}/refined_bins/{t.split('__')[1]}.fa") for t in tips)]
keep_mtime(path, lambda: "".join(x + "\n" for x in new_list))
lines.append(f"work/bins.list\t{len(old)} lines\t{len(new_list)} lines\t")
open(report, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
