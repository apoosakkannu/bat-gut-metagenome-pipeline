"""Kraken2 output of the screen contigs (>= 500 bp) from the sample job's Kraken2 run on all contigs, instead of a second
Kraken2 run in the screens job (Anbu 2026-12-07, optional item 5: RAE_8's screens job labelled 80,237 contigs, every one
with the same taxon as the sample job; the rerun cost ~19 min per sample and is why the screens job needed 128 GiB).

Kraken2 classifies each contig on its own, so with the same database and confidence (both 0.0 here) a contig gets the
same line whether it is classified with the other contigs or not. This script keeps the sample job's lines of the
screen contigs and writes them in the layout of rule assembly_kraken2 (kraken2 --use-names --report):
  contigs.tsv.gz  C/U, contig, "<name> (taxid <id>)" (names from the sample report), length, k-mer LCA list
  report.txt      the sample report's tree with clade and direct counts of these contigs only; taxa with no contig
                  left are dropped, as Kraken2 drops zero counts; children in descending clade count
Checked on the workstation against a real `kraken2 --use-names` run on RAE_8's 80,273 contigs >= 500 bp (Standard-16):
docs/csc/kraken2_from_sample.md.

usage: python -I kraken2_subset.py <sample report.txt> <sample contigs.tsv.gz> <screen contigs.fa> <out report.txt>
                                  <out contigs.tsv.gz>
"""
import gzip
import sys

rep_in, tab_in, fasta, rep_out, tab_out = sys.argv[1:6]

keep = set()
with open(fasta) as fh:
    for line in fh:
        if line.startswith(">"):
            keep.add(line[1:].split()[0])

# report tree: (rank, taxid, name, depth), parent by indentation (two spaces per level)
nodes, parent, children, order, pos = {}, {}, {}, [], {}
stack = []
with open(rep_in) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        rank, taxid, raw = f[3], f[4], f[5]
        name = raw.strip()
        depth = (len(raw) - len(raw.lstrip(" "))) // 2
        nodes[taxid] = (rank, name, depth)
        order.append(taxid); pos[taxid] = len(pos)
        if taxid == "0":
            continue
        stack = stack[:depth]
        parent[taxid] = stack[-1] if stack else None
        children.setdefault(parent[taxid], []).append(taxid)
        stack.append(taxid)

direct, seen, total = {}, set(), 0
with gzip.open(tab_in, "rt") as src, gzip.open(tab_out, "wt") as out:
    for line in src:
        f = line.rstrip("\n").split("\t")
        if f[1] not in keep:
            continue
        seen.add(f[1])
        total += 1
        taxid = f[2]
        if taxid not in nodes:
            sys.exit(f"kraken2_subset.py: taxid {taxid} of {f[1]} is not in {rep_in}")
        direct[taxid] = direct.get(taxid, 0) + 1
        f[2] = f"{nodes[taxid][1]} (taxid {taxid})"
        out.write("\t".join(f) + "\n")
missing = keep - seen
if missing:
    sys.exit(f"kraken2_subset.py: {len(missing)} screen contigs have no line in {tab_in}, e.g. {sorted(missing)[:3]}")

clade = {}
def count(t):
    c = direct.get(t, 0) + sum(count(k) for k in children.get(t, []))
    clade[t] = c
    return c
for root in children.get(None, []):
    count(root)

def row(t):
    rank, name, depth = nodes[t]
    c = clade.get(t, direct.get(t, 0))
    return f"{100 * c / total:6.2f}\t{c}\t{direct.get(t, 0)}\t{rank}\t{t}\t{'  ' * depth}{name}\n"

with open(rep_out, "w") as out:
    if direct.get("0", 0):
        out.write(row("0"))
    todo = sorted(children.get(None, []), key=lambda t: -clade[t])[::-1]
    while todo:
        t = todo.pop()
        if clade[t] == 0:
            continue
        out.write(row(t))
        # children in descending clade count; ties in the sample report's order
        todo.extend(sorted(children.get(t, []), key=lambda k: (-clade[k], pos[k]))[::-1])
print(f"kraken2_subset.py: {total} of the sample's contigs kept ({total - direct.get('0', 0)} classified)", file=sys.stderr)
