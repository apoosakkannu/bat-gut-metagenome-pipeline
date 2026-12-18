"""Bin phylogeny, step 4: root the tree on the outgroup phylum and ladderise it.

The tree is rooted at the branch leading to the common ancestor of the outgroup tips (step 3). When the outgroup is
not monophyletic the tree is rooted at their common ancestor anyway and the fact is reported, because an outgroup
split by the ingroup does not give a usable root. Support values are carried over unchanged.

usage: bin_phylogeny_root.py <tree.nwk> <tip_sources.tsv> <out rooted.nwk>
"""
import csv
import os
import sys

from Bio import Phylo

tree_path, sources_path, out_path = sys.argv[1:4]

with open(sources_path) as handle:
    sources = list(csv.DictReader(handle, delimiter="\t"))
outgroup = sorted(r["tip"] for r in sources if r["tip_kind"] == "outgroup")
if not outgroup:
    sys.exit("no outgroup tip in the tip sources table")

tree = Phylo.read(tree_path, "newick")
names = {t.name for t in tree.get_terminals()}
missing = [t for t in outgroup if t not in names]
if missing:
    sys.exit(f"outgroup tips missing from the tree: {missing}")

ancestor = tree.common_ancestor(*outgroup) if len(outgroup) > 1 else tree.find_any(name=outgroup[0])
clade_tips = {t.name for t in ancestor.get_terminals()}
monophyletic = clade_tips == set(outgroup)

tree.root_with_outgroup(ancestor)
tree.ladderize(reverse=True)

os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
Phylo.write(tree, out_path, "newick", format_branch_length="%1.8f")

print(f"tips: {len(names)}")
print(f"outgroup ({len(outgroup)}): {', '.join(outgroup)}")
print(f"outgroup monophyletic: {'yes' if monophyletic else 'no'}")
if not monophyletic:
    print("  rooted on their common ancestor, which also holds: "
          + ", ".join(sorted(clade_tips - set(outgroup))))
