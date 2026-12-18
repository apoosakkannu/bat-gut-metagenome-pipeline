"""Domain of every taxon in the Kraken2 index, from a `kraken2-inspect` report.

Kraken2 labels a read with one taxon anywhere in the tree, so a read's domain is the domain its taxon sits under.
The inspect report is the whole index as an indented tree (two spaces per level), which is enough to carry the
domain down from the four domain taxa: Bacteria (2), Eukaryota (2759), Archaea (2157) and Viruses (10239). They
are matched by taxid, not by rank code: this index names Bacteria `R2`, not `D`. Taxa above them (root, cellular
organisms) keep an empty domain: a read assigned there is classified but not placed in a domain, and the tables
count it on its own, never as unclassified.

usage: read_supported_taxonomy_domains.py <kraken2-inspect report> <out tsv>
"""
import csv
import sys

INSPECT, OUT = sys.argv[1:3]
DOMAINS = {"2": "bacterial", "2759": "eukaryotic", "2157": "archaeal", "10239": "viral"}

rows = []
stack = []  # (indent, domain)
for line in open(INSPECT):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 6:
        continue
    rank, taxid, name_field = f[3], f[4], f[5]
    indent = len(name_field) - len(name_field.lstrip(" "))
    name = name_field.strip()
    while stack and stack[-1][0] >= indent:
        stack.pop()
    domain = stack[-1][1] if stack else ""
    if taxid in DOMAINS and not domain:
        domain = DOMAINS[taxid]
    stack.append((indent, domain))
    rows.append({"taxid": taxid, "rank": rank, "name": name, "domain": domain})

with open(OUT, "w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=["taxid", "rank", "name", "domain"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

counts = {d: sum(1 for r in rows if r["domain"] == d) for d in sorted(set(DOMAINS.values()))}
print(f"taxa {len(rows)}, no domain {sum(1 for r in rows if not r['domain'])}, " +
      ", ".join(f"{k} {v}" for k, v in counts.items()))
