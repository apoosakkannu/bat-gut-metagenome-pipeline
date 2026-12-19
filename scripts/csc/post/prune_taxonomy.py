"""Pruned NCBI taxonomy dump for the PHI-base domain split (workflow/scripts/phibase_domain.py), so the CSC set-level
steps need no 160 MB taxonomy download.

phibase_domain.Taxonomy.classify(taxid, species) is the only use of the dump in the first manuscript's lens and
level-comparison scripts. For a given PHI-base virulence subset FASTA it looks up (a) each header taxid, (b) when the
dump lacks that taxid, the species name, then the genus name. The pruned dump keeps every nodes.dmp line on the
lineage (up to the root) of every taxid that any such lookup reaches, and every scientific-name line whose name is one
of the looked-up names or whose taxid is kept, in the original order (so name_to_taxid.setdefault picks the same
taxid). The lookups also include every (Pathogen_NCBI_species_Taxonomy ID, Pathogen_species) of the PHI-base table
(phi-base_v4-19_2026-03-25.csv, the same file on CSC: sha256 ddef5db1...), so a PHI-base FASTA export other than the
first manuscript's (CSC fetched 2026-11-23, the first manuscript 2026-03-01) is covered as far as the table reaches.
<out dir>/lookups.tsv lists every (taxid, species) the prune covers.
`check` classifies every (taxid, species) of the FASTA with both dumps and stops on any difference.
`cover` (CSC, no full dump there): every lookup of a FASTA must be covered: its taxid is in the pruned nodes (then its
whole lineage is, and the class is the full dump's), or the (taxid, species) pair is in lookups.tsv. Stops otherwise.

usage: python3 -I prune_taxonomy.py prune <phibase_virulence.faa> <nodes.dmp> <names.dmp> <out dir> [<phibase csv>]
       python3 -I prune_taxonomy.py check <phibase_virulence.faa> <nodes.dmp> <names.dmp> <pruned dir>
       python3 -I prune_taxonomy.py cover <phibase_virulence.faa> <pruned dir>
"""
import csv
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))
from phibase_domain import Taxonomy, read_phibase_headers  # noqa: E402


def queries(faa):
    species_of, taxid_of, _ = read_phibase_headers(faa)
    return sorted({(taxid_of.get(n, -1), n) for names in species_of.values() for n in names})


def table_queries(path):
    out = set()
    with open(path, newline="", encoding="utf-8-sig") as h:
        for r in csv.DictReader(h):
            t, n = (r.get("Pathogen_NCBI_species_Taxonomy ID") or "").strip(), (r.get("Pathogen_species") or "").strip()
            if n:
                out.add((int(t) if t.isdigit() else -1, n.replace(" ", "_")))
    return out


def prune(faa, nodes, names, out, table=None):
    tax = Taxonomy(nodes, names)
    keep, want_names = set(), set()
    look = set(queries(faa)) | (table_queries(table) if table else set())
    for taxid, name in sorted(look):
        want_names.add(name.replace("_", " "))
        want_names.add(name.replace("_", " ").split()[0])
        t = taxid if taxid in tax.parent else None
        if t is None:
            t = tax.name_to_taxid.get(name.replace("_", " "))
            if t is None:
                t = tax.name_to_taxid.get(name.replace("_", " ").split()[0])
        if t is not None:
            keep.update(tax.lineage(t))
            keep.add(t)
    # every taxid carrying a looked-up name is kept too, so name_to_taxid.setdefault resolves to the same one
    with open(names) as h:
        for line in h:
            f = line.split("\t|\t")
            if len(f) > 3 and f[3].startswith("scientific name") and f[1] in want_names:
                keep.add(int(f[0]))
    grow = set(keep)
    for t in list(grow):
        grow.update(tax.lineage(t))
    keep = grow | {1}
    os.makedirs(out, exist_ok=True)
    with open(nodes) as h, open(f"{out}/nodes.dmp", "w") as o:
        for line in h:
            f = line.split("\t|\t")
            if len(f) > 2 and int(f[0]) in keep:
                o.write(line)
    with open(names) as h, open(f"{out}/names.dmp", "w") as o:
        for line in h:
            f = line.split("\t|\t")
            if len(f) > 3 and f[3].startswith("scientific name") and (int(f[0]) in keep or f[1] in want_names):
                o.write(line)
    with open(f"{out}/lookups.tsv", "w") as o:
        o.write("taxid\tspecies\n")
        for t, n in sorted(look):
            o.write(f"{t}\t{n}\n")
    print(f"{len(keep)} taxa kept for {len(look)} (taxid, species) lookups -> {out}")


def cover(faa, pruned):
    small = Taxonomy(f"{pruned}/nodes.dmp", f"{pruned}/names.dmp")
    with open(f"{pruned}/lookups.tsv") as h:
        next(h)
        known = {(int(t), n) for t, n in (line.rstrip("\n").split("\t") for line in h)}
    q = queries(faa)
    bad = [(t, n) for t, n in q if t not in small.parent and (t, n) not in known]
    for b in bad[:20]:
        print("NOT COVERED", *b)
    if bad:
        sys.exit(f"{len(bad)} of {len(q)} PHI-base (taxid, species) lookups are not covered by {pruned}: give a full NCBI "
                 "taxonomy dump instead (see docs/csc/post/README.md)")
    print(f"all {len(q)} (taxid, species) lookups of {faa} are covered by the pruned dump")


def check(faa, nodes, names, pruned):
    full, small = Taxonomy(nodes, names), Taxonomy(f"{pruned}/nodes.dmp", f"{pruned}/names.dmp")
    q = queries(faa)
    bad = [(t, n, full.classify(t, n), small.classify(t, n)) for t, n in q if full.classify(t, n) != small.classify(t, n)]
    for b in bad[:20]:
        print("DIFFERS", *b)
    if bad:
        sys.exit(f"{len(bad)} of {len(q)} lookups differ between the full and the pruned dump")
    print(f"all {len(q)} (taxid, species) lookups classify identically with the full and the pruned dump")


if __name__ == "__main__":
    if sys.argv[1:2] == ["prune"] and len(sys.argv) in (6, 7):
        prune(*sys.argv[2:])
    elif sys.argv[1:2] == ["check"] and len(sys.argv) == 6:
        check(*sys.argv[2:])
    elif sys.argv[1:2] == ["cover"] and len(sys.argv) == 4:
        cover(*sys.argv[2:])
    else:
        sys.exit(__doc__)
