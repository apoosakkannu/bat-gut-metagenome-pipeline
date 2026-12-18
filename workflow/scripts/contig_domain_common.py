"""Kraken2 domain label of every assembled contig, and the bacteria-only contig filter.

The Stage 3c Kraken2 run labels each contig with one taxon (`<assembly>/<run>/kraken2/contigs.tsv.gz`,
`--use-names`). The run's own report (`report.txt`) carries the lineage of every taxon it saw as an indented
tree, so the domain of a contig is read off that tree without any taxonomy dump: the first of Bacteria,
Archaea, Eukaryota, Viruses on the path from the root to the contig's taxon.

Five labels come out of that:
  bacteria      - under Bacteria. Kept.
  eukaryota     - under Eukaryota. Excluded by the bacteria-only filter.
  archaea       - under Archaea. Excluded.
  viruses       - under Viruses. Excluded.
  unclassified  - Kraken2 call `U`, or a taxon with no domain on its path (root, cellular organisms, other
                  sequences). Kept, and flagged, because a bacterial contig with no close relative in the
                  database lands here and dropping it would delete real bacterial signal.

`EXCLUDED_DOMAINS` is therefore the non-bacterial, non-unclassified set. Helpers below read the contig table
written by contig_domain.py, so every downstream script applies exactly the same filter.
"""
import csv
import gzip
import re
from collections import defaultdict

DOMAINS = (("Bacteria", "bacteria"), ("Archaea", "archaea"), ("Eukaryota", "eukaryota"), ("Viruses", "viruses"))
EXCLUDED_DOMAINS = ("eukaryota", "archaea", "viruses")
KEPT_DOMAINS = ("bacteria", "unclassified")
TAXID_RE = re.compile(r"taxid (\d+)\)")


def report_lineage(report_path):
    """taxid -> (domain label, eukaryotic group) for every taxon in one Kraken2 report."""
    lineage, stack = {}, []
    with open(report_path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            names = [n for _rank, n in stack]
            dom = next((label for taxon, label in DOMAINS if taxon in names), "unclassified")
            group = ""
            if dom == "eukaryota":
                kingdoms = [n for rank, n in stack if rank == "K"]
                below = names[names.index("Eukaryota") + 1:]
                group = kingdoms[0] if kingdoms else (below[0] if below else "Eukaryota")
            lineage[f[4]] = (dom, group)
    return lineage


def contig_domains(asm, run):
    """contig -> (domain, eukaryotic group, taxon name, taxid, length) for one run's assembly."""
    lineage = report_lineage(f"{asm}/{run}/kraken2/report.txt")
    out = {}
    with gzip.open(f"{asm}/{run}/kraken2/contigs.tsv.gz", "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            m = TAXID_RE.search(f[2])
            taxid = m.group(1) if m else "0"
            if f[0] == "U" or not m:
                dom, group = "unclassified", ""
            else:
                dom, group = lineage.get(taxid, ("unclassified", ""))
            name = f[2].rsplit(" (taxid ", 1)[0]
            out[f[1]] = (dom, group, name, taxid, int(f[3]))
    return out


def contig_domain_map(labels_path, wanted=None):
    """(run, contig) -> domain from contig_domain_labels.tsv.gz, restricted to `wanted` when given.

    `wanted` is a set of (run, contig); passing the contigs a table actually mentions keeps the map small,
    since the label file carries every contig of every assembly.
    """
    out = {}
    with gzip.open(labels_path, "rt") as handle:
        next(handle)
        for line in handle:
            run, contig, dom = line.rstrip("\n").split("\t")
            if wanted is not None and (run, contig) not in wanted:
                continue
            out[(run, contig)] = dom
    return out


def excluded_contigs(labels_path):
    """run -> set of contigs the bacteria-only filter drops (eukaryotic, archaeal, viral)."""
    out = defaultdict(set)
    with gzip.open(labels_path, "rt") as handle:
        next(handle)
        for line in handle:
            run, contig, dom = line.rstrip("\n").split("\t")
            if dom in EXCLUDED_DOMAINS:
                out[run].add(contig)
    return out


def keeps(domain):
    """True for a contig the bacteria-only filter keeps (bacterial, or unclassified and flagged)."""
    return domain in KEPT_DOMAINS
