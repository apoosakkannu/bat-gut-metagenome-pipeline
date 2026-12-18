"""Everything built from results/level_comparison: tables, figures and quoted numbers.

The level comparison (reads against contigs against bins, by gene set and host group) is read by later rules and
by the manuscript. This script lists every place it reaches, so the effect of the stale-input rebuild
(rule `level_comparison_head`, commit bfb5107) can be seen at a glance:

  - `consumers.tsv`: every committed file that names `results/level_comparison`, with what it is and how it uses it
    (derived table, documentation, coverage record), found by searching the repository.
  - `quantities.tsv`: the host-group counts, the genes by level and the shares of genes found in bins, as the
    committed level comparison and the rebuild at HEAD give them, with the difference.

usage: manuscript_level_comparison_users.py <repo root> <committed dir> <rebuilt dir> <changes tsv> <out dir>
"""
import csv
import os
import re
import sys

csv.field_size_limit(10**9)
SEARCH_DIRS = ["supplement", "docs", "results/manuscript", "workflow", "config"]
SKIP = (".png", ".pdf", ".gz", ".xlsx", ".nwk", ".fa", ".faa", ".fna")
NEEDLE = "results/level_comparison"


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def kind_of(path):
    if path.startswith("workflow/"):
        return "rule or script"
    if path.endswith(".md"):
        return "documentation"
    if "pipeline_coverage" in path or "release_manifest" in path or "methods_sources" in path:
        return "coverage or provenance record"
    if path.startswith("supplement/"):
        return "supplementary table"
    return "derived table"


def consumers(root):
    out = []
    for d in SEARCH_DIRS:
        for dirpath, _, names in os.walk(os.path.join(root, d)):
            for n in sorted(names):
                p = os.path.join(dirpath, n)
                rel = os.path.relpath(p, root)
                if rel.startswith("results/level_comparison") or n.endswith(SKIP):
                    continue
                try:
                    with open(p, errors="ignore") as fh:
                        text = fh.read()
                except OSError:
                    continue
                if NEEDLE not in text:
                    continue
                hits = len(re.findall(re.escape(NEEDLE), text))
                line = next((l.strip()[:200] for l in text.splitlines() if NEEDLE in l), "")
                out.append(dict(file=rel, kind=kind_of(rel), mentions=hits, first_mention=line))
    out.sort(key=lambda r: (r["kind"], r["file"]))
    return out


def quantities(committed, rebuilt, changes):
    """The three quantity families the manuscript quotes, committed against the rebuild at HEAD."""
    rows = []
    moved = {(r["table"], r["key"]) for r in changes}
    for table, group_cols in (("by_host_group.tsv", ["host_group", "gene_set"]),
                              ("genes.tsv", ["host_group", "gene_set", "gene"]),
                              ("summary.tsv", None)):
        a = {}
        for path, tag in ((committed, "committed"), (rebuilt, "rebuilt_at_head")):
            f = os.path.join(path, table)
            if not os.path.exists(f):
                continue
            for r in rd(f):
                key = " | ".join(r.get(c, "") for c in (group_cols or list(r)[:2]))
                a.setdefault(key, {})[tag] = r
        for key, both in sorted(a.items()):
            c, b = both.get("committed"), both.get("rebuilt_at_head")
            cols = sorted(set(c or {}) | set(b or {}))
            for col in cols:
                cv, bv = (c or {}).get(col, ""), (b or {}).get(col, "")
                if cv == bv:
                    continue
                rows.append(dict(table=table, key=key, column=col, committed=cv, rebuilt_at_head=bv,
                                 quantity=("host-group count" if table == "by_host_group.tsv" else
                                           "gene by level" if table == "genes.tsv" else "summary"),
                                 moved_row="yes" if (table, key) in moved else "no"))
    return rows


if __name__ == "__main__":
    root, committed, rebuilt, changes_path, outdir = sys.argv[1:6]
    changes = rd(changes_path)
    wr(os.path.join(outdir, "consumers.tsv"), consumers(root), ["file", "kind", "mentions", "first_mention"])
    q = quantities(committed, rebuilt, changes)
    wr(os.path.join(outdir, "quantities.tsv"), q,
       ["quantity", "table", "key", "column", "committed", "rebuilt_at_head", "moved_row"])
    print(f"consumers and {len(q)} differing cells written to {outdir}")
