"""Read-supported acquired gene calls by the taxonomy of their supporting reads.

Per call (one sample, one curated headline acquired gene unit that both ResFinder and MEGARes saw at the read
level), the reads that carried the call and how Kraken2 classified them: bacterial, eukaryotic, archaeal, viral,
classified above the four domains (root or cellular organisms) or unclassified. `supporting_reads` counts reads
(each mate on its own, as KMA and the layer count them) found by either database, so it is at least the larger of
the layer's `reads_resfinder` and `reads_megares`; `supporting_pairs` counts the read pairs they come from. Kraken2
labels each read on its own (single-end), so the two mates of a pair can take different labels.

usage: read_supported_taxonomy_tables.py <layer genes tsv> <domains tsv> <runs dir> <runs txt> <out dir>
"""
import csv
import os
import sys
from collections import defaultdict

LAYER, DOMAINS, RUNS_DIR, RUNS_TXT, OUT = sys.argv[1:6]
COUNTS = ["bacterial", "eukaryotic", "archaeal", "viral", "no_domain", "unclassified"]
csv.field_size_limit(10**9)
os.makedirs(OUT, exist_ok=True)


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def wr(path, fields, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def share(n, total):
    return round(100.0 * n / total, 2) if total else ""


domain = {t["taxid"]: t["domain"] for t in rd(DOMAINS)}
runs = [r.strip() for r in open(RUNS_TXT) if r.strip()]

# ---------- Kraken2 label of every supporting read, per run
label = {}  # (run, read id) -> count name
for run in runs:
    for line in open(f"{RUNS_DIR}/{run}/kraken2.out"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 3:
            continue
        if f[0] != "C":
            label[(run, f[1])] = "unclassified"
        else:
            label[(run, f[1])] = domain.get(f[2]) or "no_domain"

# ---------- per call
per_call = defaultdict(lambda: {"reads": set(), "pairs": set(), "counts": defaultdict(int)})
for run in runs:
    for x in rd(f"{RUNS_DIR}/{run}/reads.tsv"):
        v = per_call[(run, x["gene"])]
        if x["read_id"] in v["reads"]:
            continue
        v["reads"].add(x["read_id"])
        v["pairs"].add(x["pair_id"])
        lab = label.get((run, x["read_id"]))
        if lab is None:
            raise SystemExit(f"read {x['read_id']} of {run} has no Kraken2 line")
        v["counts"][lab] += 1

GENE_FIELDS = (["host_group", "run_accession", "sample_id", "gene", "reads_resfinder", "reads_megares",
                "supporting_reads", "supporting_pairs"] + [f"reads_{c}" for c in COUNTS] + ["bacterial_share"])
rows = []
for g in rd(LAYER):
    key = (g["run_accession"], g["gene"])
    if key not in per_call:
        raise SystemExit(f"no supporting reads for {key}")
    v = per_call[key]
    n = len(v["reads"])
    row = {k: g[k] for k in ("host_group", "run_accession", "sample_id", "gene", "reads_resfinder", "reads_megares")}
    row["supporting_reads"] = n
    row["supporting_pairs"] = len(v["pairs"])
    if n < max(int(g["reads_resfinder"] or 0), int(g["reads_megares"] or 0)):
        raise SystemExit(f"{key}: {n} supporting reads, fewer than the layer's per-database count")
    row.update({f"reads_{c}": v["counts"][c] for c in COUNTS})
    row["bacterial_share"] = share(v["counts"]["bacterial"], n)
    rows.append(row)
rows.sort(key=lambda r: (r["host_group"], r["run_accession"], r["gene"]))
wr(f"{OUT}/genes.tsv", GENE_FIELDS, rows)

# ---------- per host group and gene
HG_FIELDS = (["host_group", "gene", "calls", "supporting_reads"] + [f"reads_{c}" for c in COUNTS] +
             ["bacterial_share"])
by_hg = defaultdict(list)
for r in rows:
    by_hg[(r["host_group"], r["gene"])].append(r)
hg_rows = []
for (host, gene), gs in sorted(by_hg.items()):
    n = sum(g["supporting_reads"] for g in gs)
    hg = {"host_group": host, "gene": gene, "calls": len(gs), "supporting_reads": n}
    hg.update({f"reads_{c}": sum(g[f"reads_{c}"] for g in gs) for c in COUNTS})
    hg["bacterial_share"] = share(hg["reads_bacterial"], n)
    hg_rows.append(hg)
wr(f"{OUT}/by_host_group.tsv", HG_FIELDS, hg_rows)

# ---------- one row per host group, and all host groups together
SUM_FIELDS = (["host_group", "samples", "calls", "genes", "supporting_reads"] + [f"reads_{c}" for c in COUNTS] +
              [f"share_{c}" for c in COUNTS])
sum_rows = []
groups = sorted({r["host_group"] for r in rows})
for host in groups + ["all"]:
    gs = rows if host == "all" else [r for r in rows if r["host_group"] == host]
    n = sum(g["supporting_reads"] for g in gs)
    s = {"host_group": host, "samples": len({g["run_accession"] for g in gs}), "calls": len(gs),
         "genes": len({g["gene"] for g in gs}), "supporting_reads": n}
    s.update({f"reads_{c}": sum(g[f"reads_{c}"] for g in gs) for c in COUNTS})
    s.update({f"share_{c}": share(s[f"reads_{c}"], n) for c in COUNTS})
    sum_rows.append(s)
wr(f"{OUT}/summary.tsv", SUM_FIELDS, sum_rows)

total = sum(r["supporting_reads"] for r in rows)
print(f"calls {len(rows)}, supporting reads {total}, " +
      ", ".join(f"{c} {sum(r['reads_' + c] for r in rows)}" for c in COUNTS))
