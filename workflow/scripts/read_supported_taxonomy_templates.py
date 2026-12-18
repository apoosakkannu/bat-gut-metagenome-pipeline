"""Database templates behind every read-supported acquired gene call, and the runs that carry one.

The read-supported layer (read_supported_acquired.py) counts reads per gene unit; this script writes the KMA
templates those reads aligned to, so the reads themselves can be pulled out of the KMA fragment files and given a
taxonomic label. The selection repeats read_supported_acquired.py exactly: the `level_comparison` read rule (KMA
aligned identity, minimum reads, reference coverage and reference length), the MEGARes v3 / v4 group rule and the
curated headline acquired units, restricted to the (run, gene) pairs that reached results/read_supported_acquired/
genes.tsv, i.e. that both ResFinder and MEGARes saw.

usage: read_supported_taxonomy_templates.py <results dir> <curation tsv> <settings json> <genes tsv>
                                            <out templates tsv> <out runs txt>
"""
import csv
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402

RES, CUR, SETTINGS, GENES, OUT_TEMPLATES, OUT_RUNS = sys.argv[1:7]
S = json.loads(SETTINGS)
MIN_READS, MIN_COV = int(S["min_reads"]), float(S["min_coverage"])
MIN_AA, KMA_ID = int(S["min_reference_aa"]), float(S["kma_min_identity"])
SETS = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
csv.field_size_limit(10**9)


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


# ---------- the read-supported calls, and which host set each run is read from
wanted = {(g["run_accession"], g["gene"]) for g in rd(GENES) if g["read_supported"] == "1"}
run_set = {}
for host, suf in SETS:
    for s in rd(f"{RES}/stage3b_reads{suf}/samples.tsv"):
        run_set.setdefault(s["run_accession"], (host, suf))

# ---------- read hits, the level_comparison read rule, ResFinder and MEGARes only (read_supported_acquired.py)
curation = Curation(CUR)
raw = []
seen = {}
for host, suf in SETS:
    for x in rd(f"{RES}/stage3b_reads{suf}/hits_card_internal.tsv"):
        run = x["run_accession"]
        if run not in run_set or seen.setdefault(run, host) != host:
            continue
        db = x["database"]
        if not (db == "resfinder" or db.startswith("megares")):
            continue
        if fnum(x["aligned_identity"]) < KMA_ID or int(x["reads"]) < 1:
            continue
        raw.append(x)

v4_groups = {megares_fields(x["template"])[1] for x in raw if x["database"] == "megares4"}
rows = []
for x in raw:
    db = x["database"]
    if db.startswith("megares"):
        meg, grp, snp = megares_fields(x["template"])
        if (db == "megares4") != (grp in v4_groups):
            continue
        cf = curation.megares(meg, grp, snp)
        if cf is None:
            continue
    else:
        cf = curation.resfinder(x["gene_key"], x["gene"])
    if not cf["curated_headline"]:
        continue
    n, cov = int(x["reads"]), fnum(x["gene_coverage"])
    if not (n >= MIN_READS and cov >= MIN_COV and int(x["template_length"]) / 3 >= MIN_AA):
        continue
    if (x["run_accession"], cf["gene_unit"]) not in wanted:
        continue
    rows.append({"run_accession": x["run_accession"], "gene": cf["gene_unit"], "database": db,
                 "template": x["template"], "reads": n, "aligned_identity": x["aligned_identity"],
                 "gene_coverage": x["gene_coverage"]})

rows.sort(key=lambda r: (r["run_accession"], r["gene"], r["database"], r["template"]))
with open(OUT_TEMPLATES, "w", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0]) if rows else
                       ["run_accession", "gene", "database", "template", "reads", "aligned_identity", "gene_coverage"],
                       delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

runs = sorted({r["run_accession"] for r in rows})
with open(OUT_RUNS, "w") as h:
    h.write("".join(f"{r}\n" for r in runs))

per_run = defaultdict(set)
for r in rows:
    per_run[r["run_accession"]].add(r["gene"])
missing = wanted - {(r["run_accession"], r["gene"]) for r in rows}
print(f"calls {len(wanted)}, templates {len(rows)}, runs {len(runs)}, calls with no template {len(missing)}")
if missing:
    raise SystemExit(f"no template for {sorted(missing)}")
