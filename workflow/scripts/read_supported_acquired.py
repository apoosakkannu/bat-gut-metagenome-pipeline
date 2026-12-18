"""Read-supported acquired genes: the second layer of docs/acquired_layers_decision.md.

A curated headline acquired gene unit (category `acquired`, headline 1 in config/megares_curation.tsv) that the
host-free reads of a sample show under the `level_comparison` read rule: KMA aligned identity >= `kma_min_identity`,
at least `min_reads` reads, at least `min_coverage` % of the reference covered and a reference of at least
`min_reference_aa` amino acids (3 x that in nucleotides). ResFinder and MEGARes are the two independent sources; a
gene seen by both is read-supported, a gene seen by one stays in `single_database.tsv` so it remains inspectable.

The layer is reported in copies per cell, never as carriage: a read call without an assembly is an abundance
observation, not evidence that an organism in that sample carries the gene. The carriage headline stays the contig
route of results/resistome_curated/. Copies per cell of a gene is the larger of the two database sums, as in
level_comparison.py, because the two databases count the same reads.

`contig_call` says whether the same sample has a Stage 3c `main` contig call of the same gene unit, so the rows that
the headline already covers are visible without joining another table. `closest_reference` is the reference with the
highest aligned identity among the passing read hits of the gene, with its database and identity; for a gene whose
reads come from the chromosome of a species in the sample it is usually the chromosomal allele's accession, which is
what the curation question turns on.

usage: read_supported_acquired.py <results dir> <curation tsv> <settings json> <out dir>
"""
import csv
import json
import os
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402

RES, CUR, SETTINGS, OUT = sys.argv[1:5]
S = json.loads(SETTINGS)
MIN_READS, MIN_COV = int(S["min_reads"]), float(S["min_coverage"])
MIN_AA, KMA_ID = int(S["min_reference_aa"]), float(S["kma_min_identity"])
SETS = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
DBS = ["resfinder", "megares"]
csv.field_size_limit(10**9)
os.makedirs(OUT, exist_ok=True)


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def wr(path, fields, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ---------- samples
samples = {}
for host, suf in SETS:
    for s in rd(f"{RES}/stage3b_reads{suf}/samples.tsv"):
        ctrl = s["group"] == "control"
        samples.setdefault(s["run_accession"], {"run_accession": s["run_accession"], "sample_id": s["sample_id"],
                                                "host_group": "blank" if ctrl else host})

# ---------- read hits, the level_comparison read rule, ResFinder and MEGARes only
curation = Curation(CUR)
raw = []
seen = {}
for host, suf in SETS:
    for x in rd(f"{RES}/stage3b_reads{suf}/hits_card_internal.tsv"):
        run = x["run_accession"]
        if run not in samples or seen.setdefault(run, host) != host:
            continue  # each run is read once, from its own host set
        db = x["database"]
        if not (db == "resfinder" or db.startswith("megares")):
            continue
        if fnum(x["aligned_identity"]) < KMA_ID or int(x["reads"]) < 1:
            continue
        raw.append(x)

# MEGARes 3 and 4 both run; a group hit in v4 is counted from v4 only, as in level_comparison.py.
v4_groups = {megares_fields(x["template"])[1] for x in raw if x["database"] == "megares4"}
# calls[(run, gene)][db] = [reads, max coverage, copies per cell, (identity, reference)]
calls = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0, (0.0, "")]))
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
    v = calls[(x["run_accession"], cf["gene_unit"])]["megares" if db.startswith("megares") else db]
    v[0] += n
    v[1] = max(v[1], cov)
    v[2] += fnum(x["copies_per_cell"])
    v[3] = max(v[3], (fnum(x["aligned_identity"]), x["template"]))

# ---------- contig calls of the same gene units (Stage 3c main), for context only
contig_call = set()
for host, suf in SETS:
    for x in rd(f"{RES}/stage3c_assembly{suf}/hits_card_internal.tsv"):
        db = x["database"]
        if x["main"] != "1" or not (db == "resfinder" or db.startswith("megares")):
            continue
        if db.startswith("megares"):
            meg, grp, snp = megares_fields(x["reference"])
            cf = curation.megares(meg, grp, snp)
            if cf is None:
                continue
        else:
            cf = curation.resfinder(x["gene_key"], x["gene"])
        if cf["curated_headline"]:
            contig_call.add((x["run_accession"], cf["gene_unit"]))

# ---------- per sample and gene
GENE_FIELDS = ["host_group", "run_accession", "sample_id", "gene", "databases", "n_databases", "read_supported",
               "reads_resfinder", "reads_megares", "max_reference_coverage", "copies_per_cell",
               "copies_per_cell_resfinder", "copies_per_cell_megares", "closest_reference",
               "closest_reference_identity", "closest_reference_database", "contig_call"]
genes = []
for (run, gene), per_db in sorted(calls.items(), key=lambda kv: (samples[kv[0][0]]["host_group"], kv[0][0], kv[0][1])):
    dbs = [d for d in DBS if d in per_db]
    best = max(((per_db[d][3], d) for d in dbs), key=lambda t: t[0])
    genes.append({
        "host_group": samples[run]["host_group"], "run_accession": run, "sample_id": samples[run]["sample_id"],
        "gene": gene, "databases": ";".join(dbs), "n_databases": len(dbs), "read_supported": int(len(dbs) >= 2),
        "reads_resfinder": per_db["resfinder"][0] if "resfinder" in per_db else "",
        "reads_megares": per_db["megares"][0] if "megares" in per_db else "",
        "max_reference_coverage": round(max(per_db[d][1] for d in dbs), 2),
        "copies_per_cell": round(max(per_db[d][2] for d in dbs), 6),
        "copies_per_cell_resfinder": round(per_db["resfinder"][2], 6) if "resfinder" in per_db else "",
        "copies_per_cell_megares": round(per_db["megares"][2], 6) if "megares" in per_db else "",
        "closest_reference": best[0][1], "closest_reference_identity": best[0][0],
        "closest_reference_database": best[1], "contig_call": int((run, gene) in contig_call),
    })
wr(f"{OUT}/genes.tsv", GENE_FIELDS, [g for g in genes if g["read_supported"]])
wr(f"{OUT}/single_database.tsv", GENE_FIELDS, [g for g in genes if not g["read_supported"]])

# ---------- per host group and gene (read-supported rows only)
HG_FIELDS = ["host_group", "gene", "samples", "samples_with_contig_call", "copies_per_cell_median",
             "copies_per_cell_max", "copies_per_cell_sum", "sample_ids"]
by_hg = defaultdict(list)
for g in genes:
    if g["read_supported"]:
        by_hg[(g["host_group"], g["gene"])].append(g)
hg_rows = []
for (host, gene), gs in sorted(by_hg.items()):
    cpc = [g["copies_per_cell"] for g in gs]
    hg_rows.append({"host_group": host, "gene": gene, "samples": len(gs),
                    "samples_with_contig_call": sum(g["contig_call"] for g in gs),
                    "copies_per_cell_median": round(statistics.median(cpc), 6),
                    "copies_per_cell_max": round(max(cpc), 6), "copies_per_cell_sum": round(sum(cpc), 6),
                    "sample_ids": ";".join(g["sample_id"] for g in gs)})
wr(f"{OUT}/by_host_group.tsv", HG_FIELDS, hg_rows)

# ---------- one row per host group
SUM_FIELDS = ["host_group", "samples", "samples_with_read_supported_gene", "genes", "gene_list",
              "samples_single_database_only", "genes_single_database", "copies_per_cell_sum"]
sum_rows = []
for host in [h for h, _ in SETS] + ["blank"]:
    hs = [s for s in samples.values() if s["host_group"] == host]
    sup = [g for g in genes if g["host_group"] == host and g["read_supported"]]
    single = [g for g in genes if g["host_group"] == host and not g["read_supported"]]
    sum_rows.append({
        "host_group": host, "samples": len(hs),
        "samples_with_read_supported_gene": len({g["run_accession"] for g in sup}),
        "genes": len({g["gene"] for g in sup}), "gene_list": ";".join(sorted({g["gene"] for g in sup})),
        "samples_single_database_only": len({g["run_accession"] for g in single} - {g["run_accession"] for g in sup}),
        "genes_single_database": len({g["gene"] for g in single}),
        "copies_per_cell_sum": round(sum(g["copies_per_cell"] for g in sup), 6),
    })
wr(f"{OUT}/summary.tsv", SUM_FIELDS, sum_rows)

print(f"read-supported rows {sum(g['read_supported'] for g in genes)}, "
      f"single-database rows {sum(1 for g in genes if not g['read_supported'])}, "
      f"host groups {len(sum_rows)}")
