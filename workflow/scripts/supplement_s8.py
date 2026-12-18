"""Supplementary Table S8, headline acquired resistance genes at the read-supported, contig and bin level.

Outputs:
- S8a_acquired_three_levels.tsv: one row per run and gene unit of the `resistome_acquired` set present at one of the
  three levels: read_supported / contig / bin (0/1), the read-supported databases, read copies per cell
  (read-supported calls only) and contig coverage per cell (contig calls only).
- S8b_acquired_by_host_group.tsv: one row per host group and gene: samples in the group, samples with the gene at
  each level, read copies per cell median and max over the read-supported samples, contig coverage per cell median.
- S8_columns.tsv: column dictionary of both tables (table, column, description, source).

Column sources are listed in workflow/rules/supplement_s8.smk. Joins existing tables only; nothing is recomputed.

usage: supplement_s8.py <settings json> <S8a out> <S8b out> <S8_columns out>
"""
import csv
import json
import statistics
import sys

S = json.loads(sys.argv[1])
OUT_A, OUT_B, OUT_COLS = sys.argv[2], sys.argv[3], sys.argv[4]
LC, RS = S["level_comparison"], S["read_supported"]
GENE_SET = "resistome_acquired"
TWIN = "_bacteria_only" if S["bacteria_only"] else ""

S8A = ["host_group", "run_accession", "sample_id", "gene", "read_supported", "read_supported_databases", "contig", "bin",
       "copies_per_cell_reads", "coverage_per_cell_contigs"]
S8B = ["host_group", "gene", "samples", "samples_read_supported", "samples_contig", "samples_bin",
       "copies_per_cell_reads_median", "copies_per_cell_reads_max", "coverage_per_cell_contigs_median"]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, fields, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def fmt(x):
    return "" if x is None else f"{x:.4g}"


lc = [r for r in read(f"{LC}/genes.tsv") if r["gene_set"] == GENE_SET]
rs = {(r["run_accession"], r["gene"]): r for r in read(f"{RS}/genes.tsv")}
lc_keys = {(r["run_accession"], r["gene"]): r for r in lc}

# Every read-supported call must be a filtered read-level call of the same gene in the level comparison.
missing = [k for k in rs if k not in lc_keys or lc_keys[k]["reads"] != "1"]
if missing:
    sys.exit(f"read-supported calls without a level_comparison read call: {missing}")

# --- S8a ---------------------------------------------------------------------------------------------------------
s8a = []
for r in lc:
    k = (r["run_accession"], r["gene"])
    sup = rs.get(k)
    read_supported = int(sup is not None and sup["read_supported"] == "1")
    contig, bin_ = int(r["contigs" + TWIN]), int(r["bins" + TWIN])
    if not (read_supported or contig or bin_):
        continue
    s8a.append({
        "host_group": r["host_group"], "run_accession": r["run_accession"], "sample_id": r["sample_id"],
        "gene": r["gene"], "read_supported": read_supported,
        "read_supported_databases": sup["databases"] if read_supported else "",
        "contig": contig, "bin": bin_,
        "copies_per_cell_reads": sup["copies_per_cell"] if read_supported else "",
        "coverage_per_cell_contigs": r["contig_coverage_per_cell" + TWIN] if contig else "",
    })
s8a.sort(key=lambda x: (x["host_group"], x["sample_id"], x["gene"]))
write(OUT_A, S8A, s8a)

# --- S8b ---------------------------------------------------------------------------------------------------------
group_n = {r["host_group"]: r["samples" + TWIN] for r in read(f"{LC}/by_host_group.tsv") if r["gene_set"] == GENE_SET}
rs_group = {(r["host_group"], r["gene"]): r for r in read(f"{RS}/by_host_group.tsv")}

cells = {}
for r in s8a:
    cells.setdefault((r["host_group"], r["gene"]), []).append(r)

s8b = []
for (group, gene), rows in sorted(cells.items()):
    n_rs = sum(r["read_supported"] for r in rows)
    sup = rs_group.get((group, gene))
    if n_rs != (int(sup["samples"]) if sup else 0):
        sys.exit(f"{group} {gene}: {n_rs} read-supported samples in S8a, read_supported_acquired by_host_group says "
                 f"{sup['samples'] if sup else 0}")
    contig_cpc = [float(r["coverage_per_cell_contigs"]) for r in rows if r["coverage_per_cell_contigs"] != ""]
    s8b.append({
        "host_group": group, "gene": gene, "samples": group_n[group], "samples_read_supported": n_rs,
        "samples_contig": sum(r["contig"] for r in rows), "samples_bin": sum(r["bin"] for r in rows),
        "copies_per_cell_reads_median": sup["copies_per_cell_median"] if sup else "",
        "copies_per_cell_reads_max": sup["copies_per_cell_max"] if sup else "",
        "coverage_per_cell_contigs_median": fmt(statistics.median(contig_cpc)) if contig_cpc else "",
    })
write(OUT_B, S8B, s8b)

# --- S8_columns --------------------------------------------------------------------------------------------------
LCG, RSG = f"{LC}/genes.tsv", f"{RS}/genes.tsv"
LCH, RSH = f"{LC}/by_host_group.tsv", f"{RS}/by_host_group.tsv"
CONTIG_SET = ("bacteria-only contigs (contigs whose domain call is Bacteria)" if TWIN
              else "all contigs, bacterial and non-bacterial")
DICT = [
    ("S8a_acquired_three_levels.tsv", "host_group",
     "Host group of the animal: mallard, nathusius_bat, blackbird or wood_pigeon.", f"{LCG} host_group"),
    ("S8a_acquired_three_levels.tsv", "run_accession",
     "Sequencing run the sample was measured in; the key of the row together with `gene`.", f"{LCG} run_accession"),
    ("S8a_acquired_three_levels.tsv", "sample_id", "Sample name of the run.", f"{LCG} sample_id"),
    ("S8a_acquired_three_levels.tsv", "gene",
     "Headline acquired resistance gene unit of the `resistome_acquired` gene set (curated MEGARes and ResFinder "
     "names folded to one unit per gene).", f"{LCG} gene, gene_set=resistome_acquired"),
    ("S8a_acquired_three_levels.tsv", "read_supported",
     "1 if the gene is called from the reads and passes the read-supported filter (both databases agree and the "
     "reference coverage threshold is met), 0 otherwise.", f"{RSG} read_supported"),
    ("S8a_acquired_three_levels.tsv", "read_supported_databases",
     "Databases behind the read-supported call, empty when read_supported is 0.", f"{RSG} databases"),
    ("S8a_acquired_three_levels.tsv", "contig",
     f"1 if the gene is on an assembled contig of this sample, counting {CONTIG_SET}.", f"{LCG} contigs{TWIN}"),
    ("S8a_acquired_three_levels.tsv", "bin",
     f"1 if the gene is on a contig that was binned into one of the 517 analysis-set bins, counting {CONTIG_SET}.",
     f"{LCG} bins{TWIN}"),
    ("S8a_acquired_three_levels.tsv", "copies_per_cell_reads",
     "Gene copies per bacterial cell from the reads, empty when read_supported is 0.", f"{RSG} copies_per_cell"),
    ("S8a_acquired_three_levels.tsv", "coverage_per_cell_contigs",
     "Contig coverage per bacterial cell of the gene, empty when contig is 0.",
     f"{LCG} contig_coverage_per_cell{TWIN}"),
    ("S8b_acquired_by_host_group.tsv", "host_group", "Host group, as in S8a.", "S8a"),
    ("S8b_acquired_by_host_group.tsv", "gene", "Gene unit, as in S8a.", "S8a"),
    ("S8b_acquired_by_host_group.tsv", "samples",
     "Animals in the host group that the gene could have been found in; the same for every gene of the group.",
     f"{LCH} samples{TWIN}"),
    ("S8b_acquired_by_host_group.tsv", "samples_read_supported",
     "Animals of the group with a read-supported call of the gene; checked against the read-supported table.",
     f"S8a read_supported, checked against {RSH} samples"),
    ("S8b_acquired_by_host_group.tsv", "samples_contig",
     "Animals of the group with the gene on a contig.", "S8a contig"),
    ("S8b_acquired_by_host_group.tsv", "samples_bin",
     "Animals of the group with the gene in a bin.", "S8a bin"),
    ("S8b_acquired_by_host_group.tsv", "copies_per_cell_reads_median",
     "Median copies per cell over the read-supported animals of the group, empty when there are none.",
     f"{RSH} copies_per_cell_median"),
    ("S8b_acquired_by_host_group.tsv", "copies_per_cell_reads_max",
     "Largest copies per cell over the same animals.", f"{RSH} copies_per_cell_max"),
    ("S8b_acquired_by_host_group.tsv", "coverage_per_cell_contigs_median",
     "Median contig coverage per cell over the animals of the group with a contig call, empty when there are none.",
     "S8a coverage_per_cell_contigs"),
]
with open(OUT_COLS, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["table", "column", "description", "source"])
    w.writerows(DICT)

print(f"S8a {len(s8a)} rows, S8b {len(s8b)} rows, S8_columns {len(DICT)} rows "
      f"(bacteria_only={S['bacteria_only']})")
