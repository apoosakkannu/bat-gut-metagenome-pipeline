"""Supplementary Table S7j, the complete vertebrate-disease bacteria table.

Output (under supplement/):
- S7j_host_disease_all.tsv: every row of docs/host_disease_bacteria_existing.tsv (one row per sample x taxon with
  at least one non-zero evidence route), all columns, with two bin-count columns added at the end:
  * `analysis_bins_n`: the high- or medium-quality Stage 3m analysis bins behind the row, counted here by looking
    every identifier of `bin_ids` up in the binning analysis set (results/stage3m_binning/analysis/all/bins.tsv).
    It is the same count as `bins_n`, recomputed from the analysis set rather than copied; the script stops if the
    two disagree or if a listed bin is not in the analysis set.
  * `sample_analysis_bins_n`: all high- or medium-quality analysis bins of the row's run, whatever their taxon.
    The denominator of analysis_bins_n, the same on every row of a run.
- S7j_columns.tsv: column dictionary. The descriptions of the shared columns are taken from the S7d rows of
  S7_columns.tsv, so S7d and S7j can never describe the same column differently.

S7d is the bin-backed subset of this table; S7j is the whole of it. Joins existing tables only; nothing is
recomputed.

usage: supplement_s7j.py @<settings file> <out dir>
"""
import csv
import json
import sys

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
OUT = sys.argv[2]
NEW = {
    "analysis_bins_n": "High- or medium-quality Stage 3m analysis bins behind the row, counted from the binning "
                       "analysis set (results/stage3m_binning/analysis/all/bins.tsv) over the identifiers of "
                       "bin_ids; equal to bins_n, which the build checks.",
    "sample_analysis_bins_n": "High- or medium-quality analysis bins of the run, all taxa; the denominator of "
                              "analysis_bins_n and the same on every row of a run.",
}


def read(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return reader.fieldnames, list(reader)


# --- the analysis set -------------------------------------------------------------------------------------------

bin_fields, bin_rows = read(S["bins"])
analysis_bins = {f"{r['run_accession']}_{r['bin']}" for r in bin_rows}
if len(analysis_bins) != len(bin_rows):
    sys.exit(f"{S['bins']}: {len(bin_rows)} rows but {len(analysis_bins)} distinct run/bin identifiers")
if len(bin_rows) != S["expected_analysis_bins"]:
    sys.exit(f"{S['bins']}: {len(bin_rows)} bins, expected {S['expected_analysis_bins']}")
bad_quality = sorted({r["quality"] for r in bin_rows} - set(S["analysis_qualities"]))
if bad_quality:
    sys.exit(f"{S['bins']}: unexpected bin qualities {bad_quality}")
per_run = {}
for r in bin_rows:
    per_run[r["run_accession"]] = per_run.get(r["run_accession"], 0) + 1

# --- S7j: every host-disease row -------------------------------------------------------------------------------

fields, rows = read(S["host_disease"])
if len(rows) != S["expected_rows"]:
    sys.exit(f"{S['host_disease']}: {len(rows)} rows, expected {S['expected_rows']}")
for r in rows:
    ids = [b for b in (r["bin_ids"] or "").split(";") if b]
    missing = [b for b in ids if b not in analysis_bins]
    if missing:
        sys.exit(f"{r['run_accession']} / {r['taxon']}: bin(s) {missing} are not in the analysis set")
    if len(ids) != int(r["bins_n"] or 0):
        sys.exit(f"{r['run_accession']} / {r['taxon']}: bins_n {r['bins_n']} but {len(ids)} bin_ids")
    r["analysis_bins_n"] = len(ids)
    r["sample_analysis_bins_n"] = per_run.get(r["run_accession"], 0)
out_fields = list(fields) + list(NEW)
with open(f"{OUT}/S7j_host_disease_all.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, out_fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

# --- the dictionary, shared columns described as in S7d --------------------------------------------------------

s7d = {r["column"]: r["description"] for r in read(S["s7_columns"])[1] if r["table"] == S["s7d_table"]}
missing = [c for c in fields if c not in s7d]
if missing:
    sys.exit(f"{S['s7_columns']}: no {S['s7d_table']} description for {missing}")
with open(f"{OUT}/S7j_columns.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["table", "column", "description", "source"])
    for c in out_fields:
        source = S["bins"] if c in NEW else S["host_disease"]
        w.writerow(["S7j_host_disease_all.tsv", c, NEW.get(c) or s7d[c], source])

with_bins = sum(r["analysis_bins_n"] > 0 for r in rows)
print(f"S7j_host_disease_all.tsv: {len(rows)} rows, {with_bins} with at least one analysis bin, "
      f"{len(out_fields)} columns")
print(f"S7j_columns.tsv: {len(out_fields)} rows")
