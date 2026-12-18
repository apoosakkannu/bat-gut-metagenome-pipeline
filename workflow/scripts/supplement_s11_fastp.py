"""S11a with two fastp columns per public bat sample, and the S11 column dictionary with their two lines.

    python -I workflow/scripts/supplement_s11_fastp.py <public_bats results dir> supplement/S11a_public_bat_samples.tsv \
        supplement/S11_columns.tsv docs/fastp_public_bats/fastp_public_bats_per_sample.tsv \
        supplement/S11a_public_bat_samples_fastp.tsv supplement/S11_columns_fastp.tsv

Reads <results dir>/<sample>/fastp.json (rule `public_bats_fastp`) for every S11a sample and inserts, after
`read_pairs_kept`:
- fastp_reads_removed_pct = 100 x (before_filtering.total_reads - after_filtering.total_reads)
  / before_filtering.total_reads
- fastp_adapter_trimmed_reads_pct = 100 x adapter_cutting.adapter_trimmed_reads / before_filtering.total_reads
(fields of `summary` and `adapter_cutting`; reads = read 1 + read 2). Every other S11a column and value is copied
unchanged. The script stops if `read_pairs_kept` differs from after_filtering.total_reads / 2, or if a value differs
from docs/fastp_public_bats/fastp_public_bats_per_sample.tsv (commit 37c79c7).
"""
import csv
import json
import sys
from pathlib import Path

AFTER = "read_pairs_kept"
SOURCE = "results/public_bats/<sample>/fastp.json"
NEW = {
    "fastp_reads_removed_pct": "Reads removed by fastp, % of the reads entering fastp: 100 x (before_filtering."
    "total_reads - after_filtering.total_reads) / before_filtering.total_reads (read 1 + read 2; fastp 0.24.0, "
    "same options as the Stage 2 libraries).",
    "fastp_adapter_trimmed_reads_pct": "Reads with adapter sequence trimmed by fastp, % of the reads entering fastp: "
    "100 x adapter_cutting.adapter_trimmed_reads / before_filtering.total_reads (read 1 + read 2; --detect_adapter_for_pe: "
    "by read-pair overlap and by any adapter sequence fastp detects; trimmed reads stay unless a filter removes them).",
}


def read(path):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames, list(r)


def write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def main(results, s11a, columns, docs_table, out_a, out_cols):
    cols, rows = read(s11a)
    if AFTER not in cols or set(NEW) & set(cols):
        sys.exit(f"{s11a}: expected `{AFTER}` and none of {list(NEW)}")
    at = cols.index(AFTER) + 1
    new_cols = cols[:at] + list(NEW) + cols[at:]
    docs = {r["sample"]: r for r in read(docs_table)[1]}
    out = []
    for r in rows:
        s = r["sample"]
        d = json.loads((Path(results) / s / "fastp.json").read_text())
        before = d["summary"]["before_filtering"]["total_reads"]
        after = d["summary"]["after_filtering"]["total_reads"]
        trimmed = d["adapter_cutting"]["adapter_trimmed_reads"]
        if after != 2 * int(r[AFTER]):
            sys.exit(f"{s}: fastp kept {after} reads, S11a {AFTER} = {r[AFTER]} pairs")
        removed = f"{100 * (before - after) / before:.3f}"
        adapter = f"{100 * trimmed / before:.3f}"
        ref = docs[s]
        if (removed, adapter) != (ref["reads_removed_pct"], ref["adapter_trimmed_reads_pct"]):
            sys.exit(f"{s}: {removed}/{adapter} here, {docs_table} has "
                     f"{ref['reads_removed_pct']}/{ref['adapter_trimmed_reads_pct']}")
        out.append({**r, "fastp_reads_removed_pct": removed, "fastp_adapter_trimmed_reads_pct": adapter})
    if len(out) != len(docs):
        sys.exit(f"{len(out)} S11a samples, {len(docs)} in {docs_table}")
    write(out_a, new_cols, out)

    dcols, drows = read(columns)
    name_a = Path(s11a).name
    i = next(k for k, x in enumerate(drows) if x["table"] == name_a and x["column"] == AFTER) + 1
    add = [{"table": Path(out_a).name, "column": c, "description": t, "source": SOURCE} for c, t in NEW.items()]
    # The S11a lines now describe the _fastp table, which holds every S11a column.
    drows = [{**x, "table": Path(out_a).name} if x["table"] == name_a else x for x in drows]
    write(out_cols, dcols, drows[:i] + add + drows[i:])


if __name__ == "__main__":
    main(*sys.argv[1:7])
