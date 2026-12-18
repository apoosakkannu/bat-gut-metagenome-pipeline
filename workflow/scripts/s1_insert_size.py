"""S1 with the insert size of each library, read from the Stage 2 fastp reports.

fastp (rule fastp, workflow/rules/sample_path.smk) estimates the insert size of a read pair from the overlap of its
two reads. Its report gives `insert_size.peak` (the most frequent insert size) and `insert_size.histogram` (pairs per
insert size, 0 bp upwards), plus `insert_size.unknown` (pairs whose reads do not overlap, so their insert is longer
than the two reads can measure). The report has no mean; the mean here is computed from the histogram and therefore
covers only the overlapping pairs.

usage: s1_insert_size.py <fastp runs dir> <per-library out tsv> <S1 tsv> <S1 columns tsv> <S1 out tsv> <S1 columns out>
       [<S1 tsv> <S1 columns tsv> <S1 out tsv> <S1 columns out> ...]
<fastp runs dir>/<run>/fastp.json is read for every run of the first S1 table.
"""
import csv
import hashlib
import json
import statistics
import sys

runs_dir, per_lib = sys.argv[1:3]
sets = [sys.argv[i:i + 4] for i in range(3, len(sys.argv), 4)]
NEW = [("insert_size_peak_bp", "Insert size peak of the library (bp): the most frequent insert size in the fastp report "
        "of Stage 2 (`insert_size.peak`), estimated from read pairs whose two reads overlap.", "Stage 2 fastp.json"),
       ("insert_size_mean_bp", "Mean insert size of the library (bp), computed from the fastp insert-size histogram "
        "(`insert_size.histogram`); fastp reports no mean. It covers only pairs whose reads overlap; pairs with longer "
        "inserts (`insert_size.unknown`) are not in it, so it underestimates the mean of the whole library.",
        "Stage 2 fastp.json")]

rows0 = list(csv.DictReader(open(sets[0][0]), delimiter="\t"))
lib = {}
for r in rows0:
    p = f"{runs_dir}/{r['run_accession']}/fastp.json"
    raw = open(p, "rb").read()
    i = json.loads(raw)["insert_size"]
    h = i["histogram"]
    n = sum(h)
    lib[r["run_accession"]] = {
        "run_accession": r["run_accession"], "sample_id": r["sample_id"], "group": r["group"],
        "insert_size_peak_bp": i["peak"], "insert_size_mean_bp": f"{sum(k * c for k, c in enumerate(h)) / n:.1f}",
        "pairs_with_overlap": n, "pairs_without_overlap": i["unknown"],
        "share_with_overlap": f"{n / (n + i['unknown']):.4f}", "fastp_json_sha256": hashlib.sha256(raw).hexdigest()}
with open(per_lib, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(next(iter(lib.values()))), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(lib.values())

for s1, s1c, out, outc in sets:
    rows = list(csv.DictReader(open(s1), delimiter="\t"))
    cols = list(rows[0]) + [c for c, _, _ in NEW]
    for r in rows:
        for c, _, _ in NEW:
            r[c] = lib[r["run_accession"]][c]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    crows = list(csv.reader(open(s1c), delimiter="\t"))
    with open(outc, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerows(crows)
        w.writerows([c, d, src][:len(crows[0])] for c, d, src in NEW)
    assert [r[0] for r in csv.reader(open(outc), delimiter="\t")][1:] == cols, out

pk = [v["insert_size_peak_bp"] for v in lib.values()]
mn = [float(v["insert_size_mean_bp"]) for v in lib.values()]
sh = [float(v["share_with_overlap"]) for v in lib.values()]
print(f"{len(lib)} libraries; peak median {statistics.median(pk)} (range {min(pk)}-{max(pk)}) bp; "
      f"histogram mean median {statistics.median(mn):.1f} (range {min(mn)}-{max(mn)}) bp; "
      f"pairs with overlap median {statistics.median(sh):.3f} (range {min(sh)}-{max(sh)})")
