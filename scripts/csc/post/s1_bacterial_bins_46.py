"""Patch 46: the bacterial bins of each run, by CheckM2 quality, in the read-free S1 and its column descriptions.

  s1_bacterial_bins_46.py <S4_bins.tsv> <S1.tsv> <S1.columns.tsv>

S4_bins.tsv is the S4 the paper numbers as Table S4 (patch 10's filtered S4: the bins the leaving-out rules drop are not
in it). A bin counts when its `bacterial` column is yes (GTDB-Tk domain Bacteria and not flagged as not bacterial), so
archaeal bins and flagged bins are not counted. Three columns go after bins_low_quality:
bacterial_bins_high_quality, bacterial_bins_medium_quality and bacterial_bins_low_quality; Table 1's bin row sums them.
Both files are rewritten in place; nothing else in them changes. The step stops when S1 already has the columns, when
an S4 run is not in S1, or when a run has more bacterial bins of a quality than S1 has bins of it. Called by
post_xe_s1 after s1_study_44.py. Standard library only.
"""
import csv
import os
import sys
from collections import Counter

QUALITIES = ("high", "medium", "low")
NEW = [f"bacterial_bins_{q}_quality" for q in QUALITIES]
DESCRIPTIONS = [
    (f"bacterial_bins_{q}_quality",
     f"Bacterial bins of {q} CheckM2 quality: the bins of Table S4 of this run with bacterial = yes and quality = {q} "
     "(archaeal bins and bins flagged as not bacterial are not counted; bins left out of the analysis are not in "
     "Table S4).", "Table S4 bacterial, quality")
    for q in QUALITIES]


def rd(path):
    with open(path, newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return list(r.fieldnames), list(r)


def write(path, cols, rows):
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def main(s4_path, s1_path, columns_path):
    _, s4 = rd(s4_path)
    cols, rows = rd(s1_path)
    if any(c in cols for c in NEW):
        sys.exit(f"{s1_path} already has the bacterial bin columns")
    runs = {r["run_accession"] for r in rows}
    unknown = sorted({b["run_accession"] for b in s4} - runs)
    if unknown:
        sys.exit(f"{len(unknown)} run(s) of {s4_path} are not in S1: {', '.join(unknown[:5])}")
    bad = sorted({b["quality"] for b in s4} - set(QUALITIES)) + sorted({b["bacterial"] for b in s4} - {"yes", "no"})
    if bad:
        sys.exit(f"{s4_path}: unexpected quality or bacterial values {bad}")
    n = Counter((b["run_accession"], b["quality"]) for b in s4 if b["bacterial"] == "yes")
    over = []
    for r in rows:
        for q, c in zip(QUALITIES, NEW):
            r[c] = n[(r["run_accession"], q)]
            if r[c] > int(r[f"bins_{q}_quality"] or 0):
                over.append(f"{r['run_accession']} {q}: {r[c]} bacterial of {r[f'bins_{q}_quality']}")
    if over:
        sys.exit(f"more bacterial bins than bins in S1: {'; '.join(over[:5])}")
    i = cols.index("bins_low_quality") + 1
    cols[i:i] = NEW
    write(s1_path, cols, rows)
    dcols, dic = rd(columns_path)
    j = next(k for k, r in enumerate(dic) if r["column"] == "bins_low_quality") + 1
    dic[j:j] = [dict(zip(dcols, d)) for d in DESCRIPTIONS]
    write(columns_path, dcols, dic)
    tot = {q: sum(r[c] for r in rows) for q, c in zip(QUALITIES, NEW)}
    alls = {q: sum(int(r[f"bins_{q}_quality"] or 0) for r in rows) for q in QUALITIES}
    print("S1: bacterial bins high / medium / low " + " / ".join(f"{tot[q]:,}" for q in QUALITIES)
          + f" ({sum(tot.values()):,}) of all bins " + " / ".join(f"{alls[q]:,}" for q in QUALITIES))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
