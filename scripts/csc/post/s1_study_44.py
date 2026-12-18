"""Patch 44: `study` (the BioProject of the run) after `run_accession` in the read-free S1 and its column descriptions.

  s1_study_44.py <view sheet.tsv> <S1.tsv> <S1.columns.tsv>

The study is the study column of config/csc/samples.tsv, which `view.py context` carries into the view's sheet.tsv.
Both files are rewritten in place; nothing else in them changes. A run of S1 without a study, or a run S1 has twice,
stops the step. Called by post_xe_s1 after `readfree_view.py s1`, so that Table 1 (animals per study) can be counted
from S1. Standard library only.
"""
import csv
import os
import sys

DESCRIPTION = ("study", "Study of the run (BioProject accession), as in the sample sheet.", "config/csc/samples.tsv study")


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


def main(sheet_path, s1_path, columns_path):
    _, sheet = rd(sheet_path)
    study = {r["run_accession"]: r.get("study", "") for r in sheet}
    cols, rows = rd(s1_path)
    if "study" in cols:
        sys.exit(f"{s1_path} already has a study column")
    runs = [r["run_accession"] for r in rows]
    if len(set(runs)) != len(runs):
        sys.exit(f"{s1_path}: a run is in S1 twice")
    missing = sorted(r for r in runs if not study.get(r))
    if missing:
        sys.exit(f"S1: {len(missing)} run(s) without a study in {sheet_path} (the study column of "
                 f"config/csc/samples.tsv): {', '.join(missing[:5])}")
    for r in rows:
        r["study"] = study[r["run_accession"]]
    cols.insert(cols.index("run_accession") + 1, "study")
    write(s1_path, cols, rows)
    dcols, dic = rd(columns_path)
    i = next(n for n, r in enumerate(dic) if r["column"] == "run_accession")
    dic.insert(i + 1, dict(zip(dcols, DESCRIPTION)))
    write(columns_path, dcols, dic)
    studies = sorted(set(study[r] for r in runs))
    print(f"S1: study added for {len(rows)} runs of {len(studies)} studies: {', '.join(studies)}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
