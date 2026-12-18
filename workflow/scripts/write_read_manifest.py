"""Merge per-run download records into the read manifest.

Fails if any expected FASTQ file is missing, empty, or differs in size from
its record, or if an ENA-sourced file has no matching ENA md5.
"""

import csv
import os
import shutil
import sys


def main(smk):
    rows, problems = [], []
    for record in smk.input.records:
        with open(record, newline="") as handle:
            rows.extend(csv.DictReader(handle, delimiter="\t"))
    expected = set(smk.input.r1) | set(smk.input.r2)
    seen = {row["path"] for row in rows}
    for path in sorted(expected - seen):
        problems.append(f"no download record for {path}")
    for row in rows:
        path = row["path"]
        if not os.path.exists(path):
            problems.append(f"missing: {path}")
            continue
        size = os.path.getsize(path)
        if size == 0:
            problems.append(f"empty: {path}")
        if str(size) != row["bytes"]:
            problems.append(f"size changed since download: {path} ({size} vs {row['bytes']})")
        if row["source"] == "ENA" and row["md5"] != row["ena_md5"]:
            problems.append(f"md5 differs from ENA: {path}")
    if problems:
        sys.exit("read manifest check failed:\n" + "\n".join(problems))

    rows.sort(key=lambda r: (r["run_accession"], r["mate"]))
    columns = list(rows[0].keys())
    with open(smk.output.manifest, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    shutil.copyfile(smk.output.manifest, smk.output.provenance_copy)
    print(f"{len(rows)} files from {len(smk.input.records)} runs, all present and non-empty")


if __name__ == "__main__":
    with open(snakemake.log[0], "w") as log_handle:
        sys.stdout = sys.stderr = log_handle
        main(snakemake)
