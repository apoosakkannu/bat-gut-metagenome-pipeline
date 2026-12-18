"""Check the host-free pair files of a run. Called by check_host_free.

Both files must exist and be non-empty, hold the same number of reads, and
that number must equal `hostfree_pairs` in the host table (pairs in the BAM
with both reads unmapped).
"""

import csv
import os
import sys

sys.path.insert(0, "workflow/scripts")
from check_reads import count_reads  # noqa: E402


def main(smk):
    r1, r2 = count_reads(smk.input.r1), count_reads(smk.input.r2)
    with open(smk.input.shares, newline="") as handle:
        expected = float(next(csv.DictReader(handle, delimiter="\t"))["hostfree_pairs"])
    checks = [("r1_equals_r2", r1 == r2), ("equals_host_table", r1 == expected)]
    with open(smk.output.checks, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["run_accession", "hostfree_r1", "hostfree_r2", "host_table_pairs",
                         *[name for name, _ in checks]])
        writer.writerow([smk.wildcards.run, r1, r2, int(expected),
                         *["pass" if ok else "FAIL" for _, ok in checks]])
    failed = [name for name, ok in checks if not ok]
    if failed:
        os.replace(smk.output.checks, smk.output.checks + ".failed")
        sys.exit(f"{smk.wildcards.run}: host-free checks failed: {failed}")
    print(f"host-free pairs: {r1}", flush=True)


if __name__ == "__main__":
    log_fd = os.open(snakemake.log[0], os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
    os.dup2(log_fd, 1)
    os.dup2(log_fd, 2)
    main(snakemake)
