"""Checksums of the existing outputs of the heavy steps (assembly, binning, Kraken2), which the manuscript workflow
covers by a dry run instead of a rerun.

One row per file matched by config/manuscript.yaml `heavy:` globs: step, path, bytes, mtime (UTC), sha256. Files are
hashed with <threads> worker processes.

usage: manuscript_heavy_checksums.py <spec json> <threads> <out.tsv>
"""
import csv
import datetime as dt
import glob
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    spec = json.load(open(sys.argv[1]))
    threads, out_path = int(sys.argv[2]), sys.argv[3]
    jobs = []
    for h in spec["heavy"]:
        pattern = h["glob"]
        matched = sorted(p for p in glob.glob(pattern) if os.path.isfile(p))
        if not matched:
            sys.exit(f"heavy glob {pattern} ({h['step']}) matches no file")
        jobs += [(h["step"], p) for p in matched]
    with ProcessPoolExecutor(max_workers=threads) as ex:
        digests = list(ex.map(sha256, [p for _, p in jobs], chunksize=4))
    with open(out_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["step", "path", "bytes", "mtime_utc", "sha256"])
        for (step, p), d in zip(jobs, digests):
            st = os.stat(p)
            w.writerow([step, p, st.st_size,
                        dt.datetime.fromtimestamp(st.st_mtime, dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), d])
    print(f"wrote {out_path}: {len(jobs)} files")


if __name__ == "__main__":
    main()
