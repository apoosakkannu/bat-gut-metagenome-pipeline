"""Cleaned data for all main-text numbers: the steps of rules/blank_read_removal.smk that run on the `safe`-cleaned
reads and the cleaned cell equivalents. One subcommand per step; `settings` is the JSON of BRRC_SETTINGS.

Subcommands
  phibase_subtract   the PHI-base read hits of a cleaned run: the hits of the whole run without the rows whose query
                     is a removed read, checked against a DIAMOND run on the removed reads themselves.
"""
import csv, gzip, json, os, sys


def read_names(fastq):
    """Read identifiers of a FASTQ file, without the /1 /2 or ` 1:N:...` mate suffix."""
    names = set()
    with gzip.open(fastq, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                names.add(line[1:].split()[0].rsplit("/", 1)[0])
    return names


def rows(path):
    with open(path) as fh:
        for line in fh:
            if line.strip():
                yield line.rstrip("\n").split("\t")


def phibase_subtract(st, run, out_counts):
    src = f"{st['source_results']}/stage3f_virulence/runs/{run}/phibase_reads"
    rem_dir = f"{st['work']}/phibase_removed/{run}"
    out_dir = f"{st['work']}/virulence/runs/{run}/phibase_reads"
    os.makedirs(out_dir, exist_ok=True)
    removed = read_names(f"{st['work_dir']}/runs/{st['method']}/{run}/removed_1.fastq.gz")
    counts = []
    for m in (1, 2):
        kept, dropped = [], []
        for r in rows(f"{src}/{run}.phibase_{m}.tsv"):
            (dropped if r[0].split()[0].rsplit("/", 1)[0] in removed else kept).append(r)
        with open(f"{out_dir}/{run}.phibase_{m}.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerows(kept)
        # The same hits, found again by DIAMOND on the removed reads only.
        direct = [r for r in rows(f"{rem_dir}/{run}.phibase_{m}.tsv")]
        d_keys = {(r[0], r[1]) for r in direct}
        s_keys = {(r[0], r[1]) for r in dropped}
        counts.append({
            "run_accession": run, "mate": m,
            "hits_before": len(kept) + len(dropped), "hits_after": len(kept),
            "hits_subtracted": len(dropped), "hits_on_removed_reads": len(direct),
            "subtracted_not_found_again": len(s_keys - d_keys),
            "found_again_not_subtracted": len(d_keys - s_keys),
        })
    with open(out_counts, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(counts[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(counts)
    for c in counts:
        print(c)


def main():
    cmd, settings, rest = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3:]
    if cmd == "phibase_subtract":
        phibase_subtract(settings, *rest)
    else:
        raise SystemExit(f"unknown subcommand {cmd}")


if __name__ == "__main__":
    main()
