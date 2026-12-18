"""Align, trim and build one maximum-likelihood gene tree per marker.

MAFFT `--auto --anysymbol` (the repository's alignment setting), then a gap-column trim, then
IQ-TREE with ModelFinder and 1,000 ultrafast bootstrap replicates.

The trim is done here rather than with trimAl, which this machine has no package manager to install:
a column is kept when at most `max_gap_fraction` of its residues are gaps, which is what
`trimal -gt <1 - max_gap_fraction>` does. No sequence is ever removed, so every accepted hit stays
in its tree and the per-marker sequence count is the count of the collected set.

usage: trees.py <settings json> <out dir> [marker ...]
"""
import csv
import json
import os
import subprocess
import sys

MAX_GAP_FRACTION = 0.5
MIN_COLUMNS = 50
SEED = 20261125


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].strip(), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def trim(records):
    """Drop every alignment column with more than MAX_GAP_FRACTION gaps."""
    n = len(records)
    width = len(records[0][1])
    if any(len(s) != width for _, s in records):
        raise SystemExit("the alignment is ragged")
    keep = [i for i in range(width)
            if sum(1 for _, s in records if s[i] == "-") / n <= MAX_GAP_FRACTION]
    return [(name, "".join(s[i] for i in keep)) for name, s in records], width, len(keep)


def main():
    settings, outdir = sys.argv[1], sys.argv[2]
    cfg = json.load(open(settings))
    only = set(sys.argv[3:])
    nice = cfg["nice"]
    threads = str(cfg["threads"])

    markers = [r["marker"] for r in csv.DictReader(
        open(f"{outdir}/marker_summary.tsv"), delimiter="\t")]
    if only:
        markers = [m for m in markers if m in only]

    for d in ("alignments", "trimmed", "trees", "logs"):
        os.makedirs(f"{outdir}/{d}", exist_ok=True)

    rows = []
    for marker in markers:
        faa = f"{outdir}/sequences/{marker}.faa"
        aln = f"{outdir}/alignments/{marker}.aln.faa"
        trimmed = f"{outdir}/trimmed/{marker}.trim.faa"
        prefix = f"{outdir}/trees/{marker}"

        with open(aln, "w") as fh, open(f"{outdir}/logs/{marker}.mafft.log", "w") as log:
            subprocess.run(nice + [cfg["mafft"], "--auto", "--anysymbol",
                                   "--thread", threads, faa],
                           stdout=fh, stderr=log, check=True)
        records = list(read_fasta(aln))
        kept, width, ncols = trim(records)
        if ncols < MIN_COLUMNS:
            raise SystemExit(f"{marker}: only {ncols} columns survive the trim")
        write_fasta(trimmed, kept)

        with open(f"{outdir}/logs/{marker}.iqtree.log", "w") as log:
            subprocess.run(nice + [cfg["iqtree2"], "-s", trimmed, "-m", "MFP",
                                   "-B", "1000", "-alrt", "1000", "-T", threads,
                                   "-seed", str(SEED), "-pre", prefix, "-redo"],
                           stdout=log, stderr=subprocess.STDOUT, check=True)

        model = ""
        for line in open(f"{prefix}.iqtree"):
            if line.startswith("Model of substitution:"):
                model = line.split(":", 1)[1].strip()
                break
        rows.append(dict(marker=marker, sequences=len(records), aligned_columns=width,
                         trimmed_columns=ncols, model=model))
        print(f"{marker}: {len(records)} seqs, {width} -> {ncols} columns, model {model}",
              flush=True)

    with open(f"{outdir}/tree_build.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, ["marker", "sequences", "aligned_columns", "trimmed_columns",
                                "model"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
