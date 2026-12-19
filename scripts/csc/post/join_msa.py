"""Join the GTDB-Tk bac120 marker alignments of several GTDB-Tk job sets of one CSC set (ALL and ALL_deep_last) into
the one alignment the first manuscript's bin_phylogeny_msa.py reads, and their summary tables.

GTDB-Tk writes align/gtdbtk.bac120.msa.fasta.gz with the user bins of its run and every GTDB reference genome, in the
columns of the release's bac120 mask. Two runs on the same release and version give the same columns, so the join is a
concatenation: every user bin once, every reference once. The script stops if the alignments differ in length, if a
sequence id occurs in two of them with different sequences, or if the summaries' columns differ.

usage: python -I join_msa.py <out msa.fasta.gz> <out summary.tsv> <out report.tsv> <GTDB-Tk out dir>...
       (each out dir: align/gtdbtk.bac120.msa.fasta.gz and gtdbtk.bac120.summary.tsv; an archaeal summary is added to
       the summary table when present)
"""
import csv
import gzip
import os
import sys

out_msa, out_summary, out_report, dirs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
dirs = [d for d in dirs if os.path.isdir(d)]
if not dirs:
    sys.exit("no GTDB-Tk out folder")


def fasta(path):
    name, seq = None, []
    with gzip.open(path, "rt") as h:
        for line in h:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].rstrip("\n"), []  # full header: GTDB-Tk puts the reference taxonomy after the id
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


seqs, origin, width, report = {}, {}, None, []
for d in dirs:
    n_new = n_same = 0
    for header, s in fasta(f"{d}/align/gtdbtk.bac120.msa.fasta.gz"):
        name = header  # the whole header line is the key, so a reference's taxonomy travels with it
        if width is None:
            width = len(s)
        if len(s) != width:
            sys.exit(f"{d}: {name} has {len(s)} alignment columns, {width} in {dirs[0]}")
        if name in seqs:
            if seqs[name] != s:
                sys.exit(f"{name} differs between {origin[name]} and {d}")
            n_same += 1
            continue
        seqs[name], origin[name] = s, d
        n_new += 1
    report.append({"gtdbtk_out": d, "sequences_added": n_new, "sequences_already_present": n_same})
with gzip.open(out_msa, "wt", compresslevel=6) as o:
    for name, s in seqs.items():
        o.write(f">{name}\n{s}\n")
cols, rows = None, []
for d in dirs:
    for tab in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv"):
        p = f"{d}/{tab}"
        if not os.path.exists(p):
            continue
        with open(p, newline="") as h:
            r = csv.DictReader(h, delimiter="\t")
            cols = cols or r.fieldnames
            if r.fieldnames != cols:
                sys.exit(f"{p}: columns differ from the first summary")
            rows += list(r)
with open(out_summary, "w", newline="") as h:
    w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(out_report, "w", newline="") as h:
    w = csv.DictWriter(h, ["gtdbtk_out", "sequences_added", "sequences_already_present"], delimiter="\t",
                       lineterminator="\n")
    w.writeheader()
    w.writerows(report)
print(f"{len(seqs)} sequences x {width} columns from {len(dirs)} GTDB-Tk set(s); {len(rows)} summary rows")
