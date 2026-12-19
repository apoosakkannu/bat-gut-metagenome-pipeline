#!/usr/bin/env python3
"""Collect 16S rRNA genes found by barrnap in (a) the selected bins and
(b) the Erwiniaceae / named-species contigs of item 1c, into one FASTA."""
import csv, os, sys
from collections import defaultdict

W = sys.argv[1]
S3C = "/home/resi/workspace/.resi/work/birds-bat-s3c-1117/out"

def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name: yield name, "".join(buf)
                name, buf = line[1:].rstrip("\n"), []
            else:
                buf.append(line.strip())
    if name: yield name, "".join(buf)

out = open(os.path.join(W, "out", "sixteenS_candidates.fasta"), "w")
meta = []

# (a) bins
bd = os.path.join(W, "out", "barrnap")
for f in sorted(os.listdir(bd)):
    if not f.endswith(".rrna.fa"): continue
    binid = f[:-len(".rrna.fa")]
    for name, seq in read_fasta(os.path.join(bd, f)):
        if not name.startswith("16S"): continue
        contig = name.split(":")[-3] if ":" in name else ""
        sid = f"BIN|{binid}|{name.split(':')[0]}|{len(seq)}"
        out.write(f">{sid}\n{seq}\n")
        meta.append(dict(seq_id=sid, source="bin", bin_id=binid, run_accession=binid.split("__")[0],
                         contig=contig, length_bp=len(seq), barrnap_note=name))
# (b) contigs of item 1c
rows = list(csv.DictReader(open(os.path.join(W, "out", "T1c_contigs_erwiniaceae_per_contig.tsv")), delimiter="\t"))
byrun = defaultdict(dict)
for r in rows:
    byrun[r["run_accession"]][r["contig"]] = r
os.makedirs(os.path.join(W, "work", "contigfa"), exist_ok=True)
for run, want in byrun.items():
    asm = os.path.join(S3C, run, "megahit", "asm", f"{run}.contigs.fa")
    if not os.path.exists(asm): continue
    p = os.path.join(W, "work", "contigfa", f"{run}.fa")
    with open(p, "w") as fh:
        for name, seq in read_fasta(asm):
            cid = name.split()[0]
            if cid in want:
                fh.write(f">{cid}\n{seq}\n")
print("contig fastas written for", len(byrun), "runs")
out.close()
with open(os.path.join(W, "out", "_sixteenS_bin_meta.tsv"), "w", newline="") as fh:
    if meta:
        w = csv.DictWriter(fh, fieldnames=list(meta[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(meta)
print("bin 16S sequences:", len(meta))
