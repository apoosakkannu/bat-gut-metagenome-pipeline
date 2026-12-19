#!/usr/bin/env python3
"""Item 1c: contigs >= 1.5 kb assigned to the named species or to family Erwiniaceae,
split by whether the contig is in a bin. Set B, B-clean-density applied."""
import csv, gzip, os, re, sys
from collections import defaultdict

S3C = "/home/resi/workspace/.resi/work/birds-bat-s3c-1117/out"
BINS = "/home/resi/workspace/.resi/work/birds-bat-s3b-1117/repo/results/stage3m_binning/runs"
EXPORT, OUTDIR = sys.argv[1], sys.argv[2]
MIN_BP = 1500

NAMED = ["Erwinia persicina", "Erwinia rhapontici", "Erwinia aphidicola", "Erwinia tasmaniensis",
         "Pantoea agglomerans", "Pantoea ananatis", "Pseudomonas syringae", "Clavibacter michiganensis"]

def subtree_taxids(report, root_name):
    """taxids at or below root_name, using the report's two-space indentation."""
    out, depth_root, collecting = set(), None, False
    for line in open(report):
        p = line.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        name = p[5]
        ind = len(name) - len(name.lstrip(" "))
        nm = name.strip()
        if collecting and ind <= depth_root:
            collecting = False
        if nm == root_name:
            depth_root, collecting = ind, True
        if collecting:
            out.add(p[4])
    return out

def named_taxids(report):
    out = {}
    for line in open(report):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 6 and p[5].strip() in NAMED:
            out[p[5].strip()] = p[4]
    return out

# union of Erwiniaceae subtree taxids and the named-species taxids over all runs
erw, named = set(), {}
runs = sorted(d for d in os.listdir(S3C) if d.startswith("SRR"))
for run in runs:
    rep = os.path.join(S3C, run, "kraken2", "report.txt")
    if os.path.exists(rep):
        erw |= subtree_taxids(rep, "Erwiniaceae")
        named.update(named_taxids(rep))
named_ids = {v: k for k, v in named.items()}
sys.stderr.write(f"Erwiniaceae subtree taxids: {len(erw)}; named species resolved: {len(named)}\n")

# contigs dropped by B-clean-density
dropped = set()
dg = os.path.join(EXPORT, "docs/contig_rules/density_grade_contigs.tsv")
for r in csv.DictReader(open(dg), delimiter="\t"):
    if r["kept_B_clean_density"] == "no":
        dropped.add((r["run_accession"], r["contig"]))

samples = {s["run_accession"]: s for s in
           csv.DictReader(open(os.path.join(EXPORT, "supplement/S1_samples_508_cleaned_v2.tsv")), delimiter="\t")}

per_contig, per_animal = [], []
for run, s in samples.items():
    kt = os.path.join(S3C, run, "kraken2", "contigs.tsv.gz")
    if not os.path.exists(kt):
        continue
    # contig -> bin
    cbin = {}
    bdir = os.path.join(BINS, run, "refined_bins")
    if os.path.isdir(bdir):
        for fa in sorted(os.listdir(bdir)):
            if not fa.endswith(".fa"):
                continue
            b = fa[:-3]
            for line in open(os.path.join(bdir, fa)):
                if line.startswith(">"):
                    cbin[line[1:].split()[0]] = b
    agg = defaultdict(lambda: [0, 0, 0, 0])  # key -> [n_unbinned, bp_unbinned, n_binned, bp_binned]
    with gzip.open(kt, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4 or p[0] != "C":
                continue
            contig, label, length = p[1], p[2], int(p[3])
            if length < MIN_BP:
                continue
            m = re.search(r"\(taxid (\d+)\)$", label)
            if not m:
                continue
            taxid = m.group(1)
            is_named = taxid in named_ids
            if not (is_named or taxid in erw):
                continue
            if (run, contig) in dropped:
                continue
            key = named_ids[taxid] if is_named else "Erwiniaceae (other, family level or below)"
            b = cbin.get(contig, "")
            a = agg[key]
            if b:
                a[2] += 1; a[3] += length
            else:
                a[0] += 1; a[1] += length
            per_contig.append(dict(
                run_accession=run, sample_id=s["sample_id"], host=s["host"], host_group=s["group"],
                contig=contig, contig_bp=length, kraken2_label=label.rsplit(" (taxid", 1)[0],
                ncbi_taxid=taxid, taxon_group=key, bin=b, in_bin=("yes" if b else "no")))
    for key, a in sorted(agg.items()):
        per_animal.append(dict(
            run_accession=run, sample_id=s["sample_id"], host=s["host"], host_group=s["group"],
            taxon_group=key, contigs_not_in_a_bin=a[0], bp_not_in_a_bin=a[1],
            contigs_in_a_bin=a[2], bp_in_a_bin=a[3],
            contigs_total=a[0] + a[2], bp_total=a[1] + a[3]))

def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

write(os.path.join(OUTDIR, "T1c_contigs_erwiniaceae_per_contig.tsv"), per_contig)
write(os.path.join(OUTDIR, "T1c_contigs_erwiniaceae_per_animal.tsv"), per_animal)
print("contigs", len(per_contig), "animal x taxon rows", len(per_animal))
