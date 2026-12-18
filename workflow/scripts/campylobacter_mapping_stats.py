"""Stage 3k: Campylobacter read mapping tables, one reference per bowtie2 index.

usage: campylobacter_mapping_stats.py <settings_json> <out_dir> [--summary-only]

Inputs (from the settings): the per run x reference BAMs, the carrier panel BAMs, the reference FASTA index
files, the run list and the Stage 2 ko30 cell equivalents.

Primary mapped alignments only (-F 0x904). MAPQ filter: "0" = none, "10" = MAPQ >= 10. id90 = NM / aligned
length <= 0.10 (end-to-end, so no soft clipping). Copies per cell = mean depth / cell equivalents.
"""

import collections
import csv
import json
import os
import statistics
import subprocess
import sys

S = json.loads(open(sys.argv[1]).read())
OUT = sys.argv[2]
SAM = S.get("samtools", "samtools")
W = S["work_dir"]
IDFILT = S["identity_filter"]
CARRIER_BREADTH = float(S["carrier_breadth_pct"])
CARRIER_REF = S["carrier_reference"]
MAPQS = tuple(S["mapqs"])
NC = S["carrier_contig"]


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, executable="/bin/bash")
    if r.returncode:
        sys.exit(f"FAILED: {cmd}\n{r.stderr[:2000]}")
    return r.stdout


def write(name, cols, rows):
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  {name}: {len(rows)} rows")


def flt(mapq, idf):
    s = "-F 0x904"
    if mapq:
        s += f" -q {mapq}"
    if idf:
        s += f" -e '{IDFILT}'"
    return s


def cells_of(r):
    for path in S["cells"]:
        p = path.format(run=r)
        if os.path.exists(p):
            return float(tsv(p)[0]["cells"])
    return None


def reflen_of(tag):
    return sum(int(l.split("\t")[1]) for l in open(os.path.join(W, "refs", tag + ".fna.fai")))


def cov_depth(bam, f, region=""):
    """(positions covered >= 1x, summed depth) of the filtered alignments"""
    reg = f" '{region[0]}:{region[1]}-{region[2]}'" if region else ""
    win = f"$2>={region[1]} && $2<={region[2]} && " if region else ""
    out = run(f"{SAM} view -b {f} \"{bam}\"{reg} | {SAM} depth - | "
              f"awk -F'\\t' '{win}$3>0{{c++; d+=$3}} END{{print c+0\"\\t\"d+0}}'").split()
    return int(out[0]), int(out[1])


def identities(bam, f, region=""):
    reg = f" '{region[0]}:{region[1]}-{region[2]}'" if region else ""
    out = run(f"{SAM} view {f} \"{bam}\"{reg} | awk -F'\\t' '{{nm=\"\"; for(i=12;i<=NF;i++) "
              f"if($i ~ /^NM:i:/){{split($i,a,\":\"); nm=a[3]}} if(nm!=\"\") print 1-nm/length($10)}}'")
    return [float(x) for x in out.split()]


runs = [dict(zip(("run", "sample", "group"), l.rstrip("\n").split("\t")))
        for l in open(S["runs_tsv"]) if l.strip()]
refs = [(r["reference"], r["accession"], r["organism"]) for r in S["references"]]
RLEN = {t: reflen_of(t) for t, _, _ in refs}

summary, carriage = [], []
for s in runs:
    r = s["run"]
    cells = cells_of(r)
    for tag, acc, _org in refs:
        bam = os.path.join(W, "bam", f"{r}.{tag}.bam")
        L = RLEN[tag]
        for q in MAPQS:
            n_all = int(run(f"{SAM} view -c {flt(q, False)} \"{bam}\"").strip())
            n_id = int(run(f"{SAM} view -c {flt(q, True)} \"{bam}\"").strip())
            cov_a, dep_a = cov_depth(bam, flt(q, False))
            cov_i, dep_i = cov_depth(bam, flt(q, True))
            md = dep_i / L
            summary.append({
                "sample_id": s["sample"], "run_accession": r, "group": s["group"], "reference": tag,
                "assembly_accession": acc, "ref_length_bp": L, "mapq_filter": f">={q}" if q else "none",
                "reads_mapped": n_all, "reads_mapped_id90": n_id,
                "breadth_1x_pct": round(100.0 * cov_a / L, 4),
                "breadth_1x_id90_pct": round(100.0 * cov_i / L, 4),
                "mean_depth": round(dep_a / L, 6), "mean_depth_id90": round(md, 6),
                "cells": round(cells, 3) if cells else "NA",
                "copies_per_cell_id90": round(md / cells, 8) if cells else "NA",
            })
    row = {x["mapq_filter"]: x for x in summary if x["run_accession"] == r and x["reference"] == CARRIER_REF}
    a, b = row["none"], row[">=10"]
    carriage.append({
        "sample_id": s["sample"], "run_accession": r, "group": s["group"], "reference": CARRIER_REF,
        "breadth_1x_id90_pct_mapq_none": a["breadth_1x_id90_pct"],
        "mean_depth_id90_mapq_none": a["mean_depth_id90"],
        "copies_per_cell_id90_mapq_none": a["copies_per_cell_id90"],
        "breadth_1x_id90_pct_mapq10": b["breadth_1x_id90_pct"], "mean_depth_id90_mapq10": b["mean_depth_id90"],
        "carries_c_jejuni_mapq_none": int(a["breadth_1x_id90_pct"] >= CARRIER_BREADTH),
        "carries_c_jejuni_mapq10": int(b["breadth_1x_id90_pct"] >= CARRIER_BREADTH),
        "criterion": f"breadth >= {CARRIER_BREADTH}% of NCTC 11168 at >= 90% read identity",
    })
    print(f"{s['sample']}: NCTC 11168 id90 breadth {a['breadth_1x_id90_pct']}% "
          f"(q10 {b['breadth_1x_id90_pct']}%)", flush=True)

write("campy_mapping_summary.tsv", list(summary[0].keys()), summary)
write("campy_jejuni_carriage.tsv", list(carriage[0].keys()), carriage)
carriers = [c for c in carriage if c["carries_c_jejuni_mapq_none"] or c["carries_c_jejuni_mapq10"]]
print("carriers:", [c["sample_id"] for c in carriers])
with open(os.path.join(OUT, "carriers.txt"), "w") as fh:
    fh.writelines(c["run_accession"] + "\n" for c in carriers)

refrows = [{"reference": t, "assembly_accession": a, "organism": o, "length_bp": RLEN[t],
            "n_sequences": sum(1 for _ in open(os.path.join(W, "refs", t + ".fna.fai")))}
           for t, a, o in refs]
write("campy_references.tsv", list(refrows[0].keys()), refrows)
if "--summary-only" in sys.argv:
    sys.exit(0)

TARGETS = [(t["target"], NC, int(t["start"]), int(t["end"]), t["note"]) for t in S["targets"]]
PANEL = [(p["target"], p["contig"], p["note"]) for p in S["panel"]]

RC = str.maketrans("ACGTN-", "TGCAN-")
CODE, _i = {}, 0
for _a in "TCAG":
    for _b in "TCAG":
        for _c in "TCAG":
            CODE[_a + _b + _c] = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[_i]
            _i += 1


def read_bases(bam, contig, positions, f):
    want = sorted(positions)
    out = []
    for line in run(f"{SAM} view {f} \"{bam}\" '{contig}:{want[0]}-{want[-1]}' | cut -f1,4,6,10").splitlines():
        _name, pos, cig, seq = line.split("\t")
        ref, qi, num, bases = int(pos), 0, "", {}
        for ch in cig:
            if ch.isdigit():
                num += ch
                continue
            n = int(num)
            num = ""
            if ch in "M=X":
                for k in range(n):
                    if ref + k in positions:
                        bases[ref + k] = seq[qi + k]
                ref += n
                qi += n
            elif ch in "DN":
                for k in range(n):
                    if ref + k in positions:
                        bases[ref + k] = "-"
                ref += n
            elif ch in "IS":
                qi += n
        if len(bases) == len(positions):
            out.append("".join(bases[p] for p in want))
    return out


def target_row(c, bam, name, ctg, st, en, note, q, cells):
    L = en - st + 1
    cov, dsum = cov_depth(bam, flt(q, False), (ctg, st, en))
    cov90, dsum90 = cov_depth(bam, flt(q, True), (ctg, st, en))
    ids = identities(bam, flt(q, False), (ctg, st, en))
    md = dsum / L
    return {"sample_id": c["sample_id"], "run_accession": c["run_accession"], "target": name,
            "reference_locus": f"{ctg}:{st}-{en}", "note": note, "length_bp": L,
            "mapq_filter": f">={q}" if q else "none", "reads": len(ids),
            "reads_id90": sum(1 for x in ids if x >= 0.9),
            "breadth_1x_pct": round(100.0 * cov / L, 3),
            "breadth_1x_id90_pct": round(100.0 * cov90 / L, 3),
            "mean_depth": round(md, 4), "mean_depth_id90": round(dsum90 / L, 4),
            "mean_read_identity_pct": round(100 * statistics.mean(ids), 3) if ids else "NA",
            "median_read_identity_pct": round(100 * statistics.median(ids), 3) if ids else "NA",
            "copies_per_cell": round(md / cells, 6) if cells else "NA"}


trows, vrows = [], []
for c in carriers:
    r = c["run_accession"]
    cells = cells_of(r)
    bam = os.path.join(W, "bam", f"{r}.{CARRIER_REF}.bam")
    pbam = os.path.join(W, "panel", f"{r}.bam")
    for q in MAPQS:
        for name, ctg, st, en, note in TARGETS:
            trows.append(target_row(c, bam, name, ctg, st, en, note, q, cells))
        for name, ctg, note in PANEL:
            L = int([l.split("\t")[1] for l in open(os.path.join(W, "refs", S["panel_reference"] + ".fna.fai"))
                     if l.startswith(ctg + "\t")][0])
            trows.append(target_row(c, pbam, name + " (panel)", ctg, 1, L, note, q, cells))
        for idf in (False, True):
            lab = {"mapq_filter": f">={q}" if q else "none", "identity_filter": ">=90%" if idf else "none"}
            codon = S["gyra_codon_86"]
            positions = set(range(codon[0], codon[1] + 1))
            cnt = collections.Counter(b.translate(RC)[::-1] for b in read_bases(bam, NC, positions, flt(q, idf)))
            tot = sum(cnt.values())
            for allele, n in sorted(cnt.items(), key=lambda x: -x[1]) or [("none", 0)]:
                vrows.append({"sample_id": c["sample_id"], "run_accession": r, "site": "gyrA_codon_86", **lab,
                              "locus": f"{NC}:{codon[0]}-{codon[1]} (minus strand)", "allele": allele,
                              "amino_acid": CODE.get(allele, ""), "reads": n,
                              "pct_of_reads": round(100.0 * n / tot, 2) if tot else 0,
                              "wild_type": "ACA (Thr-86)",
                              "interpretation": "no reads" if not tot else "wild type" if allele == "ACA" else
                              ("Thr-86-Ile, fluoroquinolone resistance" if CODE.get(allele) == "I"
                               else "non-reference")})
            pooled = collections.Counter()
            for copy in S["rrna_23s_copies"]:
                p74, p75 = copy["start"] + 2073, copy["start"] + 2074
                cnt = collections.Counter(read_bases(bam, NC, {p74, p75}, flt(q, idf)))
                pooled.update(cnt)
                tot = sum(cnt.values())
                for allele, n in sorted(cnt.items(), key=lambda x: -x[1]) or [("none", 0)]:
                    vrows.append({"sample_id": c["sample_id"], "run_accession": r,
                                  "site": f"23S_2074_2075_{copy['name']}", **lab,
                                  "locus": f"{NC}:{p74}-{p75}", "allele": allele, "amino_acid": "", "reads": n,
                                  "pct_of_reads": round(100.0 * n / tot, 2) if tot else 0,
                                  "wild_type": "AA (A2074 A2075)",
                                  "interpretation": "no reads" if not tot else "wild type" if allele == "AA"
                                  else "position(s) mutated"})
            tot = sum(pooled.values())
            for allele, n in sorted(pooled.items(), key=lambda x: -x[1]) or [("none", 0)]:
                vrows.append({"sample_id": c["sample_id"], "run_accession": r, "site": "23S_2074_2075_pooled",
                              **lab, "locus": "three NCTC 11168 copies pooled", "allele": allele,
                              "amino_acid": "", "reads": n,
                              "pct_of_reads": round(100.0 * n / tot, 2) if tot else 0,
                              "wild_type": "AA (A2074 A2075)",
                              "interpretation": "no reads" if not tot else "wild type" if allele == "AA"
                              else "position(s) mutated"})
    print(f"  {c['sample_id']}: targets + alleles done", flush=True)

if trows:
    write("campy_amr_targets.tsv", list(trows[0].keys()), trows)
    write("campy_amr_alleles.tsv", list(vrows[0].keys()), vrows)
print("done")
