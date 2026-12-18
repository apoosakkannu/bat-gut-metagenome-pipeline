"""Stage 3d tables: Kraken2 (main confidence, plus summary-confidence shares) + Bracken genus/species on host-free reads.

Shares are of classified BACTERIAL reads at that level = Bracken estimated reads of a taxon / Bracken estimated reads of
all bacterial taxa at the same level (genus or species), so shares sum to 1 per sample and level. Bracken also pushes
reads from root/cellular organisms down, so its bacterial total can exceed the Kraken2 Bacteria clade (the summary
records the ratio). cell_equivalents = share x Stage 2b ko30 cells of that run. Controls (blanks) are listed in every
table set; a sample taxon is flagged when its share in a blank is above 10% of its share in the sample.
"""

import csv
import os
import sys

sys.stderr = open(snakemake.log[0], "w")

RUNS = snakemake.params.runs
FILES = snakemake.params.files
meta = {r["run_accession"]: r for r in snakemake.params.samples}
BLANKS = dict(sorted(((r, meta[r]["sample_id"].removesuffix("_shotgun")) for r in snakemake.params.controls), key=lambda kv: kv[1]))
MCOLS = [("sample", "sample_id"), ("batch", "batch"), ("host", "host"), ("country", "country"), ("sex", "sex"),
         ("age", "age"), ("site", "site_16S")]
ORDER = {b: i for i, b in enumerate(snakemake.params.batches)}
RUNS = sorted(RUNS, key=lambda r: (r in BLANKS, ORDER.get(meta[r]["batch"], len(ORDER)), meta[r]["sample_id"]))
STEPS = ["kraken2_main", "kraken2_summary"] + [f"bracken_{c}_{L}" for c in ("main", "summary") for L in ("G", "S")]


def md(r):
    return {k: meta[r].get(c, "") for k, c in MCOLS}


def cells_of(r):
    return float(next(csv.DictReader(open(snakemake.params.cells[r]), delimiter="\t"))["cells"])


def report(p):
    """Kraken2 report -> total seqs, clade reads by taxid, lineage (taxid list root->self)."""
    clade, lin, stack, total = {}, {}, [], 0
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        n, t, nm = int(f[1]), f[4], f[5]
        total += n if t in ("0", "1") else 0
        if t == "0":
            clade["0"] = n
            continue
        d = (len(nm) - len(nm.lstrip(" "))) // 2
        stack = stack[:d] + [t]
        clade[t], lin[t] = n, list(stack)
    return total, clade, lin


def bracken(p):
    return {r["taxonomy_id"]: (r["name"], float(r["new_est_reads"])) for r in csv.DictReader(open(p), delimiter="\t")}


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def seconds(r):
    s = 0.0
    for step in STEPS:
        p = f"{snakemake.params.bench}/reads_profile/{r}.{step}.tsv"
        if os.path.exists(p):
            s += float(next(csv.DictReader(open(p), delimiter="\t"))["s"])
    return round(s)


# Clades always listed with the top 25 (genus ones read from the Bracken genus table; higher clades sum the genera below).
FORCE = [("Campylobacter", "194"), ("Streptococcus", "1301"), ("Escherichia", "561"), ("Enterobacteriaceae", "543"),
         ("Clostridium", "1485"), ("Fusobacterium", "848"), ("Enterococcus", "1350"), ("Bacteroides", "816"),
         ("Prevotella", "838"), ("Phocaeicola", "909656"), ("other Bacteroidales", "171549-")]
D = {}
for r in RUNS:
    f = FILES[r]
    tot, cl, lin = report(f["main"])
    tot0, cl0, _ = report(f["summary"])
    bac = cl.get("2", 0)
    lv = {}
    for L in ("G", "S"):
        b = bracken(f[f"bracken_main_{L}"])
        bb = {t: (n, x) for t, (n, x) in b.items() if "2" in lin.get(t, [])}
        tot_l = sum(x for _, x in bb.values())
        lv[L] = {t: (n, x / tot_l if tot_l else 0.0) for t, (n, x) in bb.items()}
        lv[L + "_over_kraken_bacteria"] = tot_l / bac if bac else 0.0
    D[r] = dict(tot=tot, cl=cl, lin=lin, bac=bac, tot0=tot0, cl0=cl0, lv=lv, cells=cells_of(r))


def clade_share(r, key):
    g, lin = D[r]["lv"]["G"], D[r]["lin"]
    if key.endswith("-"):  # other Bacteroidales
        excl = {"816", "838", "909656"}
        return sum(s for t, (_, s) in g.items() if key[:-1] in lin[t] and t not in excl)
    return sum(s for t, (_, s) in g.items() if key in lin[t])


def blank_shares(level, t, key=None):
    return {lab: clade_share(b, key) if key else D[b]["lv"][level].get(t, ("", 0.0))[1] for b, lab in BLANKS.items()}


def flag(s, bs):
    return ";".join(lab for lab, x in bs.items() if s > 0 and x > 0.1 * s)


def blank_cols(bs):
    return {f"{lab}_share": f"{x:.6g}" for lab, x in bs.items()}


BCOLS = [f"{lab}_share" for lab in BLANKS.values()]
META = [k for k, _ in MCOLS]

# 1. per-sample summary
S = []
for r in RUNS:
    d = D[r]
    S.append({"run_accession": r, **md(r), "hostfree_read_pairs": d["tot"], "cells_stage2": f"{d['cells']:.6g}",
              "classified_share": f"{d['cl'].get('1', 0) / d['tot']:.6g}", "bacterial_share": f"{d['bac'] / d['tot']:.6g}",
              "unclassified_share": f"{d['cl'].get('0', 0) / d['tot']:.6g}",
              "classified_share_conf0": f"{d['cl0'].get('1', 0) / d['tot0']:.6g}",
              "bacterial_share_conf0": f"{d['cl0'].get('2', 0) / d['tot0']:.6g}",
              "unclassified_share_conf0": f"{d['cl0'].get('0', 0) / d['tot0']:.6g}",
              "bracken_bacterial_genus_reads_over_kraken2_bacteria": f"{d['lv']['G_over_kraken_bacteria']:.6g}",
              "bracken_bacterial_species_reads_over_kraken2_bacteria": f"{d['lv']['S_over_kraken_bacteria']:.6g}",
              "seconds": seconds(r)})
write(snakemake.output.summary, list(S[0]), S)

# 2. top 25 genera / species + forced taxa
T = []
for r in RUNS:
    d = D[r]
    for L, lvname in (("G", "genus"), ("S", "species")):
        items = sorted(d["lv"][L].items(), key=lambda kv: -kv[1][1])
        rows = [(i + 1, t, n, s, "") for i, (t, (n, s)) in enumerate(items[:25])]
        if L == "G":
            top = {t for _, t, _, _, _ in rows}
            for n, t in FORCE:
                if t not in top:
                    rows.append(("", t.rstrip("-"), n, clade_share(r, t), "always_included"))
        for rank_, t, n, s, why in rows:
            key = t + "-" if n == "other Bacteroidales" else (t if why else None)
            if why and n not in ("Enterobacteriaceae", "other Bacteroidales"):
                key = None  # genus present in the Bracken table, read straight from it
                s = d["lv"]["G"].get(t, ("", 0.0))[1]
            bs = blank_shares(L, t, key)
            T.append({"run_accession": r, **md(r), "level": lvname, "rank": rank_, "taxon": n, "taxid": t.rstrip("-"),
                      "share_of_bacterial_reads": f"{s:.6g}", "cell_equivalents": f"{s * d['cells']:.6g}", "note": why,
                      **blank_cols(bs), "blank_flag": "" if r in BLANKS else flag(s, bs)})
write(snakemake.output.top, ["run_accession", *META, "level", "rank", "taxon", "taxid", "share_of_bacterial_reads",
                             "cell_equivalents", "note", *BCOLS, "blank_flag"], T)

# 3. blank flags: every genus/species with share >= 0.0001 in a sample whose share in either blank is > 10% of it
F = []
for r in RUNS:
    if r in BLANKS:
        continue
    for L, lvname in (("G", "genus"), ("S", "species")):
        for t, (n, s) in sorted(D[r]["lv"][L].items(), key=lambda kv: -kv[1][1]):
            if s < 1e-4:
                continue
            bs = blank_shares(L, t)
            f = flag(s, bs)
            if f:
                F.append({"run_accession": r, **md(r), "level": lvname, "taxon": n, "taxid": t,
                          "share_of_bacterial_reads": f"{s:.6g}", **blank_cols(bs),
                          "max_blank_to_sample_ratio": f"{max(bs.values()) / s:.4g}", "flagged_by": f})
write(snakemake.output.blanks, ["run_accession", *META, "level", "taxon", "taxid", "share_of_bacterial_reads", *BCOLS,
                                "max_blank_to_sample_ratio", "flagged_by"], F)

# 4. wide genus x sample (genera >= 0.5% of bacterial reads in any sample)
keep = {}
for r in RUNS:
    for t, (n, s) in D[r]["lv"]["G"].items():
        if s >= 0.005:
            keep[t] = n
cols = [f"{meta[r]['sample_id']}|{r}" for r in RUNS]
W = []
for t, n in sorted(keep.items(), key=lambda kv: -max(D[r]["lv"]["G"].get(kv[0], ("", 0))[1] for r in RUNS)):
    W.append({"genus": n, "taxid": t, **{c: f"{D[r]['lv']['G'].get(t, ('', 0.0))[1]:.6g}" for c, r in zip(cols, RUNS)}})
write(snakemake.output.wide, ["genus", "taxid"] + cols, W)

# 5. reads (Kraken2 clade reads / Bacteria clade reads) vs contig-based clade shares, for runs in the contig table
TAXID = {"Bacteria": "2", "Enterobacteriaceae": "543", "Escherichia": "561", "Streptococcus": "1301",
         "Bacteroidales": "171549", "Fusobacterium": "848", "Campylobacter": "194", "Campylobacterota": "29547",
         "Pasteurellaceae": "712", "Clostridium": "1485", "Enterococcus": "1350", "Fusobacteriota": "32066",
         "Bacteroidota": "976"}
C = []
for p in snakemake.input.contigs:
    for row in csv.DictReader(open(p), delimiter="\t"):
        r, c = row["run_accession"], row["clade"]
        if r not in D or c == "Bacteria":
            continue
        tid, d = TAXID[c], D[r]
        kr = d["cl"].get(tid, 0) / d["bac"] if d["bac"] else 0.0
        br = clade_share(r, tid)
        ct = float(row["share_of_bacterial_contig_reads"])
        hi, lo = max(kr, ct), min(kr, ct)
        big = hi - lo >= 0.01 and (lo == 0 or hi / lo >= 2)
        C.append({"run_accession": r, **md(r), "clade": c, "reads_kraken2_clade_share": f"{kr:.6g}",
                  "reads_bracken_genus_sum_share": f"{br:.6g}", "contigs_share_of_bacterial_contig_reads": f"{ct:.6g}",
                  "ratio_reads_to_contigs": f"{kr / ct:.4g}" if ct else "inf" if kr else "",
                  "large_disagreement": "yes" if big else ""})
write(snakemake.output.contigs, ["run_accession", *META, "clade", "reads_kraken2_clade_share",
                                 "reads_bracken_genus_sum_share", "contigs_share_of_bacterial_contig_reads",
                                 "ratio_reads_to_contigs", "large_disagreement"], C)
print(len(S), "samples;", len(T), "top rows;", len(F), "blank flags;", len(W), "wide genera;",
      sum(1 for c in C if c["large_disagreement"]), "large disagreements", file=sys.stderr)
