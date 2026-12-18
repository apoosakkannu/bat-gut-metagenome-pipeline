"""Stage 3c tables: resistance genes on MEGAHIT contigs of the host-free reads (mallard batch + Blank2/Blank3).

usage: python3 -I assembly_tables.py <s3c work dir> <s3b work dir> <repo dir> <out dir>
(run by rule assembly_tables on views of the per-run outputs; environment: S3C_RUNS = runs file, SAMTOOLS = samtools
binary, S3B_TABLES_SCRIPT = reads_resistance_tables.py, S3C_READS_GRIDS = colon-separated Stage 3b grid_card_internal.tsv.gz
files for the reads vs assembly comparison)

Reads <s3c>/out/<run>/<step>/ and reuses the Stage 3b annotation code (gene names, native/harmonised class,
gene key; reads_resistance_tables.py) so read and assembly results join on the same keys. Writes:

  assembly_stats.tsv                   per sample: reads, contigs, N50, mapping rate, genes, time + peak memory per step
  hits.tsv / hits_card_internal.tsv    one row per hit (best reference per contig locus and database): sample, tool,
                                       database, gene, family, class, contig, contig length, depth, copies per cell,
                                       Kraken2 taxon, geNomad scores and call, identity, coverage, main flag
  grid.tsv / grid_card_internal.tsv    BLAST/DIAMOND hits under identity 80/90/95 x coverage 50/70/90 + main
  rgi_loose_card_internal.tsv          RGI Loose hits (protein homolog models; kept apart from the main layer)
  rgi_broad_card_internal.tsv          broad layer: every RGI hit, all model types (homolog, variant, overexpression,
                                       knockout) and all cut-offs (Perfect, Strict, Loose), with mechanism
  amrfinder_flagged.tsv                AMRFinderPlus calls with identity < 80 % or HMM-only (kept in hits, main = 0)
  gene_summary[_card_internal].tsv     per sample and database: main genes (gene keys), hits, copies per cell
  blank2_mapping.tsv                   share of each mallard sample's host-free reads mapping to the Blank2 contigs
  reads_vs_assembly[_card_internal].tsv  per sample and database: gene keys found only by reads (Stage 3b strict_v1),
                                       only by assembly (main) and by both, with the gene lists
  reads_vs_assembly_grid[_card_internal].tsv  the same counts at matched thresholds (reads id/cov/r5 vs assembly id/cov)

Definitions
- main: BLAST nucleotide databases and DIAMOND (SARG, BacMet; pyrodigal proteins, blastp) identity >= 90 % and
  reference coverage >= 80 % (one HSP); AMRFinderPlus 4.2.7: every call it reports (combined nucleotide + protein
  mode, --plus) except flagged ones (identity < 80 % or method HMM: amrfinder_flag; main = 0, out of gene counts and the
  reads-vs-assembly comparison); RGI: Perfect + Strict, protein homolog models only (acquired genes).
- BLAST loci: hits on one contig that overlap are one locus; the best bitscore wins (as abricate does).
- gene depth = mean per-base depth over the hit region (samtools bedcov / region length) of host-free reads mapped
  back to the contigs with bowtie2 (all mates); contig depth = samtools coverage meandepth of the whole contig.
  copies_per_cell = gene depth / cells (main); contig_copies_per_cell = contig depth / cells
  (cells = Stage 2 ko30 estimate, same value as Stage 3b).
- taxon = Kraken2 standard-16 label of the whole contig (name, rank, taxid); unclassified contigs say so.
- geNomad 1.8.1 (db v1.7, proviruses off, no score calibration): aggregated plasmid/chromosome/virus scores per contig;
  call = plasmid or virus when the contig is in geNomad's plasmid/virus summary (default filters), else chromosome.
- family: CARD AMR gene family; MEGARes mechanism; AMRFinderPlus parent node (blastn and AMRFinderPlus); otherwise
  the gene key (gene name without allele).
"""

import csv
import gzip
import subprocess
import os
import re
import sys
from collections import defaultdict

W, WB, REPO, OUTD = sys.argv[1:5]
os.makedirs(OUTD, exist_ok=True)

# ---- reuse Stage 3b annotation helpers (everything before its KMA section)
src = open(os.environ.get("S3B_TABLES_SCRIPT", os.path.join(WB, "scripts", "tables.py"))).read().split("# ---------- KMA")[0]
ns = {"__name__": "s3b"}
_argv = sys.argv
sys.argv = ["tables.py", WB, REPO, os.path.join(W, "tmp", "s3b_unused")]
exec(compile(src, "s3b_tables_prefix", "exec"), ns)
sys.argv = _argv
gene_and_class, harmonise, gene_key, CL, tsv = (ns[k] for k in ("gene_and_class", "harmonise", "gene_key", "CL", "tsv"))
samples = ns["samples"]
csv.field_size_limit(10**8)

S3B = {r["run_accession"]: r for r in tsv(os.path.join(REPO, "results/stage3b_reads/samples.tsv"))}
FAM = CL["amrfinderplus_fam"]
IDS, COVS = (80, 90, 95), (50, 70, 90)
SAMTOOLS = os.environ.get("SAMTOOLS", os.path.join(W, "envs", "samtools", "bin", "samtools"))
NUC = ["resfinder", "card", "amrfinderplus", "megares3", "megares4", "resfinderfg", "abricate_ncbi", "abricate_argannot"]


def write(name, cols, rows):
    with open(os.path.join(OUTD, name), "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])


def is_card(r):
    return r.get("database") == "card"


def split_out(name, cols, rows):
    stem = name[:-4]
    write(name, cols, [r for r in rows if not is_card(r)])
    write(f"{stem}_card_internal.tsv", cols, rows)


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def amr_parent(sym):
    r = FAM.get(sym)
    return r["parent_node_id"] if r else ""


def family(db, gene, extra, template):
    if db == "card":
        return extra
    if db in ("megares3", "megares4"):
        f = template.split("|")
        return f[3] if len(f) > 3 else ""
    if db == "amrfinderplus":
        return amr_parent(gene) or gene_key(db, gene, extra)
    return gene_key(db, gene, extra)


RUNS_FILE = os.environ.get("S3C_RUNS", os.path.join(W, "jobs", "runs"))  # blackbird: jobs/runs_blackbird (+ blanks)
runs = [r for r in open(RUNS_FILE).read().split() if os.path.isdir(os.path.join(W, "out", r))]
hits, grid, loose, broad, flagged, stats = [], [], [], [], [], []

for run in runs:
    O = os.path.join(W, "out", run)
    sid = samples.get(run, {}).get("sample_id", run)
    grp = samples.get(run, {}).get("group", "")
    cells = float(S3B[run]["cells"]) if S3B.get(run, {}).get("cells") else None
    c2 = os.path.join(W, "stage2_runs", run, "cells.tsv")  # runs without Stage 3b (blackbird): Stage 2 ko30 cells
    if cells is None and os.path.exists(c2):
        cells = float(tsv(c2)[0]["cells"])
    status = open(os.path.join(O, "status")).read().strip() if os.path.exists(os.path.join(O, "status")) else "incomplete"
    st = {"run_accession": run, "sample_id": sid, "group": grp, "status": status, "cells": cells}
    # timing + memory
    tot, peak = 0, 0
    for d in sorted(os.listdir(O)):
        tp = os.path.join(O, d, "timing.tsv")
        if os.path.exists(tp):
            t = tsv(tp)[-1]
            st[f"seconds_{d}"] = t["seconds"]
            st[f"peak_mb_{d}"] = round(int(t["peak_rss_kb"]) / 1024)
            tot += int(t["seconds"]); peak = max(peak, int(t["peak_rss_kb"]))
    st["seconds_total"] = tot
    st["peak_mb_max"] = round(peak / 1024)
    cs = os.path.join(O, "megahit", "contig_stats.tsv")
    if os.path.exists(cs):
        c = tsv(cs)[0]
        st.update({"contigs": c["num_seqs"], "assembly_bp": c["sum_len"], "contig_min": c["min_len"],
                   "contig_max": c["max_len"], "contig_mean": c["avg_len"], "N50": c["N50"],
                   "GC": c.get("GC(%)", "")})
    ml = os.path.join(O, "megahit", "megahit.log")
    if os.path.exists(ml):
        m = re.search(r"(\d+) reads, (\d+) max length", open(ml).read())
        if m:
            st["megahit_reads"] = m.group(1)
    bl = os.path.join(O, "map", "bowtie2.log")
    if os.path.exists(bl):
        t = open(bl).read()
        m = re.search(r"(\d+) reads; of these", t)
        st["read_pairs"] = m.group(1) if m else ""
        m = re.search(r"([\d.]+)% overall alignment rate", t)
        st["reads_mapped_pct"] = m.group(1) if m else ""
    gf = os.path.join(O, "genes", f"{run}.faa")
    if os.path.exists(gf):
        st["genes"] = sum(1 for line in open(gf) if line.startswith(">"))
    stats.append(st)
    if status != "done":
        continue

    # contig annotations
    depth, clen = {}, {}
    with opn(os.path.join(O, "map", "coverage.tsv.gz")) as h:
        for r in csv.DictReader(h, delimiter="\t"):
            depth[r["#rname"]] = float(r["meandepth"]); clen[r["#rname"]] = int(r["endpos"])
    rank = {}
    with open(os.path.join(O, "kraken2", "report.txt")) as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            rank[f[4]] = f[3]
    tax = {}
    with opn(os.path.join(O, "kraken2", "contigs.tsv.gz")) as h:
        for line in h:
            f = line.split("\t")
            m = re.match(r"(.*) \(taxid (\d+)\)$", f[2])
            name, tid = (m.group(1), m.group(2)) if m else (f[2], "")
            tax[f[1]] = (name, rank.get(tid, ""), tid)
    gn = {}
    base = os.path.join(O, "genomad", "gn")
    pref = f"{run}.contigs"
    agg = os.path.join(base, f"{pref}_aggregated_classification", f"{pref}_aggregated_classification.tsv")
    for r in tsv(agg):
        gn[r["seq_name"]] = {"plasmid_score": r["plasmid_score"], "chromosome_score": r["chromosome_score"],
                             "virus_score": r["virus_score"], "genomad_call": "chromosome"}
    for kind in ("plasmid", "virus"):
        for r in tsv(os.path.join(base, f"{pref}_summary", f"{pref}_{kind}_summary.tsv")):
            gn.setdefault(r["seq_name"], {})["genomad_call"] = kind

    def ctx(contig):
        n, rk, tid = tax.get(contig, ("", "", ""))
        g = gn.get(contig, {})
        dp = depth.get(contig, "")
        return {"contig": contig, "contig_length": clen.get(contig, ""), "contig_depth": dp,
                "contig_copies_per_cell": round(dp / cells, 8) if cells and dp != "" else "NA",
                "taxon": n, "taxon_rank": rk, "taxid": tid, "plasmid_score": g.get("plasmid_score", ""),
                "chromosome_score": g.get("chromosome_score", ""), "virus_score": g.get("virus_score", ""),
                "genomad_call": g.get("genomad_call", "")}

    common = {"run_accession": run, "sample_id": sid, "group": grp, "cells": cells}

    def add_grid(row):
        for i in IDS:
            for c in COVS:
                grid.append({**row, "threshold_set": f"id{i}_cov{c}",
                             "pass": int(row["identity"] >= i and row["coverage"] >= c)})
        grid.append({**row, "threshold_set": "main", "pass": row["main"]})

    # BLAST nucleotide: best bitscore per overlapping locus
    for db in NUC:
        p = os.path.join(O, f"blastn_{db}", "hits.tsv.gz")
        loci = defaultdict(list)
        with opn(p) as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs, title = f[:13]
                a, b = sorted((int(qs), int(qe)))
                loci[q].append((float(bs), float(pid), int(ln), int(sl), a, b, int(ss), int(se), title))
        for q, hs in loci.items():
            hs.sort(key=lambda x: -x[0])
            kept = []
            for x in hs:
                if all(x[5] < k[4] or x[4] > k[5] for k in kept):
                    kept.append(x)
            for bs, pid, ln, sl, a, b, ss, se, title in kept:
                g, nat, extra = gene_and_class(db, title)
                cov = round(100 * (abs(se - ss) + 1) / sl, 3)
                row = {**common, **ctx(q), "tool": "blastn", "database": db, "reference": title, "gene": g,
                       "gene_key": gene_key(db, g, extra), "family": family(db, g, extra, title),
                       "native_class": nat, "class": harmonise(nat), "start": a, "end": b,
                       "strand": "+" if se >= ss else "-", "identity": pid, "coverage": cov,
                       "reference_length": sl, "bitscore": bs, "main": int(pid >= 90 and cov >= 80)}
                hits.append(row); add_grid(row)

    # DIAMOND blastp on pyrodigal proteins (SARG, BacMet)
    coords = {}
    with open(os.path.join(O, "genes", f"{run}.gff")) as h:
        for line in h:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            pid_ = f[8].split(";")[0][3:]
            coords[pid_] = (f[0], int(f[3]), int(f[4]), f[6])
    for db, name in (("args_oap", "diamond_sarg"), ("bacmet", "diamond_bacmet")):
        with opn(os.path.join(O, name, "hits.tsv.gz")) as h:
            for line in h:
                q, s, pid, ln, ql, sl, qs, qe, ss, se, ev, bs = line.rstrip("\n").split("\t")
                contig, a, b, strand = coords[q]
                g, nat, extra = gene_and_class(db, s)
                cov = round(100 * (int(se) - int(ss) + 1) / int(sl), 3)
                row = {**common, **ctx(contig), "tool": "diamond_blastp", "database": "sarg" if db == "args_oap" else db,
                       "reference": s, "gene": g, "gene_key": gene_key(db, g, extra), "family": gene_key(db, g, extra),
                       "native_class": nat, "class": harmonise(nat), "protein": q, "start": a, "end": b,
                       "strand": strand, "identity": float(pid), "coverage": cov, "reference_length": int(sl),
                       "bitscore": float(bs), "main": int(float(pid) >= 90 and cov >= 80)}
                hits.append(row); add_grid(row)

    # AMRFinderPlus 4.2.7
    for r in tsv(os.path.join(O, "amrfinder", "amrfinder.tsv")):
        sym = r["Element symbol"]
        nat = r["Class"] or r["Subtype"] or r["Type"]
        row = {**common, **ctx(r["Contig id"]), "tool": "amrfinderplus_4.2.7", "database": "amrfinderplus_tool",
               "reference": r["Closest reference accession"], "gene": sym, "gene_key": gene_key("amrfinderplus", sym, ""),
               "family": amr_parent(sym) or gene_key("amrfinderplus", sym, ""), "native_class": nat,
               "class": harmonise(nat), "protein": r["Protein id"], "start": r["Start"], "end": r["Stop"],
               "strand": r["Strand"], "identity": r["% Identity to reference"], "coverage": r["% Coverage of reference"],
               "reference_length": r["Reference sequence length"], "method": r["Method"],
               "element_type": f"{r['Type']}/{r['Subtype']}"}
        fl = [x for x, bad in (("identity_below_80", float(r["% Identity to reference"] or 0) < 80),
                                ("hmm_only", r["Method"].startswith("HMM"))) if bad]
        row["amrfinder_flag"] = ";".join(fl)
        row["main"] = int(not fl)
        hits.append(row)
        if fl:
            flagged.append(row)

    # RGI (CARD, internal): Perfect/Strict -> main hits; Loose -> own file; broad layer = family x drug class
    for r in tsv(os.path.join(O, "rgi", "rgi.txt")):
        orf = r["ORF_ID"].split(" # ")[0]
        contig = coords.get(orf, (orf.rsplit("_", 1)[0],))[0]
        c = coords.get(orf, (contig, "", "", ""))
        nat = r["Drug Class"]
        row = {**common, **ctx(contig), "tool": "rgi_6.0.3", "database": "card", "reference": f"ARO:{r['ARO']}",
               "gene": r["Best_Hit_ARO"], "gene_key": gene_key("card", r["Best_Hit_ARO"], ""),
               "family": r["AMR Gene Family"], "native_class": nat, "class": harmonise(nat), "protein": orf,
               "start": c[1], "end": c[2], "strand": c[3], "identity": r["Best_Identities"],
               "coverage": r.get("Percentage Length of Reference Sequence", ""), "bitscore": r["Best_Hit_Bitscore"],
               "rgi_cutoff": r["Cut_Off"], "model_type": r["Model_type"], "mechanism": r["Resistance Mechanism"],
               "main": int(r["Cut_Off"] in ("Perfect", "Strict") and r["Model_type"] == "protein homolog model")}
        broad.append(row)
        if row["main"]:
            hits.append(row)
        elif r["Model_type"] == "protein homolog model":
            loose.append(row)

# ---- gene-region depth (samtools bedcov on the read-back BAM)
by_run = defaultdict(list)
for row in hits + loose + broad + grid:
    if row.get("start") not in ("", None):
        by_run[row["run_accession"]].append(row)
for run, rows in by_run.items():
    regs = sorted({(r["contig"], int(r["start"]), int(r["end"])) for r in rows})
    bed = os.path.join(W, "tmp", f"{run}.hits.bed")
    with open(bed, "w") as h:
        for c, a, b in regs:
            h.write(f"{c}\t{a - 1}\t{b}\n")
    out = subprocess.run([SAMTOOLS, "bedcov", bed, os.path.join(W, "out", run, "map", f"{run}.bam")],
                         check=True, capture_output=True, text=True).stdout
    dep = {}
    for line in out.splitlines():
        c, a, b, sm = line.split("\t")[:4]
        dep[(c, int(a) + 1, int(b))] = int(sm) / (int(b) - int(a))
    for r in rows:
        d = dep[(r["contig"], int(r["start"]), int(r["end"]))]
        r["gene_depth"] = round(d, 4)
        r["copies_per_cell"] = round(d / r["cells"], 8) if r["cells"] else "NA"
    os.remove(bed)

HC = ["run_accession", "sample_id", "group", "tool", "database", "gene", "gene_key", "family", "native_class", "class",
      "contig", "contig_length", "gene_depth", "contig_depth", "cells", "copies_per_cell", "contig_copies_per_cell", "taxon", "taxon_rank", "taxid",
      "plasmid_score", "chromosome_score", "virus_score", "genomad_call", "start", "end", "strand", "protein",
      "identity", "coverage", "reference", "reference_length", "bitscore", "method", "element_type", "amrfinder_flag",
      "rgi_cutoff", "model_type", "mechanism", "main"]
split_out("hits.tsv", HC, hits)
write("rgi_loose_card_internal.tsv", HC, loose)
GC = ["threshold_set", "run_accession", "sample_id", "tool", "database", "gene", "gene_key", "family", "class",
      "contig", "contig_length", "gene_depth", "contig_depth", "copies_per_cell", "contig_copies_per_cell", "taxon",
      "plasmid_score", "genomad_call",
      "identity", "coverage", "pass"]
split_out("grid.tsv", GC, grid)
write("rgi_broad_card_internal.tsv", HC, broad)
write("amrfinder_flagged.tsv", HC, flagged)
gs = defaultdict(lambda: {"genes": set(), "hits": 0, "cpc": 0.0})
for h in hits:
    if h["main"]:
        a = gs[(h["run_accession"], h["sample_id"], h["tool"], h["database"])]
        a["genes"].add(h["gene_key"]); a["hits"] += 1
        a["cpc"] += h["copies_per_cell"] if h["copies_per_cell"] != "NA" else 0
split_out("gene_summary.tsv", ["run_accession", "sample_id", "tool", "database", "genes", "hits", "copies_per_cell"],
          [{"run_accession": k[0], "sample_id": k[1], "tool": k[2], "database": k[3], "genes": len(v["genes"]),
            "hits": v["hits"], "copies_per_cell": round(v["cpc"], 8)} for k, v in sorted(gs.items())])

# ---- mallard reads on the Blank2 contigs
b2 = []
BO = os.path.join(W, "out", "blank2map")
for s_ in stats:
    run = s_["run_accession"]
    if s_["group"] == "control" or not os.path.exists(os.path.join(BO, f"{run}.done")):
        continue
    t = open(os.path.join(BO, f"{run}.bowtie2.log")).read()
    pairs = int(re.search(r"(\d+) reads; of these", t).group(1))
    mapped = int(open(os.path.join(BO, f"{run}.mapped_reads.txt")).read().strip())
    b2.append({"run_accession": run, "sample_id": s_["sample_id"], "read_pairs": pairs, "reads": 2 * pairs,
               "reads_mapped": mapped, "reads_mapped_pct": round(100 * mapped / (2 * pairs), 4),
               "bowtie2_overall_alignment_pct": re.search(r"([\d.]+)% overall alignment rate", t).group(1),
               "seconds": open(os.path.join(BO, f"{run}.seconds")).read().strip()})
write("blank2_mapping.tsv", ["run_accession", "sample_id", "read_pairs", "reads", "reads_mapped", "reads_mapped_pct",
      "bowtie2_overall_alignment_pct", "seconds"], b2)

scols = ["run_accession", "sample_id", "group", "status", "read_pairs", "megahit_reads", "contigs", "assembly_bp",
         "contig_min", "contig_max", "contig_mean", "N50", "GC", "reads_mapped_pct", "genes", "cells",
         "seconds_total", "peak_mb_max"]
scols += sorted({k for s in stats for k in s if k.startswith(("seconds_", "peak_mb_")) and k not in scols})
write("assembly_stats.tsv", scols, stats)

# ---- reads (Stage 3b) vs assembly, by gene key
R2A = {"resfinder": ["resfinder"], "card": ["card"], "amrfinderplus": ["amrfinderplus", "amrfinderplus_tool"],
       "megares3": ["megares3"], "megares4": ["megares4"], "resfinderfg": ["resfinderfg"],
       "abricate_ncbi": ["abricate_ncbi"], "abricate_argannot": ["abricate_argannot"], "args_oap": ["sarg"],
       "bacmet": ["bacmet"]}
reads_pass = defaultdict(set)
GRIDS = (os.environ["S3C_READS_GRIDS"].split(":") if os.environ.get("S3C_READS_GRIDS") else
         [os.path.join(REPO, "results", d, "grid_card_internal.tsv.gz") for d in
          ("stage3b_reads", "stage3b_reads_blackbird", "stage3b_reads_wood_pigeon", "stage3b_reads_nathusius_bat")])
for gp in GRIDS:  # mallard + blanks, then per species
    if not os.path.exists(gp):
        continue
    with gzip.open(gp, "rt") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if r["pass"] == "1":
                reads_pass[(r["threshold_set"], r["database"], r["run_accession"])].add(r["gene_key"])
asm_pass = defaultdict(set)
for g in grid:
    if g["pass"]:
        asm_pass[(g["threshold_set"], g["database"], g["run_accession"])].add(g["gene_key"])
for h in hits:  # AMRFinderPlus tool + RGI have no grid: main only (flagged AMRFinderPlus calls excluded)
    if h["main"] and (h["database"] == "amrfinderplus_tool" or h["tool"].startswith("rgi")):
        asm_pass[("main", h["database"] + ("_rgi" if h["tool"].startswith("rgi") else ""), h["run_accession"])].add(h["gene_key"])
R2A["card"] = ["card", "card_rgi"]


def compare(rs, as_, rd, ad, run, sid, extra):
    a, b = reads_pass[(rs, rd, run)], asm_pass[(as_, ad, run)]
    return {**extra, "run_accession": run, "sample_id": sid, "reads_database": rd, "assembly_database": ad,
            "reads_genes": len(a), "assembly_genes": len(b), "both": len(a & b), "reads_only": len(a - b),
            "assembly_only": len(b - a), "reads_only_genes": ",".join(sorted(a - b)),
            "assembly_only_genes": ",".join(sorted(b - a)), "both_genes": ",".join(sorted(a & b)),
            "database": "card" if rd == "card" else rd}


done_runs = [(s["run_accession"], s["sample_id"]) for s in stats if s["status"] == "done"]
cmp_main, cmp_grid = [], []
for run, sid in done_runs:
    for rd, ads in R2A.items():
        for ad in ads:
            cmp_main.append(compare("strict_v1", "main", rd, ad, run, sid, {"reads_rule": "strict_v1 (id90 cov60)",
                                                                             "assembly_rule": "main"}))
            if ad in ("amrfinderplus_tool", "card_rgi"):
                continue
            for i in IDS:
                for c in COVS:
                    x = compare(f"id{i}_cov{c}_r5", f"id{i}_cov{c}", rd, ad, run, sid,
                                {"threshold_set": f"id{i}_cov{c}", "reads_rule": f"id{i}_cov{c}_r5"})
                    for k in ("reads_only_genes", "assembly_only_genes", "both_genes"):
                        x.pop(k)
                    cmp_grid.append(x)
CC = ["run_accession", "sample_id", "reads_database", "assembly_database", "reads_rule", "assembly_rule", "reads_genes",
      "assembly_genes", "both", "reads_only", "assembly_only", "reads_only_genes", "assembly_only_genes", "both_genes"]
split_out("reads_vs_assembly.tsv", CC, cmp_main)
split_out("reads_vs_assembly_grid.tsv", ["threshold_set", "run_accession", "sample_id", "reads_database",
          "assembly_database", "reads_rule", "reads_genes", "assembly_genes", "both", "reads_only", "assembly_only"],
          cmp_grid)
print(f"{len(runs)} runs ({len(done_runs)} done), {len(hits)} hits, {len(loose)} RGI loose, {len(grid)} grid rows -> {OUTD}")
