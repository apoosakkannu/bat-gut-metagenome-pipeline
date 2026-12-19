"""Stage 3b tables: every resistance database on the host-free reads of one table set (its batch + Blank2/Blank3).

usage: python3 -I reads_resistance_tables.py <work dir> <repo dir> <out dir>
(run by rule reads_resistance_tables on a view of the per-run outputs; environment: BIRDS_BAT_DB_DIR = Stage 3a database
folder, S3B_SET_LABEL = table set name used in the blank_genes column <label>_samples_with_gene, default mallard)

Reads <work>/out/<run>/<tool>/ (KMA .res/.mapstat, DIAMOND tabular, ARGs-OAP, DeepARG) and the Stage 2 cell counts
(<work>/stage2_runs/<run>/cells.tsv, ARGs-OAP 3.2.4 ko30 method; ARGs-OAP's own nCell as fallback). Writes:

  hits.tsv / hits_card_internal.tsv      one row per database, sample and reference sequence (template) with any read:
                                         gene, native class, harmonised class, reads, aligned identity, gene coverage,
                                         depth (copies), copies per cell, strict_v1 flag
  grid.tsv / grid_card_internal.tsv      the same rows under each threshold set (identity 80/90/95 x coverage 50/70/90
                                         x minimum reads 5/10) plus strict_v1: metrics at that identity and pass 0/1
  gene_summary[_card_internal].tsv       per threshold set, database and sample: passing genes, reads, copies per cell
  blank_genes[_card_internal].tsv        genes passing in Blank2 / Blank3, per database and threshold set, with the
                                         number of mallard samples where the same gene key passes
  compare_gene[_card_internal].tsv       gene key x sample x threshold set: which databases detect it
  compare_class[_card_internal].tsv      harmonised class x sample x threshold set x database: genes and copies per cell
  class_mapping.tsv                      every native class string per database -> harmonised class(es)
  card_gene_family_card_internal.tsv     every CARD protein homolog template -> ARO, AMR gene family, drug class,
                                         mechanism; flags templates from Escherichia coli
  samples.tsv                            sample, run, cells, reads per tool, run time per tool

Definitions
- KMA (ResFinder, CARD, AMRFinderPlus AMR_CDS, MEGARes 3.00/4.00, ResFinderFG, abricate NCBI, ARG-ANNOT):
  aligned identity = Query_Identity; gene coverage = Template_Coverage; reads = mapstat readCountAln;
  depth = KMA Depth (aligned bases / template length). KMA reports one identity per template, so the identity
  threshold filters templates, not reads.
- DIAMOND read hits (BacMet, ARGs-OAP SARG, DeepARG SS): one best hit per read (each mate counted as a read).
  At identity threshold t only reads with pident >= t are kept, then reads = their count, gene coverage = protein
  positions covered by their alignments / protein length, depth = summed aligned length / protein length,
  aligned identity = alignment-length-weighted mean pident.
  ARGs-OAP: the reads ARGs-OAP stage two kept (e <= 1e-7, identity >= 80, read coverage >= 75 %, >= 25 aa) are
  re-aligned to SARG with DIAMOND (best hit, same filters) to get subject positions; ARGs-OAP's own normalised
  tables are kept unchanged in out/.
  DeepARG: reads DeepARG classified as ARG (model SS, probability >= 0.8); positions from the best-hit alignment.
- copies per cell = depth / cells (Stage 2 cells.tsv). DeepARG check (deeparg_ss_sub1M): 1M-pair subsample, seed 20261116;
  depth is for the subsample, copies per cell are scaled to the whole run (x pairs in run / pairs sampled).
- strict_v1 = the Stage 2 KMA rule (template identity >= 90 % and template coverage >= 60 %, no read minimum);
  for DIAMOND tools aligned identity >= 90 % and gene coverage >= 60 %.
- gene key (cross-database comparison): gene name lower-cased, 'bla' prefix and allele suffix (-<digits>...) removed,
  non-alphanumerics removed; MEGARes uses its group field. Approximate: different naming schemes can still disagree.
"""

import csv
import gzip
import os
import re
import sys
from collections import defaultdict

WORK, REPO, OUT = sys.argv[1:4]
A = os.environ.get("BIRDS_BAT_DB_DIR", "/home/resi/workspace/.resi/work/birds-bat-s3a-1117/db")
SET_LABEL = os.environ.get("S3B_SET_LABEL", "mallard")
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(10**8)

KMA_DBS = ["resfinder", "card", "amrfinderplus", "megares3", "megares4", "resfinderfg", "abricate_ncbi",
           "abricate_argannot"]
DMND_DBS = ["bacmet", "args_oap", "deeparg_ss", "deeparg_ss_sub1M"]
# Only tools finished for every run are tabled (env S3B_TOOLS = comma list of database names; default all).
ONLY = set(os.environ["S3B_TOOLS"].split(",")) if os.environ.get("S3B_TOOLS") else None
IDS, COVS, READS = (80, 90, 95), (50, 70, 90), (5, 10)
SETS = [f"id{i}_cov{c}_r{r}" for i in IDS for c in COVS for r in READS] + ["strict_v1"]


def tsv(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(name, cols, rows):
    with open(os.path.join(OUT, name), "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])


def split_out(name, cols, rows):
    """CARD rows go to *_card_internal.tsv only (CARD licence: internal checks)."""
    stem = name[:-4]
    write(name, cols, [r for r in rows if r.get("database") != "card" and not r.get("_card")])
    write(f"{stem}_card_internal.tsv", cols, rows)


# ---------- samples and cells
# CSC route (scripts/csc/read_tables.sh): S3B_SAMPLES_TSV = its own sample table (run_accession, sample_id, group) and
# S3B_RUN_PREFIX = "" for public bat names (RAE_8, 91, ...). Unset, both are the first manuscript's.
samples = {r["run_accession"]: r for r in tsv(os.environ.get("S3B_SAMPLES_TSV", os.path.join(REPO, "resources/samples.tsv")))}
runs = sorted(d for d in os.listdir(os.path.join(WORK, "out")) if d.startswith(os.environ.get("S3B_RUN_PREFIX", "SRR")))


def cells_of(run):
    p = os.path.join(WORK, "stage2_runs", run, "cells.tsv")
    if os.path.exists(p):
        return float(tsv(p)[0]["cells"]), "stage2_ko30"
    p = os.path.join(WORK, "out", run, "args_oap", "out", "metadata.txt")
    if os.path.exists(p):
        return float(tsv(p)[0]["nCell"]), "args_oap_stage_one"
    return None, "missing"


# ---------- native classes
def load_classes():
    c = {}
    c["resfinder"] = {r["Gene_accession no."]: r["Class"] for r in tsv(f"{A}/resfinder/repo/phenotypes.txt")}
    c["resfinderfg"] = {r["Gene_accession no."]: r["Class"] for r in tsv(f"{A}/resfinderfg/repo/phenotypes.txt")}
    aro = {r["ARO Accession"]: r for r in tsv(f"{A}/card/aro_index.tsv")}
    c["card_aro"] = aro
    fam = {}
    with open(f"{A}/amrfinderplus/latest/fam.tsv") as h:
        head = h.readline().lstrip("#").rstrip("\n").split("\t")
        for line in h:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            fam[r["node_id"]] = r
    c["amrfinderplus_fam"] = fam
    sarg = {}
    for f in ("single", "two", "multi"):
        for r in tsv(f"{A}/sarg_argsoap/{f}-component_structure.txt"):
            sarg[r["gene"]] = (r["type"], r["subtype"])
    c["sarg"] = sarg
    bac = {r["BacMet_ID"]: r for r in tsv(f"{A}/bacmet/BacMet2_EXP.753.mapping.txt")}
    c["bacmet"] = bac
    dl = {}
    # DeepARG is not run on CSC (no database there); its lengths are only read when the file exists.
    if os.path.exists(f"{A}/deeparg/deeparg/database/v2/features.gene.length"):
        with open(f"{A}/deeparg/deeparg/database/v2/features.gene.length") as h:
            for line in h:
                k, v = line.rstrip("\n").split("\t")
                dl[k] = int(v)
    c["deeparg_len"] = dl
    return c


CL = load_classes()
ARGANNOT = {"AGly": "aminoglycoside", "Bla": "beta-lactam", "Flq": "fluoroquinolone", "Gly": "glycopeptide",
            "MLS": "macrolide-lincosamide-streptogramin", "Phe": "phenicol", "Rif": "rifampicin",
            "Sul": "sulfonamide", "Tet": "tetracycline", "Tmt": "trimethoprim", "Fcd": "fosfomycin",
            "Fcyn": "fosfomycin", "Col": "colistin", "Ntmdz": "nitroimidazole", "Oxzln": "oxazolidinone",
            "Bla_Carb": "beta-lactam"}


def gene_and_class(db, template):
    """-> gene, native class, extra annotation."""
    t = template
    if db == "resfinder":
        return re.split(r"_\d+_", t)[0], CL["resfinder"].get(t, ""), ""
    if db == "resfinderfg":
        return re.split(r"_\d+_", t)[0], CL["resfinderfg"].get(t, ""), ""
    if db == "card":
        f = t.split("|")
        aro = next((x for x in f if x.startswith("ARO:")), "")
        r = CL["card_aro"].get(aro, {})
        name = f[-1].split(" [")[0] if f else t
        return name, r.get("Drug Class", ""), r.get("AMR Gene Family", "")
    if db == "amrfinderplus":
        f = t.split(" ")[0].split("|")
        node, sym = (f[4], f[5]) if len(f) > 5 else (t, t)
        r = CL["amrfinderplus_fam"].get(node) or CL["amrfinderplus_fam"].get(sym) or {}
        typ0 = " ".join(x for x in (r.get("type", ""), r.get("subtype", "")) if x)
        seen = set()
        while r and not r.get("class") and r.get("parent_node_id") and r["parent_node_id"] not in seen:
            seen.add(r["parent_node_id"])
            r = CL["amrfinderplus_fam"].get(r["parent_node_id"], {})
        typ = typ0 or r.get("type", "")
        cls = r.get("class", "") or typ
        return sym, cls, typ
    if db in ("megares3", "megares4"):
        f = t.split("|")
        return (f[4] if len(f) > 4 else t), (f[2] if len(f) > 2 else ""), ";".join(f[1:2] + f[5:6])
    if db == "abricate_ncbi":
        f = t.split("~~~")
        desc = f[3] if len(f) > 3 else ""
        return f[1], desc.split(" ")[0], ""
    if db == "abricate_argannot":
        f = t.split("~~~")
        m = re.match(r"\((\w+)\)", f[1])
        return f[1], (ARGANNOT.get(m.group(1), m.group(1)) if m else ""), ""
    if db == "args_oap":
        typ, sub = CL["sarg"].get(t, ("", ""))
        return (sub.split("__", 1)[1] if "__" in sub else (sub or t)), typ, ""
    if db == "bacmet":
        bid = t.split("|")[0]
        r = CL["bacmet"].get(bid, {})
        return r.get("Gene_name", t.split("|")[1] if "|" in t else t), r.get("Compound", ""), ""
    if db.startswith("deeparg_ss"):
        f = t.split("|")
        return (f[2] if len(f) > 2 else t), (f[3] if len(f) > 3 else ""), ""
    return t, "", ""


# ---------- class harmonisation
RULES = [
    ("aminoglycoside", r"aminoglycos|amikacin|gentamicin|kanamycin|tobramycin|streptomycin|spectinomycin|neomycin|apramycin|hygromycin|aminocyclitol|plazomicin|16s-rrna-methyl"),
    ("beta-lactam", r"beta.?lactam|betalactam|penam|cephalospor|carbapenem|cephamycin|monobactam|penem|methicillin|ampicillin|carbenicillin|piperacillin|amoxicillin|cefotaxime|ceftazidime|ceftriaxone|bla"),
    ("macrolide-lincosamide-streptogramin", r"macrolide|lincosamide|streptogramin|erythromycin|azithromycin|clindamycin|tylosin|mls|pristinamycin|virginiamycin|spiramycin"),
    ("tetracycline", r"tetracycl|tigecycline|doxycycline|minocycline|oxytetracycline"),
    ("phenicol", r"phenicol|chloramphenicol|florfenicol"),
    ("sulfonamide", r"sulfonamide|sulphonamide|sulfamethoxazole|sulfadiazine|sulfisoxazole|folate pathway"),
    ("trimethoprim", r"trimethoprim|diaminopyrimidine"),
    ("quinolone", r"quinolone|fluoroquinolone|ciprofloxacin|nalidixic"),
    ("glycopeptide", r"glycopeptide|vancomycin|teicoplanin"),
    ("polymyxin", r"polymyxin|colistin|peptide antibiotic"),
    ("fosfomycin", r"fosfomycin|phosphonic"),
    ("rifamycin", r"rifamycin|rifampicin|rifampin"),
    ("oxazolidinone", r"oxazolidinone|linezolid"),
    ("nitroimidazole", r"nitroimidazole|metronidazole"),
    ("fusidic acid", r"fusid"),
    ("pleuromutilin", r"pleuromutilin|tiamulin"),
    ("bacitracin", r"bacitracin"),
    ("mupirocin", r"mupirocin|pseudomonic"),
    ("streptothricin", r"streptothricin|nucleoside"),
    ("bleomycin", r"bleomycin"),
    ("multidrug", r"multidrug|multi-drug|multi-compound|efflux"),
    ("metal", r"\bmetal|copper|zinc|cadmium|mercury|arsenic|silver|nickel|cobalt|chromium|lead|tellurite|tellurium|gallium|aluminium|aluminum|iron|antimony|bismuth|\(cu\)|\(zn\)|\(hg\)|\(as\)|\(ag\)|\(ni\)|\(co\)|\(cd\)|\(cr\)|\(pb\)|\(te\)"),
    ("biocide", r"biocide|quaternary|qac|triclosan|chlorhexidine|disinfect|acridine|ethidium|benzalkonium|cetrimide|cetylpyridinium|antiseptic|phenolic|biguanide|peroxide|sodium dodecyl|sds|paraquat|acriflavine|crystal violet|rhodamine|dapi|hoechst|deoxycholate|bile"),
    ("elfamycin", r"elfamycin"),
    ("aminocoumarin", r"aminocoumarin|novobiocin"),
    ("peptide", r"lipopeptide|daptomycin|cationic antimicrobial peptide|defensin"),
    ("d-cycloserine", r"cycloserine|analog of d-alanine"),
    ("virulence-stress", r"^virulence|^stress|toxin"),
]


def harmonise(native):
    n = native.lower().replace("_", " ")
    out = [c for c, rx in RULES if re.search(rx, n)]
    if not out:
        return "other" if n.strip() else "unclassified"
    anti = [c for c in out if c not in ("multidrug", "metal", "biocide", "virulence-stress", "peptide")]
    if len(anti) >= 3 and "multidrug" not in out:
        out.append("multidrug")
    return ";".join(out)


def gene_key(db, gene, extra):
    g = gene
    if db in ("megares3", "megares4"):
        g = gene  # group field
    g = re.sub(r"^\(\w+\)", "", g)            # ARG-ANNOT class prefix
    g = re.sub(r"^bla", "", g, flags=re.I)
    g = re.sub(r"-\d.*$", "", g)              # allele suffix
    return re.sub(r"[^a-z0-9]", "", g.lower())


# ---------- KMA
def read_kma(run, db):
    d = os.path.join(WORK, "out", run, f"kma_{db}")
    res = os.path.join(d, f"{run}.kma_{db}.res")
    if not os.path.exists(os.path.join(d, ".done")):
        return None
    ms = {}
    with open(os.path.join(d, f"{run}.kma_{db}.mapstat")) as h:
        head = None
        for line in h:
            if line.startswith("# refSequence"):
                head = line[2:].rstrip("\n").split("\t")
                continue
            if line.startswith("#") or not line.strip():
                continue
            v = line.rstrip("\n").split("\t")
            ms[v[0].strip()] = dict(zip(head, v))
    rows = []
    with open(res) as h:
        head = [x.strip() for x in h.readline().lstrip("#").rstrip("\n").split("\t")]
        for line in h:
            r = dict(zip(head, [x.strip() for x in line.rstrip("\n").split("\t")]))
            m = ms.get(r["Template"], {})
            rows.append({"template": r["Template"], "template_length": int(r["Template_length"]),
                         "template_identity": float(r["Template_Identity"]),
                         "aligned_identity": float(r["Query_Identity"]),
                         "gene_coverage": float(r["Template_Coverage"]), "depth": float(r["Depth"]),
                         "reads": int(m.get("readCountAln", 0) or 0)})
    return rows


# ---------- DIAMOND read hits -> per template, per identity floor
def dmnd_hits(run, db):
    """-> list of (template, slen, pident, alnlen, sstart, send) best hit per read, or None if not done."""
    d = os.path.join(WORK, "out", run, {"bacmet": "bacmet_diamond"}.get(db, db))
    if not os.path.exists(os.path.join(d, ".done")):
        return None
    hits = []
    if db == "bacmet":
        for m in (1, 2):
            with open(os.path.join(d, f"{run}.bacmet_{m}.tsv")) as h:
                for line in h:
                    q, s, pid, ln, ql, sl, ss, se, *_ = line.rstrip("\n").split("\t")
                    hits.append((s, int(sl), float(pid), int(ln), int(ss), int(se)))
    elif db == "args_oap":
        p = os.path.join(d, "sarg_positions.tsv")
        if not os.path.exists(p):
            return None
        with open(p) as h:
            for line in h:
                q, s, pid, ln, ql, sl, ss, se, ev, bs = line.rstrip("\n").split("\t")
                hits.append((s, int(sl), float(pid), int(ln), int(ss), int(se)))
    elif db.startswith("deeparg_ss"):
        arg = {}
        with open(os.path.join(d, f"{run}.deeparg_ss.mapping.ARG")) as h:
            head = h.readline().lstrip("#").rstrip("\n").split("\t")
            for line in h:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                arg[r["read_id"]] = r["best-hit"]
        p = os.path.join(d, f"{run}.deeparg_ss.align.arg_reads.tsv.gz")
        best = {}
        if os.path.exists(p):
            with gzip.open(p, "rt") as h:
                for line in h:
                    f = line.rstrip("\n").split("\t")
                    q, s = f[0], f[1]
                    if arg.get(q) == s and q not in best:
                        best[q] = (s, CL["deeparg_len"].get(s, 0), float(f[2]), int(f[3]), int(f[8]), int(f[9]))
        hits = list(best.values())
    return hits


def summarise_dmnd(hits, floor):
    by = defaultdict(list)
    for h in hits:
        if h[2] >= floor:
            by[h[0]].append(h)
    out = {}
    for t, hs in by.items():
        sl = hs[0][1] or 1
        iv = sorted((min(a, b), max(a, b)) for *_, a, b in hs)
        cov, cs, ce = 0, None, None
        for a, b in iv:
            if cs is None or a > ce + 1:
                if cs is not None:
                    cov += ce - cs + 1
                cs, ce = a, b
            else:
                ce = max(ce, b)
        if cs is not None:
            cov += ce - cs + 1
        aln = sum(h[3] for h in hs)
        out[t] = {"template": t, "template_length": sl, "reads": len(hs),
                  "aligned_identity": round(sum(h[2] * h[3] for h in hs) / aln, 3) if aln else 0,
                  "gene_coverage": round(100 * min(cov, sl) / sl, 3), "depth": round(aln / sl, 6),
                  "template_identity": ""}
    return out


# ---------- build
hits, grid, srows = [], [], []
SCALE = {}
for run in runs:
    s = samples.get(run, {})
    sid = s.get("sample_id", run)
    cells, csrc = cells_of(run)
    srow = {"run_accession": run, "sample_id": sid, "group": s.get("group", ""), "cells": cells, "cells_source": csrc}
    for d in sorted(os.listdir(os.path.join(WORK, "out", run))):
        tp = os.path.join(WORK, "out", run, d, "timing.tsv")
        if os.path.exists(tp):
            trow = tsv(tp)
            if trow:  # a timing file with only its header (CSC run, 12 Dec 2026) leaves the cell empty
                srow[f"seconds_{d}"] = trow[0]["seconds"]
            else:
                print(f"WARNING: {run}/{d}/timing.tsv has no data row; seconds_{d} left empty", file=sys.stderr)
    srows.append(srow)

    def add(db, base, per_floor):
        g, nat, extra = gene_and_class(db, base["template"])
        common = {"database": db, "run_accession": run, "sample_id": sid, "template": base["template"], "gene": g,
                  "gene_key": gene_key(db, g, extra), "native_class": nat, "class": harmonise(nat),
                  "annotation": extra, "template_length": base["template_length"], "cells": cells}
        sc = SCALE.get((run, db), 1.0)
        cpc = lambda dep: round(dep * sc / cells, 8) if cells else "NA"
        strict = (base["template_identity"] if db in KMA_DBS else base["aligned_identity"])
        sv1 = int(strict != "" and float(strict) >= 90 and base["gene_coverage"] >= 60)
        hits.append({**common, "reads": base["reads"], "aligned_identity": base["aligned_identity"],
                     "template_identity": base["template_identity"], "gene_coverage": base["gene_coverage"],
                     "depth": base["depth"], "copies_per_cell": cpc(base["depth"]), "strict_v1": sv1})
        for i in IDS:
            m = per_floor(i)
            if m is None:
                continue
            for c in COVS:
                for r in READS:
                    ok = int(m["aligned_identity"] >= i and m["gene_coverage"] >= c and m["reads"] >= r)
                    grid.append({**common, "threshold_set": f"id{i}_cov{c}_r{r}", "reads": m["reads"],
                                 "aligned_identity": m["aligned_identity"], "gene_coverage": m["gene_coverage"],
                                 "depth": m["depth"], "copies_per_cell": cpc(m["depth"]), "pass": ok})
        grid.append({**common, "threshold_set": "strict_v1", "reads": base["reads"],
                     "aligned_identity": base["aligned_identity"], "gene_coverage": base["gene_coverage"],
                     "depth": base["depth"], "copies_per_cell": cpc(base["depth"]), "pass": sv1})

    for db in KMA_DBS:
        if ONLY and db not in ONLY:
            continue
        rows = read_kma(run, db)
        for b in rows or []:
            add(db, b, lambda i, b=b: b)
    for db in DMND_DBS:
        if ONLY and db not in ONLY:
            continue
        hs = dmnd_hits(run, db)
        if hs is None:
            continue
        scale = 1.0  # subsample: copies scaled up to the whole run (pairs in run / pairs sampled)
        sp = os.path.join(WORK, "out", run, db, "subsample.tsv")
        if os.path.exists(sp):
            sr = tsv(sp)[0]
            scale = int(sr["pairs_in_run"]) / (int(sr["reads_in_fasta"]) / 2)
            hs = [h for h in hs]
            SCALE[(run, db)] = scale
        floors = {i: summarise_dmnd(hs, i) for i in IDS}
        base = summarise_dmnd(hs, 0)
        for t, b in base.items():
            add(db, b, lambda i, t=t: floors[i].get(t))

HC = ["database", "run_accession", "sample_id", "template", "gene", "gene_key", "native_class", "class", "annotation",
      "template_length", "reads", "aligned_identity", "template_identity", "gene_coverage", "depth", "cells",
      "copies_per_cell", "strict_v1"]
split_out("hits.tsv", HC, hits)
GC = ["threshold_set", "database", "run_accession", "sample_id", "template", "gene", "gene_key", "class", "reads",
      "aligned_identity", "gene_coverage", "depth", "copies_per_cell", "pass"]
split_out("grid.tsv", GC, grid)

# per threshold set x db x sample
agg = defaultdict(lambda: {"genes": set(), "templates": 0, "reads": 0, "cpc": 0.0})
for g in grid:
    if g["pass"]:
        a = agg[(g["threshold_set"], g["database"], g["run_accession"], g["sample_id"])]
        a["genes"].add(g["gene"]); a["templates"] += 1; a["reads"] += g["reads"]
        a["cpc"] += g["copies_per_cell"] if g["copies_per_cell"] != "NA" else 0
dbs_run = sorted({h["database"] for h in hits})
summ = []
for ts in SETS:
    for db in dbs_run:
        for run in runs:
            sid = samples.get(run, {}).get("sample_id", run)
            a = agg.get((ts, db, run, sid), {"genes": set(), "templates": 0, "reads": 0, "cpc": 0.0})
            summ.append({"threshold_set": ts, "database": db, "run_accession": run, "sample_id": sid,
                         "genes": len(a["genes"]), "templates": a["templates"], "reads": a["reads"],
                         "copies_per_cell": round(a["cpc"], 8)})
split_out("gene_summary.tsv", ["threshold_set", "database", "run_accession", "sample_id", "genes", "templates",
                               "reads", "copies_per_cell"], summ)

# blanks
blank_runs = {r for r in runs if samples.get(r, {}).get("group") == "control"}
passed_key = defaultdict(set)
for g in grid:
    if g["pass"] and g["run_accession"] not in blank_runs:
        passed_key[(g["threshold_set"], g["database"], g["gene_key"])].add(g["run_accession"])
blank = []
for g in grid:
    if g["pass"] and g["run_accession"] in blank_runs:
        blank.append({**g, f"{SET_LABEL}_samples_with_gene":
                      len(passed_key[(g["threshold_set"], g["database"], g["gene_key"])])})
split_out("blank_genes.tsv", ["threshold_set", "database", "sample_id", "run_accession", "gene", "gene_key", "class",
                              "template", "reads", "aligned_identity", "gene_coverage", "depth", "copies_per_cell",
                              f"{SET_LABEL}_samples_with_gene"], blank)

# gene-level comparison
for card in (False, True):
    det = defaultdict(set)
    for g in grid:
        if g["pass"] and (card or g["database"] != "card"):
            det[(g["threshold_set"], g["run_accession"], g["sample_id"], g["gene_key"])].add(g["database"])
    rows = []
    dlist = [d for d in dbs_run if card or d != "card"]
    for (ts, run, sid, key), ds in sorted(det.items()):
        rows.append({"threshold_set": ts, "run_accession": run, "sample_id": sid, "gene_key": key,
                     "n_databases": len(ds), "databases": ",".join(sorted(ds)), **{d: int(d in ds) for d in dlist}})
    write("compare_gene_card_internal.tsv" if card else "compare_gene.tsv",
          ["threshold_set", "run_accession", "sample_id", "gene_key", "n_databases", "databases"] + dlist, rows)

# class-level comparison (a gene with several classes counts once in each)
ca = defaultdict(lambda: {"genes": set(), "cpc": 0.0})
for g in grid:
    if g["pass"]:
        for c in g["class"].split(";"):
            a = ca[(g["threshold_set"], g["run_accession"], g["sample_id"], c, g["database"])]
            a["genes"].add(g["gene"]); a["cpc"] += g["copies_per_cell"] if g["copies_per_cell"] != "NA" else 0
crow = [{"threshold_set": k[0], "run_accession": k[1], "sample_id": k[2], "class": k[3], "database": k[4],
         "genes": len(v["genes"]), "copies_per_cell": round(v["cpc"], 8)} for k, v in sorted(ca.items())]
split_out("compare_class.tsv", ["threshold_set", "run_accession", "sample_id", "class", "database", "genes",
                                "copies_per_cell"], crow)

# class mapping (all reference sequences that had any read, plus counts)
cm = defaultdict(int)
for h in hits:
    cm[(h["database"], h["native_class"], h["class"])] += 1
split_out("class_mapping.tsv", ["database", "native_class", "class", "hit_rows"],
          [{"database": k[0], "native_class": k[1], "class": k[2], "hit_rows": v} for k, v in sorted(cm.items())])

# CARD gene -> family table (every protein homolog template)
fam = []
with open(f"{A}/card/kma/card_homolog.name") as h:
    for line in h:
        t = line.rstrip("\n")
        f = t.split("|")
        aro = next((x for x in f if x.startswith("ARO:")), "")
        r = CL["card_aro"].get(aro, {})
        org = t.split(" [", 1)[1].rstrip("]") if " [" in t else ""
        fam.append({"template": t, "aro": aro, "gene": f[-1].split(" [")[0], "organism": org,
                    "escherichia_coli": int(org.startswith("Escherichia coli")),
                    "amr_gene_family": r.get("AMR Gene Family", ""), "drug_class": r.get("Drug Class", ""),
                    "class": harmonise(r.get("Drug Class", "")), "resistance_mechanism": r.get("Resistance Mechanism", "")})
write("card_gene_family_card_internal.tsv", ["template", "aro", "gene", "organism", "escherichia_coli",
      "amr_gene_family", "drug_class", "class", "resistance_mechanism"], fam)

scols = ["run_accession", "sample_id", "group", "cells", "cells_source"] + sorted({k for r in srows for k in r if k.startswith("seconds_")})
write("samples.tsv", scols, srows)
print(f"{len(runs)} runs, {len(hits)} hit rows, {len(grid)} grid rows -> {OUT}")
