#!/usr/bin/env python3
"""Stage 3j: culture-comparable gene panel from existing Stage 3b/3c tables plus a sensitive ResFinder read search.

Step 1  every row of the Stage 3b read tables and Stage 3c contig tables (all databases, all rules) is matched to
        the panel; per sample x panel gene the best hit is reported, overall and among ResFinder/AMRFinderPlus hits.
Step 2  for sample x gene pairs without a supported hit, the bowtie2 search of the host-free reads against the full
        ResFinder database (culture_panel_search.sh) is scored: identity >= 80 %, template coverage >= 50 %,
        >= 5 read pairs on the best template of the gene.
Support a hit counts only if ResFinder or AMRFinderPlus (KMA on AMR_CDS, blastn on AMR_CDS or the AMRFinderPlus
        tool) found the gene; MEGARes / ARG-ANNOT / NCBI-abricate / SARG / DeepARG / ARGs-OAP / CARD alone never do.
mcr     ResFinder names mcr-1 to mcr-10 only to the allele level; a hit is counted as mcr-1 to mcr-10 only at
        >= --mcr-min-identity nucleotide (or protein) identity, the ResFinder gene-calling default, and never when
        AMRFinderPlus names an mcr outside 1-10 (mcr-11 ...). Below that it is reported as mcr_like_not_mcr1_to_10.
AMRFinderPlus assembly calls (the AMRFinderPlus tool on the Stage 3c contigs, database amrfinderplus_tool) are one of
        the contig sources and count as support; hits.tsv / presence_long.tsv name the call, and
        host_summary_amrfinderplus_effect.tsv gives the per-host counts with and without that source.
Flags   transposase / integrase / insertion-sequence: hit annotation text, known IS-derived reference entries, and
        for contig hits (and step-2 reads, through the read -> contig mapping) overlap with a geNomad-annotated
        transposase, integrase, recombinase or IS gene.

Outputs (outdir): hits.tsv (one row per sample x gene with any hit), hits_all.tsv (every matching table row and
search template), presence_matrix.tsv, presence_long.tsv, host_summary.tsv; *_card_internal.tsv copies of the hit
tables with CARD/RGI rows.  For the Nathusius bat: pass its sample_qc.tsv, its stage3b/3c result directories and
its search directory.
host_summary_tet_family.tsv: per host, tet(O) itself, the tet(O/W/32/O) mosaic (related variant) and their union.
"""
import argparse
import collections
import csv
import gzip
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import excluded_contigs  # noqa: E402

csv.field_size_limit(10 ** 9)

PANEL = ["blaCTX-M", "blaTEM", "blaSHV", "blaCMY", "blaOXA-1", "blaDHA", "blaACC", "blaNDM", "blaKPC", "blaVIM",
         "blaIMP", "blaOXA-48-like", "mcr-1_to_10", "qnrA", "qnrB", "qnrS", "aac(6')-Ib-cr", "sul1", "sul2", "sul3",
         "dfrA", "tet(A)", "tet(B)", "tet(M)", "tet(O)", "aadA", "strA", "strB", "erm(B)", "mef(A)", "vanA", "vanB",
         "mecA", "cfr", "optrA", "poxtA", "floR"]
SUPPORT_DBS = {"resfinder", "amrfinderplus", "amrfinderplus_tool"}
CARD_DBS = {"card"}
MOBILE_RE = re.compile(r"transpos|integrase|insertion[ _]?(sequence|element)|\bIS\d|\btnp|\bintI|recombinase|resolvase",
                       re.I)
# MEGARes 'CTX' entries that are IS903 tnpA, not CTX-M (checked against NCBI; see project notes)
IS_DERIVED_TEMPLATES = {"MEG_2378", "MEG_2430", "MEG_2435"}
# MEGARes entries carrying non-gene flank: MEG_2434 = blaCTX-M-8 CDS at 274-1149 plus 273 bp upstream sequence
FLANKED_TEMPLATES = {"MEG_2434": "reference_includes_273bp_upstream_flank"}
REL_ID, REL_COV, REL_READS = 80.0, 50.0, 5
MCR_MIN_ID = 90.0
MCR_LIKE = "mcr_like_not_mcr1_to_10"
AMRFINDER_TOOL = "amrfinderplus_tool"

# MEGARes group (last header field) -> panel gene, group-level only
MEGARES_GROUPS = {"CTX": "blaCTX-M", "TEM": "blaTEM", "SHV": "blaSHV", "CMY": "blaCMY", "DHA": "blaDHA",
                  "ACC": "blaACC", "NDM": "blaNDM", "KPC": "blaKPC", "VIM": "blaVIM", "IMP": "blaIMP",
                  "MCR": "mcr-1_to_10", "QNRA": "qnrA", "QNRB": "qnrB", "QNRS": "qnrS", "SULI": "sul1",
                  "SULII": "sul2", "SULIII": "sul3", "DFRA": "dfrA", "TETA": "tet(A)", "TETB": "tet(B)",
                  "TETM": "tet(M)", "TETO": "tet(O)", "AADA": "aadA", "APH3-DPRIME": "strA", "APH6": "strB",
                  "ERMB": "erm(B)", "MEFA": "mef(A)", "VANA": "vanA", "VANB": "vanB", "MECA": "mecA", "CFR": "cfr",
                  "OPTRA": "optrA", "POXT": "poxtA", "FLOR": "floR"}


def load_oxa_families(amrprot):
    fam = {}
    with open(amrprot) as fh:
        for line in fh:
            if line.startswith(">"):
                f = line[1:].split("|")
                if len(f) > 4 and f[3].startswith("blaOXA-"):
                    fam[f[3].lower()] = f[4]
    fam.setdefault("blaoxa-30", "blaOXA-1_fam")   # OXA-30 is OXA-1 (renamed)
    return fam


def classify(db, gene, template, oxa_fam):
    """-> (panel_gene, match) with match exact | group (database group, not gene-level) | related, or None."""
    g = gene.strip()
    tag = ""
    m = re.match(r"^\(([A-Za-z]+)\)(.*)$", g)            # ARG-ANNOT '(Bla)blaTEM-1'
    if m:
        tag, g = m.group(1).lower(), m.group(2)
    gl = g.lower().replace("’", "'")
    if db.startswith("megares"):
        grp = template.split("|")[-1] if "|" in template else g
        if grp == "RequiresSNPConfirmation":
            grp = template.split("|")[-2]
        pg = MEGARES_GROUPS.get(grp.upper())
        return (pg, "group") if pg else None
    b = gl[3:] if gl.startswith("bla") else gl
    bla_ok = tag in ("", "bla")
    if bla_ok:
        if re.match(r"^ctx-?m", b):
            return "blaCTX-M", "exact"
        for key, pg in (("tem", "blaTEM"), ("shv", "blaSHV"), ("cmy", "blaCMY"), ("dha", "blaDHA"),
                        ("acc", "blaACC"), ("ndm", "blaNDM"), ("kpc", "blaKPC"), ("vim", "blaVIM"),
                        ("imp", "blaIMP")):
            if re.match(rf"^{key}(-?\d+[a-z]?)?$", b):
                return pg, "exact"
        mo = re.match(r"^oxa-?(\d+)$", b)
        if mo:
            f = oxa_fam.get(f"blaoxa-{mo.group(1)}", "")
            if f == "blaOXA-1_fam":
                return "blaOXA-1", "exact"
            if f == "blaOXA-48_fam":
                return "blaOXA-48-like", "exact"
            return None
    mo = re.match(r"^mcr-?(\d+)(\.\d+)?$", gl)
    if mo and 1 <= int(mo.group(1)) <= 10:
        return "mcr-1_to_10", "exact"
    if mo:
        return "mcr-1_to_10", "mcr_like"                 # mcr-11 and later: outside the culture panel
    mo = re.match(r"^qnr([abs])\d*$", gl)
    if mo:
        return f"qnr{mo.group(1).upper()}", "exact"
    if re.match(r"^aac\(6'\)-ib-cr\d*$", gl):
        return "aac(6')-Ib-cr", "exact"
    if re.match(r"^aac\(6'\)-ib(\d+|-[a-z]+)?$", gl):
        return "aac(6')-Ib-cr", "related"
    mo = re.match(r"^sul([123])$", gl)
    if mo:
        return f"sul{mo.group(1)}", "exact"
    if re.match(r"^dfra\d+[a-z]?$", gl):
        return "dfrA", "exact"
    mo = re.match(r"^tet\(?([abmo])\)?$", gl)
    if mo:
        return f"tet({mo.group(1).upper()})", "exact"
    if re.match(r"^tet\(?(o/|w/32/o|o/w)", gl):
        return "tet(O)", "related"                       # mosaic tet(O/W/32/O) etc.
    if re.match(r"^aada\d+[a-z]?$", gl):
        return "aadA", "exact"
    if gl in ("stra", "aph(3'')-ib"):
        return "strA", "exact"
    if gl in ("strb", "aph(6)-id"):
        return "strB", "exact"
    if gl in ("erm(b)", "ermb"):
        return "erm(B)", "exact"
    if gl in ("mef(a)", "mefa"):
        return "mef(A)", "exact"
    if gl in ("mef(e)", "mefe"):
        return "mef(A)", "related"
    if gl in ("vana", "vanhax"):
        return "vanA", "exact"
    if gl in ("vanb", "vanhbx"):
        return "vanB", "exact"
    if gl == "meca":
        return "mecA", "exact"
    if gl in ("meca1", "meca2"):
        return "mecA", "related"                         # staphylococcal intrinsic homologues
    if gl == "cfr":
        return "cfr", "exact"
    if re.match(r"^cfr\(?[a-e]\)?$", gl):
        return "cfr", "related"                          # cfr(A)-cfr(E) variants
    if gl == "optra":
        return "optrA", "exact"
    if gl == "poxta":
        return "poxtA", "exact"
    if gl == "flor":
        return "floR", "exact"
    return None


def fnum(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def mobile_text(*fields):
    txt = " ".join(f for f in fields if f)
    if MOBILE_RE.search(txt):
        return "annotation_" + MOBILE_RE.search(txt).group(0).strip().lower().replace(" ", "_")
    tid = fields[0].split("|")[0] if fields and fields[0] else ""
    if tid in IS_DERIVED_TEMPLATES:
        return "is903_tnpA_reference"
    if tid in FLANKED_TEMPLATES:
        return FLANKED_TEMPLATES[tid]
    return ""


class Genomad:
    """geNomad gene annotations per run: mobile-element genes per contig."""

    def __init__(self, pattern):
        self.pattern = pattern
        self.cache = {}

    def mobile_genes(self, run):
        if run in self.cache:
            return self.cache[run]
        path = self.pattern.format(run=run)
        genes = collections.defaultdict(list)
        if os.path.exists(path):
            with open(path) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if MOBILE_RE.search(r.get("annotation_description", "") or ""):
                        contig = r["gene"].rsplit("_", 1)[0]
                        genes[contig].append((int(r["start"]), int(r["end"]), r["annotation_description"]))
        else:
            genes = None
        self.cache[run] = genes
        return genes

    def overlap(self, run, contig, start, end):
        genes = self.mobile_genes(run)
        if genes is None:
            return "genomad_missing"
        lo, hi = min(start, end), max(start, end)
        for s, e, desc in genes.get(contig, []):
            ov = min(hi, e) - max(lo, s) + 1
            if ov >= 0.5 * (hi - lo + 1):
                return "genomad_" + re.sub(r"\W+", "_", desc.strip().lower())[:40]
        return ""


def read_reads_tables(dirs, runs, oxa_fam):
    rows, seen = [], set()
    for d in dirs:
        path = os.path.join(d, "hits_card_internal.tsv")
        if not os.path.exists(path):
            path = os.path.join(d, "hits.tsv")
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["run_accession"] not in runs:
                    continue
                c = classify(r["database"], r["gene"], r["template"], oxa_fam)
                if not c:
                    continue
                key = ("reads", r["database"], r["run_accession"], r["template"])
                if key in seen:
                    continue
                seen.add(key)
                rows.append({"run_accession": r["run_accession"], "panel_gene": c[0], "match": c[1],
                             "level": "reads_3b", "database": r["database"], "gene": r["gene"],
                             "reference": r["template"], "contig": "", "identity": fnum(r["aligned_identity"]),
                             "coverage": fnum(r["gene_coverage"]), "reads": int(fnum(r["reads"])),
                             "copies_per_cell": fnum(r["copies_per_cell"]), "main_pass": int(r["strict_v1"]),
                             "main_rule": "strict_v1", "mobile_flag": mobile_text(r["template"], r.get("annotation", "")),
                             "source": os.path.basename(d.rstrip("/"))})
    return rows


def read_contig_tables(dirs, runs, oxa_fam, genomad, drop=None):
    """Panel calls from the Stage 3c contig tables; `drop` is the bacteria-only filter's run -> contigs."""
    drop = drop or {}
    rows, seen = [], set()
    for d in dirs:
        path = os.path.join(d, "hits_card_internal.tsv")
        if not os.path.exists(path):
            path = os.path.join(d, "hits.tsv")
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["run_accession"] not in runs:
                    continue
                if r["contig"] in drop.get(r["run_accession"], ()):
                    continue
                c = classify(r["database"], r["gene"], r["reference"], oxa_fam)
                if not c:
                    continue
                key = ("contigs", r["database"], r["run_accession"], r["reference"], r["contig"], r["start"])
                if key in seen:
                    continue
                seen.add(key)
                flag = mobile_text(r["reference"], r.get("mechanism", ""))
                if not flag and r["start"] and r["end"]:
                    flag = genomad.overlap(r["run_accession"], r["contig"], int(r["start"]), int(r["end"]))
                rows.append({"run_accession": r["run_accession"], "panel_gene": c[0], "match": c[1],
                             "level": "contigs_3c", "database": r["database"], "gene": r["gene"],
                             "reference": r["reference"], "contig": f"{r['contig']}:{r['start']}-{r['end']}",
                             "identity": fnum(r["identity"]), "coverage": fnum(r["coverage"]), "reads": "",
                             "copies_per_cell": fnum(r["copies_per_cell"]), "main_pass": int(fnum(r["main"])),
                             "main_rule": "stage3c_main", "mobile_flag": flag,
                             "source": os.path.basename(d.rstrip("/"))})
    return rows


def fasta_lengths(path):
    lens, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                lens[name] = 0
            else:
                lens[name] += len(line.strip())
    return lens


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def score_search(sam_path, tlen, oxa_fam):
    """-> {panel_gene: best template stats}, {template: set(read names)} for panel templates."""
    per_t = collections.defaultdict(lambda: {"frags": set(), "ivs": [], "match": 0, "alnlen": 0, "refbases": 0})
    with gzip.open(sam_path, "rt") as fh:
        for line in fh:
            f = line.split("\t", 12)
            t, cigar = f[2], f[5]
            if cigar == "*":
                continue
            ops = CIGAR_RE.findall(cigar)
            m = sum(int(n) for n, o in ops if o in "M=X")
            ins = sum(int(n) for n, o in ops if o == "I")
            dl = sum(int(n) for n, o in ops if o == "D")
            nm = int(re.search(r"NM:i:(\d+)", line).group(1))
            alen = m + ins + dl
            if alen < 50:
                continue
            ident = (m - (nm - ins - dl)) / alen
            if ident < REL_ID / 100:
                continue
            s = per_t[t]
            s["frags"].add(f[0])
            pos = int(f[3])
            s["ivs"].append((pos, pos + m + dl - 1))
            s["match"] += m - (nm - ins - dl)
            s["alnlen"] += alen
            s["refbases"] += m + dl
    best = {}
    names = {}
    for t, s in per_t.items():
        gene = t.rsplit("_", 2)[0]
        c = classify("resfinder", gene, t, oxa_fam)
        if not c:
            continue
        L = tlen[t]
        cov, last = 0, 0
        for a, b in sorted(s["ivs"]):
            a, b = max(a, last + 1), min(b, L)
            if b >= a:
                cov += b - a + 1
                last = b
        stats = {"template": t, "gene": gene, "match": c[1], "fragments": len(s["frags"]),
                 "identity": 100 * s["match"] / s["alnlen"], "coverage": 100 * cov / L,
                 "depth": s["refbases"] / L}
        stats["pass"] = int(stats["identity"] >= REL_ID and stats["coverage"] >= REL_COV
                            and stats["fragments"] >= REL_READS)
        if c[0] == "mcr-1_to_10" and c[1] == "exact" and stats["identity"] < MCR_MIN_ID:
            stats["match"] = "mcr_like"
        names[t] = s["frags"]
        k = (stats["pass"], stats["coverage"], stats["fragments"])
        key = c[0] if stats["match"] == "exact" else (c[0], stats["match"])
        cur = best.get(key)
        if cur is None or k > (cur["pass"], cur["coverage"], cur["fragments"]):
            best[key] = stats
    return best, names


def reads_to_contigs(bam, names, samtools):
    """read name -> list of (contig, start, end) from the Stage 3c read->contig BAM."""
    if not os.path.exists(bam):
        return None
    out = collections.defaultdict(list)
    p = subprocess.Popen([samtools, "view", "-F", "4", "-@", "2", bam], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        q, _, line_rest = line.partition("\t")
        if q in names:
            f = line_rest.split("\t", 5)
            pos = int(f[2])
            out[q].append((f[1], pos, pos + 149))
    p.wait()
    return out


def main():
    global MCR_MIN_ID
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc", required=True, help="sample_qc.tsv from sample_qc.py")
    ap.add_argument("--reads-dirs", nargs="+", required=True, help="Stage 3b results directories")
    ap.add_argument("--contig-dirs", nargs="+", required=True, help="Stage 3c results directories")
    ap.add_argument("--search-dir", required=True, help="culture_panel_search.sh output (<run>.sam.gz)")
    ap.add_argument("--resfinder-fasta", required=True)
    ap.add_argument("--amrprot", required=True, help="AMRFinderPlus AMRProt.fa (OXA family map)")
    ap.add_argument("--genomad-genes", required=True,
                    help="path pattern with {run} to geNomad <run>.contigs_genes.tsv")
    ap.add_argument("--contig-bam", required=True, help="path pattern with {run} to Stage 3c read->contig BAM")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--mcr-min-identity", type=float, default=MCR_MIN_ID)
    ap.add_argument("--contig-domain-labels", default="none",
                    help="results/contig_domain/contig_domain_labels.tsv.gz: drop the contig calls on contigs "
                         "Kraken2 labelled eukaryotic, archaeal or viral (the bacteria-only pass). The read "
                         "route and the read-mapping search route carry no contig and are unaffected.")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    MCR_MIN_ID = a.mcr_min_identity

    with open(a.qc) as fh:
        qc = {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t")}
    runs = list(qc)
    oxa_fam = load_oxa_families(a.amrprot)
    genomad = Genomad(a.genomad_genes)

    drop = excluded_contigs(a.contig_domain_labels) if a.contig_domain_labels != "none" else {}
    rows = read_reads_tables(a.reads_dirs, set(runs), oxa_fam) + read_contig_tables(a.contig_dirs, set(runs),
                                                                                    oxa_fam, genomad, drop)
    for r in rows:
        if r["panel_gene"] == "mcr-1_to_10" and r["match"] == "exact" and r["identity"] < MCR_MIN_ID:
            r["match"] = "mcr_like"
        r["supported_db"] = int(r["database"] in SUPPORT_DBS)
        r["relaxed_pass"] = int(r["identity"] >= REL_ID and r["coverage"] >= REL_COV
                                and (r["level"] == "contigs_3c" or r["reads"] >= REL_READS))
    by = collections.defaultdict(list)
    for r in rows:
        by[(r["run_accession"], r["panel_gene"])].append(r)

    tlen = fasta_lengths(a.resfinder_fasta)
    search = {}
    missing_search = []
    for run in runs:
        p = os.path.join(a.search_dir, f"{run}.sam.gz")
        if os.path.exists(p) and os.path.exists(os.path.join(a.search_dir, f"{run}.done")):
            search[run] = score_search(p, tlen, oxa_fam)
        else:
            missing_search.append(run)
    if missing_search:
        print(f"WARNING: no search output for {len(missing_search)} runs: {' '.join(missing_search)}", file=sys.stderr)

    def rank(r):
        return (r["match"] == "exact", r["supported_db"], r["main_pass"], r["relaxed_pass"],
                r["identity"] * r["coverage"], r["copies_per_cell"])

    hits, long_rows, all_rows = [], [], []
    for run in runs:
        q = qc[run]
        cells = float(q["cell_equivalents"])
        lod = float(q["detection_limit_cpc"])
        for pg in PANEL:
            cand = by.get((run, pg), [])
            gene_rows = [r for r in cand if r["database"] not in CARD_DBS]
            sup = [r for r in gene_rows if r["supported_db"] and r["match"] == "exact"]
            best = max(gene_rows, key=rank) if gene_rows else None
            bsup = max(sup, key=rank) if sup else None
            sres = search.get(run, ({}, {}))[0].get(pg)
            status, evidence, cpc = "", "", ""
            if bsup and any(r["main_pass"] for r in sup):
                bm = max((r for r in sup if r["main_pass"]), key=rank)
                status, evidence, cpc = "present", f"{bm['level']}:{bm['database']}:main", bm["copies_per_cell"]
            elif bsup and any(r["relaxed_pass"] for r in sup):
                br = max((r for r in sup if r["relaxed_pass"]), key=rank)
                status, evidence, cpc = "present_relaxed", f"{br['level']}:{br['database']}:80/50/5", br["copies_per_cell"]
            elif sres and sres["match"] == "exact" and sres["pass"]:
                status, evidence, cpc = "present_relaxed", "search:resfinder:80/50/5", sres["depth"] / cells
            else:
                status = "absent" if cells >= 80 else "not_assessable"
                ml = [r for r in gene_rows if r["supported_db"] and r["match"] == "mcr_like"
                      and (r["main_pass"] or r["relaxed_pass"])]
                sml = search.get(run, ({}, {}))[0].get((pg, "mcr_like"))
                rel = [r for r in gene_rows if r["supported_db"] and r["match"] == "related"
                       and (r["main_pass"] or r["relaxed_pass"])]
                srel = search.get(run, ({}, {}))[0].get((pg, "related"))
                if ml:
                    br = max(ml, key=rank)
                    status, cpc = MCR_LIKE, br["copies_per_cell"]
                    evidence = f"{br['level']}:{br['database']}:{br['gene']}:{'main' if br['main_pass'] else '80/50/5'}"
                elif sml and sml["pass"]:
                    status, cpc = MCR_LIKE, sml["depth"] / cells
                    evidence = f"search:resfinder:{sml['gene']}:80/50/5"
                elif rel:
                    br = max(rel, key=rank)
                    status, cpc = "related_variant_only", br["copies_per_cell"]
                    evidence = f"{br['level']}:{br['database']}:{br['gene']}:{'main' if br['main_pass'] else '80/50/5'}"
                elif srel and srel["pass"]:
                    status, cpc = "related_variant_only", srel["depth"] / cells
                    evidence = f"search:resfinder:{srel['gene']}:80/50/5"
            mobile = sorted({r["mobile_flag"] for r in sup + ([best] if best else []) if r["mobile_flag"]})
            search_mobile = ""
            if sres and sres["pass"] and status == "present_relaxed" and evidence.startswith("search"):
                names = search[run][1][sres["template"]]
                hitsmap = reads_to_contigs(a.contig_bam.format(run=run), names, a.samtools)
                if hitsmap is None:
                    search_mobile = "contig_bam_missing"
                else:
                    flags = collections.Counter()
                    for n in names:
                        for contig, s, e in hitsmap.get(n, []):
                            fl = genomad.overlap(run, contig, s, e)
                            if fl:
                                flags[fl] += 1
                    placed = sum(1 for n in names if hitsmap.get(n))
                    if flags:
                        fl, n = flags.most_common(1)[0]
                        search_mobile = f"{fl}({n}/{len(names)} reads)"
                    search_mobile = search_mobile or f"no_mobile_gene({placed}/{len(names)} reads on contigs)"
            unsupported_only = int(bool(gene_rows) and not sup)
            amr = [r for r in gene_rows if r["database"] == AMRFINDER_TOOL]
            amr_call = ";".join(f"{r['gene']}({r['identity']:.1f}/{r['coverage']:.1f}"
                                f"{'' if r['main_pass'] or r['relaxed_pass'] else ',below_80/50'})"
                                for r in sorted(amr, key=rank, reverse=True))
            sup_wo = [r for r in sup if r["database"] != AMRFINDER_TOOL]
            if status.startswith("present") and not evidence.startswith("search") and not any(
                    r["main_pass"] or r["relaxed_pass"] for r in sup_wo) and not (
                    sres and sres["match"] == "exact" and sres["pass"]):
                only_amr = 1
            else:
                only_amr = 0
            long_rows.append({
                "run_accession": run, "sample_id": q["sample_id"], "host": q["host"], "batch": q["batch"],
                "cell_equivalents": q["cell_equivalents"], "load_tier": q["load_tier"], "panel_gene": pg,
                "status": status, "evidence": evidence,
                "copies_per_cell": f"{cpc:.5g}" if cpc != "" else "",
                "detection_limit_cpc": q["detection_limit_cpc"] if not status.startswith("present") else "",
                "unsupported_hits_only": unsupported_only,
                "unsupported_databases": ";".join(sorted({r["database"] for r in gene_rows if not r["supported_db"]
                                                           or r["match"] != "exact"})) if unsupported_only else "",
                "mobile_flag": ";".join(mobile + ([search_mobile] if search_mobile else [])),
                "supported_by": ";".join(sorted({r["database"] for r in sup if r["main_pass"] or r["relaxed_pass"]}
                                                | ({"resfinder_bowtie2_local"} if sres and sres["pass"]
                                                   and sres["match"] == "exact" else set()))),
                "amrfinderplus_assembly_call": amr_call,
                "present_only_through_amrfinderplus_assembly": only_amr})
            if not gene_rows and not sres:
                continue

            def pack(prefix, r):
                if not r:
                    return {f"{prefix}{k}": "" for k in ("level", "database", "gene", "match", "reference",
                                                          "contig", "identity", "coverage", "reads",
                                                          "copies_per_cell", "main_pass", "mobile_flag")}
                return {f"{prefix}level": r["level"], f"{prefix}database": r["database"], f"{prefix}gene": r["gene"],
                        f"{prefix}match": r["match"], f"{prefix}reference": r["reference"],
                        f"{prefix}contig": r["contig"], f"{prefix}identity": f"{r['identity']:.2f}",
                        f"{prefix}coverage": f"{r['coverage']:.2f}", f"{prefix}reads": r["reads"],
                        f"{prefix}copies_per_cell": f"{r['copies_per_cell']:.5g}", f"{prefix}main_pass": r["main_pass"],
                        f"{prefix}mobile_flag": r["mobile_flag"]}
            h = {"run_accession": run, "sample_id": q["sample_id"], "host": q["host"],
                 "cell_equivalents": q["cell_equivalents"], "load_tier": q["load_tier"], "panel_gene": pg,
                 "status": status, "evidence": evidence, "n_table_rows": len(gene_rows),
                 "databases_hit": ";".join(sorted({r["database"] for r in gene_rows})),
                 "supported_by": ";".join(sorted({r["database"] for r in sup})),
                 "unsupported_hits_only": unsupported_only, "amrfinderplus_assembly_call": amr_call}
            h.update(pack("best_", best))
            h.update(pack("best_supported_", bsup))
            h.update({"search_template": sres["template"] if sres else "",
                      "search_match": sres["match"] if sres else "",
                      "search_fragments": sres["fragments"] if sres else "",
                      "search_identity": f"{sres['identity']:.2f}" if sres else "",
                      "search_coverage": f"{sres['coverage']:.2f}" if sres else "",
                      "search_copies_per_cell": f"{sres['depth'] / cells:.5g}" if sres else "",
                      "search_pass_80_50_5": sres["pass"] if sres else "",
                      "search_mobile_flag": search_mobile})
            hits.append(h)
        for r in by_run_rows(by, run):
            all_rows.append({**r, "sample_id": q["sample_id"], "host": q["host"]})
        for key, s in search.get(run, ({}, {}))[0].items():
            pg = key if isinstance(key, str) else key[0]
            all_rows.append({"run_accession": run, "sample_id": q["sample_id"], "host": q["host"], "panel_gene": pg,
                             "match": s["match"], "level": "reads_search", "database": "resfinder_bowtie2_local",
                             "gene": s["gene"], "reference": s["template"], "contig": "",
                             "identity": round(s["identity"], 2), "coverage": round(s["coverage"], 2),
                             "reads": s["fragments"], "copies_per_cell": s["depth"] / cells, "main_pass": "",
                             "main_rule": "", "relaxed_pass": s["pass"], "supported_db": 1, "mobile_flag": "",
                             "source": os.path.basename(a.search_dir.rstrip("/"))})

    os.makedirs(a.outdir, exist_ok=True)
    write(os.path.join(a.outdir, "hits.tsv"), hits)
    allcols = ["run_accession", "sample_id", "host", "panel_gene", "match", "level", "database", "gene", "reference",
               "contig", "identity", "coverage", "reads", "copies_per_cell", "main_pass", "main_rule", "relaxed_pass",
               "supported_db", "mobile_flag", "source"]
    write(os.path.join(a.outdir, "hits_all.tsv"), [r for r in all_rows if r["database"] not in CARD_DBS], allcols)
    write(os.path.join(a.outdir, "hits_all_card_internal.tsv"), all_rows, allcols)
    write(os.path.join(a.outdir, "presence_long.tsv"), long_rows)

    # wide matrix
    mat = []
    for run in runs:
        q = qc[run]
        row = {"run_accession": run, "sample_id": q["sample_id"], "host": q["host"],
               "cell_equivalents": q["cell_equivalents"], "load_tier": q["load_tier"],
               "detection_limit_cpc": q["detection_limit_cpc"]}
        for lr in long_rows:
            if lr["run_accession"] != run:
                continue
            s = lr["status"]
            if s.startswith("present"):
                v = f"{'P' if s == 'present' else 'p'} {lr['copies_per_cell']}"
            elif s == MCR_LIKE:
                v = f"mcr-like {lr['evidence'].split(':')[2]} {lr['copies_per_cell']}"
            elif s == "related_variant_only":
                v = f"rel {lr['evidence'].split(':')[2]} {lr['copies_per_cell']}"
            elif s == "absent":
                v = f"absent <{lr['detection_limit_cpc']}"
            else:
                v = "not_assessable"
            row[lr["panel_gene"]] = v
        mat.append(row)
    write(os.path.join(a.outdir, "presence_matrix.tsv"), mat)

    # host summary: adequate samples (>= 80 cells)
    blanks_present = collections.defaultdict(list)
    for lr in long_rows:
        if lr["batch"] == "controls" and lr["status"].startswith("present"):
            blanks_present[lr["panel_gene"]].append(lr["sample_id"].replace("_shotgun", ""))
    hosts = []
    for lr in long_rows:
        if lr["host"] not in hosts and lr["batch"] != "controls":
            hosts.append(lr["host"])
    summ = []
    for host in hosts:
        sub = [lr for lr in long_rows if lr["host"] == host]
        n_all = len({lr["run_accession"] for lr in sub})
        adequate = {lr["run_accession"] for lr in sub if float(lr["cell_equivalents"]) >= 80}
        for pg in PANEL:
            g = [lr for lr in sub if lr["panel_gene"] == pg and lr["run_accession"] in adequate]
            pos = [lr for lr in g if lr["status"].startswith("present")]
            low = [lr for lr in sub if lr["panel_gene"] == pg and lr["run_accession"] not in adequate
                   and lr["status"].startswith("present")]
            summ.append({"host": host, "panel_gene": pg, "samples_total": n_all, "samples_adequate": len(adequate),
                         "adequate_with_gene": len(pos),
                         "adequate_with_gene_main_rule": sum(1 for lr in pos if lr["status"] == "present"),
                         "adequate_with_related_variant_only": sum(1 for lr in g if lr["status"] == "related_variant_only"),
                         "adequate_with_mcr_like": sum(1 for lr in g if lr["status"] == MCR_LIKE),
                         "fraction_adequate_with_gene": f"{len(pos) / len(adequate):.3f}" if adequate else "NA",
                         "adequate_samples_with_gene": ";".join(lr["sample_id"].replace("_shotgun", "") for lr in pos),
                         "detected_in_low_load_samples": ";".join(lr["sample_id"].replace("_shotgun", "") for lr in low),
                         "detected_in_blanks": ";".join(blanks_present.get(pg, []))})
    write(os.path.join(a.outdir, "host_summary.tsv"), summ)

    # AMRFinderPlus assembly calls: per host and gene, adequate samples with the gene with and without that source
    eff = []
    for host in hosts:
        sub = [lr for lr in long_rows if lr["host"] == host and float(lr["cell_equivalents"]) >= 80]
        for pg in PANEL:
            g = [lr for lr in sub if lr["panel_gene"] == pg and lr["status"].startswith("present")]
            only = [lr for lr in g if lr["present_only_through_amrfinderplus_assembly"]]
            called = [lr for lr in sub if lr["panel_gene"] == pg and lr["amrfinderplus_assembly_call"]]
            if not g and not called:
                continue
            eff.append({"host": host, "panel_gene": pg, "samples_adequate": len({lr["run_accession"] for lr in sub}),
                        "adequate_with_gene": len(g), "adequate_with_gene_without_amrfinderplus_assembly": len(g) - len(only),
                        "added_by_amrfinderplus_assembly": ";".join(lr["sample_id"].replace("_shotgun", "") for lr in only),
                        "adequate_with_amrfinderplus_assembly_call": ";".join(
                            f"{lr['sample_id'].replace('_shotgun', '')}={lr['amrfinderplus_assembly_call']}" for lr in called)})
    write(os.path.join(a.outdir, "host_summary_amrfinderplus_effect.tsv"), eff,
          ["host", "panel_gene", "samples_adequate", "adequate_with_gene",
           "adequate_with_gene_without_amrfinderplus_assembly", "added_by_amrfinderplus_assembly",
           "adequate_with_amrfinderplus_assembly_call"])

    # tet(O) family: tet(O) itself, the tet(O/W/32/O) mosaic (only 'related' variant of tet(O)) and their union
    tet = []
    for host in hosts:
        sub = [lr for lr in long_rows if lr["host"] == host and lr["panel_gene"] == "tet(O)"]
        n_all = len(sub)
        ad = [lr for lr in sub if float(lr["cell_equivalents"]) >= 80]
        own = [lr for lr in ad if lr["status"].startswith("present")]
        mos = [lr for lr in ad if lr["status"] == "related_variant_only"]
        both_note = "no sample carries both" if not ({lr["run_accession"] for lr in own}
                                                      & {lr["run_accession"] for lr in mos}) else "some samples carry both"
        for label, sel, note in (("tet(O)", own, "tet(O) itself (present or present_relaxed)"),
                                 ("tet(O/W/32/O) mosaic", mos, "related variant only; not counted as tet(O)"),
                                 ("tet(O) family (tet(O) or the mosaic)", own + mos,
                                  f"union of the two rows above; {both_note}")):
            tet.append({"host": host, "gene_row": label, "samples_total": n_all, "samples_adequate": len(ad),
                        "adequate_with_gene": len(sel),
                        "fraction_adequate_with_gene": f"{len(sel) / len(ad):.3f}" if ad else "NA",
                        "adequate_samples_with_gene": ";".join(lr["sample_id"].replace("_shotgun", "") for lr in sel),
                        "copies_per_cell": ";".join(f"{lr['sample_id'].replace('_shotgun', '')}={lr['copies_per_cell']}"
                                                    for lr in sel),
                        "note": note})
    write(os.path.join(a.outdir, "host_summary_tet_family.tsv"), tet,
          ["host", "gene_row", "samples_total", "samples_adequate", "adequate_with_gene", "fraction_adequate_with_gene",
           "adequate_samples_with_gene", "copies_per_cell", "note"])
    print(f"{len(hits)} sample x gene hit rows, {len(all_rows)} raw rows -> {a.outdir}", file=sys.stderr)


def by_run_rows(by, run):
    for (r_run, _), rs in by.items():
        if r_run == run:
            yield from rs


def write(path, rows, cols=None):
    if not rows:
        open(path, "w").close()
        return
    cols = cols or list(rows[0])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
