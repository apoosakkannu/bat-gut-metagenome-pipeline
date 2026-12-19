"""Contig-level tables of the CSC route in length tiers, filtered from files every sample already writes (no job).

usage: contig_tables.py <batch|ALL> [<samples dir> <stage3c dir> <si stage3c dir> <output dir> [<stage3f dir>]]
  defaults: results/public_bats_csc/samples, results/public_bats_csc/stage3c_assembly,
            results/public_bats_csc/si_contigs_200_499/stage3c_assembly, results/public_bats_csc/tables/<batch>,
            results/public_bats_csc/stage3f_virulence
Writes into the output dir (one row per sample x taxon or per hit; batch, study, species, NCBI name, diet on every row):
  kraken2_contig_profile_all.tsv      Kraken2 contig profile, all contigs (>= 200 bp, the assembly floor)
  kraken2_contig_profile_ge500.tsv    the same, contigs >= 500 bp only
  contig_screens_ge500.tsv            screen hits on set B contigs >= 500 bp (Stage 3c resistance and Stage 3f virulence
                                      contig screens, tool virulence_*): Kraken2 domain bacteria or unclassified
                                      (Anbu 2026-12-04: every screen on contigs >= 500 bp, bacterial + unclassified;
                                      this replaces the first manuscript's 1,500 bp; no >= 1,500 bp table any more)
  supporting_info/contig_screens_ge500_other_domains.tsv  the hits on contigs >= 500 bp that set B leaves out
                                      (Kraken2 eukaryota, archaea, viruses); never in the main tables
  supporting_info/contig_screens_200_499.tsv  screen hits on contigs of 200-499 bp (run_screens.sh --short-contigs);
                                      supporting information, kept out of the main tables
Kraken2 profile: per taxon id as Kraken2 assigned it (the contig's LCA), with rank and name from the sample's
kraken2/report.txt; contigs, bp, reads mapped (coverage.tsv.gz) and shares of the tier's contigs / bp / mapped reads.
The Kraken2 eukaryotic label is `host (eukaryote)` (column host_eukaryote). Screen hits: BLAST databases (contig =
qseqid), DIAMOND SARG / BacMet (gene id -> contig), AMRFinderPlus (Contig id), RGI (Contig -> contig); contig length
from contig_labels.tsv.gz, else from the screened FASTA. Kraken2 domain of a contig (column `domain`): read off the
sample's own kraken2/report.txt tree by contig_domain_common.report_lineage (workflow/scripts), as the plant and function
steps read it; a contig without a Kraken2 row is `unclassified`. Missing inputs are listed in contig_tables_missing.txt.
Copies per cell (screen hits, 2026-12-04): contig_depth = samtools coverage meandepth of the contig in the screens job's
read-back (stage3c map/coverage.tsv.gz), cells = stage2_cells/<s>/cells.tsv (ARGs-OAP stage one ko30),
contig_copies_per_cell = contig_depth / cells, as the first manuscript's Stage 3c contig_copies_per_cell (its gene-region
copies_per_cell needs samtools bedcov on the BAM and is not made here).
CGE VirulenceFinder (2026-12-04, fifth virulence database; stage3f runs/<s>/virulencefinder/hits.tsv): tool
virulence_virulencefinder, database virulencefinder:<db prefix>, gene, species_group (Escherichia coli, Enterococcus,
S. aureus, ...), identity, coverage; rows = the tool's own calls (identity >= 90 %, coverage >= 60 %).
passes_identity90_coverage80 (virulence rows) = the Stage 3c main rule of the other virulence contig screens
(identity >= 90 %, reference coverage >= 80 %). bin = the refined bin holding the contig (empty: unbinned).
call_rule / passes_call_rule (virulence rows, 2026-12-11): the rule the source is actually called by, so this table
and the merged calls of scripts/csc/post/virulence_merge.py agree on what a call is. For VFDB, Victors, the E. coli
set and VirulenceFinder that is the same 90 / 80 as above, so passes_call_rule repeats passes_identity90_coverage80.
PHI-base is the exception: the first manuscript calls it at identity >= 80 % over >= 60 aa (level_comparison.py,
`phibase_bacterial_diagnostic`), not at 90 / 80, and that published rule is the one kept here. Before this column a
PHI-base row carried a 90 / 80 flag that the merged tables never used, and the two could disagree in both
directions. passes_identity90_coverage80 is left as it was, so nothing that already reads it changes meaning.
Standard library only; runs on Python 3.9.
"""
import csv, glob, gzip, os, sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                                "workflow", "scripts"))
from contig_domain_common import report_lineage  # noqa: E402

SET_B = ("bacteria", "unclassified")       # config contig_rules.contig_set.domains
MIN_BP = 500                               # Anbu 2026-12-04: every screen on contigs >= 500 bp

BATCH = sys.argv[1]
R = "results/public_bats_csc"
SDIR = sys.argv[2] if len(sys.argv) > 2 else f"{R}/samples"
ASW = sys.argv[3] if len(sys.argv) > 3 else f"{R}/stage3c_assembly"
SIW = sys.argv[4] if len(sys.argv) > 4 else f"{R}/si_contigs_200_499/stage3c_assembly"
OUT = sys.argv[5] if len(sys.argv) > 5 else f"{R}/tables/{BATCH}"
VRW = sys.argv[6] if len(sys.argv) > 6 else f"{R}/stage3f_virulence"
META = ["batch", "study", "species", "ncbi_species", "diet", "wild_captive", "country"]
sheet = [r for r in csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t") if BATCH in ("ALL", r["batch"])
         and r.get("left_out", "no") != "yes"]  # left-out samples: config/csc/left_out_runs.tsv
if not sheet:
    sys.exit(f"no samples of batch {BATCH} in config/csc/samples.tsv")
os.makedirs(f"{OUT}/supporting_info", exist_ok=True)
missing = []


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def lengths_of(s, fasta=None):
    path = f"{SDIR}/{s}/contig_labels.tsv.gz"
    if os.path.exists(path):
        with gzip.open(path, "rt") as h:
            return {r["contig"]: int(r["length"]) for r in csv.DictReader(h, delimiter="\t")}
    out, name = {}, None
    if fasta and os.path.exists(fasta):
        with open(fasta) as h:
            for line in h:
                if line.startswith(">"):
                    name = line[1:].split()[0]; out[name] = 0
                else:
                    out[name] += len(line.strip())
    return out


class Writer:
    def __init__(self, path, cols):
        self.h = open(path, "w", newline="")
        self.w = csv.DictWriter(self.h, cols, delimiter="\t", lineterminator="\n", restval="", extrasaction="ignore")
        self.w.writeheader(); self.n = 0

    def row(self, r):
        self.w.writerow(r); self.n += 1

    def close(self):
        self.h.close()


# ---- Kraken2 contig profile, all contigs and >= 500 bp
KCOLS = ["sample"] + META + ["tier", "taxid", "rank", "name", "host_eukaryote", "contigs", "bp", "reads",
                             "contigs_share_pct", "bp_share_pct", "reads_share_pct"]
kw = {t: Writer(f"{OUT}/kraken2_contig_profile_{t}.tsv", KCOLS) for t in ("all", "ge500")}
for m in sheet:
    s = m["sample"]; base = f"{SDIR}/{s}"
    if not os.path.exists(f"{base}/contig_labels.tsv.gz"):
        missing.append(f"{s}\tkraken2 contig profile\tno contig_labels.tsv.gz"); continue
    names = {}
    if os.path.exists(f"{base}/kraken2/report.txt"):
        for line in open(f"{base}/kraken2/report.txt"):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6:
                names[f[4]] = (f[3], f[5].strip())
    reads = {}
    if os.path.exists(f"{base}/coverage.tsv.gz"):
        with gzip.open(f"{base}/coverage.tsv.gz", "rt") as h:
            for line in h:
                if not line.startswith("#"):
                    f = line.split("\t"); reads[f[0]] = int(f[3])
    agg = {t: defaultdict(lambda: [0, 0, 0, "no"]) for t in kw}
    with gzip.open(f"{base}/contig_labels.tsv.gz", "rt") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            L = int(r["length"])
            for t in kw:
                if t == "ge500" and L < MIN_BP:
                    continue
                a = agg[t][r["kraken2_taxid"]]
                a[0] += 1; a[1] += L; a[2] += reads.get(r["contig"], 0); a[3] = r["host_eukaryotic"]
    for t, d in agg.items():
        tc = sum(v[0] for v in d.values()) or 1; tb = sum(v[1] for v in d.values()) or 1
        tr = sum(v[2] for v in d.values()) or 1
        for taxid, (c, b, rd, euk) in sorted(d.items(), key=lambda x: -x[1][1]):
            rank, name = names.get(taxid, ("U" if taxid == "0" else "", "unclassified" if taxid == "0" else ""))
            kw[t].row({"sample": s, **{k: m.get(k, "") for k in META}, "tier": "all contigs (>= 200 bp)" if t == "all"
                       else "contigs >= 500 bp", "taxid": taxid, "rank": rank, "name": name, "host_eukaryote": euk,
                       "contigs": c, "bp": b, "reads": rd, "contigs_share_pct": round(100 * c / tc, 4),
                       "bp_share_pct": round(100 * b / tb, 4), "reads_share_pct": round(100 * rd / tr, 4)})


# ---- screen hits on contigs
HCOLS = ["sample"] + META + ["tier", "tool", "database", "contig", "contig_length", "domain", "gene", "target", "identity_pct",
                             "target_coverage_pct", "evalue", "bitscore", "contig_depth", "cells", "contig_copies_per_cell",
                             "species_group", "passes_identity90_coverage80", "call_rule", "passes_call_rule", "bin"]
MAIN_CALL_RULE = "identity >= 90 %, reference coverage >= 80 %"
PHIBASE_CALL_RULE = "identity >= 80 % over >= 60 aa"


def hits(run_dir):
    """(tool, database, contig, gene, target, identity, coverage, evalue, bitscore[, extra]) of one run's contig
    screens. PHI-base rows carry an `extra` dict with their own calling rule: the rule is not 90 / 80 (see the
    module docstring), and it needs the aligned length in amino acids, which no column of the table holds."""
    for path in sorted(glob.glob(f"{run_dir}/blastn_*/hits.tsv.gz")):
        db = os.path.basename(os.path.dirname(path))[len("blastn_"):]
        with opener(path) as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                cov = 100 * int(f[3]) / int(f[5]) if f[5] not in ("", "0") else ""
                yield "blastn", db, f[0], "", f[1], f[2], cov, f[10], f[11]
    for path in sorted(glob.glob(f"{run_dir}/diamond_*/hits.tsv.gz") + glob.glob(f"{run_dir}/phibase_genes/hits.tsv.gz")):
        db = os.path.basename(os.path.dirname(path)).replace("diamond_", "").replace("phibase_genes", "phibase")
        with opener(path) as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                cov = 100 * int(f[3]) / int(f[5]) if f[5] not in ("", "0") else ""
                row = ("diamond", db, f[0].rsplit("_", 1)[0], f[0], f[1], f[2], cov, f[10], f[11])
                if db != "phibase":
                    yield row
                    continue
                try:
                    passes = int(float(f[2]) >= 80 and int(f[3]) >= 60)
                except ValueError:
                    passes = ""
                yield row + ({"call_rule": PHIBASE_CALL_RULE, "passes_call_rule": passes},)
    path = f"{run_dir}/amrfinder/amrfinder.tsv"
    if os.path.exists(path):
        with open(path) as h:
            for r in csv.DictReader(h, delimiter="\t"):
                g = lambda *ks: next((r[k] for k in ks if k in r), "")
                yield ("amrfinderplus", "amrfinderplus", g("Contig id"), g("Protein id", "Protein identifier"),
                       g("Element symbol", "Gene symbol"), g("% Identity to reference", "% Identity to reference sequence"),
                       g("% Coverage of reference", "% Coverage of reference sequence"), "", "")
    path = f"{run_dir}/rgi/rgi.txt"
    if os.path.exists(path):
        with open(path) as h:
            for r in csv.DictReader(h, delimiter="\t"):
                # RGI 6 leaves "Contig" empty for protein input; ORF_ID then starts with the gene id ("k141_9_1 # ...")
                gene = (r.get("Contig") or r.get("ORF_ID") or "").split(" ")[0]
                yield ("rgi", "card", gene.rsplit("_", 1)[0], gene, r.get("Best_Hit_ARO", ""), r.get("Best_Identities", ""),
                       r.get("Percentage Length of Reference Sequence", ""), "", r.get("Best_Hit_Bitscore", ""))


def domains_of(s):
    """contig -> Kraken2 domain (bacteria, unclassified, eukaryota, archaea, viruses), from the sample's report tree."""
    rep, tab = f"{SDIR}/{s}/kraken2/report.txt", f"{SDIR}/{s}/kraken2/contigs.tsv.gz"
    if not (os.path.exists(rep) and os.path.exists(tab)):
        return None
    lineage = report_lineage(rep)
    out = {}
    with gzip.open(tab, "rt") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            out[f[1]] = "unclassified" if f[0] == "U" or f[2] == "0" else lineage.get(f[2], ("unclassified", ""))[0]
    return out


def bins_of(s):
    """contig -> refined bin of the sample (samples/<s>/bins/refined_bins/<bin>.fa headers); empty when unbinned."""
    out = {}
    for path in glob.glob(f"{SDIR}/{s}/bins/refined_bins/*.fa"):
        b = os.path.basename(path)[:-3]
        with open(path) as h:
            for line in h:
                if line.startswith(">"):
                    out[line[1:].split()[0]] = b
    return out


def virulencefinder_hits(vf_dir):
    """CGE VirulenceFinder rows (scripts/csc/rules/virulencefinder.smk) as hits() tuples + species group and rule flag."""
    path = f"{vf_dir}/virulencefinder/hits.tsv"
    if not os.path.exists(path):
        return None
    with open(path) as h:
        return [("virulence_virulencefinder", f"virulencefinder:{r['database']}", r["contig"], r["gene"], r["gene"],
                 r["identity_pct"], float(r["coverage_pct"]) if r["coverage_pct"] else "", "", "",
                 {"species_group": r["species_group"], "passes_identity90_coverage80": r["passes_identity90_coverage80"]})
                for r in csv.DictReader(h, delimiter="\t")]


def depth_and_cells(s, run_dir):
    """contig -> mean depth (Stage 3c read-back, map/coverage.tsv.gz, samtools coverage meandepth) and the sample's
    cells (stage2_cells/<s>/cells.tsv, from ARGs-OAP stage one; scripts/csc/rules/cells.smk). Empty where missing."""
    dp, cells = {}, None
    path = f"{run_dir}/map/coverage.tsv.gz"
    if os.path.exists(path):
        with gzip.open(path, "rt") as h:
            for r in csv.DictReader(h, delimiter="\t"):
                dp[r["#rname"]] = float(r["meandepth"])
    path = f"{R}/stage2_cells/{s}/cells.tsv"
    if os.path.exists(path):
        cells = float(next(csv.DictReader(open(path), delimiter="\t"))["cells"])
    return dp, cells


def screens(stage3c, tiers, note):
    """tiers: name -> (path, min bp, max bp (0 = none), domains kept (None = all))"""
    ws = {t: Writer(p, HCOLS) for t, (p, lo, hi, doms) in tiers.items()}
    for m in sheet:
        s = m["sample"]; run_dir = f"{stage3c}/runs/{s}"
        if not os.path.isdir(run_dir):
            missing.append(f"{s}\t{note}\tno {run_dir}"); continue
        L = lengths_of(s, f"{run_dir}/megahit/asm/{s}.contigs.fa")
        D = domains_of(s)
        if D is None and any(doms is not None for (_p, _lo, _hi, doms) in tiers.values()):
            missing.append(f"{s}\t{note}\tno kraken2/report.txt or contigs.tsv.gz (domain filter)"); continue
        found = list(hits(run_dir))
        DP, cells = depth_and_cells(s, run_dir)
        if stage3c == ASW and cells is None:
            missing.append(f"{s}\t{note}\tno stage2_cells/{s}/cells.tsv (contig_copies_per_cell empty)")
        # Stage 3f virulence contig screens (BLASTN of the same contigs, PHI-base of the same genes), main run only
        if stage3c == ASW:
            if os.path.isdir(f"{VRW}/runs/{s}"):
                found += [(f"virulence_{h[0]}",) + h[1:] for h in hits(f"{VRW}/runs/{s}")]
                vf = virulencefinder_hits(f"{VRW}/runs/{s}")
                if vf is None:
                    missing.append(f"{s}\tVirulenceFinder\tno {VRW}/runs/{s}/virulencefinder/hits.tsv")
                else:
                    found += vf
            else:
                missing.append(f"{s}\tvirulence contig screens\tno {VRW}/runs/{s}")
        B = bins_of(s)
        for tool, db, contig, gene, target, ident, cov, ev, bits, *extra in found:
            extra = extra[0] if extra else {}
            if "passes_identity90_coverage80" not in extra and tool.startswith("virulence_") and ident != "" and cov != "":
                extra = {**extra, "passes_identity90_coverage80": int(float(ident) >= 90 and float(cov) >= 80)}
            # The call rule of the source, so this table and virulence_merged_*.tsv agree on what is a call. Only
            # PHI-base brings its own; every other virulence source is called at 90 / 80.
            if tool.startswith("virulence_") and "call_rule" not in extra:
                extra = {**extra, "call_rule": MAIN_CALL_RULE,
                         "passes_call_rule": extra.get("passes_identity90_coverage80", "")}
            n = L.get(contig)
            dom = D.get(contig, "unclassified") if D is not None else ""
            for t, (p, lo, hi, doms) in tiers.items():
                if n is None or n < lo or (hi and n > hi):
                    continue
                if doms is not None and (dom in SET_B) != (doms == SET_B):
                    continue
                ws[t].row({"sample": s, **{k: m.get(k, "") for k in META}, "tier": t, "tool": tool, "database": db,
                           "contig": contig, "contig_length": n, "domain": dom, "gene": gene, "target": target, "identity_pct": ident,
                           "target_coverage_pct": round(cov, 2) if isinstance(cov, float) else cov, "evalue": ev,
                           "bitscore": bits, "contig_depth": DP.get(contig, ""), "cells": "" if cells is None else cells,
                           "contig_copies_per_cell": round(DP[contig] / cells, 8) if cells and contig in DP else "",
                           "bin": B.get(contig, ""), **extra})
    for w in ws.values():
        w.close()
    return {t: w.n for t, w in ws.items()}


main = screens(ASW, {"set B contigs >= 500 bp": (f"{OUT}/contig_screens_ge500.tsv", MIN_BP, 0, SET_B),
                     "other domains, contigs >= 500 bp (supporting information)":
                     (f"{OUT}/supporting_info/contig_screens_ge500_other_domains.tsv", MIN_BP, 0, "other")},
               "contig screens")
# The optional 200-499 bp run (run_screens.sh --short-contigs) is not part of the decision of 2026-12-04; its table is
# written only when that run exists.
si = {}
if os.path.isdir(SIW):
    si = screens(SIW, {"contigs 200-499 bp (supporting information)":
                       (f"{OUT}/supporting_info/contig_screens_200_499.tsv", 200, 499, None)}, "short-contig screens (SI)")
for w in kw.values():
    w.close()
with open(f"{OUT}/contig_tables_missing.txt", "w") as h:
    h.write("".join(x + "\n" for x in missing))
print(f"{BATCH}: kraken2 profile rows all {kw['all'].n}, >=500 {kw['ge500'].n}; screen hits "
      + ", ".join(f"{k}: {v}" for k, v in {**main, **si}.items()) + f"; {len(missing)} missing -> {OUT}")
