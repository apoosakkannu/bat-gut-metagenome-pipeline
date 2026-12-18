"""Reads, contigs and bins: the resistome and the virulome of every run counted at three levels, side by side.

Gene sets (a gene is counted once per sample and level, however many references, alleles or contigs carry it):
- resistome_acquired / resistome_intrinsic / resistome_species_intrinsic: ResFinder and MEGARes hits categorised by
  config/megares_curation.tsv (resistome_curation_common.py, the rules of resistome_curated.py): headline acquired
  (category acquired, headline 1), category intrinsic, category species_intrinsic. Gene = gene unit (a ResFinder gene
  and its MEGARes group are one gene). A MEGARes group with no curation row (possible at the unfiltered read level
  only) is left out and counted in the log.
- vfdb, ecoli_vf: gene name of the reference header; references whose source species the species-to-lens table
  marks `not_bacterial` are left out, as in the lens tables.
- phibase_bacterial_diagnostic: PHI-base proteins of bacterial source organisms that are diagnostic under the filter
  their own host label's lens reads (`lens_filter`); gene = gene name within source species (`gene|species`).

Levels:
- reads (filtered): at least `min_reads` reads, at least `min_coverage` % of the reference covered and a reference of
  at least `min_reference_aa` amino acids (3 x that in nucleotides for KMA references), at the identity of the read
  route (KMA aligned identity >= `kma_min_identity`; PHI-base DIAMOND blastx reads >= `phibase_min_identity`, each
  read's single best hit, reads, coverage and depth summed per protein).
- reads_unfiltered: the same identity, any number of reads, any coverage, any reference length.
- contigs: the existing contig cut-offs (resistance Stage 3c `main`; VFDB / E. coli set blastn identity >= 90 %,
  reference coverage >= 80 % and the lens minimum reference length; PHI-base blastp identity >= 80 % over >= 60 aa).
- contigs_uncut: the same before the lens minimum reference length (differs from contigs for VFDB and the E. coli set).
- bins: contig calls on a contig of a Stage 3m refined bin (any quality; `_hq` = high-quality bins).

Copies per cell: reads = KMA depth (PHI-base: aligned aa / protein length) / cells, summed over the references of a
gene within one database and the larger database sum taken (ResFinder and MEGARes count the same reads), contigs =
mean read depth of each contig carrying the gene (Stage 3c samtools coverage) / cells, summed over its contigs.
Cells = Stage 3b samples.tsv.

usage: level_comparison.py <results dir> <curation tsv> <stage3f dir> <binning dir> <assembly dir> <phibase meta>
                           <phibase faa> <gut-relative homolog table> <settings json> <runs file> <out dir> <contig domain labels | none>

Bacteria-only pass: with a contig domain label file (results/contig_domain) instead of `none` as the last
argument, contig calls on contigs Kraken2 labelled eukaryotic, archaeal or viral are skipped, so the
`contigs`, `contigs_uncut`, `bins` and `bins_hq` levels count only the contigs the filter keeps. The read
levels cannot be filtered this way and are identical in both passes. bacteria_only_merge.py puts the two
passes side by side.

"""
import csv
import glob
import gzip
import json
import os
import statistics
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402
from virulence_lens_common import gene_name, gut_homologs, host_label, species_lens  # noqa: E402
from virulence_source_species import source  # noqa: E402
from phibase_domain import Taxonomy, protein_domains, protein_gene_species  # noqa: E402
from contig_domain_common import excluded_contigs  # noqa: E402

(RES, CUR, VRW, BINW, ASM, PHIMETA, PHIFAA, GUTREL, SETTINGS, RUNS_FILE, OUT, CD_LABELS) = sys.argv[1:13]
# Contigs the bacteria-only filter drops, empty in the unfiltered pass. The read levels are untouched: a read
# carries no contig, so `reads` and `reads_unfiltered` are the same in both passes by construction.
DROP = excluded_contigs(CD_LABELS) if CD_LABELS != "none" else {}
S = json.loads(SETTINGS)
R = S["reads"]
MIN_READS, MIN_COV, MIN_AA = int(R["min_reads"]), float(R["min_coverage"]), int(R["min_reference_aa"])
KMA_ID, PHI_ID = float(R["kma_min_identity"]), float(R["phibase_min_identity"])
MIN_REF_LEN = S["min_reference_length"]
LENS_FILTER = S["lens_filter"]
csv.field_size_limit(10**9)
os.makedirs(OUT, exist_ok=True)

SETS_3B = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon", "blank"]
GENE_SETS = ["resistome_acquired", "resistome_intrinsic", "resistome_species_intrinsic", "vfdb", "ecoli_vf",
             "phibase_bacterial_diagnostic"]
CAT_SET = {"intrinsic": "resistome_intrinsic", "species_intrinsic": "resistome_species_intrinsic"}
LEVELS = ["reads_unfiltered", "reads", "contigs_uncut", "contigs", "bins", "bins_hq"]
log = Counter()


def rd(path):
    return csv.DictReader(open(path, newline="", errors="replace"), delimiter="\t")


def opn(path):
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


runs = [l.strip() for l in open(RUNS_FILE) if l.strip()]

# ---------- samples: host group and cells (the resistome_curated rule: blanks are their own group, first set wins)
samples = {}
for host, suf in SETS_3B:
    for s in rd(f"{RES}/stage3b_reads{suf}/samples.tsv"):
        ctrl = s["group"] == "control" or s["sample_id"].lower().startswith("blank")
        samples.setdefault(s["run_accession"], {"run_accession": s["run_accession"], "sample_id": s["sample_id"],
                                                "host_group": "blank" if ctrl else host, "cells": float(s["cells"])})
missing = [r for r in runs if r not in samples]
if missing:
    sys.exit(f"runs with no Stage 3b sample row: {missing}")

# ---------- contig depth and bins
depth = {}  # (run, contig) -> mean depth
for run in runs:
    with opn(f"{ASM}/{run}/map/coverage.tsv.gz") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            depth[(run, r["#rname"])] = float(r["meandepth"])
quality = {}
for p in glob.glob(f"{BINW}/runs/*/bins.tsv"):
    for r in rd(p):
        quality[(r["run_accession"], r["bin"])] = r["quality"]
bin_of = {}
for run in runs:
    for fa in sorted(glob.glob(f"{BINW}/runs/{run}/refined_bins/*.fa")):
        label = os.path.basename(fa)[:-3]
        if (run, label) not in quality:
            sys.exit(f"{fa} has no row in its run's bins.tsv")
        with open(fa, errors="replace") as h:
            for line in h:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = label

# ---------- calls
# reads[(run, set, gene)] = {db: [reads, max coverage, copies per cell]} (filtered); unf = same for unfiltered
reads_f = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
reads_u = defaultdict(lambda: defaultdict(lambda: [0, 0.0, 0.0]))
contigs = defaultdict(set)  # (run, set, gene) -> {contig}
contigs_uncut = defaultdict(set)  # the same before the minimum reference length (VFDB / E. coli set)


def add_read(run, gset, gene, db, n, cov, cpc, passed):
    for d, ok in ((reads_u, True), (reads_f, passed)):
        if ok:
            v = d[(run, gset, gene)][db]
            v[0] += n
            v[1] = max(v[1], cov)
            v[2] += cpc


def add_contig(run, gset, gene, contig, long_ref=True):
    if contig in DROP.get(run, ()):
        return
    if (run, contig) not in depth:
        sys.exit(f"{run} {contig} carries a {gset} call but is not in the Stage 3c coverage table")
    contigs_uncut[(run, gset, gene)].add(contig)
    if long_ref:
        contigs[(run, gset, gene)].add(contig)


def read_pass(n, cov, ref_aa):
    return n >= MIN_READS and cov >= MIN_COV and ref_aa >= MIN_AA


# ---------- resistome
curation = Curation(CUR)
raw = []
seen = {}
for host, suf in SETS_3B:
    for level, path, col in (("reads", f"{RES}/stage3b_reads{suf}/hits_card_internal.tsv", "template"),
                             ("contigs", f"{RES}/stage3c_assembly{suf}/hits_card_internal.tsv", "reference")):
        for x in rd(path):
            run = x["run_accession"]
            if run not in samples or seen.setdefault((level, run), host) != host:
                continue
            db = x["database"]
            if not (db == "resfinder" or db.startswith("megares")):
                continue
            if level == "reads" and not (fnum(x["aligned_identity"]) >= KMA_ID and int(x["reads"]) >= 1):
                continue
            if level == "contigs" and x["main"] != "1":
                continue
            raw.append((level, run, x, col))
v4_groups = {megares_fields(x[col])[1] for _, _, x, col in raw if x["database"] == "megares4"}
for level, run, x, col in raw:
    db = x["database"]
    if db.startswith("megares"):
        meg, grp, snp = megares_fields(x[col])
        if (db == "megares4") != (grp in v4_groups):
            continue
        cf = curation.megares(meg, grp, snp)
        if cf is None:
            log[f"resistome {level}: MEGARes group without a curation row ({grp})"] += 1
            continue
    else:
        cf = curation.resfinder(x["gene_key"], x["gene"])
    if cf["curated_headline"]:
        gset = "resistome_acquired"
    elif cf["curated_category"] in CAT_SET:
        gset = CAT_SET[cf["curated_category"]]
    else:
        continue
    gene = cf["gene_unit"]
    if level == "reads":
        dbk = "megares" if db.startswith("megares") else db
        n, cov = int(x["reads"]), fnum(x["gene_coverage"])
        add_read(run, gset, gene, dbk, n, cov, fnum(x["copies_per_cell"]),
                 read_pass(n, cov, int(x["template_length"]) / 3))
    else:
        add_contig(run, gset, gene, x["contig"])

# ---------- virulome: VFDB and the E. coli set
SPECIES_LENS = species_lens(S["species_lens"])
missing_species = Counter()  # read-level references the lens table never needed (no contig hit); all bacterial


def bacterial_reference(db, title):
    """False for references the species-to-lens table marks not_bacterial; species missing from it are kept."""
    _g, species, _b = source(db, title)
    label = SPECIES_LENS.get(species.lower())
    if label is None:
        missing_species[(db, species or "none")] += 1
    return label != "not_bacterial"


for run in runs:
    for db in ("vfdb", "ecoli_vf"):
        base = f"{VRW}/runs/{run}/kma_{db}/{run}.kma_{db}"
        if os.path.exists(base + ".res"):
            n_aln = {}
            with open(base + ".mapstat", errors="replace") as h:
                head = None
                for line in h:
                    if line.startswith("## "):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if head is None:
                        head = [c.lstrip("# ") for c in f]
                        continue
                    r = dict(zip(head, f))
                    n_aln[r["refSequence"].strip()] = int(r["readCountAln"])
            for r in rd(base + ".res"):
                t = r["#Template"].strip()
                if t not in n_aln:
                    sys.exit(f"{base}.res template missing from the mapstat: {t[:80]}")
                n = n_aln[t]
                if fnum(r["Query_Identity"]) < KMA_ID or n < 1 or not bacterial_reference(db, t):
                    continue
                cov = fnum(r["Template_Coverage"])
                add_read(run, db, gene_name(t), db, n, cov, fnum(r["Depth"]) / samples[run]["cells"],
                         read_pass(n, cov, int(r["Template_length"]) / 3))
        hits = f"{VRW}/runs/{run}/blastn_{db}/hits.tsv.gz"
        if os.path.exists(hits):
            with gzip.open(hits, "rt", errors="replace") as h:
                for line in h:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    length, slen = int(f[3]), int(f[5])
                    if not (float(f[2]) >= 90 and slen and length / slen >= 0.80):
                        continue
                    title = f[12] if len(f) > 12 else f[1]
                    if bacterial_reference(db, title):
                        add_contig(run, db, gene_name(title), f[0], slen >= int(MIN_REF_LEN.get(db, 0)))

# ---------- virulome: PHI-base, bacterial source organisms, diagnostic under each label's lens filter
label_of = {r["protein_id"]: host_label(r) for r in rd(PHIMETA)}
has_gut, has_com = gut_homologs(GUTREL, set(S["commensal_gut_relatives"]))
DIAG = {"all": lambda p: p not in has_gut, "commensal": lambda p: p not in has_com}
TAX = Taxonomy(S["taxonomy_nodes"], S["taxonomy_names"])
BACTERIAL = {p for p, d in protein_domains(PHIFAA, None, None, TAX).items() if "Bacteria" in d}
PHI_GENES = {}  # protein -> sorted `gene|species` names, for the bacterial diagnostic proteins only
for p, v in protein_gene_species(PHIFAA, None, None, TAX).items():
    if p in BACTERIAL and DIAG[LENS_FILTER.get(label_of.get(p, "generic"), "all")](p):
        names = sorted({f"{g}|{s}" for g, s, d in v if d == "Bacteria" and g})
        if names:
            PHI_GENES[p] = names

for run in runs:
    cells = samples[run]["cells"]
    per_protein = defaultdict(list)  # protein -> [(sstart, send, aln length)]
    slen_of = {}
    for mate in (1, 2):
        p = f"{VRW}/runs/{run}/phibase_reads/{run}.phibase_{mate}.tsv"
        if not os.path.exists(p):
            continue
        with open(p, errors="replace") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12 or float(f[2]) < PHI_ID:
                    continue
                protein = f[1].split("#")[0].strip()
                if protein not in PHI_GENES:
                    continue
                slen_of[protein] = int(f[5])
                a, b = int(f[8]), int(f[9])
                per_protein[protein].append((min(a, b), max(a, b), int(f[3])))
    for protein, hs in per_protein.items():
        sl = slen_of[protein]
        covered, cs, ce = 0, None, None
        for a, b, _l in sorted(hs):
            if cs is None or a > ce + 1:
                if cs is not None:
                    covered += ce - cs + 1
                cs, ce = a, b
            else:
                ce = max(ce, b)
        covered += ce - cs + 1
        cov = 100 * min(covered, sl) / sl
        cpc = sum(l for *_x, l in hs) / sl / cells
        for gene in PHI_GENES[protein]:
            add_read(run, "phibase_bacterial_diagnostic", gene, "phibase", len(hs), cov, cpc,
                     read_pass(len(hs), cov, sl))
    hits = f"{VRW}/runs/{run}/phibase_genes/hits.tsv.gz"
    if os.path.exists(hits):
        with gzip.open(hits, "rt", errors="replace") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12 or float(f[2]) < 80 or int(f[3]) < 60:
                    continue
                protein = f[1].split("#")[0]
                for gene in PHI_GENES.get(protein, ()):
                    add_contig(run, "phibase_bacterial_diagnostic", gene, f[0].rsplit("_", 1)[0])

# ---------- per (run, set, gene) rows
genes = []
for key in sorted(set(reads_u) | set(contigs_uncut), key=lambda k: (HOSTS.index(samples[k[0]]["host_group"]),
                                                             samples[k[0]]["sample_id"], GENE_SETS.index(k[1]), k[2])):
    run, gset, gene = key
    s = samples[run]
    cs = contigs.get(key, set())
    bins = sorted({bin_of[(run, c)] for c in cs if (run, c) in bin_of})
    hq = [b for b in bins if quality[(run, b)] == "high"]

    def best(d):
        v = d.get(key)
        return max(v.values(), key=lambda x: x[2]) if v else None
    fu, ff = best(reads_u), best(reads_f)
    genes.append({
        "host_group": s["host_group"], "run_accession": run, "sample_id": s["sample_id"], "gene_set": gset, "gene": gene,
        "reads_unfiltered": int(fu is not None), "reads": int(ff is not None),
        "contigs_uncut": int(bool(contigs_uncut.get(key))), "contigs": int(bool(cs)),
        "bins": int(bool(bins)), "bins_hq": int(bool(hq)),
        "read_count_unfiltered": fu[0] if fu else 0, "read_count": ff[0] if ff else 0,
        "read_max_reference_coverage": f"{fu[1]:.2f}" if fu else "",
        "read_copies_per_cell": f"{ff[2]:.6g}" if ff else "",
        "read_copies_per_cell_unfiltered": f"{fu[2]:.6g}" if fu else "",
        "contig_coverage_per_cell": f"{sum(depth[(run, c)] for c in cs) / s['cells']:.6g}" if cs else "",
        "n_contigs": len(cs), "contig_list": ";".join(sorted(cs)), "bin_list": ";".join(bins),
    })
GCOLS = list(genes[0])


def write(name, rows, cols):
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


write("genes.tsv", genes, GCOLS)


# ---------- metrics
def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(pairs):
    if len(pairs) < 3:
        return ""
    a, b = ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs])
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    return f"{num / den:.3f}" if den else ""


def pct(n, d):
    return f"{100 * n / d:.1f}" if d else ""


def med(xs):
    return f"{statistics.median(xs):.4g}" if xs else ""


def metrics(rows, union):
    """One row of counts. `union`: distinct genes over several samples (host group); else one sample's rows."""
    lv = {l: {r["gene"] for r in rows if r[l]} for l in LEVELS}
    rd_, ct = lv["reads"], lv["contigs"]
    out = {f"genes_{l}": len(lv[l]) for l in LEVELS}
    out.update({"reads_only": len(rd_ - ct), "contigs_only": len(ct - rd_), "both": len(rd_ & ct),
                "in_bins": len(lv["bins"]), "in_hq_bins": len(lv["bins_hq"]),
                "unfiltered_reads_only": len(lv["reads_unfiltered"] - ct),
                "contigs_only_in_unfiltered_reads": len((ct - rd_) & lv["reads_unfiltered"]),
                "contigs_as_pct_of_reads": pct(len(ct), len(rd_)),
                "reads_genes_in_contigs_pct": pct(len(rd_ & ct), len(rd_)),
                "bins_as_pct_of_contigs": pct(len(lv["bins"]), len(ct))})
    # copies per cell and the correlation are over (sample, gene) pairs, classified within their own sample
    ro = [float(r["read_copies_per_cell"]) for r in rows if r["reads"] and not r["contigs"]]
    bo = [(float(r["read_copies_per_cell"]), float(r["contig_coverage_per_cell"])) for r in rows if r["reads"] and r["contigs"]]
    top = sorted(((float(r["read_copies_per_cell"]), r["gene"], r["sample_id"]) for r in rows
                  if r["reads"] and not r["contigs"]), reverse=True)[:5]
    out.update({"reads_only_pairs": len(ro), "reads_only_cpc_median": med(ro),
                "reads_only_cpc_max": f"{max(ro):.4g}" if ro else "",
                "reads_only_cpc_sum": f"{sum(ro):.4g}" if ro else "",
                "both_read_cpc_median": med([p[0] for p in bo]),
                "both_pairs": len(bo), "spearman_read_cpc_vs_contig_cpc": spearman(bo),
                "reads_only_top_cpc": ";".join(f"{g}{'@' + sid if union else ''}={c:.3g}" for c, g, sid in top)})
    return out


by_key = defaultdict(list)
for g in genes:
    by_key[(g["run_accession"], g["gene_set"])].append(g)
srows = []
for run in sorted(runs, key=lambda r: (HOSTS.index(samples[r]["host_group"]), samples[r]["sample_id"])):
    s = samples[run]
    for gset in GENE_SETS:
        srows.append({"host_group": s["host_group"], "run_accession": run, "sample_id": s["sample_id"],
                      "cells": f"{s['cells']:.1f}", "gene_set": gset, **metrics(by_key[(run, gset)], False)})
hrows = []
for host in HOSTS:
    hr = [r for r in runs if samples[r]["host_group"] == host]
    for gset in GENE_SETS:
        rows = [g for r in hr for g in by_key[(r, gset)]]
        m = metrics(rows, True)
        m["samples_with_genes_reads"] = len({g["run_accession"] for g in rows if g["reads"]})
        m["samples_with_genes_contigs"] = len({g["run_accession"] for g in rows if g["contigs"]})
        hrows.append({"host_group": host, "samples": len(hr), "gene_set": gset, **m})
MCOLS = [c for c in srows[0] if c not in ("host_group", "run_accession", "sample_id", "cells", "gene_set")]
write("by_sample.tsv", srows, ["host_group", "run_accession", "sample_id", "cells", "gene_set"] + MCOLS)
write("by_host_group.tsv", hrows, ["host_group", "samples", "gene_set", "samples_with_genes_reads",
                                   "samples_with_genes_contigs"] + MCOLS)
SUMMARY = ["host_group", "samples", "gene_set", "genes_reads_unfiltered", "genes_reads", "genes_contigs_uncut", "genes_contigs", "genes_bins",
           "reads_only", "contigs_only", "both", "contigs_as_pct_of_reads", "reads_genes_in_contigs_pct",
           "bins_as_pct_of_contigs", "reads_only_cpc_median", "both_read_cpc_median", "both_pairs",
           "spearman_read_cpc_vs_contig_cpc"]
write("summary.tsv", hrows, SUMMARY)
for db in ("vfdb", "ecoli_vf"):
    sp = sorted(s for d, s in missing_species if d == db)
    if sp:
        log[f"{db}: references kept whose source species is not in the species-to-lens table ({', '.join(sp)})"] = \
            sum(v for (d, _s), v in missing_species.items() if d == db)
for k, v in sorted(log.items()):
    print(f"{v}\t{k}", file=sys.stderr)
print(f"{len(runs)} runs, {len(genes)} (sample, set, gene) rows -> {OUT}", file=sys.stderr)
