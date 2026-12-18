"""Blank audit: what the two extraction blanks carry, beside the host groups, and which animal x gene pairs the
blanks could explain.

Three kinds of row, each at read level and on contigs where that level exists:
- resistance: ResFinder and MEGARes hits in the four curated categories of config/megares_curation.tsv
  (resistome_curation_common.py): `acquired` (the headline acquired layer), `intrinsic`, `species_intrinsic`,
  `biocide_metal`. Gene = gene unit.
- virulence: VFDB, Victors, the E. coli set (lens = the species-to-lens label of the reference's source species;
  `not_bacterial` species left out, species missing from the table = `unknown`) and the bacterial lens-diagnostic
  PHI-base proteins (lens = the PHI-base host label of the protein, each label diagnostic under its own
  `lens_filter`). Gene = reference gene name (Victors: its locus label), PHI-base `gene|species`. One row per
  database and lens plus a database row over all lenses (`lens` = all).
- marker_family: the 13 contig marker families of contig_function_counts (kept contigs >= 1.5 kb, all kept scope);
  contig level only, the family taken as the unit. Animal values from results/contig_function_counts, blank values
  from supplement/S10f_blank_marker_density.tsv (same matcher on the blank annotation of contig_function_blanks).

Calls are made with the rules of level_comparison.py (read level = its filtered `reads` level; contigs = its
`contigs` level after the minimum reference length), on all contigs (no bacteria-only filter). The resistance
categories acquired / intrinsic / species-intrinsic and the VFDB, E. coli set and PHI-base genes summed over lenses
are checked against results/level_comparison/genes.tsv (presence, read count, contigs per gene); the script stops on
any difference.

Densities:
- per gene: reads level = reads on the gene (the database with the larger copies per cell when ResFinder and
  MEGARes both see it, as level_comparison) per Mb of host-free reads; contigs = contigs carrying the gene per Mb
  assembled (Stage 3c, all contigs >= 500 bp). Host-free Mb = host-free read pairs x 2 x `read_length` (nominal;
  Stage 3c assembly_stats.tsv `read_pairs` = Stage 2 host-free pairs). Marker families: family genes per Mb of kept
  contigs.
- per row: distinct genes, genes per Mb and abundance per Mb (summed gene reads, or gene-contig pairs) for each
  blank; the per-animal median of the same three for each host group (animals without the row's genes count as 0).

Flags: for every animal and gene (or family) at one level where the animal and at least one blank have the gene,
`flag` = 1 when a blank's density is >= `flag_fraction` x the animal's. Blank3 has no kept contigs >= 1.5 kb, so
its marker-family values are NA and never flag.

usage: blank_audit.py <settings json | @file> <summary out> <flags out>
"""
import csv
import gzip
import json
import os
import statistics
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402
from virulence_lens_common import DB_LABELS, LABELS, gene_name, gut_homologs, host_label, species_lens  # noqa: E402
from virulence_source_species import source  # noqa: E402
from phibase_domain import Taxonomy, protein_domains, protein_gene_species  # noqa: E402

if len(sys.argv) != 4:
    sys.exit(__doc__)
S = json.load(open(sys.argv[1][1:])) if sys.argv[1].startswith("@") else json.loads(sys.argv[1])
SUMMARY_OUT, FLAGS_OUT = sys.argv[2:4]
RES, VRW = S["results"], S["virulence_dir"]
R = S["reads"]
MIN_READS, MIN_COV, MIN_AA = int(R["min_reads"]), float(R["min_coverage"]), int(R["min_reference_aa"])
KMA_ID, PHI_ID = float(R["kma_min_identity"]), float(R["phibase_min_identity"])
MIN_REF_LEN = S["min_reference_length"]
READ_LENGTH, FRACTION = float(S["read_length"]), float(S["flag_fraction"])
csv.field_size_limit(10**9)
log = Counter()

SETS_3B = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon"]
RES_CATS = ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]
VIR_DBS = ["vfdb", "victors", "ecoli_vf", "phibase"]
LENSES = {db: list(DB_LABELS) for db in ("vfdb", "victors", "ecoli_vf")}
LENSES["phibase"] = list(LABELS)
LEVELS = ["reads", "contigs"]
# level_comparison gene sets for the cross-check
LC_SET = {("resistance", "acquired"): "resistome_acquired", ("resistance", "intrinsic"): "resistome_intrinsic",
          ("resistance", "species_intrinsic"): "resistome_species_intrinsic", ("virulence", "vfdb"): "vfdb",
          ("virulence", "ecoli_vf"): "ecoli_vf", ("virulence", "phibase"): "phibase_bacterial_diagnostic"}


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    return csv.DictReader(op, delimiter="\t")


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def fmt(x, nd=4):
    if x is None:
        return "NA"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{nd}f}"


runs = [l.strip() for l in open(S["runs_file"]) if l.strip()]

# ---------- samples, host group (blanks their own group, first set wins) and denominators
samples = {}
for host, suf in SETS_3B:
    for s in rd(f"{RES}/stage3b_reads{suf}/samples.tsv"):
        ctrl = s["group"] == "control" or s["sample_id"].lower().startswith("blank")
        samples.setdefault(s["run_accession"], {"run": s["run_accession"], "sample_id": s["sample_id"],
                                                "host_group": "blank" if ctrl else host})
asm = {}
for _host, suf in SETS_3B:
    for a in rd(f"{RES}/stage3c_assembly{suf}/assembly_stats.tsv"):
        asm.setdefault(a["run_accession"], a)
for run in runs:
    if run not in samples or run not in asm:
        sys.exit(f"{run}: no Stage 3b sample row or no Stage 3c assembly_stats row")
    samples[run]["read_mb"] = int(asm[run]["read_pairs"]) * 2 * READ_LENGTH / 1e6
    samples[run]["contig_mb"] = int(asm[run]["assembly_bp"]) / 1e6
blanks = sorted((r for r in runs if samples[r]["host_group"] == "blank"), key=lambda r: samples[r]["sample_id"])
animals = [r for r in runs if samples[r]["host_group"] != "blank"]
if len(blanks) != 2:
    sys.exit(f"expected two blanks, found {blanks}")
BLABEL = {r: samples[r]["sample_id"].split("_")[0] for r in blanks}  # Blank2, Blank3

# ---------- calls: key = (run, domain, set, lens, gene)
reads_f = defaultdict(lambda: defaultdict(lambda: [0, 0.0]))  # key -> db -> [reads, copies per cell]
contigs = defaultdict(set)


def read_pass(n, cov, ref_aa):
    return n >= MIN_READS and cov >= MIN_COV and ref_aa >= MIN_AA


def add_read(key, db, n, cpc):
    v = reads_f[key][db]
    v[0] += n
    v[1] += cpc


# resistance
curation = Curation(S["curation"])
raw, seen = [], {}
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
            log[f"resistance {level}: MEGARes group without a curation row"] += 1
            continue
    else:
        cf = curation.resfinder(x["gene_key"], x["gene"])
    if cf["curated_headline"]:
        cat = "acquired"
    elif cf["curated_category"] in ("intrinsic", "species_intrinsic", "biocide_metal"):
        cat = cf["curated_category"]
    else:
        continue
    key = (run, "resistance", cat, "", cf["gene_unit"])
    if level == "reads":
        n, cov = int(x["reads"]), fnum(x["gene_coverage"])
        if read_pass(n, cov, int(x["template_length"]) / 3):
            add_read(key, "megares" if db.startswith("megares") else db, n, fnum(x["copies_per_cell"]))
    else:
        contigs[key].add(x["contig"])

# VFDB, Victors, E. coli set
SPECIES_LENS = species_lens(S["species_lens"])


def ref_lens(db, title):
    """Species-lens label of a reference, `unknown` for a species missing from the table, None if not bacterial."""
    _g, species, _b = source(db, title)
    label = SPECIES_LENS.get(species.lower())
    if label is None:
        log[f"{db}: source species not in the species-lens table (counted as unknown)"] += 1
        return "unknown"
    return None if label == "not_bacterial" else label


for run in runs:
    for db in ("vfdb", "victors", "ecoli_vf"):
        base = f"{VRW}/runs/{run}/kma_{db}/{run}.kma_{db}"
        if os.path.exists(base + ".res"):
            n_aln, head = {}, None
            with open(base + ".mapstat") as h:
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
                n = n_aln[t]
                if fnum(r["Query_Identity"]) < KMA_ID or n < 1:
                    continue
                lens = ref_lens(db, t)
                cov = fnum(r["Template_Coverage"])
                if lens is None or not read_pass(n, cov, int(r["Template_length"]) / 3):
                    continue
                add_read((run, "virulence", db, lens, gene_name(t)), db, n, fnum(r["Depth"]))
        hits = f"{VRW}/runs/{run}/blastn_{db}/hits.tsv.gz"
        if os.path.exists(hits):
            with gzip.open(hits, "rt") as h:
                for line in h:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    length, slen = int(f[3]), int(f[5])
                    if not (float(f[2]) >= 90 and slen and length / slen >= 0.80):
                        continue
                    if slen < int(MIN_REF_LEN.get(db, 0)):
                        continue
                    title = f[12] if len(f) > 12 else f[1]
                    lens = ref_lens(db, title)
                    if lens is not None:
                        contigs[(run, "virulence", db, lens, gene_name(title))].add(f[0])

# PHI-base: bacterial source organisms, diagnostic under each label's lens filter
label_of = {r["protein_id"]: host_label(r) for r in rd(S["phibase_meta"])}
has_gut, has_com = gut_homologs(S["gut_relative_hits"], set(S["commensal_gut_relatives"]))
DIAG = {"all": lambda p: p not in has_gut, "commensal": lambda p: p not in has_com}
TAX = Taxonomy(S["taxonomy_nodes"], S["taxonomy_names"])
BACTERIAL = {p for p, d in protein_domains(S["phibase_faa"], None, None, TAX).items() if "Bacteria" in d}
PHI_GENES = {}  # protein -> (label, sorted `gene|species` names)
for p, v in protein_gene_species(S["phibase_faa"], None, None, TAX).items():
    label = label_of.get(p, "generic")
    if p in BACTERIAL and DIAG[S["lens_filter"].get(label, "all")](p):
        names = sorted({f"{g}|{s}" for g, s, d in v if d == "Bacteria" and g})
        if names:
            PHI_GENES[p] = (label, names)
for run in runs:
    per_protein, slen_of = defaultdict(list), {}
    for mate in (1, 2):
        p = f"{VRW}/runs/{run}/phibase_reads/{run}.phibase_{mate}.tsv"
        if not os.path.exists(p):
            continue
        with open(p) as h:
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
        if not read_pass(len(hs), 100 * min(covered, sl) / sl, sl):
            continue
        label, names = PHI_GENES[protein]
        for gene in names:
            add_read((run, "virulence", "phibase", label, gene), "phibase", len(hs), sum(l for *_x, l in hs) / sl)
    hits = f"{VRW}/runs/{run}/phibase_genes/hits.tsv.gz"
    if os.path.exists(hits):
        with gzip.open(hits, "rt") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12 or float(f[2]) < 80 or int(f[3]) < 60:
                    continue
                entry = PHI_GENES.get(f[1].split("#")[0])
                if entry:
                    for gene in entry[1]:
                        contigs[(run, "virulence", "phibase", entry[0], gene)].add(f[0].rsplit("_", 1)[0])

# ---------- per (run, domain, set, lens, gene, level) amounts; the `all` lens row of each database is the union
amount = defaultdict(dict)  # (run, domain, set, lens, level) -> {gene: count}
for key, dbs in reads_f.items():
    run, dom, st, lens, gene = key
    n = max(dbs.values(), key=lambda v: v[1])[0]
    amount[(run, dom, st, lens, "reads")][gene] = n
for key, cs in contigs.items():
    run, dom, st, lens, gene = key
    amount[(run, dom, st, lens, "contigs")][gene] = len(cs)
for (run, dom, st, lens, level), genes in list(amount.items()):
    if dom == "virulence":
        tot = amount[(run, dom, st, "all", level)]
        for g, n in genes.items():
            if level == "contigs":
                # a contig can carry references of two lenses; count contigs once
                tot[g] = len(set().union(*(contigs[(run, dom, st, l, g)] for l in LENSES[st] if (run, dom, st, l, g) in contigs)))
            else:
                tot[g] = tot.get(g, 0) + n

# ---------- cross-check against level_comparison (all-contig columns)
lc = defaultdict(dict)
for g in rd(S["level_comparison_genes"]):
    lc[(g["run_accession"], g["gene_set"])][g["gene"]] = (int(g["reads"]), int(g["read_count"]), int(g["n_contigs"]))
bad = []
for (dom, st), gset in LC_SET.items():
    lens = "" if dom == "resistance" else "all"
    for run in runs:
        mine = {}
        for g, n in amount.get((run, dom, st, lens, "reads"), {}).items():
            mine.setdefault(g, [0, 0, 0])[:2] = [1, n]
        for g, n in amount.get((run, dom, st, lens, "contigs"), {}).items():
            mine.setdefault(g, [0, 0, 0])[2] = n
        theirs = {g: v for g, v in lc.get((run, gset), {}).items() if v[0] or v[2]}
        for g in set(mine) | set(theirs):
            if tuple(mine.get(g, (0, 0, 0))) != theirs.get(g, (0, 0, 0)):
                bad.append((run, gset, g, mine.get(g), theirs.get(g)))
# level_comparison was built before the carb / sfo curation rows (MEG_1524 / MEG_6185 -> species-intrinsic), so a
# resistance gene may sit under another category and gene unit there. Such a difference is accepted when the same run
# carries a gene with identical read count and contigs on the other side; it is logged, anything else stops the script.
moved = []
for d in [x for x in bad if x[1].startswith("resistome_")]:
    run, gset, g, m, t = d
    other = [x for x in bad if x is not d and x[0] == run and x[1].startswith("resistome_")
             and (x[3] if m is None else x[4]) is not None and tuple(x[3] if m is None else x[4]) == tuple(m or t)]
    if other:
        moved.append(d)
for d in moved:
    log[f"level_comparison cross-check: moved since level_comparison (curation row) {d[0]} {d[1]} {d[2]}"] = 1
bad = [x for x in bad if x not in moved]
if bad:
    sys.exit("level_comparison cross-check failed:\n" + "\n".join(map(str, bad[:20])) + f"\n({len(bad)} differences)")
log["level_comparison cross-check: identical (gene sets x runs)"] = len(LC_SET) * len(runs)

# ---------- marker families
fam_animal = defaultdict(dict)  # family -> run -> (genes, genes per mb)
fam_name = {}
for r in rd(S["marker_counts"]):
    fam_animal[r["family_id"]][r["run_accession"]] = (int(r["genes"]), float(r["genes_per_mb"]))
    fam_name[r["family_id"]] = r["family"]
fam_blank = defaultdict(dict)
fam_blank_mb = {}
for r in rd(S["marker_blanks"]):
    if r["family_genes_per_mb"] in ("", "NA"):
        continue
    fam_blank[r["family_id"]][r["run_accession"]] = (int(r["family_genes"]), float(r["family_genes_per_mb"]))
    fam_blank_mb[r["run_accession"]] = float(r["contig_mb"])
for fam, per in fam_animal.items():
    missing = [r for r in animals if r not in per]
    if missing:
        sys.exit(f"marker family {fam}: no counts row for {missing}")

# ---------- rows
ROWS = [("resistance", c, "") for c in RES_CATS]
ROWS += [("virulence", db, l) for db in VIR_DBS for l in LENSES[db] + ["all"]]
ROWS += [("marker_family", f, "") for f in fam_animal]


def denom(run, dom, level):
    if dom == "marker_family":
        return fam_blank_mb.get(run) if samples[run]["host_group"] == "blank" else None
    return samples[run]["read_mb" if level == "reads" else "contig_mb"]


def run_values(run, dom, st, lens, level):
    """(genes, genes per Mb, abundance, abundance per Mb, {gene: density}) of one run, or None when not available."""
    if dom == "marker_family":
        if level != "contigs":
            return None
        src = fam_blank[st] if samples[run]["host_group"] == "blank" else fam_animal[st]
        if run not in src:
            return None
        n, d = src[run]
        return (n, d, n, d, {st: d} if n else {})
    mb = denom(run, dom, level)
    genes = amount.get((run, dom, st, lens, level), {})
    ab = sum(genes.values())
    return (len(genes), len(genes) / mb, ab, ab / mb, {g: n / mb for g, n in genes.items()})


summary, flags = [], []
for dom, st, lens in ROWS:
    for level in LEVELS:
        if dom == "marker_family" and level == "reads":
            continue
        row = {"domain": dom, "set": st, "lens": lens or "-", "level": level,
               "description": fam_name.get(st, "") if dom == "marker_family" else ""}
        bvals = {b: run_values(b, dom, st, lens, level) for b in blanks}
        for b in blanks:
            v, lab = bvals[b], BLABEL[b]
            mb = denom(b, dom, level)
            row[f"{lab}_denominator_mb"] = fmt(mb, 4)
            for i, c in enumerate(("genes", "genes_per_mb", "abundance", "abundance_per_mb")):
                row[f"{lab}_{c}"] = fmt(v[i] if v else None, 4)
            row[f"{lab}_gene_list"] = ";".join(sorted(v[4])) if v and dom != "marker_family" else ""
        avals = {a: run_values(a, dom, st, lens, level) for a in animals}
        for host in HOSTS:
            hv = [avals[a] for a in animals if samples[a]["host_group"] == host and avals[a] is not None]
            row[f"{host}_animals"] = len(hv)
            for i, c in enumerate(("genes", "genes_per_mb", "abundance_per_mb")):
                j = (0, 1, 3)[i]
                row[f"{host}_median_{c}"] = fmt(statistics.median(x[j] for x in hv), 4) if hv else "NA"
        # flags
        pairs = fl = 0
        flagged_animals = set()
        for a in animals:
            av = avals[a]
            if av is None:
                continue
            for g, ad in sorted(av[4].items()):
                bd = {b: (bvals[b][4].get(g, 0.0) if bvals[b] is not None else None) for b in blanks}
                if not any(bd.values()):
                    continue
                ratios = {b: (bd[b] / ad if bd[b] is not None else None) for b in blanks}
                flag = int(any(x is not None and x >= FRACTION for x in ratios.values()))
                pairs += 1
                fl += flag
                if flag:
                    flagged_animals.add(a)
                s = samples[a]
                fr = {"domain": dom, "set": st, "lens": lens or "-", "level": level, "gene": g,
                      "host_group": s["host_group"], "run_accession": a, "sample_id": s["sample_id"],
                      "animal_count": (amount[(a, dom, st, lens, level)][g] if dom != "marker_family" else av[0]),
                      "animal_per_mb": fmt(ad, 6)}
                for b in blanks:
                    lab = BLABEL[b]
                    fr[f"{lab}_per_mb"] = fmt(bd[b], 6)
                    fr[f"{lab}_ratio"] = fmt(ratios[b], 4)
                fr["max_ratio"] = fmt(max(x for x in ratios.values() if x is not None), 4)
                fr["flagged_by"] = ";".join(BLABEL[b] for b in blanks if ratios[b] is not None and ratios[b] >= FRACTION)
                fr["flag"] = flag
                flags.append(fr)
        row["pairs_with_blank_gene"] = pairs
        row["pairs_flagged"] = fl
        row["animals_flagged"] = len(flagged_animals)
        summary.append(row)


def write(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


write(SUMMARY_OUT, summary)
write(FLAGS_OUT, flags)
for b in blanks:
    log[f"{BLABEL[b]} host-free read Mb (nominal) {samples[b]['read_mb']:.2f}, assembled Mb {samples[b]['contig_mb']:.4f}"] = 1
log[f"summary rows {len(summary)}, flag rows {len(flags)}, flagged {sum(f['flag'] for f in flags)}"] = 1
for k, v in sorted(log.items()):
    print(f"{k}: {v}")
