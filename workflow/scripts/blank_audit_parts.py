"""Blank audit in two parts: genes (every KEGG ortholog and CAZyme family on the kept contigs of the extraction blank,
plus the resistance and virulence rows of blank_audit) and bins (analysis bins of the genera that dominate the blanks).

Part 1, genes (blank_audit_part1_genes.tsv, one row per feature and level; blank_audit_part1_flags.tsv.gz, one row per
animal x gene pair):
- domain `kegg_ko` / `cazyme`: every KO and CAZy family with at least one gene on the kept contigs (>= 1.5 kb, all kept
  domains) of an extraction blank (results/contig_function_blanks; only Blank2 has kept contigs, Blank3 has none and
  is NA). Density = genes per Mb of kept contig bases, for the blank and for each animal (results/contig_function, the
  same selection and eggNOG settings). Host-group medians over all animals of the group, 0 for an animal without the
  feature. A pair (animal, feature) is listed when the animal carries the feature, and flagged when the blank density
  is >= `flag_fraction` x the animal's.
- domain `resistance` / `virulence`: the rows and flags of blank_audit (blank_audit.tsv, blank_audit_flags.tsv),
  read level and contigs, carried over unchanged in the shared columns: the four resistance categories and the
  virulence genes per database and lens. Their flags are per animal x gene within the row, with the same fraction.
  The contig marker families of blank_audit are left out (they are KO / CAZy sets, now listed one by one).

Part 2, bins (blank_audit_part2_bins.tsv, one row per bacterial analysis bin of supplement/S4_bins.tsv):
- `blank_genus` = yes when the GTDB genus, without its GTDB letter suffix (`Pseudomonas_E` -> Pseudomonas), is one of
  `blank_genera`.
- `low_load` = yes when the animal's bacterial cell equivalents (supplement/S1_samples.tsv) are below `min_cells`.
- `blank_like_profile` = yes when the summed share of the `blank_genera` among the animal's bacterial reads (Bracken
  genus level, supplement/S3a_read_profiles.tsv) is >= `blank_like_share`. Bray-Curtis similarity of the animal's
  genus profile to each blank is given beside it for context; it does not enter the flag.
- `flag` = 1 when `blank_genus` and (`low_load` or `blank_like_profile`).

usage: blank_audit_parts.py <settings json> <part1 out> <part1 flags out (.gz)> <part2 out>
"""
import csv
import gzip
import json
import os
import re
import statistics
import sys
from collections import Counter, defaultdict

if len(sys.argv) != 5:
    sys.exit(__doc__)
S = json.loads(sys.argv[1])
P1_OUT, P1_FLAGS_OUT, P2_OUT = sys.argv[2:5]
FRACTION = float(S["flag_fraction"])
GENERA = list(S["blank_genera"])
MIN_CELLS, BL_SHARE = float(S["min_cells"]), float(S["blank_like_share"])
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon"]
HOST_OF = {"Mallard": "mallard", "Black bird": "blackbird", "Nathusius bat": "nathusius_bat", "Wood pigeon": "wood_pigeon"}
log = Counter()


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    return list(csv.DictReader(op, delimiter="\t"))


def fmt(x, nd=4):
    if x is None:
        return "NA"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{nd}f}"


def write(path, rows, fields):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    op = gzip.open(path, "wt", newline="", compresslevel=9) if path.endswith(".gz") else open(path, "w", newline="")
    with op as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


# ---------- samples
s1 = {r["run_accession"]: r for r in rd(S["s1"])}
blanks = sorted((r for r, x in s1.items() if x["group"] == "control"), key=lambda r: s1[r]["sample_id"])
BLABEL = {r: s1[r]["sample_id"].split("_")[0] for r in blanks}  # Blank2, Blank3
if len(blanks) != 2:
    sys.exit(f"expected two blanks in S1, found {blanks}")
animals = sorted(r for r, x in s1.items() if x["group"] == "sample")
host_group = {r: HOST_OF[s1[r]["host"]] for r in animals}

# ---------- Part 1: KEGG KO and CAZy families on kept contigs
asum = {r["run_accession"]: r for r in rd(S["animal_summary"])}
bsum = {r["run_accession"]: r for r in rd(S["blank_summary"])}
fn_animals = sorted(asum)
missing = [r for r in fn_animals if r not in host_group]
if missing:
    sys.exit(f"contig_function runs not animals of S1: {missing}")
for b in blanks:
    if b not in bsum:
        sys.exit(f"{b}: no contig_function_blanks summary row")
KEPT_MB = {r: int(x["contig_bp"]) / 1e6 for r, x in {**asum, **bsum}.items()}
blank_has_contigs = {b: int(bsum[b]["contigs"]) > 0 for b in blanks}
log[f"function animals {len(fn_animals)} (S1 animals {len(animals)})"] = 1

FEATURES = (("kegg_ko", "ko", S["animal_kos"], S["blank_kos"]),
            ("cazyme", "cazy_family", S["animal_cazy"], S["blank_cazy"]))
p1_rows, p1_flags = [], []
for dom, col, apath, bpath in FEATURES:
    adens = defaultdict(dict)  # feature -> run -> (genes, genes per mb)
    desc = {}
    for r in rd(apath):
        n = int(r["genes"])
        if n:
            adens[r[col]][r["run_accession"]] = (n, n / KEPT_MB[r["run_accession"]])
    bdens = defaultdict(dict)
    for r in rd(bpath):
        n = int(r["genes"])
        if n:
            bdens[r[col]][r["run_accession"]] = (n, n / KEPT_MB[r["run_accession"]])
        if col == "cazy_family":
            desc[r[col]] = r["cazy_class"]
    # the tables round genes_per_mb to 3 decimals; check the recomputed density against them
    for r in rd(apath)[:2000] + rd(bpath):
        d = int(r["genes"]) / KEPT_MB[r["run_accession"]]
        if abs(d - float(r["genes_per_mb"])) > 0.0006:
            sys.exit(f"{dom} {r['run_accession']} {r[col]}: genes_per_mb {r['genes_per_mb']} vs recomputed {d}")
    for feat in sorted(bdens):
        row = {"part": "genes", "domain": dom, "set": dom, "lens": "-", "level": "contigs", "feature": feat,
               "description": desc.get(feat, "")}
        bd = {}
        for b in blanks:
            lab = BLABEL[b]
            if not blank_has_contigs[b]:
                bd[b] = None
                row.update({f"{lab}_denominator_mb": "NA", f"{lab}_genes": "NA", f"{lab}_genes_per_mb": "NA"})
                continue
            n, d = bdens[feat].get(b, (0, 0.0))
            bd[b] = d
            row.update({f"{lab}_denominator_mb": fmt(KEPT_MB[b]), f"{lab}_genes": n, f"{lab}_genes_per_mb": fmt(d)})
        for host in HOSTS:
            hv = [adens[feat].get(a, (0, 0.0))[1] for a in fn_animals if host_group[a] == host]
            row[f"{host}_animals"] = len(hv)
            row[f"{host}_animals_with_feature"] = sum(1 for x in hv if x > 0)
            row[f"{host}_median_genes_per_mb"] = fmt(statistics.median(hv)) if hv else "NA"
        pairs = flagged = 0
        flagged_runs = []
        for a in fn_animals:
            if a not in adens[feat]:
                continue
            n, ad = adens[feat][a]
            ratios = {b: (bd[b] / ad if bd[b] is not None else None) for b in blanks}
            fl = int(any(x is not None and x >= FRACTION for x in ratios.values()))
            pairs += 1
            flagged += fl
            if fl:
                flagged_runs.append(s1[a]["sample_id"])
            fr = {"part": "genes", "domain": dom, "set": dom, "lens": "-", "level": "contigs", "gene": feat,
                  "host_group": host_group[a], "run_accession": a, "sample_id": s1[a]["sample_id"],
                  "animal_count": n, "animal_per_mb": fmt(ad, 6)}
            for b in blanks:
                fr[f"{BLABEL[b]}_per_mb"] = fmt(bd[b], 6)
                fr[f"{BLABEL[b]}_ratio"] = fmt(ratios[b])
            known = [x for x in ratios.values() if x is not None]
            fr["max_ratio"] = fmt(max(known)) if known else "NA"
            fr["flagged_by"] = ";".join(BLABEL[b] for b in blanks if ratios[b] is not None and ratios[b] >= FRACTION)
            fr["flag"] = fl
            p1_flags.append(fr)
        row["animals_with_feature"] = pairs
        row["animals_flagged"] = flagged
        row["animals_not_flagged"] = pairs - flagged
        row["blank_only"] = "yes" if pairs == 0 else "no"
        row["flagged_samples"] = ";".join(flagged_runs)
        p1_rows.append(row)
    log[f"{dom}: features in a blank {len(bdens)}, in any animal {len(adens)}, blank-only "
        f"{sum(1 for f in bdens if f not in adens)}"] = 1

# resistance and virulence rows of blank_audit, carried over
ba_flags = defaultdict(list)
for f in rd(S["audit_flags"]):
    if f["domain"] in ("resistance", "virulence"):
        ba_flags[(f["domain"], f["set"], f["lens"], f["level"])].append(f)
n_carried = 0
for r in rd(S["audit_table"]):
    if r["domain"] not in ("resistance", "virulence"):
        continue
    key = (r["domain"], r["set"], r["lens"], r["level"])
    fl = ba_flags.get(key, [])
    row = {"part": "genes", "domain": r["domain"], "set": r["set"], "lens": r["lens"], "level": r["level"],
           "feature": f"{r['set']}" + (f" / {r['lens']}" if r["lens"] != "-" else ""), "description": ""}
    for lab in BLABEL.values():
        row[f"{lab}_denominator_mb"] = r[f"{lab}_denominator_mb"]
        row[f"{lab}_genes"] = r[f"{lab}_genes"]
        row[f"{lab}_genes_per_mb"] = r[f"{lab}_genes_per_mb"]
    for host in HOSTS:
        row[f"{host}_animals"] = r[f"{host}_animals"]
        row[f"{host}_animals_with_feature"] = "NA"
        row[f"{host}_median_genes_per_mb"] = r[f"{host}_median_genes_per_mb"]
    with_gene = sorted({f["run_accession"] for f in fl})
    flagged_runs = sorted({f["run_accession"] for f in fl if f["flag"] == "1"}, key=lambda a: s1[a]["sample_id"])
    if len(flagged_runs) != int(r["animals_flagged"]):
        sys.exit(f"blank_audit {key}: animals_flagged {r['animals_flagged']} vs flags table {len(flagged_runs)}")
    row["animals_with_feature"] = len(with_gene)
    row["animals_flagged"] = len(flagged_runs)
    row["animals_not_flagged"] = len(with_gene) - len(flagged_runs)
    row["blank_only"] = "NA"
    row["flagged_samples"] = ";".join(s1[a]["sample_id"] for a in flagged_runs)
    p1_rows.append(row)
    for f in fl:
        p1_flags.append({"part": "genes", **{k: f[k] for k in f}})
    n_carried += 1
log[f"blank_audit resistance / virulence rows carried over {n_carried}"] = 1

P1_FIELDS = ["part", "domain", "set", "lens", "level", "feature", "description"]
for lab in BLABEL.values():
    P1_FIELDS += [f"{lab}_denominator_mb", f"{lab}_genes", f"{lab}_genes_per_mb"]
for host in HOSTS:
    P1_FIELDS += [f"{host}_animals", f"{host}_animals_with_feature", f"{host}_median_genes_per_mb"]
P1_FIELDS += ["animals_with_feature", "animals_flagged", "animals_not_flagged", "blank_only", "flagged_samples"]
FLAG_FIELDS = ["part", "domain", "set", "lens", "level", "gene", "host_group", "run_accession", "sample_id",
               "animal_count", "animal_per_mb"]
for lab in BLABEL.values():
    FLAG_FIELDS += [f"{lab}_per_mb", f"{lab}_ratio"]
FLAG_FIELDS += ["max_ratio", "flagged_by", "flag"]

# ---------- Part 2: bins
genus_share = defaultdict(dict)
for r in rd(S["s3a"]):
    if r["rank"] == "genus":
        genus_share[r["run_accession"]][r["taxon"]] = float(r["share_of_bacterial_reads"])
for run in animals + blanks:
    if run not in genus_share:
        sys.exit(f"{run}: no genus rows in S3a")


def bray_curtis_similarity(a, b):
    keys = set(a) | set(b)
    num = sum(abs(a.get(k, 0.0) - b.get(k, 0.0)) for k in keys)
    den = sum(a.get(k, 0.0) + b.get(k, 0.0) for k in keys)
    return 1 - num / den if den else None


animal_info = {}
for run in animals + blanks:
    gs = genus_share[run]
    share = sum(gs.get(g, 0.0) for g in GENERA)
    animal_info[run] = {"cells": float(s1[run]["cell_equivalents"]), "share": share,
                        "bc": {b: bray_curtis_similarity(gs, genus_share[b]) for b in blanks}}
for b in blanks:
    log[f"{BLABEL[b]}: blank-genus share {animal_info[b]['share']:.3f}, cell equivalents {animal_info[b]['cells']}"] = 1
for host in HOSTS:
    hs = [a for a in animals if host_group[a] == host]
    log[f"{host}: animals {len(hs)}, low load {sum(animal_info[a]['cells'] < MIN_CELLS for a in hs)}, "
        f"blank-like {sum(animal_info[a]['share'] >= BL_SHARE for a in hs)}"] = 1


def strip_suffix(genus):
    return re.sub(r"_[A-Z]+$", "", genus)


p2_rows = []
for b in rd(S["s4"]):
    if b["analysis_set"] != "yes" or b["bacterial"] != "yes":
        continue
    run = b["run_accession"]
    info = animal_info[run]
    bg = strip_suffix(b["gtdb_genus"]) in GENERA
    low = info["cells"] < MIN_CELLS
    bl = info["share"] >= BL_SHARE
    flag = int(bg and (low or bl))
    reasons = [x for x, ok in (("low_load", low), ("blank_like_profile", bl)) if ok]
    row = {"part": "bins", "bin_id": b["bin_id"], "run_accession": run, "sample_id": b["sample_id"],
           "host_group": b["host_group"], "quality": b["quality"], "checkm2_completeness": b["checkm2_completeness"],
           "checkm2_contamination": b["checkm2_contamination"], "size_bp": b["size_bp"], "mean_depth": b["mean_depth"],
           "gtdb_genus": b["gtdb_genus"], "gtdb_species": b["gtdb_species"], "blank_genus": "yes" if bg else "no",
           "animal_cell_equivalents": s1[run]["cell_equivalents"], "animal_load_tier": s1[run]["load_tier"],
           "low_load": "yes" if low else "no", "animal_blank_genus_share": fmt(info["share"]),
           "blank_like_profile": "yes" if bl else "no"}
    for bk in blanks:
        row[f"bray_curtis_similarity_{BLABEL[bk]}"] = fmt(info["bc"][bk])
    row["flag"] = flag
    row["flag_reason"] = ";".join(reasons) if flag else ""
    p2_rows.append(row)
if not p2_rows:
    sys.exit("no bacterial analysis bins in S4")
log[f"bins: bacterial analysis bins {len(p2_rows)}, blank genus {sum(r['blank_genus'] == 'yes' for r in p2_rows)}, "
    f"flagged {sum(r['flag'] for r in p2_rows)}"] = 1

write(P1_OUT, p1_rows, P1_FIELDS)
write(P1_FLAGS_OUT, p1_flags, FLAG_FIELDS)
write(P2_OUT, p2_rows, list(p2_rows[0]))
log[f"part 1 rows {len(p1_rows)}, flag rows {len(p1_flags)}, flagged {sum(int(f['flag']) for f in p1_flags)}"] = 1
for k, v in sorted(log.items()):
    print(f"{k}: {v}")
