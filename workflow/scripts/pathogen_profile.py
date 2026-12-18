"""Profile table of the pathogen groups of config/pathogen_taxa.tsv: their bins and their share of the bacterial reads.

Two independent sides, never mixed:

bins   the 509 bacterial analysis bins (results/bin_function_table/bin_function_table.tsv is the bacterial set,
       results/funcgen/funcgen_bins.tsv holds GTDB-Tk and CheckM2 per bin). A bin matches a target when its GTDB
       name does, after the GTDB alphabet suffixes are removed (`Campylobacter_D jejuni` -> `Campylobacter jejuni`,
       `Phocaeicola plebeius_A` -> `Phocaeicola plebeius`), or when it matches one of the target's `gtdb_aliases`.
       A genus target matches on the genus, a species target on the species. Reported per target: bins, the animals
       carrying them, CheckM2 completeness (median and range) and the best GTDB-Tk ANI with the bin and the
       reference it was measured against. GTDB-Tk reports an ANI only when it placed the bin by ANI to a reference
       genome, so `best_ani` can be empty while bins exist.

reads  Kraken2 + Bracken on the host-free reads (results/stage3d_reads_profile/runs/<run>, main confidence). The
       share of a target is its Bracken estimated reads divided by the Bracken estimated reads of all BACTERIAL
       taxa at the same level, as in reads_profile_tables.py: a genus target is read from bracken_main_G.tsv, a
       species target from bracken_main_S.tsv, and bacterial is decided from the Kraken2 report lineage (taxid 2
       in the lineage). Shares are of classified bacterial reads, not of all reads. The target taxid comes from the
       Kraken2 database taxonomy (ktaxonomy.tsv) by scientific name; a name the database does not carry is reported
       as `not_in_kraken2_taxonomy` and has no read side.

An animal is a S1 sample of group `sample`; the two controls (blanks) are profiled as well and reported separately
in `max_share_in_blank_pct`, so a target that is mostly reagent background is visible. `animals_ge_threshold` are
the animals whose share reaches `min_read_share`; the median and maximum are over those animals only.

usage: pathogen_profile.py <settings json> <pathogen_taxa.tsv> <ktaxonomy.tsv> <S1_samples.tsv>
                           <bin_function_table.tsv> <funcgen_bins.tsv> <profile out> <bins out> <reads out>
"""
import csv
import json
import os
import re
import statistics
import sys

SETTINGS, TAXA, KTAX, S1, BFT, FUNCGEN, OUT_PROFILE, OUT_BINS, OUT_READS = sys.argv[1:10]
cfg = json.loads(SETTINGS)
RUN_DIR = cfg["run_dir"].rstrip("/")
MIN_SHARE = float(cfg["min_read_share"])
CONF = cfg["confidence"]
EXPECTED_BINS = int(cfg["expected_bacterial_bins"])
BACTERIA_TAXID = "2"
SUFFIX = re.compile(r"_[A-Z]+$")


def read_tsv(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def norm(name):
    """GTDB name without its alphabet suffixes: `Campylobacter_D jejuni` -> `Campylobacter jejuni`."""
    return " ".join(SUFFIX.sub("", p) for p in name.replace("s__", "").replace("g__", "").split() if p)


def number(value):
    """GTDB-Tk writes `N/A` where it has no ANI; both that and an empty cell mean no value."""
    return None if value.strip() in ("", "N/A") else float(value)


def pct(x):
    return f"{100 * x:.4g}"


# ---------------------------------------------------------------- targets
targets = read_tsv(TAXA)
if {t["rank"] for t in targets} - {"genus", "species"}:
    sys.exit("rank must be genus or species")
if len({t["label"] for t in targets}) != len(targets):
    sys.exit("duplicate label in the taxa table")

RANK_CODE = {"genus": "G", "species": "S"}
ktax = {}
for line in open(KTAX):
    f = [c.strip() for c in line.rstrip("\n").split("\t|\t")]
    if len(f) >= 5 and f[2] in ("G", "S"):
        ktax.setdefault((f[2], f[4]), f[0])

for t in targets:
    t["ncbi_taxid"] = ktax.get((RANK_CODE[t["rank"]], t["ncbi_name"]), "")
    t["names"] = {norm(t["ncbi_name"])} | {norm(a) for a in t["gtdb_aliases"].split(";") if a.strip()}

# ---------------------------------------------------------------- bins
bacterial = {r["bin_id"] for r in read_tsv(BFT)}
if len(bacterial) != EXPECTED_BINS:
    sys.exit(f"{len(bacterial)} bacterial bins in {BFT}, expected {EXPECTED_BINS}")
bins = [r for r in read_tsv(FUNCGEN) if r["bin_id"] in bacterial]
if len(bins) != EXPECTED_BINS:
    sys.exit(f"{len(bins)} of the bacterial bins found in {FUNCGEN}")

s1 = {r["run_accession"]: r for r in read_tsv(S1)}
ANIMALS = [r for r in s1.values() if r["group"] == "sample"]
CONTROLS = [r for r in s1.values() if r["group"] != "sample"]
if not ANIMALS or not CONTROLS:
    sys.exit("S1 has no animals or no controls")

bin_rows, bins_of = [], {t["label"]: [] for t in targets}
for b in bins:
    genus, species = norm(b["gtdb_genus"]), norm(b["gtdb_species"])
    for t in targets:
        # A genus target matches on the genus, a species target on the species; a species name in `gtdb_aliases`
        # also matches whatever the target's rank is (Shigella -> Escherichia flexneri).
        hit = (t["rank"] == "genus" and genus in t["names"]) or (species and species in t["names"])
        if not hit:
            continue
        bins_of[t["label"]].append(b)
        bin_rows.append({
            "label": t["label"], "rank": t["rank"], "bin_id": b["bin_id"], "sample_id": b["sample_id"],
            "run_accession": b["run_accession"], "host": b["host"], "quality": b["quality"],
            "checkm2_completeness": b["checkm2_completeness"], "checkm2_contamination": b["checkm2_contamination"],
            "size_bp": b["size_bp"], "contigs": b["contigs"], "gtdb_genus": b["gtdb_genus"],
            "gtdb_species": b["gtdb_species"], "gtdb_closest_reference": b["gtdb_closest_reference"],
            "gtdb_closest_ani": b["gtdb_closest_ani"], "gtdb_closest_af": b["gtdb_closest_af"],
            "gtdb_classification_method": b["gtdb_classification_method"],
            "kraken2_majority_genus": b["kraken2_majority_genus"],
        })

# ---------------------------------------------------------------- reads
def lineages(path):
    """Kraken2 report -> {taxid: lineage taxids, root first}."""
    lin, stack = {}, []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        taxid, name = f[4], f[5]
        if f[3] == "U":
            continue
        depth = (len(name) - len(name.lstrip(" "))) // 2
        stack = stack[:depth] + [taxid]
        lin[taxid] = list(stack)
    return lin


def bracken(path):
    return {r["taxonomy_id"]: float(r["new_est_reads"]) for r in csv.DictReader(open(path, newline=""), delimiter="\t")}


shares, read_rows = {}, []
for run, meta in sorted(s1.items(), key=lambda kv: kv[1]["sample_id"]):
    lin = lineages(f"{RUN_DIR}/{run}/kraken2_{CONF}.report")
    for rank, code in RANK_CODE.items():
        est = bracken(f"{RUN_DIR}/{run}/bracken_{CONF}_{code}.tsv")
        total = sum(v for t, v in est.items() if BACTERIA_TAXID in lin.get(t, []))
        if total <= 0:
            sys.exit(f"{run}: no bacterial {rank} reads")
        for t in targets:
            if t["rank"] != rank or not t["ncbi_taxid"]:
                continue
            reads = est.get(t["ncbi_taxid"], 0.0)
            shares[(t["label"], run)] = reads / total
            if reads > 0:
                read_rows.append({
                    "label": t["label"], "rank": rank, "ncbi_taxid": t["ncbi_taxid"], "sample_id": meta["sample_id"],
                    "run_accession": run, "host": meta["host"], "group": meta["group"],
                    "bracken_reads": f"{reads:.6g}", "bacterial_reads_at_rank": f"{total:.6g}",
                    "share_of_bacterial_reads_pct": pct(reads / total),
                    "at_or_above_threshold": "1" if reads / total >= MIN_SHARE else "0",
                })

# ---------------------------------------------------------------- profile table
profile = []
for t in targets:
    bs = bins_of[t["label"]]
    comp = sorted(float(b["checkm2_completeness"]) for b in bs)
    ani = [(number(b["gtdb_closest_ani"]), b) for b in bs if number(b["gtdb_closest_ani"]) is not None]
    best = max(ani, key=lambda x: x[0])[1] if ani else None
    animal_share = [(shares[(t["label"], r["run_accession"])], r) for r in ANIMALS
                    if (t["label"], r["run_accession"]) in shares]
    above = sorted((s for s, _ in animal_share if s >= MIN_SHARE), reverse=True)
    top = max(animal_share, default=None, key=lambda x: x[0])
    blank = max((shares[(t["label"], r["run_accession"])] for r in CONTROLS
                 if (t["label"], r["run_accession"]) in shares), default=None)
    profile.append({
        "label": t["label"], "rank": t["rank"], "ncbi_name": t["ncbi_name"],
        "ncbi_taxid": t["ncbi_taxid"] or "not_in_kraken2_taxonomy",
        "bins": len(bs),
        "animals_with_bin": len({b["run_accession"] for b in bs}),
        "hosts_with_bin": "; ".join(sorted({b["host"] for b in bs})),
        "animals_with_bin_list": "; ".join(sorted({b["sample_id"] for b in bs})),
        "bin_completeness_median": f"{statistics.median(comp):.2f}" if comp else "",
        "bin_completeness_min": f"{comp[0]:.2f}" if comp else "",
        "bin_completeness_max": f"{comp[-1]:.2f}" if comp else "",
        "bins_high_quality": sum(1 for b in bs if b["quality"] == "high"),
        "best_ani": f"{max(a for a, _ in ani):.2f}" if ani else "",
        "best_ani_bin": best["bin_id"] if best else "",
        "best_ani_gtdb_species": best["gtdb_species"] if best else "",
        "best_ani_reference": best["gtdb_closest_reference"] if best else "",
        "gtdb_names_matched": "; ".join(sorted({f"{b['gtdb_genus']} | {b['gtdb_species'] or '(no species)'}" for b in bs})),
        "animals_profiled": len(animal_share),
        "animals_with_reads": sum(1 for s, _ in animal_share if s > 0),
        "animals_ge_threshold": len(above),
        "animals_ge_threshold_list": "; ".join(r["sample_id"] for s, r in
                                               sorted(animal_share, key=lambda x: -x[0]) if s >= MIN_SHARE),
        "hosts_ge_threshold": "; ".join(sorted({r["host"] for s, r in animal_share if s >= MIN_SHARE})),
        "share_median_pct": pct(statistics.median(above)) if above else "",
        "share_max_pct": pct(above[0]) if above else "",
        "share_max_animal": top[1]["sample_id"] if top and top[0] >= MIN_SHARE else "",
        "max_share_any_animal_pct": pct(top[0]) if top else "",
        "max_share_in_blank_pct": pct(blank) if blank is not None else "",
        "note": t["note"],
    })

write_tsv(OUT_PROFILE, list(profile[0]), profile)
write_tsv(OUT_BINS, list(bin_rows[0]) if bin_rows else ["label", "bin_id"], bin_rows)
write_tsv(OUT_READS, list(read_rows[0]) if read_rows else ["label", "run_accession"], read_rows)

n_bins = sum(p["bins"] for p in profile)
print(f"{len(targets)} targets, {n_bins} matched bins of {len(bins)} bacterial analysis bins, "
      f"{len(ANIMALS)} animals and {len(CONTROLS)} controls profiled at confidence {CONF}, "
      f"threshold {100 * MIN_SHARE:g}% of bacterial reads", file=sys.stderr)
