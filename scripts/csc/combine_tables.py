"""Combine the per-sample results of one batch of the CSC route (or of the whole set: batch ALL) into two tables (reads only; no other file changes).

  results/public_bats_csc/tables/<batch>/samples.tsv  sample sheet columns + every column of samples/<s>/summary.tsv
                                                      + below_floor_cleaned / below_floor_hostfree (3.5 Gbp; flags only)
  results/public_bats_csc/tables/<batch>/bins.tsv     one row per refined bin: CheckM2 completeness/contamination,
                                                      quality class (config binning.quality), GTDB-Tk classification
Study, batch, species, diet, wild/captive and both floor flags are on every row. Samples not finished are listed in
missing.txt. usage: python3 -I scripts/csc/combine_tables.py <batch> [<samples dir> <output dir>]
(the two optional folders are for testing on another run's layout; defaults below)
Standard library only; runs on the login node Python 3.9 (tested with 3.8).
"""
import csv, os, sys

BATCH = sys.argv[1]
R = "results/public_bats_csc"
SDIR = sys.argv[2] if len(sys.argv) > 2 else f"{R}/samples"
META = ["study", "batch", "species", "ncbi_species", "diet", "wild_captive", "country", "below_floor"]
# Kraken2 (PlusPF) holds no bat genome; its contig label for taxa under Chordata (eukaryota_taxid 7711 in csc.yaml) is
# called `host (eukaryote)` everywhere.
REN = {"eukaryotic_contigs": "host_eukaryote_contigs", "eukaryotic_bp": "host_eukaryote_bp",
       "eukaryotic_contigs_pct": "host_eukaryote_contigs_pct", "eukaryotic_bp_pct": "host_eukaryote_bp_pct"}
HIGH, MEDIUM = (70, 10), (50, 10)          # config/config.yaml binning.quality
# ALL = the whole set in one table pair (one row per sample, one row per bin; the batch column on every row).
sheet = [r for r in csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t") if BATCH in ("ALL", r["batch"])
         and r.get("left_out", "no") != "yes"]  # left-out samples: config/csc/left_out_runs.tsv
if not sheet:
    sys.exit(f"no samples of batch {BATCH} in config/csc/samples.tsv")
out = sys.argv[3] if len(sys.argv) > 3 else f"{R}/tables/{BATCH}"
os.makedirs(out, exist_ok=True)


def read_tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


samples, bins, missing = [], [], []
for m in sheet:
    s = m["sample"]
    summ = f"{SDIR}/{s}/summary.tsv"
    if not os.path.exists(summ):
        missing.append(s)
        continue
    row = {"sample": s, **{k: m[k] for k in META}}
    row.update({REN.get(k, k): v for k, v in read_tsv(summ)[0].items() if k not in row})
    kept = float(row.get("bases_kept") or 0)
    row["below_floor_cleaned"] = "yes" if kept < 3.5e9 else "no"
    hf = row.get("bases_hostfree") or ""
    row["below_floor_hostfree"] = ("yes" if float(hf) < 3.5e9 else "no") if hf else "no host removal"
    samples.append(row)
    gt = {}
    gpath = f"{SDIR}/{s}/gtdbtk/gtdbtk.summary.tsv"
    if os.path.exists(gpath):
        gt = {g["user_genome"].split("__", 1)[-1]: g for g in read_tsv(gpath)}
    for c in read_tsv(f"{SDIR}/{s}/bins/refined_bins.checkm2.tsv"):
        comp, cont = float(c["Completeness"]), float(c["Contamination"])
        q = ("high" if comp >= HIGH[0] and cont <= HIGH[1] else
             "medium" if comp >= MEDIUM[0] and cont <= MEDIUM[1] else "low")
        g = gt.get(c["Name"], {})
        bins.append({"sample": s, **{k: m[k] for k in META}, "below_floor_cleaned": row["below_floor_cleaned"],
                     "below_floor_hostfree": row["below_floor_hostfree"], "bin": c["Name"],
                     "completeness": comp, "contamination": cont, "quality": q,
                     "genome_size": c.get("Genome_Size", ""),
                     "gtdb_classification": g.get("classification", "not run" if not gt else "not classified"),
                     "gtdb_closest_genome_ani": g.get("closest_genome_ani", "")})


def write(name, rows):
    if not rows:
        return
    cols = list(rows[0])
    for r in rows:
        cols += [k for k in r if k not in cols]
    with open(f"{out}/{name}", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


write("samples.tsv", samples)
write("bins.tsv", bins)
with open(f"{out}/missing.txt", "w") as h:
    h.write("".join(f"{s}\n" for s in missing))
print(f"{BATCH}: {len(samples)} samples, {len(bins)} bins, {len(missing)} not finished -> {out}")
