"""Plant marker screens of the CSC route (second paper): the two plant marker panels of the first manuscript's public
bats, per sample (rules in scripts/csc/rules/plant_screens.smk).

usage:
  plant_screens.py genes   SETTINGS SAMPLE long|short OUT_FAA THREADS
  plant_screens.py query   SETTINGS SAMPLE WORK_DIR OUT_GENES OUT_DENOM OUT_PPM_FAA OUT_PAM_FAA
  plant_screens.py tables  SETTINGS SAMPLE OUT_DIR
  plant_screens.py combine BATCH [SAMPLES_DIR PLANT_DIR OUT_DIR]       (login node, standard library only)

What the first manuscript used for its 23 public bats (workflow/rules/public_bat_plant_markers_23.smk, commit
eb1d38c, on top of plant_pathogen_markers_public.smk and plant_association_markers.smk) is reused here, not
restated:
  genes    workflow/scripts/public_bat_plant_markers_23.py `genes` -> plant_association_markers.py `public_genes`:
           pyrodigal meta mode on the sample's contigs of one length class (long >= 1,500 bp, short 500-1,499 bp)
           whose Kraken2 domain is bacteria or unclassified (Kraken2 report tree, contig_domain_common.report_lineage).
  query    public_bat_plant_markers_23.py `query`: the gene table, the set B denominators (bp per length class and
           domain) and the FASTAs to search. With one sample that is both new and unseen by either earlier run,
           both FASTAs are all of its proteins, both length classes, exactly as for DL2205 and SZ2201 there.
  tables   the marker call of public_bat_plant_markers_23.py `tables` (ppm_panel, pam_panel, best_markers with
           the decoy rule of commit a429c2e, better; the tiers of csc_contig_screens.plant_tiers: primary, sens60 and
           sens40 of `plant_association_markers.tiers` on both length classes, length_class `all`), the
           same per-contig, per-sample, per-bin and per-tier rows, for one sample. Left out: the plant-eating vs
           insect-eating comparison and the prior-run change table (they compare cohorts, not one sample) and the
           GTDB names of S11b (filled by `combine` from the CSC GTDB-Tk set run).
  combine  every sample of a batch (or ALL) into results/public_bats_csc/tables/<batch>/plant_screens/, with the
           GTDB-Tk name of each bin when results/public_bats_csc/samples/<s>/gtdbtk/gtdbtk.summary.tsv exists.
"""
import collections
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import sys

SEP = "__"
csv.field_size_limit(10 ** 7)
RANK_NAMES = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus", "s": "species"}


def die(msg):
    sys.exit(f"plant_screens: {msg}")


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def p23(cfg):
    """The first manuscript's public_bat_plant_markers_23.py, unchanged."""
    if cfg["script_dir"] not in sys.path:
        sys.path.insert(0, cfg["script_dir"])
    return load_module(f"{cfg['script_dir']}/public_bat_plant_markers_23.py", "public_bat_plant_markers_23")


def one_sample(cfg, sample):
    """The settings public_bat_plant_markers_23.py expects, for one sample that no earlier run has seen."""
    c = dict(cfg)
    c.update({"samples": [sample], "new_gene_samples": [sample], "ppm_samples": [],
              "own_genes_dir": cfg["genes_dir"].replace("{run}", sample)})
    return c


def fasta(path):
    out, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


def check_panels(cfg):
    """Both pinned panel FASTAs against the sha256 of every protein in the first manuscript's config and panel table."""
    ppm = fasta(cfg["ppm_faa"])
    want = [(f"{r['marker']}|{r['accession']}", r["sha256"]) for r in cfg["ppm_references"]]
    if list(ppm) != [k for k, _ in want]:
        die(f"{cfg['ppm_faa']}: proteins or their order differ from plant_pathogen_markers.references")
    bad = [k for k, h in want if hashlib.sha256(ppm[k].encode()).hexdigest() != h]
    pam = fasta(cfg["pam_faa"])
    p = p23(cfg)
    rows = list(p.rd(cfg["pam_panel_tsv"]))
    bad += [f"{r['marker']}|{r['accession']}" for r in rows
            if hashlib.sha256(pam.get(f"{r['marker']}|{r['accession']}", "").encode()).hexdigest() != r["sha256"]]
    if len(pam) != len(rows):
        die(f"{cfg['pam_faa']}: {len(pam)} proteins, {len(rows)} rows in {cfg['pam_panel_tsv']}")
    if bad:
        die(f"sha256 differs from the pinned panel for {len(bad)} proteins, e.g. {bad[0]}")
    return len(ppm), len(pam)


# ------------------------------------------------------------------ per sample


def genes(cfg, sample, which, out_faa, threads):
    p23(cfg).genes(one_sample(cfg, sample), sample, which, out_faa, threads)


def query(cfg, sample, work_dir, out_genes, out_denom, out_ppm, out_pam):
    p23(cfg).query(one_sample(cfg, sample), work_dir, out_genes, out_denom, out_ppm, out_pam)


def sheet_row(cfg, sample):
    for r in csv.DictReader(open(cfg["sample_sheet"]), delimiter="\t"):
        if r["sample"] == sample:
            return r
    die(f"{sample} not in {cfg['sample_sheet']}")


# The sheet's `diet` column (fruit, nectar, insect, blood, meat, fish) against the first manuscript's labels of
# plant_diets / insect_diets. `diet_recorded` is free text in batches B, N, F-J (e.g. Nathusius' bats: "insectivory
# (species; not recorded per animal)") and fell into `other` when it was compared instead (fixed 2026-12-04).
SHEET_DIET = {"frugivory": "fruit", "nectarivory": "nectar", "insectivory": "insect"}


def diet_group(cfg, r):
    d = r.get("diet", "")
    plant = {SHEET_DIET.get(x, x) for x in cfg["plant_diets"]}
    insect = {SHEET_DIET.get(x, x) for x in cfg["insect_diets"]}
    return "plant_eating" if d in plant else "insect_eating" if d in insect else "other"


def quality(cfg, comp, cont):
    for q in ("high", "medium"):
        t = cfg["quality"][q]
        if comp >= float(t["completeness"]) and cont <= float(t["contamination"]):
            return q
    return "low"


def sample_bins(cfg, sample):
    """contig -> refined bin, and bin -> CheckM2 row with quality class, for one sample."""
    base = f"{cfg['public_dir']}/{sample}/bins"
    contig_bin, bins = {}, {}
    rb = f"{base}/refined_bins"
    for fa in sorted(os.listdir(rb)) if os.path.isdir(rb) else []:
        if not fa.endswith(".fa"):
            continue
        with open(f"{rb}/{fa}") as fh:
            for line in fh:
                if line.startswith(">"):
                    contig_bin[line[1:].split()[0]] = fa[:-3]
    for r in csv.DictReader(open(f"{base}/refined_bins.checkm2.tsv"), delimiter="\t"):
        comp, cont = float(r["Completeness"]), float(r["Contamination"])
        q = quality(cfg, comp, cont)
        bins[r["Name"]] = {"quality": q, "completeness": r["Completeness"], "contamination": r["Contamination"],
                           "in_analysis_set": "yes" if q in cfg["analysis_qualities"] else "no"}
    missing = set(contig_bin.values()) - set(bins)
    if missing:
        die(f"{sample}: refined bins without a CheckM2 row: {sorted(missing)[:3]}")
    return contig_bin, bins


CONTIG_COLS = ["panel", "tier", "sample", "cohort", "host_species", "diet", "diet_group", "study",
               "low_set_b_yield", "contig", "contig_bp", "domain", "kraken2_genus", "length_class",
               "partial_gene", "bin", "gtdb_name", "gtdb_genus", "bin_quality", "bin_completeness",
               "gene", "marker", "family_id", "specific", "excluded_marker", "reference_accession",
               "identity", "query_cover", "subject_cover", "evalue", "bitscore"]
SAMPLE_COLS = ["panel", "tier", "marker_set", "sample", "cohort", "host_species", "diet", "diet_group", "study",
               "set_b_mb", "low_set_b_yield", "genes", "markers", "panel_markers", "genes_per_mb", "markers_per_mb"]
BIN_COLS = ["panel", "tier", "sample", "bin", "gtdb_name", "gtdb_genus", "gtdb_lowest_rank", "quality",
            "completeness", "contamination", "in_analysis_set", "marker", "family_id", "specific", "genes",
            "best_contig", "reference_accession", "identity", "query_cover", "subject_cover", "evalue", "bitscore"]
TIER_COLS = ["sample", "panel", "tier", "min_identity", "min_query_cover", "min_subject_cover", "length_class",
             "partial_gene", "marker_genes", "genes_bacteria", "genes_unclassified", "genes_in_bin",
             "genes_dropped_to_decoy", "hits_rejected", "markers_found", "panel_markers"]


def tables(cfg, sample, out_dir):
    """public_bat_plant_markers_23.tables, the per-contig, per-sample, per-bin and per-tier part, for one sample."""
    p = p23(cfg)
    n_ppm, n_pam = check_panels(cfg)
    os.makedirs(out_dir, exist_ok=True)
    bacteria = cfg["bacteria_domain"]
    tiers = cfg["tiers"]
    wd = cfg["work_dir"].replace("{run}", sample)
    panels = {
        "plant_pathogen": dict(zip(("rank", "fam", "decoys", "families"), p.ppm_panel(cfg)),
                               hits=[f"{out_dir}/hits_pathogen.tsv.gz"]),
        "plant_association": dict(zip(("rank", "fam", "decoys", "families"), p.pam_panel(cfg)),
                                  hits=[f"{out_dir}/hits_association.tsv.gz"]),
    }
    gene = {r["query"]: r for r in p.rd(f"{wd}/genes.tsv.gz")}
    denom = collections.defaultdict(float)
    for r in p.rd(f"{wd}/denom.tsv"):
        denom[r["length_class"]] += int(r["contig_bp"])
    sr = sheet_row(cfg, sample)
    host, diet, study, dgroup = sr["species"], sr.get("diet_recorded", ""), sr["study"], diet_group(cfg, sr)
    # Anbu 2026-12-04: the flag (the first manuscript's 20 Mb) is counted on all set B contigs >= 500 bp, as the
    # per-Mb rates are; the first manuscript counted only the >= 1,500 bp contigs.
    low = "yes" if sum(denom.values()) / 1e6 < float(cfg["low_yield_mb"]) else "no"
    contig_bin, bins = sample_bins(cfg, sample)
    excluded = set(cfg["excluded_markers"])

    contig_files, sample_rows, bin_rows, tier_rows = {}, [], [], []
    for panel_id, P in sorted(panels.items()):
        rank, fam, decoys, families = P["rank"], P["fam"], P["decoys"], P["families"]
        markers = [m for m in rank if m not in decoys]
        missing_excluded = excluded & set(rank)
        for tier in tiers:
            tid, lc = tier["tier_id"], tier["length_class"]
            kept, dropped, rejected = p.best_markers(
                P["hits"], rank, decoys, float(cfg["max_evalue"]), float(tier["min_identity"]),
                float(tier["min_query_cover"]), float(tier["min_subject_cover"]), wanted={sample})
            rows, bin_best, bin_genes = [], {}, collections.Counter()
            unit_genes, unit_markers = collections.Counter(), set()
            # length_class `all` (CSC, csc_contig_screens.plant_tiers): both classes, i.e. every set B contig >= 500 bp
            n_decoy = sum(1 for qs in dropped.values() for q in qs
                          if q in gene and lc in ("all", gene[q]["length_class"]))
            for q, call in kept.items():
                g = gene.get(q)
                if g is None:
                    die(f"query {q} is not in the gene table of {sample}")
                if lc not in ("all", g["length_class"]):
                    continue
                marker, accession, pident, qcov, scov, evalue, bits = call
                contig = g["contig"]
                bname = contig_bin.get(contig, "")
                b = bins.get(bname) if bname else None
                rows.append([
                    panel_id, tid, sample, "public_bats_csc", host, diet, dgroup, study, low,
                    contig, g["contig_bp"], g["domain"], g["kraken2_genus"] or "NA", g["length_class"],
                    "yes" if tier["partial_gene"] or g["length_class"] == "short" else "no",
                    bname or "NA", "NA", "NA", b["quality"] if b else "NA", b["completeness"] if b else "NA",
                    g["gene"], marker, fam[marker], "yes" if families[fam[marker]][1] else "no",
                    "yes" if marker in excluded else "no",
                    accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}", f"{bits:.1f}"])
                unit_genes[marker] += 1
                unit_markers.add(marker)
                if bname:
                    key = (bname, marker)
                    bin_genes[key] += 1
                    if p.better(call, bin_best.get(key)):
                        bin_best[key] = call + (contig,)
            contig_files[f"markers_by_contig_{panel_id}_{tid}.tsv.gz"] = rows

            mb = (sum(denom.values()) if lc == "all" else denom.get(lc, 0.0)) / 1e6
            for which, keep in (("all", None), ("no_hrpR_hrpS_ams", excluded)):
                gset = sum(n for m, n in unit_genes.items() if keep is None or m not in keep)
                mset = {m for m in unit_markers if keep is None or m not in keep}
                sample_rows.append([
                    panel_id, tid, which, sample, "public_bats_csc", host, diet, dgroup, study, p.num(mb), low,
                    gset, len(mset), len(markers) - (len(missing_excluded) if keep else 0),
                    p.num(gset / mb) if mb else "NA", p.num(len(mset) / mb) if mb else "NA"])

            for (bname, mk), call in sorted(bin_best.items()):
                b = bins[bname]
                bin_rows.append([panel_id, tid, sample, bname, "NA", "NA", "NA", b["quality"], b["completeness"],
                                 b["contamination"], b["in_analysis_set"], mk, fam[mk],
                                 "yes" if families[fam[mk]][1] else "no", bin_genes[(bname, mk)],
                                 call[7], call[1], f"{call[2]:.1f}", f"{call[3]:.1f}", f"{call[4]:.1f}",
                                 f"{call[5]:.3g}", f"{call[6]:.1f}"])

            tier_rows.append([sample, panel_id, tid, tier["min_identity"], tier["min_query_cover"],
                              tier["min_subject_cover"], lc, "yes" if tier["partial_gene"] else "no",
                              len(rows), sum(1 for r in rows if r[11] == bacteria),
                              sum(1 for r in rows if r[11] != bacteria), sum(1 for r in rows if r[15] != "NA"),
                              n_decoy, rejected, len({r[21] for r in rows}), len(markers)])

    for name, rr in sorted(contig_files.items()):
        p.wr(f"{out_dir}/{name}", CONTIG_COLS, rr)
    p.wr(f"{out_dir}/markers_by_sample.tsv", SAMPLE_COLS, sample_rows)
    p.wr(f"{out_dir}/markers_by_bin.tsv", BIN_COLS, bin_rows)
    p.wr(f"{out_dir}/tier_summary.tsv", TIER_COLS, tier_rows)
    p.wr(f"{out_dir}/protein_sources.tsv", ["sample", "length_class", "source", "path", "proteins"],
         [[r["sample"], r["length_class"], r["source"], r["path"], r["proteins"]]
          for r in p.rd(f"{wd}/protein_sources.tsv")])
    with open(f"{out_dir}/panels.txt", "w") as fh:
        fh.write(f"plant_pathogen\t{cfg['ppm_faa']}\t{n_ppm} proteins, sha256 per protein = "
                 f"config plant_pathogen_markers.references\n"
                 f"plant_association\t{cfg['pam_faa']}\t{n_pam} proteins, sha256 per protein = {cfg['pam_panel_tsv']}\n")
    print("; ".join(f"{r[1]}/{r[2]}: {r[8]} marker genes, {r[11]} in a bin, {r[14]} markers" for r in tier_rows),
          file=sys.stderr)


# ------------------------------------------------------------------ combine (login node)


def gtdb_lowest(classification):
    """supplement_s11.gtdb_lowest of the first manuscript (S11b gtdb_lowest_rank / gtdb_name)."""
    parts = [x for x in classification.split(";") if len(x) > 3 and x[1:3] == "__"]
    if not parts or classification.startswith("Unclassified"):
        return "unclassified", classification or "unclassified"
    return RANK_NAMES[parts[-1][0]], parts[-1]


def read(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, cols, rows):
    op = gzip.open(path, "wt", newline="") if path.endswith(".gz") else open(path, "w", newline="")
    with op as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def combine(batch, sdir, pdir, out):
    sheet = [r for r in csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t") if batch in ("ALL", r["batch"])
             and r.get("left_out", "no") != "yes"]  # left-out samples: config/csc/left_out_runs.tsv
    if not sheet:
        die(f"no samples of batch {batch} in config/csc/samples.tsv")
    os.makedirs(out, exist_ok=True)
    names = ["markers_by_sample.tsv", "markers_by_bin.tsv", "tier_summary.tsv"]
    contig_names = sorted({f for r in sheet if os.path.isdir(f"{pdir}/runs/{r['sample']}")
                           for f in os.listdir(f"{pdir}/runs/{r['sample']}") if f.startswith("markers_by_contig_")})
    acc = {n: [] for n in names + contig_names}
    missing, no_gtdb = [], []
    for r in sheet:
        s = r["sample"]
        d = f"{pdir}/runs/{s}"
        if not os.path.exists(f"{d}/.sample_done"):
            missing.append(s)
            continue
        gp = f"{sdir}/{s}/gtdbtk/gtdbtk.summary.tsv"
        gt = {g["user_genome"]: g["classification"] for g in read(gp)} if os.path.exists(gp) else None
        if gt is None:
            no_gtdb.append(s)
        for n in acc:
            if not os.path.exists(f"{d}/{n}"):
                continue
            for row in read(f"{d}/{n}"):
                if gt is not None and row.get("bin", "NA") != "NA" and "gtdb_name" in row:
                    cl = gt.get(f"{s}__{row['bin']}", "")
                    rank, name = gtdb_lowest(cl) if cl else ("NA", "NA")
                    row["gtdb_name"] = name
                    row["gtdb_genus"] = next((x[3:] for x in cl.split(";") if x.startswith("g__") and len(x) > 3),
                                             "") or "NA"
                    if "gtdb_lowest_rank" in row:
                        row["gtdb_lowest_rank"] = rank
                row = {"batch": r["batch"], **row}
                acc[n].append(row)
    for n, rows in acc.items():
        if rows:
            write(f"{out}/{n}", list(rows[0]), rows)
    with open(f"{out}/missing.txt", "w") as fh:
        fh.write("".join(f"{s}\tno plant screens\n" for s in missing)
                 + "".join(f"{s}\tno GTDB-Tk summary (gtdb columns NA)\n" for s in no_gtdb))
    print(f"plant screens {batch}: {len(sheet) - len(missing)} of {len(sheet)} samples, "
          f"{len(no_gtdb)} without GTDB-Tk -> {out}", file=sys.stderr)


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "combine":
        R = "results/public_bats_csc"
        combine(args[0], *(args[1:4] if len(args) >= 4 else (f"{R}/samples", f"{R}/plant_screens",
                                                              f"{R}/tables/{args[0]}/plant_screens")))
        sys.exit(0)
    a0 = args[0]
    cfg = json.loads(open(a0[1:]).read()) if a0.startswith("@") else json.loads(a0)
    if mode == "genes":
        genes(cfg, args[1], args[2], args[3], int(args[4]))
    elif mode == "query":
        query(cfg, *args[1:])
    elif mode == "tables":
        tables(cfg, args[1], args[2])
    else:
        die(f"unknown mode {mode}")
