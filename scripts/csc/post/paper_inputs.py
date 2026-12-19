"""Inputs of the second paper's tables in the first manuscript's supplement layouts, from the CSC set's results.

The first manuscript's table scripts read its supplementary tables (S1 samples, S3b contig domains, S3c bin GTDB,
S11 public bat samples) and those were built from first-manuscript-only sources (BioSample sheet, hunted status, batch
QC tables). Here the same columns are filled from the CSC results; every column says where it comes from in the
`<table>.columns.tsv` written beside it. Nothing is recomputed except sums and shares of existing counts.

  s1   <post dir> <context.json> <tables samples.tsv> <cells dir> <out S1.tsv>
       run_accession, sample_id, group (sample), host (host-group label), country, sample_type, raw_read_pairs,
       raw_bases_gbp, host_share, human_share, host_free_pairs, cell_equivalents, kraken2_bacterial_share (patch 5's
       read profile when present, else NA), assembly_size_mb, n50_bp (Stage 3c contigs >= 500 bp), contigs_ge_1500bp,
       bins_high_quality, bins_medium_quality, bins_low_quality, bins_analysis_set, binned
  s3b  <post dir> <context.json> <stage3c runs dir> <out S3b.tsv>
       run / host_group / all rows x domain (contig_domain_common.contig_domains, the first manuscript's labels) x length
       class 500-999, 1000-1499, 1500-4999, 5000-9999, >=10000 and all (the first manuscript's S3b classes)
  s3c  <gtdbtk summary.tsv> <out S3c.tsv>      bin_id, gtdb_classification, red_value, closest reference and ANI
  s11  <post dir> <context.json> <sheet tsv> <csc.yaml samples json> <out dir>
       the views supplement_s11.py reads: selection.tsv (sample_alias, project, run_accession, host_species, diet,
       wild_captive, country from the CSC sheet; biosample and instrument empty: not in the sheet) and bioprojects.tsv
       (project; study title, submitter, release date and publication empty: the CSC sheet has the study accession only)
"""
import csv
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "workflow", "scripts"))
csv.field_size_limit(10**9)


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(path, cols, rows, dictionary=None):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    if dictionary:
        with open(path[:-4] + ".columns.tsv", "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["column", "description", "source"])
            for c in cols:
                w.writerow([c, *dictionary.get(c, ("", ""))])


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def s1(post, ctx_path, samples_tsv, cells_dir, out):
    ctx = json.load(open(ctx_path))
    sheet = {r["run_accession"]: r for r in rd(f"{post}/sheet.tsv")}
    summ = {r["sample"]: r for r in rd(samples_tsv)}
    asm = {r["run_accession"]: r for r in rd(f"{post}/stage3c_assembly/assembly_stats.tsv")}
    bins = {r["run_accession"]: r for r in rd(f"{post}/stage3m_binning/all/summary.tsv")}
    prof = f"{post}/stage3d_reads_profile/summary.tsv"
    bact = {r["run_accession"]: r.get("bacterial_share", "") for r in rd(prof)} if os.path.exists(prof) else {}
    rows = []
    for run in ctx["samples"]:
        m, s, a, b = sheet[run], summ.get(run, {}), asm.get(run, {}), bins.get(run)
        reads_in, hostfree = num(s.get("reads_in")), num(s.get("reads_hostfree"))
        human = sum(num(s.get(c)) or 0 for c in ("human_nuclear", "human_mito"))
        cells = rd(f"{cells_dir}/{run}/cells.tsv")[0]["cells"] if os.path.exists(f"{cells_dir}/{run}/cells.tsv") else ""
        hq, mq, lq = (int(b[c]) if b else 0 for c in ("high_quality_bins", "medium_quality_bins", "low_quality_bins"))
        rows.append({
            "run_accession": run, "sample_id": m["sample_id"], "group": "control" if m["group"] == "control" else "sample",
            "host": ctx["labels"].get(m["host"], m["host"]), "host_group": m["host"], "species": m["species"],
            "country": s.get("country", ""), "sample_type": "not recorded",
            "raw_read_pairs": s.get("read_pairs_raw", ""),
            "raw_bases_gbp": round(num(s.get("bases_raw")) / 1e9, 3) if num(s.get("bases_raw")) else "",
            "host_share": round(1 - hostfree / reads_in, 5) if reads_in and hostfree is not None else "",
            "human_share": round(human / reads_in, 5) if reads_in else "",
            "host_free_pairs": int(hostfree // 2) if hostfree is not None else "",
            "cell_equivalents": cells, "kraken2_bacterial_share": bact.get(run, "NA") or "NA",
            "assembly_size_mb": round(num(a["assembly_bp"]) / 1e6, 3) if num(a.get("assembly_bp")) else "",
            "n50_bp": a.get("N50", ""), "contigs_ge_1500bp": s.get("contigs_ge_1500", ""),
            "bins_high_quality": hq, "bins_medium_quality": mq, "bins_low_quality": lq, "bins_analysis_set": hq + mq,
            "binned": "yes" if b else "no"})
    D = {"run_accession": ("Sample (run accession; the CSC sample name).", "config/csc/samples.tsv"),
         "sample_id": ("Sample name.", "config/csc/samples.tsv"),
         "group": ("sample (no extraction blanks in the CSC set).", "config/csc/samples.tsv"),
         "host": ("Host-group label (diet group).", "config/csc/samples.tsv diet"),
         "host_group": ("Host group key (diet).", "config/csc/samples.tsv diet"),
         "species": ("Bat species as recorded.", "config/csc/samples.tsv species"),
         "country": ("Country.", "tables/<set>/samples.tsv country"),
         "sample_type": ("Not in the CSC sheet.", "-"),
         "raw_read_pairs": ("Read pairs downloaded.", "sample job summary read_pairs_raw"),
         "raw_bases_gbp": ("Bases downloaded, Gbp.", "sample job summary bases_raw / 1e9"),
         "host_share": ("Share of the reads entering host removal that align to the host reference (bat nuclear + "
                        "mitochondrial + human).", "sample job summary 1 - reads_hostfree / reads_in"),
         "human_share": ("Share of those reads that align to human (nuclear + mitochondrial).",
                         "sample job summary (human_nuclear + human_mito) / reads_in"),
         "host_free_pairs": ("Host-free read pairs.", "sample job summary reads_hostfree / 2"),
         "cell_equivalents": ("Bacterial cell equivalents (ARGs-OAP stage one, Stage 2 ko30 equivalent).",
                              "stage2_cells/<s>/cells.tsv"),
         "kraken2_bacterial_share": ("Share of host-free read pairs Kraken2 assigns to Bacteria (main confidence); NA "
                                     "until patch 5's read profile exists.", "post/<set>/stage3d_reads_profile/summary.tsv"),
         "assembly_size_mb": ("Total length of the contigs >= 500 bp, Mb.", "post/<set>/stage3c_assembly/assembly_stats.tsv"),
         "n50_bp": ("N50 of the contigs >= 500 bp.", "post/<set>/stage3c_assembly/assembly_stats.tsv"),
         "contigs_ge_1500bp": ("Contigs of 1,500 bp or more (binning input).", "sample job summary contigs_ge_1500"),
         "bins_high_quality": ("Refined bins, CheckM2 high quality.", "post/<set>/stage3m_binning/all/summary.tsv"),
         "bins_medium_quality": ("Refined bins, medium quality.", "post/<set>/stage3m_binning/all/summary.tsv"),
         "bins_low_quality": ("Refined bins, low quality.", "post/<set>/stage3m_binning/all/summary.tsv"),
         "bins_analysis_set": ("High + medium quality bins.", "sum"),
         "binned": ("Sample in the set's function job (bins tabulated).", "post/<set>/stage3m_binning/all/summary.tsv")}
    write(out, list(rows[0]), rows, D)
    print(f"S1: {len(rows)} samples")


LENGTHS = [("500-999", 500, 999), ("1000-1499", 1000, 1499), ("1500-4999", 1500, 4999), ("5000-9999", 5000, 9999),
           (">=10000", 10000, 10**12)]
DOMAINS = ("bacteria", "unclassified", "eukaryota", "archaea", "viruses")


def s3b(post, ctx_path, asm, out):
    from contig_domain_common import contig_domains  # the first manuscript's labels (as contig_domain.py)
    ctx = json.load(open(ctx_path))
    sheet = {r["run_accession"]: r for r in rd(f"{post}/sheet.tsv")}
    per = {}
    for run in ctx["samples"]:
        c = {(d, L): [0, 0] for d in DOMAINS for L, _, _ in LENGTHS}
        for _contig, (dom, _g, _t, _tid, length) in contig_domains(asm, run).items():
            if length < 500:
                continue
            L = next(n for n, lo, hi in LENGTHS if lo <= length <= hi)
            c[(dom, L)][0] += 1
            c[(dom, L)][1] += length
        per[run] = c
    rows = []

    def emit(level, name, sid, host, runs, counts):
        tot_c = sum(v[0] for v in counts.values())
        tot_b = sum(v[1] for v in counts.values())
        for d in DOMAINS + ("all",):
            for L in [n for n, _, _ in LENGTHS] + ["all"]:
                ks = [(dd, LL) for dd in (DOMAINS if d == "all" else (d,))
                      for LL in ([n for n, _, _ in LENGTHS] if L == "all" else (L,))]
                nc, nb = sum(counts[k][0] for k in ks), sum(counts[k][1] for k in ks)
                rows.append({"level": level, "name": name, "sample_id": sid, "host_group": host, "runs": runs,
                             "domain": d, "length_class": L, "contigs": nc, "bases": nb,
                             "contigs_share": round(nc / tot_c, 6) if tot_c else "",
                             "bases_share": round(nb / tot_b, 6) if tot_b else "",
                             "dropped_by_bacteria_only_filter": "yes" if d in ("eukaryota", "archaea", "viruses")
                             else ("no" if d != "all" else "")})

    def add(cs):
        out = {k: [0, 0] for k in cs[0]}
        for c in cs:
            for k, v in c.items():
                out[k][0] += v[0]
                out[k][1] += v[1]
        return out
    for run in ctx["samples"]:
        label = ctx["labels"].get(sheet[run]["host"], sheet[run]["host"])
        emit("run", run, sheet[run]["sample_id"], label, 1, per[run])
    for g in ctx["groups"]:
        runs = [r for r in ctx["samples"] if sheet[r]["host"] == g]
        emit("host_group", ctx["labels"][g], "", ctx["labels"][g], len(runs), add([per[r] for r in runs]))
    emit("all", "all", "", "", len(ctx["samples"]), add(list(per.values())))
    write(out, list(rows[0]), rows, {"length_class": ("Contig length class (bp); `all` = every contig >= 500 bp.", ""),
                                     "domain": ("Kraken2 domain of the contig (contig_domain_common.py).", "")})
    print(f"S3b: {len(rows)} rows")


def s3c(gtdb, out):
    rows = []
    for r in rd(gtdb):
        rows.append({"bin_id": r["user_genome"], "gtdb_classification": r.get("classification", ""),
                     "red_value": "" if r.get("red_value", "N/A") == "N/A" else r.get("red_value", ""),
                     "closest_genome_reference": r.get("closest_genome_reference", ""),
                     "closest_genome_ani": r.get("closest_genome_ani", ""),
                     "classification_method": r.get("classification_method", "")})
    write(out, list(rows[0]), rows, {"red_value": ("GTDB-Tk relative evolutionary divergence (blank when not placed by RED).",
                                                   "GTDB-Tk summary")})
    print(f"S3c: {len(rows)} bins")


def s11(post, ctx_path, sheet_tsv, samples_json, outdir):
    ctx = json.load(open(ctx_path))
    pb = {r["sample"]: r for r in json.load(open(samples_json))}
    sh = {r["sample"]: r for r in rd(sheet_tsv)}
    os.makedirs(outdir, exist_ok=True)
    sel = [{"sample_alias": s, "project": pb[s]["project"], "run_accession": ",".join(pb[s]["runs"]), "biosample": "",
            "host_species": sh[s]["species"], "diet": sh[s].get("diet_recorded") or sh[s]["diet"],
            "wild_captive": sh[s].get("wild_captive", ""), "country": sh[s].get("country", ""), "instrument": ""}
           for s in ctx["samples"] if s in pb]
    write(f"{outdir}/selection.tsv", list(sel[0]) if sel else ["sample_alias"], sel)
    projects = sorted({r["project"] for r in sel})
    write(f"{outdir}/bioprojects.tsv", ["project", "study_title", "submitter", "release_date", "linked_publication",
                                        "linked_publication_basis"], [{"project": p} for p in projects])
    print(f"S11 views: {len(sel)} samples, {len(projects)} projects")


if __name__ == "__main__":
    mode, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("", [])
    fn, n = {"s1": (s1, 5), "s3b": (s3b, 4), "s3c": (s3c, 2), "s11": (s11, 5)}.get(mode, (None, -1))
    if fn is None or len(args) != n:
        sys.exit(__doc__)
    fn(*args)
