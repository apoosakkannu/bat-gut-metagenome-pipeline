"""Patch 37, item 4: the plant-pathogen panel extension screened on the contigs and bins, beside the old screen.

usage: python3 -I plant_ext_screen_37.py tables  <settings json> <sample> <out dir>
       python3 -I plant_ext_screen_37.py combine <batch> <samples dir> <runs dir> <out dir>

Nothing of the existing screen is re-run or rewritten. The rule searches the extension panel with DIAMOND against
the proteins the existing screen already called (results/public_bats_csc/plant_screens/runs/<s>/genes/{long,short}/
<s>.faa, pyrodigal on the set B contigs >= 500 bp that Kraken2 calls bacteria or unclassified), and this script
turns those hits into the same tables the existing screen writes, under a panel id of its own
(`plant_pathogen_ext`), in results/public_bats_csc/post/<set>/plant_ext_37/runs/<s>/.

Every rule of the screen is the existing one, taken from the existing code rather than restated:
  - the hit filter and the decoy rule are public_bat_plant_markers_23.best_markers (DIAMOND e-value 1e-10, the
    tier's identity and covers, best hit by e-value then bitscore then panel order; a query whose best hit is a
    decoy is dropped, and counted against the marker it would otherwise have been called);
  - the tiers are csc_contig_screens.plant_tiers of config/csc/csc.yaml, the same three the existing screen uses
    (primary 80/80/80, sens60 60/80/80, sens40 40/50/50, on all set B contigs >= 500 bp), with the request's
    40 % identity and 50 % cover as the first pass and 80/80 as the marker call;
  - the gene table, the set B denominators, the bins and their CheckM2 quality, the sample sheet row, the diet
    group and the low-yield flag are scripts/csc/plant_screens.py's, imported, not copied;
  - `combine` is scripts/csc/plant_screens.py's combine, which adds the GTDB-Tk name and genus of every bin.
The columns are plant_screens.CONTIG_COLS, SAMPLE_COLS, BIN_COLS and TIER_COLS, so the new tables can be read with
the readers of the old ones and the two panels can be put side by side.

The marker set column has one value here, `all`: the excluded_markers of the first manuscript (hrpR, hrpS, ams) are
markers of the existing panel and none of them is in the extension.
"""
import collections
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PLANT_SCREENS = os.path.normpath(f"{HERE}/../plant_screens.py")
PANEL_ID = "plant_pathogen_ext"
MARKER_SET = "all"


def die(msg):
    sys.exit(f"plant_ext_screen_37: {msg}")


def screens():
    """scripts/csc/plant_screens.py, loaded by path (it is not a package and nothing of it is changed)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("plant_screens", PLANT_SCREENS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def ext_panel(cfg):
    """(panel order, marker -> family_id, decoys, family_id -> (name, specific)) of the extension panel."""
    rank, fam, families, decoy_families = {}, {}, {}, set()
    with open(cfg["ext_references"], newline="") as h:
        rows = list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))
    for r in rows:
        fid = r["family_id"]
        families[fid] = (r["family"], r["specific"] == "true")
        if r["decoy"] == "true":
            decoy_families.add(fid)
        mk = r["marker"]
        if mk not in rank:
            rank[mk], fam[mk] = len(rank), fid
        elif fam[mk] != fid:
            die(f"extension marker {mk} is listed in two families")
    if not decoy_families:
        die(f"{cfg['ext_references']}: no decoy family, so the decoy rule would never drop a hit")
    return rank, fam, {m for m, f in fam.items() if f in decoy_families}, families


def check_panel(cfg):
    """Every protein of the extension FASTA against its pinned sha256, as plant_screens.check_panels does."""
    import hashlib
    ps = screens()
    faa = ps.fasta(cfg["ext_faa"])
    with open(cfg["ext_references"], newline="") as h:
        rows = list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))
    want = [(f"{r['marker']}|{r['accession']}", r["sha256"]) for r in rows]
    if list(faa) != [k for k, _ in want]:
        die(f"{cfg['ext_faa']}: proteins or their order differ from {cfg['ext_references']}")
    bad = [k for k, s in want if hashlib.sha256(faa[k].encode()).hexdigest() != s]
    if bad:
        die(f"sha256 differs from the pinned extension panel for {len(bad)} proteins, e.g. {bad[0]}")
    return len(faa)


def tables(cfg, sample, out_dir):
    ps = screens()
    p = ps.p23(cfg)
    n_ext = check_panel(cfg)
    os.makedirs(out_dir, exist_ok=True)
    bacteria = cfg["bacteria_domain"]
    wd = cfg["work_dir"].replace("{run}", sample)
    rank, fam, decoys, families = ext_panel(cfg)
    markers = [m for m in rank if m not in decoys]

    gene = {r["query"]: r for r in p.rd(f"{wd}/genes.tsv.gz")}
    denom = collections.defaultdict(float)
    for r in p.rd(f"{wd}/denom.tsv"):
        denom[r["length_class"]] += int(r["contig_bp"])
    sr = ps.sheet_row(cfg, sample)
    host, diet, study = sr["species"], sr.get("diet_recorded", ""), sr["study"]
    dgroup = ps.diet_group(cfg, sr)
    low = "yes" if sum(denom.values()) / 1e6 < float(cfg["low_yield_mb"]) else "no"
    contig_bin, bins = ps.sample_bins(cfg, sample)
    hits = [f"{out_dir}/hits_pathogen_ext.tsv.gz"]

    contig_files, sample_rows, bin_rows, tier_rows = {}, [], [], []
    for tier in cfg["tiers"]:
        tid, lc = tier["tier_id"], tier["length_class"]
        kept, dropped, rejected = p.best_markers(
            hits, rank, decoys, float(cfg["max_evalue"]), float(tier["min_identity"]),
            float(tier["min_query_cover"]), float(tier["min_subject_cover"]), wanted={sample})
        rows, bin_best, bin_genes = [], {}, collections.Counter()
        unit_genes, unit_markers = collections.Counter(), set()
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
                PANEL_ID, tid, sample, "public_bats_csc", host, diet, dgroup, study, low,
                contig, g["contig_bp"], g["domain"], g["kraken2_genus"] or "NA", g["length_class"],
                "yes" if tier["partial_gene"] or g["length_class"] == "short" else "no",
                bname or "NA", "NA", "NA", b["quality"] if b else "NA", b["completeness"] if b else "NA",
                g["gene"], marker, fam[marker], "yes" if families[fam[marker]][1] else "no", "no",
                accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}", f"{bits:.1f}"])
            unit_genes[marker] += 1
            unit_markers.add(marker)
            if bname:
                key = (bname, marker)
                bin_genes[key] += 1
                if p.better(call, bin_best.get(key)):
                    bin_best[key] = call + (contig,)
        contig_files[f"markers_by_contig_{PANEL_ID}_{tid}.tsv.gz"] = rows

        mb = (sum(denom.values()) if lc == "all" else denom.get(lc, 0.0)) / 1e6
        gset, mset = sum(unit_genes.values()), unit_markers
        sample_rows.append([PANEL_ID, tid, MARKER_SET, sample, "public_bats_csc", host, diet, dgroup, study,
                            p.num(mb), low, gset, len(mset), len(markers),
                            p.num(gset / mb) if mb else "NA", p.num(len(mset) / mb) if mb else "NA"])

        for (bname, mk), call in sorted(bin_best.items()):
            b = bins[bname]
            bin_rows.append([PANEL_ID, tid, sample, bname, "NA", "NA", "NA", b["quality"], b["completeness"],
                             b["contamination"], b["in_analysis_set"], mk, fam[mk],
                             "yes" if families[fam[mk]][1] else "no", bin_genes[(bname, mk)],
                             call[7], call[1], f"{call[2]:.1f}", f"{call[3]:.1f}", f"{call[4]:.1f}",
                             f"{call[5]:.3g}", f"{call[6]:.1f}"])

        tier_rows.append([sample, PANEL_ID, tid, tier["min_identity"], tier["min_query_cover"],
                          tier["min_subject_cover"], lc, "yes" if tier["partial_gene"] else "no",
                          len(rows), sum(1 for r in rows if r[11] == bacteria),
                          sum(1 for r in rows if r[11] != bacteria), sum(1 for r in rows if r[15] != "NA"),
                          n_decoy, rejected, len({r[21] for r in rows}), len(markers)])

    for name, rr in sorted(contig_files.items()):
        p.wr(f"{out_dir}/{name}", ps.CONTIG_COLS, rr)
    p.wr(f"{out_dir}/markers_by_sample.tsv", ps.SAMPLE_COLS, sample_rows)
    p.wr(f"{out_dir}/markers_by_bin.tsv", ps.BIN_COLS, bin_rows)
    p.wr(f"{out_dir}/tier_summary.tsv", ps.TIER_COLS, tier_rows)
    with open(f"{out_dir}/panels.txt", "w") as fh:
        fh.write(f"{PANEL_ID}\t{cfg['ext_faa']}\t{n_ext} proteins, sha256 per protein = "
                 f"{cfg['ext_references']}\n")
    print("; ".join(f"{r[2]}: {r[8]} marker genes, {r[11]} in a bin, {r[14]} markers" for r in tier_rows),
          file=sys.stderr)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "tables":
        import json
        tables(json.loads(sys.argv[2]), sys.argv[3], sys.argv[4])
    elif mode == "combine":
        screens().combine(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    else:
        die(__doc__)
