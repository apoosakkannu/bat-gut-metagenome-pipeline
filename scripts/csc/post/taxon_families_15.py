"""Patch 15: the GTDB-Tk family and the NCBI family of every taxon of patch 9's list (Anbu, 2026-12-14; S12o).

usage:
  taxon_families_15.py targets P9_TAXA P9_BINS S4 SAMPLES_DIR POST_SAMPLES OUT_TSV
  taxon_families_15.py add TABLE KEY_COLUMN FAMILIES_TSV OUT_TSV

targets
  One row per label of P9_TAXA (pathogen_taxa_extended.tsv, S12a: the pathogen, opportunist, plant-pathogen and
  plant-associated taxa).
  gtdb_family   the family of the GTDB-Tk classification (S4 gtdb_family, `f__` removed) of the taxon's bins in
                P9_BINS (S12f): kept bins (left_out = no) first (gtdb_family_source `kept bins`), else any bin row of
                the taxon (`any bin row`), else the S4 bins whose GTDB genus is the label's genus (`S4 bins of the
                genus`), else NA (`no bin`). Several families are joined with ';'.
  ncbi_family   the family (rank F) above the taxon in the Kraken2 (NCBI) tree of the post-set samples'
                kraken2/report.txt: the line named ncbi_name (else the label; GTDB alphabet suffixes such as
                Pantoea_A removed), first found in any report; NA when no report has the taxon (ncbi_family_source).
  GTDB and NCBI disagree by design for some families (GTDB puts Erwinia and Pantoea in Enterobacteriaceae; NCBI
  has Erwiniaceae), which is why both are given.
add
  TABLE with the columns gtdb_family, gtdb_family_source, ncbi_family and ncbi_family_source inserted after KEY_COLUMN,
  joined on label (for S12o, whose rule is on CSC: run it on that table). A key with no row gets NA.

Standard library only.
"""
import csv
import os
import re
import sys

COLS = ["gtdb_family", "gtdb_family_source", "ncbi_family", "ncbi_family_source"]


def die(msg):
    sys.exit(f"taxon_families_15: {msg}")


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def plain(name):
    """GTDB alphabet suffixes removed from every word (Pantoea_A agglomerans -> Pantoea agglomerans)."""
    return " ".join(re.sub(r"_[A-Z]+$", "", w) for w in name.split())


def ncbi_families(report_paths, names):
    """name -> family (rank F) from the first report that has a line with that name."""
    want, found = set(names), {}
    for path in report_paths:
        if not want - set(found):
            break
        stack = []
        with open(path) as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) < 6:
                    continue
                raw = f[5]
                depth = (len(raw) - len(raw.lstrip(" "))) // 2
                stack = stack[:depth] + [(f[3], raw.strip())]
                name = raw.strip()
                if name in want and name not in found:
                    fam = [n for rank, n in reversed(stack) if rank == "F"]
                    found[name] = fam[0] if fam else "NA (no family rank above it)"
    return found


def targets(p9_taxa, p9_bins, s4_path, sdir, post_samples, out):
    s4 = {r["bin_id"]: r for r in rd(s4_path)}

    def fam(b):
        return re.sub(r"^f__", "", s4[b].get("gtdb_family", "")) if b in s4 else ""

    kept, anyrow = {}, {}
    for r in rd(p9_bins):
        anyrow.setdefault(r["label"], set()).add(r["bin_id"])
        if r.get("left_out", "no") == "no":
            kept.setdefault(r["label"], set()).add(r["bin_id"])
    by_genus = {}
    for b, r in s4.items():
        g = plain(r.get("gtdb_genus", "").replace("g__", ""))
        if g and fam(b):
            by_genus.setdefault(g, set()).add(fam(b))
    taxa = rd(p9_taxa)
    with open(post_samples) as h:
        samples = [s.strip() for s in h if s.strip()]
    reports = [f"{sdir}/{s}/kraken2/report.txt" for s in samples if os.path.exists(f"{sdir}/{s}/kraken2/report.txt")]
    if not reports:
        die(f"no kraken2/report.txt under {sdir} for the samples of {post_samples}")
    asked = {}
    for t in taxa:
        asked[t["label"]] = [n for n in dict.fromkeys([t.get("ncbi_name", ""), t["label"], plain(t["label"])]) if n]
    found = ncbi_families(reports, {n for v in asked.values() for n in v})
    rows = []
    for t in taxa:
        lab = t["label"]
        g = src = ""
        for name, bset in (("kept bins", kept.get(lab)), ("any bin row", anyrow.get(lab))):
            fams = sorted({fam(b) for b in bset or ()} - {""})
            if fams:
                g, src = ";".join(fams), name
                break
        if not g:
            fams = sorted(by_genus.get(plain(lab).split()[0], ()))
            g, src = (";".join(fams), "S4 bins of the genus") if fams else ("NA", "no bin")
        hit = next((n for n in asked[lab] if n in found), None)
        rows.append({"label": lab, "group": t.get("group", ""), "rank": t.get("rank", ""),
                     "ncbi_name": t.get("ncbi_name", ""), "bins_kept": len(kept.get(lab, ())),
                     "bins_any_row": len(anyrow.get(lab, ())), "gtdb_family": g, "gtdb_family_source": src,
                     "ncbi_family": found[hit] if hit else "NA",
                     "ncbi_family_source": f"Kraken2 report line '{hit}'" if hit else "not in the Kraken2 reports of the set"})
    wr(out, ["label", "group", "rank", "ncbi_name", "bins_kept", "bins_any_row"] + COLS, rows)
    wb = [r for r in rows if r["bins_kept"]]
    print(f"families: {len(rows)} taxa, {len(wb)} with kept bins: "
          + "; ".join(f"{r['label']} GTDB {r['gtdb_family']} / NCBI {r['ncbi_family']}" for r in wb) + f" -> {out}")


def add(table, key, fam_path, out):
    fam = {r["label"]: r for r in rd(fam_path)}
    rows = rd(table)
    if not rows:
        die(f"{table} has no row")
    if key not in rows[0]:
        die(f"{table} has no column {key}")
    clash = [c for c in COLS if c in rows[0]]
    if clash:
        die(f"{table} already has {clash}")
    cols = list(rows[0])
    cols = cols[:cols.index(key) + 1] + COLS + cols[cols.index(key) + 1:]
    miss = 0
    for r in rows:
        f = fam.get(r[key])
        miss += f is None
        for c in COLS:
            r[c] = f[c] if f else "NA"
    wr(out, cols, rows)
    print(f"families added to {len(rows)} rows ({miss} keys with no family row) -> {out}")


if __name__ == "__main__":
    if len(sys.argv) == 8 and sys.argv[1] == "targets":
        targets(*sys.argv[2:])
    elif len(sys.argv) == 6 and sys.argv[1] == "add":
        add(*sys.argv[2:])
    else:
        sys.exit(__doc__)
