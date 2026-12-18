#!/usr/bin/env python3
"""Supplementary Tables S3a (read profiles), S3b (contig domains by length class) and S3c (bin GTDB lineage and ANI),
plus the deposit file of contig domain labels with contig length.

Nothing is rerun. S3a reads the per-run Stage 3d Kraken2 report (main confidence) and Bracken genus/species tables;
S3b and the deposit file read the Stage 3c Kraken2 contig labels through contig_domain_common.py, the same helper the
contig_domain rule uses; S3c joins the Stage 3m bin table, the GTDB-Tk summary and the bin domain check. Each output
is checked against the existing table it must reproduce (Stage 3d top-25 tables, contig_domain_summary.tsv,
contig_domain_labels.tsv.gz). Each table has a column dictionary (`<table>.columns.tsv`: column, description, source).

Usage: supplement_s3.py '<settings json>' <sample sheet> <assembly dir> <runs file> <S3a> <S3a dict> <S3b> <S3b dict>
       <S3c> <S3c dict> <deposit labels .tsv.gz> <deposit dict>
The settings are `supplement:` in config/config.yaml.
"""
import csv
import gzip
import hashlib
import io
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import EXCLUDED_DOMAINS, contig_domains  # noqa: E402

LABELS = ("bacteria", "unclassified", "eukaryota", "archaea", "viruses")
RANKS = (("G", "genus"), ("S", "species"))
GTDB_RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, columns, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow([c[0] for c in columns])
        for r in rows:
            w.writerow([r[c[0]] for c in columns])


def write_dictionary(path, columns):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description", "source"])
        w.writerows(columns)


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


# ---------------------------------------------------------------- S3a
def profile_files(sources, run):
    """Kraken2 report and Bracken G/S tables of one run from the first source that has them; every other source
    holding the run must have identical files."""
    found = []
    for src in sources:
        files = {"kraken2": src["kraken2"].format(run=run)}
        for level, _ in RANKS:
            files[level] = src["bracken"].format(run=run, level=level)
        if all(os.path.exists(p) for p in files.values()):
            found.append(files)
    if not found:
        sys.exit(f"S3a: no Stage 3d Kraken2/Bracken files for {run}")
    for other in found[1:]:
        for key, path in other.items():
            if md5(path) != md5(found[0][key]):
                sys.exit(f"S3a: {run} {key} differs between {found[0][key]} and {path}")
    return found[0], len(found)


def lineage(report):
    """taxid -> taxids from the root to the taxon, from the indented Kraken2 report tree."""
    out, stack = {}, []
    with open(report) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[4] == "0":
                continue
            depth = (len(f[5]) - len(f[5].lstrip(" "))) // 2
            stack = stack[:depth] + [f[4]]
            out[f[4]] = list(stack)
    return out


def bacterial_profile(files):
    """level -> taxid -> (name, kraken2 reads, bracken reads, share of bacterial Bracken reads at that level)."""
    lin = lineage(files["kraken2"])
    out = {}
    for level, _ in RANKS:
        rows = [r for r in read_tsv(files[level]) if "2" in lin.get(r["taxonomy_id"], [])]
        total = sum(float(r["new_est_reads"]) for r in rows)
        out[level] = {r["taxonomy_id"]: (r["name"], int(r["kraken_assigned_reads"]), int(r["new_est_reads"]),
                                         float(r["new_est_reads"]) / total if total else 0.0) for r in rows}
    return out


S3A_SRC = "Stage 3d Bracken table (main confidence)"
S3A_COLUMNS = [
    ("run_accession", "SRA run accession (PRJNA1204523).", "resources/samples.tsv"),
    ("sample_id", "Sample name of the SRA run.", "resources/samples.tsv"),
    ("host", "Host animal as in the sample sheet; `missing` for the two extraction blanks.", "resources/samples.tsv"),
    ("rank", "`genus` or `species`: the Bracken re-estimation level.", S3A_SRC),
    ("taxon", "Taxon name (NCBI taxonomy of the Kraken2 Standard-16 index).", f"{S3A_SRC} `name`"),
    ("taxid", "NCBI taxonomy ID.", f"{S3A_SRC} `taxonomy_id`"),
    ("kraken2_reads", "Read pairs Kraken2 (confidence 0.1) assigned to the taxon and below, before Bracken.",
     f"{S3A_SRC} `kraken_assigned_reads`"),
    ("reads", "Bracken estimated read pairs of the taxon (Kraken2 reads plus reads redistributed from higher ranks).",
     f"{S3A_SRC} `new_est_reads`"),
    ("share_of_bacterial_reads", "`reads` / Bracken reads of all bacterial taxa at the same rank in the run, so the "
     "shares sum to 1 per run and rank. Only bacterial taxa (Bacteria on the Kraken2 report path) are listed; Bracken "
     "taxa of other domains and taxa below the Bracken threshold (10 reads) are not.",
     f"{S3A_SRC} `new_est_reads`; domain from the Stage 3d Kraken2 report"),
    ("Blank2_share", "Share of the same taxon in extraction blank Blank2 (same rank, same definition); 0 when absent.",
     S3A_SRC),
    ("Blank3_share", "Share of the same taxon in extraction blank Blank3; 0 when absent.", S3A_SRC),
    ("blank_flag", "Stage 3d blank flag: the blank(s) in which the taxon's share is above 10% of its share in the "
     "sample (`Blank2`, `Blank3` or `Blank2;Blank3`); `no` when neither; `blank control` for the blanks themselves.",
     "Stage 3d rule (reads_profile_tables.py), recomputed and checked against the top-25 tables"),
]


def build_s3a(settings, runs, meta, blanks):
    ratio = settings["blank_flag_ratio"]
    profiles, sources_used = {}, {}
    for run in runs:
        files, n = profile_files(settings["profile_sources"], run)
        profiles[run] = bacterial_profile(files)
        sources_used[run] = n
    rows = []
    for run in runs:
        for level, rank in RANKS:
            prof = profiles[run][level]
            for taxid, (name, k2, reads, share) in sorted(prof.items(), key=lambda kv: (-kv[1][2], kv[1][0])):
                bshare = {lab: profiles[b][level].get(taxid, ("", 0, 0, 0.0))[3] for b, lab in blanks.items()}
                if run in blanks:
                    flag = "blank control"
                else:
                    flag = ";".join(lab for lab, x in bshare.items() if share > 0 and x > ratio * share) or "no"
                rows.append({
                    "run_accession": run, "sample_id": meta[run]["sample_id"], "host": meta[run]["host"],
                    "rank": rank, "taxon": name, "taxid": taxid, "kraken2_reads": k2, "reads": reads,
                    "share_of_bacterial_reads": f"{share:.6g}",
                    **{f"{lab}_share": f"{x:.6g}" for lab, x in bshare.items()}, "blank_flag": flag,
                })
    # Every Stage 3d top-25 row read straight from Bracken (not a forced clade sum) must reappear unchanged.
    index = {(r["run_accession"], r["rank"], r["taxid"]): r for r in rows}
    checked = 0
    for path in settings["profile_check_tables"]:
        for t in read_tsv(path):
            if t["note"]:
                continue
            r = index.get((t["run_accession"], t["level"], t["taxid"]))
            if r is None:
                sys.exit(f"S3a: {path} row {t['run_accession']} {t['level']} {t['taxon']} not in S3a")
            old_flag = "blank control" if t["run_accession"] in blanks else (t["blank_flag"] or "no")
            if (r["share_of_bacterial_reads"], r["blank_flag"]) != (t["share_of_bacterial_reads"], old_flag):
                sys.exit(f"S3a: {t['run_accession']} {t['level']} {t['taxon']} differs from {path}")
            checked += 1
    both = sum(1 for n in sources_used.values() if n > 1)
    print(f"S3a: {len(rows)} rows, {len(runs)} runs ({both} in two identical sources), {checked} top-25 rows match")
    return rows


# ---------------------------------------------------------------- S3b and deposit
def length_classes(bounds):
    bounds = sorted(bounds)
    labels = [f"{lo}-{hi - 1}" for lo, hi in zip(bounds, bounds[1:])] + [f">={bounds[-1]}"]
    return bounds, labels


def length_class(length, bounds, labels):
    if length < bounds[0]:
        sys.exit(f"S3b: contig of {length} bp is below the first length class ({bounds[0]} bp)")
    for lo, label in zip(reversed(bounds), reversed(labels)):
        if length >= lo:
            return label


S3B_COLUMNS = [
    ("level", "`run`, `host_group` or `all`.", "supplement_s3.py"),
    ("name", "Run accession, host group or `all`.", "resources/samples.tsv"),
    ("sample_id", "Sample name (run rows only).", "resources/samples.tsv"),
    ("host_group", "Sample-sheet host; `blank control` for the two extraction blanks (run and host_group rows).",
     "resources/samples.tsv"),
    ("runs", "Number of runs in the row.", "resources/samples.tsv"),
    ("domain", "Kraken2 domain of the contig: `bacteria`, `unclassified` (Kraken2 `U` or no domain on the taxon "
     "path; kept by the bacteria-only filter and flagged), `eukaryota`, `archaea`, `viruses` (the three dropped by "
     "the filter), or `all`.", "Stage 3c Kraken2 contig labels via contig_domain_common.py"),
    ("length_class", "Contig length class in bp (lower bound inclusive), or `all`. Contigs >= 1,500 bp were the "
     "binning input.", "config `supplement.s3.length_class_bounds`"),
    ("contigs", "Number of contigs.", "Stage 3c MEGAHIT assembly (Kraken2 contig table length)"),
    ("bases", "Total contig length, bp.", "Stage 3c MEGAHIT assembly (Kraken2 contig table length)"),
    ("contigs_share", "`contigs` / all contigs of the row's run(s) (domain `all`, length class `all`).",
     "supplement_s3.py"),
    ("bases_share", "`bases` / all contig bases of the row's run(s).", "supplement_s3.py"),
    ("dropped_by_bacteria_only_filter", "`yes` for eukaryota, archaea and viruses; `no` for bacteria and "
     "unclassified; empty for domain `all`.", "contig_domain_common.py `EXCLUDED_DOMAINS`"),
]

DEPOSIT_COLUMNS = [
    ("run_accession", "SRA run accession (PRJNA1204523).", "Stage 3c assembly"),
    ("contig", "MEGAHIT contig name, unique within the run.", "Stage 3c Kraken2 contig table"),
    ("domain", "Kraken2 domain label (bacteria, unclassified, eukaryota, archaea, viruses), identical to "
     "results/contig_domain/contig_domain_labels.tsv.gz.", "contig_domain_common.py"),
    ("contig_length", "Contig length, bp.", "Stage 3c Kraken2 contig table (MEGAHIT contig length)"),
]


def build_s3b(settings, runs, meta, asm, deposit_path):
    bounds, labels = length_classes(settings["length_class_bounds"])
    host_of = {r: ("blank control" if meta[r]["group"] == "control" else meta[r]["host"]) for r in runs}
    counts, deposit_rows = {}, []
    # Sorted runs: the order of contig_domain_labels.tsv.gz (contig_domain.runs).
    for run in sorted(runs):
        c = {(d, lc): [0, 0] for d in LABELS for lc in labels}
        for contig, (dom, _group, _taxon, _taxid, length) in sorted(contig_domains(asm, run).items()):
            cell = c[(dom, length_class(length, bounds, labels))]
            cell[0] += 1
            cell[1] += length
            deposit_rows.append((run, contig, dom, length))
        counts[run] = c

    # The deposit labels must be the existing label file plus a length column, row for row.
    with gzip.open(settings["contig_domain_labels"], "rt") as fh:
        next(fh)
        old = [tuple(line.rstrip("\n").split("\t")) for line in fh]
    if old != [r[:3] for r in deposit_rows]:
        sys.exit(f"deposit: run/contig/domain differ from {settings['contig_domain_labels']}")
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow([c[0] for c in DEPOSIT_COLUMNS])
    w.writerows(deposit_rows)
    with open(deposit_path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        gz.write(buf.getvalue().encode())

    # Per-run domain totals must match contig_domain_summary.tsv.
    summary = {r["name"]: r for r in read_tsv(settings["contig_domain_summary"]) if r["level"] == "run"}
    for run in runs:
        for d in LABELS:
            n = sum(counts[run][(d, lc)][0] for lc in labels)
            bp = sum(counts[run][(d, lc)][1] for lc in labels)
            if (n, bp) != (int(summary[run][f"contigs_{d}"]), int(summary[run][f"bp_{d}"])):
                sys.exit(f"S3b: {run} {d} {n} contigs / {bp} bp != contig_domain_summary")

    groups = [("run", r, [r]) for r in runs]
    order = list(dict.fromkeys(host_of[r] for r in runs if host_of[r] != "blank control")) + ["blank control"]
    groups += [("host_group", h, [r for r in runs if host_of[r] == h]) for h in order]
    groups.append(("all", "all", list(runs)))
    rows = []
    for level, name, members in groups:
        def total(doms, lcs):
            n = sum(counts[r][(d, lc)][0] for r in members for d in doms for lc in lcs)
            bp = sum(counts[r][(d, lc)][1] for r in members for d in doms for lc in lcs)
            return n, bp
        all_n, all_bp = total(LABELS, labels)
        for d in LABELS + ("all",):
            for lc in labels + ["all"]:
                n, bp = total(LABELS if d == "all" else (d,), labels if lc == "all" else (lc,))
                rows.append({
                    "level": level, "name": name,
                    "sample_id": meta[name]["sample_id"] if level == "run" else "",
                    "host_group": host_of[name] if level == "run" else (name if level == "host_group" else ""),
                    "runs": len(members), "domain": d, "length_class": lc, "contigs": n, "bases": bp,
                    "contigs_share": f"{n / all_n:.6g}" if all_n else "",
                    "bases_share": f"{bp / all_bp:.6g}" if all_bp else "",
                    "dropped_by_bacteria_only_filter": "" if d == "all" else
                    ("yes" if d in EXCLUDED_DOMAINS else "no"),
                })
    print(f"S3b: {len(rows)} rows; deposit {len(deposit_rows)} contigs, labels identical to the existing file")
    return rows


# ---------------------------------------------------------------- S3c
GT = "results/funcgen/gtdbtk/gtdbtk.summary.tsv (GTDB-Tk classify_wf, GTDB R220)"
BINS = "results/stage3m_binning/all/bins.tsv"
S3C_COLUMNS = [
    ("bin_id", "`<run>__<bin>`, the bin name used in every bin table.", BINS),
    ("run_accession", "SRA run accession.", BINS),
    ("sample_id", "Sample name.", BINS),
    ("host", "Host animal.", BINS),
    ("bin", "metaWRAP bin name within the run.", BINS),
    ("quality", "CheckM2 quality class: `high` (completeness >= 70%, contamination <= 10%), `medium` (>= 50%), "
     "`low`.", f"{BINS} `quality`"),
    ("analysis_set", "`yes` for high and medium bins (the set every bin analysis uses), `no` for low.",
     "results/stage3m_binning/analysis/all/bins.tsv"),
    ("checkm2_completeness", "CheckM2 completeness, %.", BINS),
    ("checkm2_contamination", "CheckM2 contamination, %.", BINS),
    ("size_bp", "Bin size, bp.", BINS),
    ("contigs", "Contigs in the bin.", BINS),
    *[(f"gtdb_{r}", f"GTDB {r} (rank prefix removed); empty when GTDB-Tk left the rank unassigned.",
       f"{GT} `classification`") for r in GTDB_RANKS],
    ("gtdb_classification", "Full GTDB-Tk classification string.", f"{GT} `classification`"),
    ("gtdb_classification_method", "How GTDB-Tk reached the classification (ANI to a reference, or tree topology).",
     f"{GT} `classification_method`"),
    ("closest_genome_reference", "GTDB species representative with ANI within its species radius; empty when none "
     "(no species call by ANI).", f"{GT} `closest_genome_reference`"),
    ("closest_genome_taxonomy", "GTDB taxonomy of that reference.", f"{GT} `closest_genome_taxonomy`"),
    ("closest_genome_ani", "ANI (skani, %) of the bin to that reference.", f"{GT} `closest_genome_ani`"),
    ("closest_genome_af", "Alignment fraction of the bin to that reference.", f"{GT} `closest_genome_af`"),
    ("closest_genome_radius", "ANI species radius of that reference, %.", f"{GT} `closest_genome_reference_radius`"),
    ("closest_placement_reference", "Closest reference by tree placement; empty when GTDB-Tk reports none.",
     f"{GT} `closest_placement_reference`"),
    ("closest_placement_taxonomy", "GTDB taxonomy of the placement reference.", f"{GT} `closest_placement_taxonomy`"),
    ("closest_placement_ani", "ANI (%) to the placement reference.", f"{GT} `closest_placement_ani`"),
    ("closest_placement_af", "Alignment fraction to the placement reference.", f"{GT} `closest_placement_af`"),
    ("msa_percent", "Share of the marker-set alignment the bin covers, %.", f"{GT} `msa_percent`"),
    ("red_value", "Relative evolutionary divergence of the placement; empty when classified by ANI.",
     f"{GT} `red_value`"),
    ("translation_table", "Genetic code GTDB-Tk inferred.", f"{GT} `translation_table`"),
    ("gtdb_note", "GTDB-Tk note.", f"{GT} `note`"),
    ("gtdb_warnings", "GTDB-Tk warnings.", f"{GT} `warnings`"),
    ("domain_call", "Bin domain check (analysis set only): `bacterial`, `bacterial_with_eukaryotic_contigs` or "
     "`not_bacterial` (GTDB `Archaea` bins that are eukaryotic by eggNOG); `not_checked` for low-quality bins, which "
     "are outside the analysis set (one of them, SRR31861040__bin.4, is the third GTDB `Archaea` bin).", "results/bin_domain_check/bin_domain_check.tsv `domain_call`"),
    ("domain_call_reasons", "Tests that fired in the domain check.",
     "results/bin_domain_check/bin_domain_check.tsv `domain_call_reasons`"),
]


def na(x):
    return "" if x in ("N/A", "") else x


def build_s3c(settings):
    bins = read_tsv(settings["bins"])
    analysis = {f"{r['run_accession']}__{r['bin']}" for r in read_tsv(settings["analysis_bins"])}
    gt = {r["user_genome"]: r for r in read_tsv(settings["gtdbtk"])}
    dc = {r["bin_id"]: r for r in read_tsv(settings["bin_domain_check"])}
    ids = [f"{b['run_accession']}__{b['bin']}" for b in bins]
    if len(set(ids)) != len(ids) or set(ids) != set(gt):
        sys.exit(f"S3c: {len(ids)} bins in {settings['bins']} vs {len(gt)} in {settings['gtdbtk']}")
    if not analysis <= set(ids) or set(dc) != analysis:
        sys.exit("S3c: analysis set and bin domain check do not cover the same bins")
    rows = []
    for bid, b in zip(ids, bins):
        g = gt[bid]
        if (b["quality"] in ("high", "medium")) != (bid in analysis):
            sys.exit(f"S3c: {bid} quality {b['quality']} vs analysis set")
        ranks = dict(zip(GTDB_RANKS, [""] * len(GTDB_RANKS)))
        for part in g["classification"].split(";"):
            if "__" in part:
                p, v = part.split("__", 1)
                key = {"d": "domain", "p": "phylum", "c": "class", "o": "order", "f": "family", "g": "genus",
                       "s": "species"}[p]
                ranks[key] = v
        d = dc.get(bid)
        rows.append({
            "bin_id": bid, **{k: b[k] for k in ("run_accession", "sample_id", "host", "bin", "quality")},
            "analysis_set": "yes" if bid in analysis else "no",
            **{k: b[k] for k in ("checkm2_completeness", "checkm2_contamination", "size_bp", "contigs")},
            **{f"gtdb_{k}": v for k, v in ranks.items()},
            "gtdb_classification": g["classification"],
            "gtdb_classification_method": na(g["classification_method"]),
            "closest_genome_reference": na(g["closest_genome_reference"]),
            "closest_genome_taxonomy": na(g["closest_genome_taxonomy"]),
            "closest_genome_ani": na(g["closest_genome_ani"]), "closest_genome_af": na(g["closest_genome_af"]),
            "closest_genome_radius": na(g["closest_genome_reference_radius"]),
            "closest_placement_reference": na(g["closest_placement_reference"]),
            "closest_placement_taxonomy": na(g["closest_placement_taxonomy"]),
            "closest_placement_ani": na(g["closest_placement_ani"]),
            "closest_placement_af": na(g["closest_placement_af"]),
            "msa_percent": na(g["msa_percent"]), "red_value": na(g["red_value"]),
            "translation_table": na(g["translation_table"]), "gtdb_note": na(g["note"]),
            "gtdb_warnings": na(g["warnings"]),
            "domain_call": d["domain_call"] if d else "not_checked",
            "domain_call_reasons": d["domain_call_reasons"] if d else "",
        })
    ani = sum(1 for r in rows if r["closest_genome_ani"])
    print(f"S3c: {len(rows)} bins ({len(analysis)} analysis set), {ani} with an ANI species reference")
    return rows


def main():
    settings_all = json.loads(sys.argv[1])
    settings = settings_all["s3"]
    sheet, asm, runs_file = sys.argv[2:5]
    s3a, s3a_d, s3b, s3b_d, s3c, s3c_d, deposit, deposit_d = sys.argv[5:13]
    meta = {r["run_accession"]: r for r in read_tsv(sheet)}
    with open(runs_file) as fh:
        runs = [line.strip() for line in fh if line.strip()]
    if len(runs) != settings_all["expected_runs"] or set(runs) != set(meta):
        sys.exit(f"{len(runs)} runs in {runs_file}; expected the {settings_all['expected_runs']} sample-sheet runs")
    # Same order as S1/S2: the sample-sheet order.
    runs = [r for r in meta if r in set(runs)]
    blanks = dict(sorted(((r, meta[r]["sample_id"].removesuffix("_shotgun")) for r in runs
                          if meta[r]["group"] == "control"), key=lambda kv: kv[1]))
    if list(blanks.values()) != ["Blank2", "Blank3"]:
        sys.exit(f"expected blanks Blank2 and Blank3, found {list(blanks.values())}")

    write(s3a, S3A_COLUMNS, build_s3a(settings, runs, meta, blanks))
    write_dictionary(s3a_d, S3A_COLUMNS)
    write(s3b, S3B_COLUMNS, build_s3b(settings, runs, meta, asm, deposit))
    write_dictionary(s3b_d, S3B_COLUMNS)
    write_dictionary(deposit_d, DEPOSIT_COLUMNS)
    write(s3c, S3C_COLUMNS, build_s3c(settings))
    write_dictionary(s3c_d, S3C_COLUMNS)


if __name__ == "__main__":
    main()
