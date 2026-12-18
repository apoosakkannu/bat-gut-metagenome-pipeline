"""eggNOG / CAZyme function annotation of the bacterial contigs of the public bat samples, and the S5e marker-family
counts per megabase (rules `public_bat_function_annotation` and `public_bat_function_counts`).

Usage:
  public_bat_function.py select SETTINGS GENES_LIST FAA_LIST STATS_LIST OUT_FAA OUT_SELECTED
  public_bat_function.py tables SETTINGS DIET STATS_LIST SELECTED EMAPPER_ANNOTATIONS
                                OUT_GENES OUT_CAZY OUT_KOS OUT_SUMMARY
  public_bat_function.py counts SETTINGS DIET GENES SUMMARY PB_DIR OUT_COUNTS OUT_TOTALS

The *_LIST arguments are space-separated paths, one per sample, in the order of `samples`.

select: the proteins the plant marker run (plant_pathogen_markers_public_genes, pyrodigal 3.7.1 meta mode, the
        Stage 3c caller and version) called on the kept contigs of each sample, restricted to contigs of at least
        `min_contig_bp` that Kraken2 labels `bacteria`. Unclassified, eukaryotic, archaeal and viral contigs are
        left out. No gene is called again: the plant marker run kept bacteria + unclassified contigs of the same
        length floor, so every bacterial contig is already in it. Writes one combined FASTA (ids
        `<sample>__<contig>_<n>`, as the plant marker run wrote them) and a table of the selected genes.

tables: joins the eggNOG-mapper annotations back to the selected genes and writes the four tables of
        contig_function_annotation with the same column names. CAZy families and KOs are parsed by the functions
        of contig_function_annotation.py, so the two cohorts are read identically.

counts: the marker-family counts of contig_function_counts (S5e, counts_by_sample.tsv) and its totals table (S5f,
        totals_by_sample.tsv), same columns, family matching imported from contig_function_counts.py.

Column conventions, so the public bats can be stacked under the 60 animals:

- The 60-animal tables carry two scopes: the unsuffixed columns are bacteria + unclassified contigs, the
  `_bacteria` columns the Kraken2-Bacteria contigs. Here only bacterial contigs are kept, so the `_bacteria`
  columns hold the values and the unsuffixed columns are `NA`. Compare the cohorts on the `_bacteria` columns.
- run_accession = the SRA run(s) of the sample, comma-separated; sample_id = the sample name (RAE_8);
  host = the host species (the diet table has no common names).
- depth_weighted uses the samtools coverage `meandepth` of each contig from the public_bats mapping
  (results/public_bats/<sample>/coverage.tsv.gz), as Stage 3c does for the 60 animals. depth_weighted_per_cell
  and cell_equivalents are `NA`: no cell-equivalent estimate exists for the public bat samples.
- genes_in_bins: genes on a contig of a metaWRAP refined bin in the analysis qualities (high + medium CheckM2
  tiers of `config binning.quality`), the analysis-set rule of the 60 animals.
- Five columns are appended at the end of every per-sample table: cohort, host_species, diet_group (test =
  fruit/nectar, control = insect-eating), diet and study (BioProject), from docs/bat_diet_selection.tsv.
"""

import collections
import csv
import glob
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_function_annotation import cazy_class, split_field  # noqa: E402
from contig_function_counts import matcher, split_ids  # noqa: E402

SEP = "__"
NA = "NA"
COHORT_COLS = ["cohort", "host_species", "diet_group", "diet", "study"]


def read_tsv(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def writer(fh):
    return csv.writer(fh, delimiter="\t", lineterminator="\n")


def sample_meta(cfg, diet_path):
    """sample -> (run_accession, sample_id, host, cohort columns)."""
    diet = {r["sample_alias"]: r for r in read_tsv(diet_path)}
    out = {}
    for s in cfg["samples"]:
        if s not in diet:
            sys.exit(f"{s}: no row in {diet_path}")
        d = diet[s]
        out[s] = {
            "lead": [",".join(cfg["runs"][s]), s, d["host_species"]],
            "cohort": [cfg["cohort"], d["host_species"], d["group"], d["diet"], d["project"]],
        }
    return out


# ---------------------------------------------------------------- select


def select(cfg, genes_list, faa_list, stats_list, out_faa, out_selected):
    samples = cfg["samples"]
    genes_paths, faa_paths, stats_paths = genes_list.split(), faa_list.split(), stats_list.split()
    if not len(genes_paths) == len(faa_paths) == len(stats_paths) == len(samples):
        sys.exit("one genes table, FASTA and stats file per sample expected")
    min_bp, domain = int(cfg["min_contig_bp"]), cfg["domain"]
    with open(out_faa, "w") as faa, open(out_selected, "w", newline="") as sel:
        w = writer(sel)
        w.writerow(["sample", "contig", "contig_bp", "domain", "gene", "query"])
        for sample, gpath, fpath, spath in zip(samples, genes_paths, faa_paths, stats_paths):
            stats = next(read_tsv(spath))
            if stats["sample"] != sample:
                sys.exit(f"{spath}: stats of {stats['sample']}, expected {sample}")
            keep = set()
            for r in read_tsv(gpath):
                if r["sample"] != sample:
                    sys.exit(f"{gpath}: row of sample {r['sample']}, expected {sample}")
                if r["domain"] == domain and int(r["contig_bp"]) >= min_bp:
                    keep.add(r["query"])
                    w.writerow([sample, r["contig"], r["contig_bp"], r["domain"], r["gene"], r["query"]])
            n, write = 0, False
            with open(fpath) as fh:
                for line in fh:
                    if line.startswith(">"):
                        write = line[1:].split()[0] in keep
                        n += write
                    if write:
                        faa.write(line)
            if n != len(keep):
                sys.exit(f"{sample}: {len(keep)} bacterial genes in the gene table, {n} in the FASTA")
            print(f"{sample}\t{stats['contigs_bacteria']} bacterial contigs\t{n} genes", file=sys.stderr)


# ---------------------------------------------------------------- tables


def read_annotations(path):
    ann, header = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line[1:].rstrip("\n").split("\t")
                continue
            r = dict(zip(header, line.rstrip("\n").split("\t")))
            ann[r["query"]] = r
    return ann


def tables(cfg, diet_path, stats_list, selected_path, ann_path, out_genes, out_cazy, out_kos, out_summary):
    meta = sample_meta(cfg, diet_path)
    ann = read_annotations(ann_path)
    summary = collections.defaultdict(collections.Counter)
    cazy = collections.defaultdict(int)  # (sample, family) -> genes
    kos = collections.defaultdict(int)
    with open(selected_path) as fh, gzip.open(out_genes, "wt", newline="") as og:
        w = writer(og)
        # The columns of results/contig_function/contig_genes.tsv.gz.
        w.writerow(["run_accession", "contig", "contig_bp", "domain", "gene", "eggnog_hit", "seed_ortholog",
                    "max_annot_lvl", "preferred_name", "description", "kegg_ko", "cazy_families", "cazy_classes"])
        for r in csv.DictReader(fh, delimiter="\t"):
            s = r["sample"]
            a = ann.get(r["query"])
            fams = split_field(a["CAZy"]) if a else []
            ko_list = split_field(a["KEGG_ko"], "ko:") if a else []
            summary[s]["genes"] += 1
            summary[s]["eggnog_genes"] += a is not None
            summary[s]["ko_genes"] += bool(ko_list)
            summary[s]["cazy_genes"] += bool(fams)
            for f in fams:
                cazy[(s, f)] += 1
            for k in ko_list:
                kos[(s, k)] += 1
            w.writerow([meta[s]["lead"][0], r["contig"], r["contig_bp"], r["domain"], r["gene"], int(a is not None),
                        a["seed_ortholog"] if a else "", a["max_annot_lvl"] if a else "",
                        a["Preferred_name"] if a else "", a["Description"] if a else "", ",".join(ko_list),
                        ",".join(fams), ",".join(sorted({cazy_class(f) for f in fams}))])
    unmatched = set(ann) - {q for q in ann if q.split(SEP, 1)[0] in meta}
    if unmatched:
        sys.exit(f"{len(unmatched)} annotated queries of unknown samples, e.g. {sorted(unmatched)[0]}")

    # Per-Mb denominator: the bacterial contigs and bases the plant marker run recorded per sample (every kept
    # bacterial contig, including those on which pyrodigal called no gene, which have no gene row).
    stats = {}
    for path in stats_list.split():
        r = next(read_tsv(path))
        stats[r["sample"]] = (int(r["contigs_bacteria"]), int(r["contig_bp_bacteria"]))
    if set(stats) != set(cfg["samples"]):
        sys.exit(f"stats files cover {sorted(stats)}, expected {cfg['samples']}")
    bp = {s: stats[s][1] for s in cfg["samples"]}

    def per_mb(n, s):
        return f"{n / bp[s] * 1e6:.3f}" if bp[s] else NA

    for path, counts, key_cols in ((out_cazy, cazy, ["cazy_family", "cazy_class"]), (out_kos, kos, ["ko"])):
        with open(path, "w", newline="") as fh:
            w = writer(fh)
            w.writerow(["run_accession", "sample_id", "host", *key_cols, "genes", "genes_per_mb",
                        "genes_bacteria", "genes_per_mb_bacteria", *COHORT_COLS])
            for (s, key), n in sorted(counts.items()):
                keys = [key, cazy_class(key)] if len(key_cols) == 2 else [key]
                w.writerow([*meta[s]["lead"], *keys, NA, NA, n, per_mb(n, s), *meta[s]["cohort"]])

    cols = ["contigs", "contig_bp", "genes", "eggnog_genes", "ko_genes", "cazy_genes"]
    with open(out_summary, "w", newline="") as fh:
        w = writer(fh)
        w.writerow(["run_accession", "sample_id", "host", *cols, *[f"{c}_bacteria" for c in cols], *COHORT_COLS])
        for s in cfg["samples"]:
            vals = [stats[s][0], bp[s], summary[s]["genes"], summary[s]["eggnog_genes"],
                    summary[s]["ko_genes"], summary[s]["cazy_genes"]]
            w.writerow([*meta[s]["lead"], *[NA] * len(cols), *vals, *meta[s]["cohort"]])


# ---------------------------------------------------------------- counts


def contig_names(path):
    with open(path) as fh:
        return [line[1:].split()[0] for line in fh if line.startswith(">")]


def analysis_bin_contigs(cfg, sample, pb_dir):
    """Contigs of the sample's refined bins in the analysis qualities (CheckM2 tiers of config binning.quality)."""
    quality = cfg["quality"]
    rows = list(read_tsv(f"{pb_dir}/{sample}/bins/refined_bins.checkm2.tsv"))
    fastas = sorted(glob.glob(f"{pb_dir}/{sample}/bins/refined_bins/*.fa"))
    if len(fastas) != len(rows):
        sys.exit(f"{sample}: {len(fastas)} bin FASTAs vs {len(rows)} CheckM2 rows")
    keep = set()
    for r in rows:
        comp, cont = float(r["Completeness"]), float(r["Contamination"])
        tier = next((t for t in ("high", "medium")
                     if comp >= quality[t]["completeness"] and cont <= quality[t]["contamination"]), "low")
        if tier in cfg["analysis_qualities"]:
            keep.add(r["Name"])
    contigs = set()
    for fa in fastas:
        if os.path.basename(fa)[: -len(".fa")] in keep:
            contigs.update(contig_names(fa))
    return contigs, len(keep)


def counts(cfg, diet_path, genes_path, summary_path, pb_dir, out_counts, out_totals):
    samples = cfg["samples"]
    meta = sample_meta(cfg, diet_path)
    run_to_sample = {meta[s]["lead"][0]: s for s in samples}
    families = cfg["families"]
    tests = [(f["family_id"], matcher(f["evidence"], f["identifiers"]), f["evidence"]) for f in families]

    contigs, hits = {}, collections.defaultdict(collections.Counter)
    genes_total = collections.Counter()
    for r in read_tsv(genes_path):
        s = run_to_sample[r["run_accession"]]
        if r["domain"] != cfg["domain"]:
            sys.exit(f"{s} {r['contig']}: domain {r['domain']}, only {cfg['domain']} is kept")
        key = (s, r["contig"])
        contigs.setdefault(key, int(r["contig_bp"]))
        genes_total[s] += 1
        toks = {"ko": split_ids(r["kegg_ko"]), "cazy_family": split_ids(r["cazy_families"])}
        for fid, test, evidence in tests:
            if test(toks[evidence]):
                hits[key][fid] += 1

    denom = {}
    for r in read_tsv(summary_path):
        denom[r["sample_id"]] = (int(r["contigs_bacteria"]), int(r["contig_bp_bacteria"]))
    if set(denom) != set(samples):
        sys.exit(f"{summary_path} covers {len(denom)} of the {len(samples)} samples")

    depth, binned, outside, n_bins = {}, set(), collections.Counter(), {}
    for s in samples:
        want = {c for (x, c) in contigs if x == s}
        for r in read_tsv(f"{pb_dir}/{s}/coverage.tsv.gz"):
            if r["#rname"] in want:
                depth[(s, r["#rname"])] = float(r["meandepth"])
        absent = [c for c in want if (s, c) not in depth]
        if absent:
            sys.exit(f"{s}: {len(absent)} kept contigs have no coverage row, e.g. {absent[0]}")
        bin_contigs, n_bins[s] = analysis_bin_contigs(cfg, s, pb_dir)
        for c in bin_contigs:
            if (s, c) in contigs:
                binned.add((s, c))
            else:
                outside[s] += 1

    per = collections.defaultdict(lambda: {"genes": 0, "depth": 0.0, "binned": 0})
    totals = collections.defaultdict(collections.Counter)
    for key, bp in contigs.items():
        s, d, in_bin = key[0], depth[key], key in binned
        t = totals[s]
        t["contigs_with_genes"] += 1
        t["depth_sum"] += d
        if in_bin:
            t["binned_contigs"] += 1
            t["binned_contig_bp"] += bp
        for fid, n in hits.get(key, {}).items():
            acc = per[(s, fid)]
            acc["genes"] += n
            acc["depth"] += n * d
            acc["binned"] += n if in_bin else 0

    cols = ["genes", "genes_per_mb", "depth_weighted", "depth_weighted_per_cell", "genes_in_bins",
            "pct_genes_in_bins"]
    with open(out_counts, "w", newline="") as fh:
        w = writer(fh)
        w.writerow(["run_accession", "sample_id", "host", "family_id", "family", "evidence", "identifiers",
                    *cols, *[f"{c}_bacteria" for c in cols], *COHORT_COLS])
        for s in samples:
            bp = denom[s][1]
            for f in families:
                acc = per[(s, f["family_id"])]
                vals = [acc["genes"], f"{acc['genes'] / bp * 1e6:.3f}" if bp else NA, f"{acc['depth']:.3f}", NA,
                        acc["binned"], f"{100 * acc['binned'] / acc['genes']:.2f}" if acc["genes"] else NA]
                w.writerow([*meta[s]["lead"], f["family_id"], f["name"], f["evidence"], ";".join(f["identifiers"]),
                            *[NA] * len(cols), *vals, *meta[s]["cohort"]])

    tcols = ["contigs", "contig_bp", "contigs_with_genes", "genes", "depth_sum", "binned_contigs",
             "binned_contig_bp"]
    with open(out_totals, "w", newline="") as fh:
        w = writer(fh)
        w.writerow(["run_accession", "sample_id", "host", "cell_equivalents", "bin_contigs_without_gene_rows",
                    *tcols, *[f"{c}_bacteria" for c in tcols], *COHORT_COLS])
        for s in samples:
            t = totals[s]
            vals = [*denom[s], t["contigs_with_genes"], genes_total[s], f"{t['depth_sum']:.3f}",
                    t["binned_contigs"], t["binned_contig_bp"]]
            w.writerow([*meta[s]["lead"], NA, outside[s], *[NA] * len(tcols), *vals, *meta[s]["cohort"]])

    print(f"{len(contigs)} bacterial contigs with genes, {sum(genes_total.values())} genes, {len(families)} "
          f"families, {len(samples)} samples, {sum(n_bins.values())} analysis bins; bin contigs with no gene "
          f"row: {sum(outside.values())}", file=sys.stderr)


if __name__ == "__main__":
    mode, cfg = sys.argv[1], json.loads(sys.argv[2])
    if mode == "select" and len(sys.argv) == 8:
        select(cfg, *sys.argv[3:8])
    elif mode == "tables" and len(sys.argv) == 11:
        tables(cfg, *sys.argv[3:11])
    elif mode == "counts" and len(sys.argv) == 9:
        counts(cfg, *sys.argv[3:9])
    else:
        sys.exit(__doc__)
