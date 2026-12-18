"""Why the mallard intrinsic and biocide/metal gene counts fall in the clean versions of e2714fd.

Our 60 animals only, mallard host group only, `primary` length tier (>= 1.5 kb) - the tier whose Table 4
figures the author asked about: intrinsic 48 -> 27 -> 15 and biocide/metal 85 -> 59 -> 21 across
`B` / `B-clean-strong` / `B-clean-all`.

Nothing is re-searched, no original table is read for its values and no result of e2714fd is rewritten.
The gene calls are the same `results/resistome_curated/hits.tsv` contig route that
resistome_contig_rules.py reads; the only thing that varies is the CONTIG FILTER of
`contig_rules_common.ContigRules`. The script reproduces the Table 4 counts first and refuses to write
anything if they disagree, so the trace is provably a trace of the published numbers.

A gene unit is counted once per host group: it survives a version when AT LEAST ONE mallard contig that
carries it survives. So a unit is "lost" in a clean version only when EVERY mallard contig carrying it is
dropped, and the trace therefore lists every carrying contig of every lost unit, not just one.

Outputs (OUT_DIR)
-----------------
  mallard_intrinsic_drop_trace.tsv  one row per (category, lost unit, animal, contig): the animal, contig,
                                    bin, bin genus, contig length, depth, blank grade, blank read total,
                                    the rules that flagged it and the version that first drops it.
  mallard_intrinsic_drop_bins.tsv   the same rows grouped by the bin they sit in: one row per
                                    (category, version, bin) with the lost units and contigs it accounts for,
                                    the bin's blank evidence and its ribosomal enrichment where the
                                    357d2b0 bin audit measured it.
  mallard_intrinsic_drop_summary.tsv  the counts the author asked for: the Table 4 figures reproduced, how
                                    many lost units sit only on contigs with 1-5 blank reads, and what the
                                    blank reads of those contigs are known to cover.

usage: mallard_intrinsic_drop_trace.py @<settings json> <out dir>
"""
import csv
import glob
import gzip
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules, PRIMARY_TIER  # noqa: E402
from contig_domain_common import contig_domains  # noqa: E402

csv.field_size_limit(10**9)

HOST = "mallard"
HOST_LABEL = "Mallard"
N_ANIMALS = 60
N_BINS = 509
CATEGORIES = [("intrinsic", "intrinsic_genes_contig"), ("biocide_metal", "biocide_metal_genes_contig")]
# the Table 4 figures of e2714fd this trace explains, mallard / primary tier
EXPECTED = {"intrinsic": {"B": 48, "B_clean_strong": 27, "B_clean_all": 15},
            "biocide_metal": {"B": 85, "B_clean_strong": 59, "B_clean_all": 21}}
WEAK_READ_BAND = (1, 5)  # "1 to 5 blank reads": below the >= 6 reads that alone make a flag strong


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs):
    return ";".join(sorted(set(xs), key=str.lower))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main():
    if len(sys.argv) != 3 or not sys.argv[1].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(sys.argv[1][1:]))
    out_dir = sys.argv[2].rstrip("/")
    os.makedirs(out_dir, exist_ok=True)

    cr = ContigRules.from_block(S["contig_rules"])
    cr.assert_not_public_write(out_dir)
    versions = cr.versions()
    clean_versions = [v for v in versions if v != "B"]
    res = S["results"].rstrip("/")

    # ---------- animals: the 60, then the mallard subset -------------------------------------------
    animals = {}
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        if r["host_group"] != "blank":
            animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
    if len(animals) != N_ANIMALS:
        sys.exit(f"expected {N_ANIMALS} animals, found {len(animals)}")
    runs = sorted((r for r, (h, _) in animals.items() if h == HOST), key=lambda x: animals[x][1])
    print(f"{len(runs)} mallard animals of the {len(animals)}")

    # ---------- bins: contig -> bin, and the version keep flag -------------------------------------
    bins509 = cr.analysis_bin_ids()
    if len(bins509) != N_BINS:
        sys.exit(f"expected {N_BINS} analysis bins, found {len(bins509)}")
    cr.all_bin_ids()
    bin_of = {}
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
        run = fa.split("/")[-3]
        if run not in runs:
            continue
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in bins509:
            continue
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = bin_id
    bin_kept = {(v, b): cr.keep_bin(v, b) for v in versions for b in bins509}

    # bin genus: set B is the bacteria-only column family of bin_function_table
    bin_genus = {}
    for r in rd(S["contig_rules"]["bins"]["analysis_bins"]):
        bin_genus[r["bin_id"]] = (r.get("gtdb_genus_bacteria_only") or r.get("gtdb_genus") or "",
                                  r.get("kraken2_majority_genus_bacteria_only")
                                  or r.get("kraken2_majority_genus") or "")

    # ---------- the curated intrinsic / biocide-metal call sets ------------------------------------
    # curated[category][run][unit] = {contig, ...}; exactly the rule of resistome_contig_rules.py
    curated = {c: defaultdict(lambda: defaultdict(set)) for c, _ in CATEGORIES}
    wanted_cats = {c for c, _ in CATEGORIES}
    for r in rd(f"{res}/resistome_curated/hits.tsv"):
        run = r["run_accession"]
        if r["route"] != "contigs" or run not in runs or r["bacteria_only"] != "1":
            continue
        if r["curated_category"] in wanted_cats:
            curated[r["curated_category"]][run][r["gene_unit"]].add(r["contig"])

    # ---------- contig length and domain, from the assemblies themselves ---------------------------
    wanted = {(run, c) for cat in wanted_cats for run, units in curated[cat].items()
              for cs in units.values() for c in cs}
    contig_bp, contig_dom = {}, {}
    asm = S["assembly_dir"].rstrip("/")
    for run in runs:
        for contig, (dom, _g, _n, _t, bp) in contig_domains(asm, run).items():
            if (run, contig) in wanted:
                contig_bp[(run, contig)] = bp
                contig_dom[(run, contig)] = dom
    missing = [k for k in wanted if k not in contig_bp]
    if missing:
        sys.exit(f"{len(missing)} called contigs have no assembly length, e.g. {missing[:3]}")

    def keeps(version, run, contig):
        return cr.keep_contig(version, run, contig, contig_dom[(run, contig)],
                              contig_bp[(run, contig)], PRIMARY_TIER)

    # ---------- reproduce the Table 4 figures before explaining them -------------------------------
    # surviving[(category, version)] = {unit -> {(run, contig), ...}} over the mallard animals
    surviving = {}
    for cat, _q in CATEGORIES:
        for v in versions:
            units = defaultdict(set)
            for run in runs:
                for unit, contigs in curated[cat].get(run, {}).items():
                    good = {c for c in contigs if keeps(v, run, c)}
                    if good:
                        units[unit] |= {(run, c) for c in good}
            surviving[(cat, v)] = units
    problems = []
    for cat, _q in CATEGORIES:
        for v in versions:
            got, want = len(surviving[(cat, v)]), EXPECTED[cat][v]
            if got != want:
                problems.append(f"{cat} {v}: {got} distinct mallard gene units, Table 4 of e2714fd says {want}")
    if problems:
        sys.exit("the rebuild does not reproduce Table 4, nothing written:\n  " + "\n  ".join(problems))
    print("reproduced Table 4 (mallard, primary tier) for every category and version")

    # ---------- the blank evidence of every contig the trace touches -------------------------------
    blank = {}
    with gzip.open(S["contig_rules"]["blank_similar"]["table"], "rt", newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            key = (r["run_accession"], r["contig"])
            if key in wanted:
                blank[key] = r

    # ---------- the lost units, contig by contig ---------------------------------------------------
    trace_cols = ["category", "version", "version_label", "gene_unit", "host_group", "run_accession",
                  "sample_id", "contig", "contig_bp", "depth", "bin", "in_analysis_bin", "bin_gtdb_genus",
                  "bin_kraken2_majority_genus", "contig_kraken2_genus", "grade", "flagged_by",
                  "blank_read_total", "blank_kmer_share", "kept_B", "kept_B_clean_strong",
                  "kept_B_clean_all", "first_version_that_drops_it", "dropped_because", "note"]
    trace, lost_units = [], {}
    for cat, _q in CATEGORIES:
        for v in clean_versions:
            lost = sorted(set(surviving[(cat, "B")]) - set(surviving[(cat, v)]), key=str.lower)
            lost_units[(cat, v)] = lost
            for unit in lost:
                for run, contig in sorted(surviving[(cat, "B")][unit]):
                    b = blank.get((run, contig), {})
                    bin_id = bin_of.get((run, contig), "")
                    first = next((x for x in versions if not keeps(x, run, contig)), "")
                    grade = cr.blank_grade(run, contig)
                    if bin_id and not bin_kept.get((v, bin_id), True):
                        why = f"its bin {bin_id} is dropped by the bin rule"
                    elif grade != "none":
                        why = f"the contig is flagged {grade} ({b.get('flagged_by', '')})"
                    else:
                        why = "not dropped in this version"
                    trace.append({
                        "category": cat, "version": v, "version_label": cr.version_label(v),
                        "gene_unit": unit, "host_group": HOST_LABEL, "run_accession": run,
                        "sample_id": animals[run][1], "contig": contig,
                        "contig_bp": contig_bp[(run, contig)], "depth": b.get("depth", ""),
                        "bin": bin_id or (b.get("bin", "") if b.get("bin", "") not in ("", "NA") else "") or "unbinned",
                        "in_analysis_bin": "yes" if bin_id else "no",
                        "bin_gtdb_genus": bin_genus.get(bin_id, ("", ""))[0],
                        "bin_kraken2_majority_genus": bin_genus.get(bin_id, ("", ""))[1],
                        "contig_kraken2_genus": b.get("kraken2_genus", ""),
                        "grade": grade, "flagged_by": b.get("flagged_by", ""),
                        "blank_read_total": b.get("blank_read_total", "0"),
                        "blank_kmer_share": b.get("blank_kmer_share", ""),
                        "kept_B": "yes" if keeps("B", run, contig) else "no",
                        "kept_B_clean_strong": "yes" if keeps("B_clean_strong", run, contig) else "no",
                        "kept_B_clean_all": "yes" if keeps("B_clean_all", run, contig) else "no",
                        "first_version_that_drops_it": first, "dropped_because": why, "note": ""})
    write_tsv(f"{out_dir}/mallard_intrinsic_drop_trace.tsv", trace_cols, trace)

    # ---------- grouped by the bin the contigs sit in ----------------------------------------------
    bin_cols = ["category", "version", "version_label", "bin", "run_accession", "sample_id",
                "bin_gtdb_genus", "bin_kraken2_majority_genus", "bin_dropped_by_bin_rule",
                "lost_gene_units_n", "lost_gene_units", "contigs_n", "contigs_bp", "blank_read_total",
                "grades", "blank_reads_per_mb", "blank_covered_share_of_bin",
                "ribosomal_fold_enrichment", "ribosomal_fisher_p", "genes_touched_by_blank_reads",
                "ribosomal_evidence", "note"]
    ribo = {}
    ribo_path = os.path.join(os.path.dirname(S["contig_rules"]["bins"]["per_bin_measures"]["table"]),
                             "ribosomal_enrichment.tsv")
    if os.path.exists(ribo_path):
        ribo = {r["bin"]: r for r in rd(ribo_path)}
    covered = defaultdict(list)
    cov_path = os.path.join(os.path.dirname(ribo_path), "covered_genes.tsv")
    if os.path.exists(cov_path):
        for r in rd(cov_path):
            covered[r["bin"]].append(f"{r['preferred_name'] or r['description']}({r['genes_overlapped']})")
    brows = []
    groups = defaultdict(list)
    for t in trace:
        groups[(t["category"], t["version"], t["bin"], t["run_accession"])].append(t)
    for (cat, v, bin_id, run), ts in sorted(groups.items()):
        info = {}
        try:
            info = cr.bin_info(bin_id)
        except ValueError:
            pass
        r = ribo.get(bin_id, {})
        if r:
            ev = (f"{r['ribosomal_protein_genes_touched']} of {r['genes_touched_by_blank_reads']} genes "
                  f"touched by blank reads are ribosomal proteins "
                  f"({r['ribosomal_fold_enrichment']}x, Fisher p {r['fisher_p_one_sided']})")
        else:
            ev = "the 357d2b0 bin audit did not measure this bin"
        brows.append({
            "category": cat, "version": v, "version_label": cr.version_label(v), "bin": bin_id,
            "run_accession": run, "sample_id": ts[0]["sample_id"],
            "bin_gtdb_genus": ts[0]["bin_gtdb_genus"],
            "bin_kraken2_majority_genus": ts[0]["bin_kraken2_majority_genus"],
            "bin_dropped_by_bin_rule": "yes" if bin_id in bins509 and cr.bin_dropped_by_rule(bin_id) else "no",
            "lost_gene_units_n": len({t["gene_unit"] for t in ts}),
            "lost_gene_units": j(t["gene_unit"] for t in ts),
            "contigs_n": len({t["contig"] for t in ts}),
            "contigs_bp": sum(int(d[1]) for d in {(x["contig"], x["contig_bp"]) for x in ts}),
            "blank_read_total": sum(int(d[1] or 0)
                                    for d in {(x["contig"], x["blank_read_total"]) for x in ts}),
            "grades": j(t["grade"] for t in ts),
            "blank_reads_per_mb": info.get("blank_reads_per_mb", "NA"),
            "blank_covered_share_of_bin": info.get("blank_covered_share_of_bin", "NA"),
            "ribosomal_fold_enrichment": info.get("ribosomal_fold_enrichment", "NA"),
            "ribosomal_fisher_p": info.get("ribosomal_fisher_p", "NA"),
            "genes_touched_by_blank_reads": r.get("genes_touched_by_blank_reads", "NA"),
            "ribosomal_evidence": ev,
            "note": ("blank reads of this bin overlap: " + j(covered[bin_id])) if covered.get(bin_id) else ""})
    write_tsv(f"{out_dir}/mallard_intrinsic_drop_bins.tsv", bin_cols, brows)

    # ---------- the summary the author asked for ---------------------------------------------------
    srows = []
    for cat, q in CATEGORIES:
        srows.append({"question": f"{cat}: the Table 4 figures this trace explains",
                      "answer": " -> ".join(f"{cr.version_label(v)} {len(surviving[(cat, v)])}"
                                            for v in versions),
                      "scope": f"{HOST_LABEL}, primary tier (>= 1.5 kb), distinct gene units at contig level",
                      "evidence": "rebuilt from resistome_curated/hits.tsv; equals table4_contig_rules.tsv"})
    lo, hi = WEAK_READ_BAND
    for cat, _q in CATEGORIES:
        for v in clean_versions:
            lost = lost_units[(cat, v)]
            per_unit = defaultdict(list)
            for t in trace:
                if t["category"] == cat and t["version"] == v:
                    per_unit[t["gene_unit"]].append(t)
            band = [u for u in lost
                    if per_unit[u] and all(lo <= int(t["blank_read_total"] or 0) <= hi for t in per_unit[u])]
            any_band = [u for u in lost
                        if any(lo <= int(t["blank_read_total"] or 0) <= hi for t in per_unit[u])]
            srows.append({
                "question": f"{cat}: gene units in B but not in {cr.version_label(v)}",
                "answer": f"{len(lost)} of {len(surviving[(cat, 'B')])}: {j(lost)}",
                "scope": f"{HOST_LABEL}, primary tier", "evidence": "mallard_intrinsic_drop_trace.tsv"})
            srows.append({
                "question": f"{cat}: of those, units whose every carrying contig has {lo}-{hi} blank reads",
                "answer": f"{len(band)} ({j(band)})" if band else "0",
                "scope": f"{HOST_LABEL}, primary tier",
                "evidence": f"blank_read_total of every contig of the unit is between {lo} and {hi}"})
            srows.append({
                "question": f"{cat}: of those, units with at least one contig at {lo}-{hi} blank reads",
                "answer": f"{len(any_band)} ({j(any_band)})" if any_band else "0",
                "scope": f"{HOST_LABEL}, primary tier", "evidence": "mallard_intrinsic_drop_trace.tsv"})
    # why the fall is so large: how concentrated the mallard catalogue is in one animal and one bin
    for cat, _q in CATEGORIES:
        units_b = surviving[(cat, "B")]
        carriers = defaultdict(set)
        for unit, places in units_b.items():
            for run, _c in places:
                carriers[unit].add(run)
        srows.append({
            "question": f"{cat}: how many mallard animals carry each gene unit in B",
            "answer": (f"{len(units_b)} units over {len({r for us in carriers.values() for r in us})} of "
                       f"{len(runs)} animals; "
                       f"{sum(1 for u in units_b if len(carriers[u]) == 1)} units sit in one animal only"),
            "scope": f"{HOST_LABEL}, primary tier",
            "evidence": "rebuilt call set, carriers counted per gene unit"})
        top = max({r for us in carriers.values() for r in us},
                  key=lambda r: sum(1 for u in units_b if r in carriers[u]))
        only_top = [u for u in units_b if carriers[u] == {top}]
        srows.append({
            "question": f"{cat}: the single animal the catalogue depends on",
            "answer": (f"{animals[top][1]} ({top}) carries "
                       f"{sum(1 for u in units_b if top in carriers[u])} of {len(units_b)} units, "
                       f"{len(only_top)} of them found in no other mallard"),
            "scope": f"{HOST_LABEL}, primary tier",
            "evidence": "this concentration is why removing its contigs removes most of the catalogue"})
    traced_bins = {t["bin"] for t in trace if t["in_analysis_bin"] == "yes"}
    measured = sorted(b for b in traced_bins if b in ribo)
    for b in measured:
        r = ribo[b]
        srows.append({
            "question": f"do the blank reads of {b} sit on ribosomal or other conserved genes",
            "answer": (f"{r['ribosomal_protein_genes_touched']} of the "
                       f"{r['genes_touched_by_blank_reads']} genes its blank reads touch are ribosomal "
                       f"proteins ({r['ribosomal_fold_enrichment']}x the bin's own "
                       f"{r['ribosomal_protein_genes']}/{r['genes_in_bin']} share, Fisher p "
                       f"{r['fisher_p_one_sided']}); the other "
                       f"{int(r['genes_touched_by_blank_reads']) - int(r['ribosomal_protein_genes_touched'])} "
                       "are ordinary conserved housekeeping genes, e.g. " + j(covered.get(b, ["none listed"]))),
            "scope": (f"the whole bin's {r['blank_read_alignments']} blank-read alignments, NOT split by "
                      "contig or by flag grade, so it cannot be restricted to the 1-5 read contigs"),
            "evidence": "docs/blank_similar_bins_check/ribosomal_enrichment.tsv and covered_genes.tsv"})
    unmeasured = sorted(b for b in traced_bins if b not in ribo)
    srows.append({
        "question": "bins carrying the lost units that the blank-read gene audit never measured",
        "answer": j(unmeasured) if unmeasured else "none",
        "scope": f"{len(traced_bins)} analysis bins carry the lost units",
        "evidence": "the 357d2b0 audit measured 14 bins only; no per-contig gene-level table exists"})
    write_tsv(f"{out_dir}/mallard_intrinsic_drop_summary.tsv",
              ["question", "answer", "scope", "evidence"], srows)


if __name__ == "__main__":
    main()
