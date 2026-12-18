"""Every Supplementary Note 1 number that no released table prints, recomputed from the
released S1, S2, S3b, S3d and S4 tables and the carry-over species list. One row per number; long format.
usage: s3d_note1_numbers.py S1 S2 S3b S3d S4 excluded_species out.tsv"""
import csv, statistics as st, sys
s1, s2, s3b, s3d, s4, exc, out = sys.argv[1:8]
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
S1 = [r for r in rd(s1) if r["group"] == "sample"]; S2 = rd(s2); S3B = rd(s3b); S3D = rd(s3d); S4 = rd(s4); EX = rd(exc)
HOSTS = [("Mallard", "mallards"), ("Nathusius bat", "bats"), ("Black bird", "blackbirds"), ("Wood pigeon", "wood pigeons")]
A2 = [r for r in S2 if r["host"] != "missing"]
rows = []
def add(qid, quantity, scope, value, unit, source, derivation):
    rows.append(dict(number_id=qid, quantity=quantity, scope=scope, value=value, unit=unit, source_table=source,
                     derivation=derivation))
f = lambda rs, c: [float(r[c]) for r in rs]
def rng(qid, q, scope, vals, unit, src, col, scale=1.0, nd=4):
    add(qid + "_min", q + ", minimum", scope, round(min(vals) * scale, nd), unit, src, f"min of {col}")
    add(qid + "_max", q + ", maximum", scope, round(max(vals) * scale, nd), unit, src, f"max of {col}")
# S2: sequencing quality (60 animal runs unless stated)
for c, q in [("q30_share_before_qc", "Q30 base share before QC"), ("q30_share_after_qc", "Q30 base share after QC"),
             ("gc_content_before_qc", "GC content before QC"), ("duplication_rate", "duplication rate"),
             ("adapter_trimmed_read_share", "adapter-trimmed read share"), ("trimming_loss_share", "reads removed by QC")]:
    rng("s2_" + c, q, "60 animals", f(A2, c), "%", "S2", c, 100, 2)
add("s2_adapter_median_62", "adapter-trimmed read share, median", "62 runs (blanks included)",
    round(st.median(f(S2, "adapter_trimmed_read_share")) * 100, 2), "%", "S2", "median of adapter_trimmed_read_share")
add("s2_adapter_median_60", "adapter-trimmed read share, median", "60 animals",
    round(st.median(f(A2, "adapter_trimmed_read_share")) * 100, 2), "%", "S2", "median of adapter_trimmed_read_share")
for h, lab in HOSTS:
    hr = [r for r in A2 if r["host"] == h]
    add(f"s2_trim_median_{lab}", "reads removed by QC, median", lab, round(st.median(f(hr, "trimming_loss_share")) * 100, 2),
        "%", "S2", "median of trimming_loss_share")
    if h == "Wood pigeon":
        rng("s2_adapter_wood_pigeon", "adapter-trimmed read share", lab, f(hr, "adapter_trimmed_read_share"), "%", "S2",
            "adapter_trimmed_read_share", 100, 2)
add("s2_runs", "sequencing runs", "62 runs", len(S2), "runs", "S2", "rows")
add("s2_mean_read_length", "mean read length before QC", "62 runs",
    round(sum(f(S2, "raw_bases_gbp")) * 1e9 / (2 * sum(f(S2, "raw_read_pairs"))), 1), "bases", "S2",
    "sum raw_bases_gbp x 1e9 / (2 x sum raw_read_pairs); raw_bases_gbp has 3 decimals")
# S1: contigs and bins
add("s1_contigs_animals", "contigs", "60 animals", int(sum(f(S1, "contigs"))), "contigs", "S1", "sum of contigs")
for h, lab in HOSTS + [(None, "60 animals")]:
    hr = [r for r in S1 if h is None or r["host"] == h]
    add(f"s1_contigs_ge_1500_{lab.replace(' ', '_')}", "contigs of at least 1.5 kb, total", lab,
        int(sum(f(hr, "contigs_ge_1500bp"))), "contigs", "S1", "sum of contigs_ge_1500bp")
    if h in ("Black bird", "Wood pigeon"):
        add(f"s1_with_bins_{lab.replace(' ', '_')}", "samples with at least one bacterial analysis bin", lab,
            f"{sum(float(r['bins_bacterial_analysis_set']) > 0 for r in hr)} of {len(hr)}", "samples", "S1",
            "bins_bacterial_analysis_set > 0")
add("s1_min_bins_mallard_bat", "fewest bacterial analysis bins in a mallard or bat", "mallards and bats",
    int(min(f([r for r in S1 if r["host"] in ("Mallard", "Nathusius bat")], "bins_bacterial_analysis_set"))), "bins", "S1",
    "min of bins_bacterial_analysis_set")
# S3b: contig domains (level host_group, length class all)
hg = [r for r in S3B if r["level"] == "host_group" and r["length_class"] == "all"]
tot = lambda rs, doms, c="contigs": sum(float(r[c]) for r in rs if r["domain"] in doms)
ALL = ("bacteria", "unclassified", "eukaryota", "archaea", "viruses")
an = [r for r in hg if r["name"] in [h for h, _ in HOSTS]]
for d in ("eukaryota", "archaea", "viruses"):
    add(f"s3b_{d}_contigs", f"{d} contigs", "60 animals", int(tot(an, (d,))), "contigs", "S3b", "host_group rows, length class all")
nb = tot(an, ("eukaryota", "archaea", "viruses")); alln = tot(an, ALL)
add("s3b_nonbacterial_contigs", "eukaryotic, archaeal or viral contigs", "60 animals", int(nb), "contigs", "S3b", "sum of the three")
add("s3b_nonbacterial_share", "share of contigs labelled eukaryotic, archaeal or viral", "60 animals", round(100 * nb / alln, 2),
    "%", "S3b", "non-bacterial classified contigs / all contigs")
for h, lab in HOSTS:
    hr = [r for r in an if r["name"] == h]
    add(f"s3b_nonbacterial_share_{lab.replace(' ', '_')}", "share of contigs labelled eukaryotic, archaeal or viral", lab,
        round(100 * tot(hr, ("eukaryota", "archaea", "viruses")) / tot(hr, ALL), 2), "%", "S3b", "as above, per host group")
add("s3b_unclassified_contig_share", "unclassified share of contigs", "60 animals",
    round(100 * tot(an, ("unclassified",)) / alln, 1), "%", "S3b", "unclassified contigs / all contigs")
g5 = [r for r in S3B if r["level"] == "host_group" and r["length_class"] in ("5000-9999", ">=10000") and r["name"] in [h for h, _ in HOSTS]]
add("s3b_unclassified_contig_share_ge5kb", "unclassified share of contigs of at least 5 kb", "60 animals",
    round(100 * tot(g5, ("unclassified",)) / tot(g5, ALL), 1), "%", "S3b", "length classes 5000-9999 and >=10000")
# S4: bins
q = lambda c, v: [r for r in S4 if r[c] == v]
add("s4_bins", "bins", "all hosts", len(S4), "bins", "S4", "rows")
for h, lab in HOSTS:
    add(f"s4_bins_{lab.replace(' ', '_')}", "bins", lab, sum(r["host"] == h for r in S4), "bins", "S4", "rows by host")
add("s4_gtdb_bacteria", "bins GTDB-Tk places in Bacteria", "all hosts", len(q("gtdb_domain", "Bacteria")), "bins", "S4", "gtdb_domain")
add("s4_gtdb_archaea", "bins GTDB-Tk places in Archaea", "all hosts", len(q("gtdb_domain", "Archaea")), "bins", "S4", "gtdb_domain")
ex = [r for r in S4 if r["eukaryotic_flag"] == "yes" or (r["archaeal_flag"] == "yes" and r["low_quality_flag"] != "yes")]
add("s4_excluded_nonbacterial", "bins excluded as non-bacterial", "analysis set", len(ex), "bins", "S4",
    "eukaryotic_flag = yes or archaeal_flag = yes, low-quality bins left out")
add("s4_excluded_archaeal", "of them archaeal", "analysis set", sum(r["gtdb_domain"] == "Archaea" for r in ex), "bins", "S4", "gtdb_domain")
eb = [r for r in ex if r["gtdb_domain"] == "Bacteria"]
add("s4_excluded_bacterial_domain", "of them placed in Bacteria", "analysis set", len(eb), "bins", "S4", "gtdb_domain")
for fam in sorted({r["gtdb_family"] for r in eb}):
    add(f"s4_excluded_{fam}", f"of them in {fam}", "analysis set", sum(r["gtdb_family"] == fam for r in eb), "bins", "S4", "gtdb_family")
add("s4_low_quality", "low-quality bins", "all hosts", len(q("quality", "low")), "bins", "S4", "quality = low")
ab = [r for r in S4 if r["analysis_set"] == "yes" and r["bacterial"] == "yes"]
add("s4_bacterial_analysis", "bacterial analysis bins", "all hosts", len(ab), "bins", "S4", "analysis_set = yes and bacterial = yes")
add("s4_bacterial_analysis_ge70", "of them at least 70% complete", "all hosts", sum(float(r["checkm2_completeness"]) >= 70 for r in ab),
    "bins", "S4", "checkm2_completeness >= 70")
# S3d: read-level blank removal
si = lambda c: sum(int(r[c]) for r in S3D)
add("s3d_pairs", "host-free read pairs", "60 animals", si("host_free_pairs"), "pairs", "S3d", "sum of host_free_pairs")
add("s3d_pairs_removed", "read pairs removed", "60 animals", si("pairs_removed"), "pairs", "S3d", "sum of pairs_removed")
add("s3d_pct_removed", "read pairs removed", "60 animals", round(100 * si("pairs_removed") / si("host_free_pairs"), 4), "%", "S3d",
    "sum of pairs_removed / sum of host_free_pairs")
rng("s3d_pct_removed_animal", "read pairs removed per animal", "60 animals", f(S3D, "pct_pairs_removed"), "%", "S3d", "pct_pairs_removed")
add("s3d_candidates", "candidate pairs", "60 animals", si("candidate_pairs"), "pairs", "S3d", "sum of candidate_pairs")
add("s3d_candidates_kept", "candidate pairs kept (match the animal's own bins)", "60 animals", si("candidate_pairs_matching_own_bins"),
    "pairs", "S3d", "sum of candidate_pairs_matching_own_bins")
add("s3d_max_cell_fall", "largest fall of cell equivalents", "60 animals",
    round(100 * max(1 - float(r["cell_equivalents_after"]) / float(r["cell_equivalents_before"]) for r in S3D), 2), "%", "S3d",
    "max of 1 - cell_equivalents_after / cell_equivalents_before")
for h, lab in HOSTS:
    hr = [r for r in S3D if r["host"] == h]
    for state in ("before", "after"):
        v = f(hr, f"cell_equivalents_{state}")
        add(f"s3d_cells_{state}_median_{lab.replace(' ', '_')}", f"cell equivalents {state} removal, median", lab, round(st.median(v), 2), "cells", "S3d", f"cell_equivalents_{state}")
        rng(f"s3d_cells_{state}_{lab.replace(' ', '_')}", f"cell equivalents {state} removal", lab, v, "cells", "S3d", f"cell_equivalents_{state}", 1, 2)
    load = [float(r["cell_equivalents_after"]) / (int(r["pairs_after"]) / 1e6) for r in hr]
    add(f"s3d_load_per_million_median_{lab.replace(' ', '_')}", "cell equivalents per million host-free pairs after removal, median", lab,
        round(st.median(load), 2), "cells per million pairs", "S3d", "cell_equivalents_after / (pairs_after / 1e6)")
    rng(f"s3d_load_per_million_{lab.replace(' ', '_')}", "cell equivalents per million host-free pairs after removal", lab, load,
        "cells per million pairs", "S3d", "cell_equivalents_after / (pairs_after / 1e6)", 1, 2)
for b in ("Blank2", "Blank3"):
    add(f"excluded_species_{b}", "carry-over species left out of the blank reference", b, sum(r["blank"] == b for r in EX),
        "species", "S3d part excluded_species", "rows by blank")
with open(out, "w", encoding="utf-8", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(len(rows), "rows")
