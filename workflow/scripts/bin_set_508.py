"""The 508-bin analysis set: S1, S4, S5a and S14 versions and the filtered bin function table (rule `bin_set_508`).

The project-wide bacterial analysis set becomes 508 bins: the 509 bacterial analysis bins minus every bin the
contig-rules bin rule drops (`contig_rules.bins.drop_rule`, v5: >= 500 blank reads per Mb, an asm5 alignment to a
blank contig and >= 10 % of the bin's set B bases on blank-similar contigs). That rule drops exactly
SRR31861027__bin.2; the script fails if it drops anything else.

- S4_bins_508.tsv: S4 with `analysis_set` = no for the dropped bin, plus `analysis_set_exclusion_reason`
  (low_quality / blank_similar_bin_rule, empty when in the set), `blank_reads_per_mb` and
  `blank_similar_bp_share` for every bin. Every other column is copied unchanged.
- S1_samples_508.tsv: S1 with `bins_analysis_set` recounted from S4_bins_508, plus `bins_bacterial_analysis_set`
  (bins of the 508 set) and `blank_similar_bp_share` (share of the animal's set B bases >= 1.5 kb on blank-similar
  contigs, results/blank_similar_contigs/by_animal.tsv). Every other column is copied unchanged.
- S5a_bin_function_508.tsv and S14_pathogen_species_bins_508.tsv: the rows of S5a and S14 in the 508 set.
- bin_function_table_508.tsv: results/bin_function_table/bin_function_table.tsv restricted to the 508 set, the input
  of function_summary_508.
- bin_counts_508.tsv: docs/bin_counts.tsv recounted on S4_bins_508 with a `blank_similar_bin_rule` step.

usage: bin_set_508.py <settings json file> <out S4> <out S4 columns> <out S1> <out S1 columns> <out S5a> <out S14>
                      <out bin function table> <out bin counts>
"""
import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules  # noqa: E402

(settings_path, out_s4, out_s4_cols, out_s1, out_s1_cols, out_s5a, out_s14, out_bft,
 out_counts) = sys.argv[1:10]
with open(settings_path) as fh:
    S = json.load(fh)
EXPECTED_BINS = int(S["expected_bins"])
EXPECTED_DROPPED = sorted(S["expected_dropped"])
REASON_LOW = "low_quality"
REASON_BLANK = "blank_similar_bin_rule"


def rd(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return reader.fieldnames, list(reader)


def write(path, fields, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def insert_after(fields, anchor, new):
    i = fields.index(anchor) + 1
    return fields[:i] + new + fields[i:]


cr = ContigRules.from_block(S["contig_rules"])

# ---------------------------------------------------------------- S4
s4_fields, s4 = rd(S["s4"])
dropped = sorted(r["bin_id"] for r in s4 if r["analysis_set"] == "yes" and r["bacterial"] == "yes"
                 and cr.bin_dropped_by_rule(r["bin_id"]))
if dropped != EXPECTED_DROPPED:
    sys.exit(f"bin rule drops {dropped}, expected {EXPECTED_DROPPED}")
for r in s4:
    info = cr.bin_info(r["bin_id"])
    if r["bin_id"] in dropped:
        r["analysis_set"] = "no"
        reason = REASON_BLANK
    elif r["analysis_set"] == "no":
        if r["low_quality_flag"] != "yes":
            sys.exit(f"{r['bin_id']}: outside the analysis set but not low quality")
        reason = REASON_LOW
    else:
        reason = ""
    r["analysis_set_exclusion_reason"] = reason
    r["blank_reads_per_mb"] = f"{info['blank_reads_per_mb']:.2f}"
    r["blank_similar_bp_share"] = f"{cr.bin_blank_bp_share(r['bin_id']):.4f}"
new_s4_cols = ["analysis_set_exclusion_reason", "blank_reads_per_mb", "blank_similar_bp_share"]
s4_out_fields = insert_after(s4_fields, "analysis_set", new_s4_cols)
write(out_s4, s4_out_fields, s4)
set508 = {r["bin_id"] for r in s4 if r["analysis_set"] == "yes" and r["bacterial"] == "yes"}
if len(set508) != EXPECTED_BINS:
    sys.exit(f"{len(set508)} bacterial analysis bins, expected {EXPECTED_BINS}")

_, s4_cols = rd(S["s4_columns"])
cols_out = []
for c in s4_cols:
    if c["column"] == "analysis_set":
        c = {**c, "description": "yes when the bin is in the analysis set: high or medium quality and not dropped "
             "by the blank-similar bin rule (`analysis_set_exclusion_reason`). The bacterial analysis set used by "
             f"every bin analysis is `analysis_set` yes and `bacterial` yes ({EXPECTED_BINS} bins).",
             "source": "results/stage3m_binning/analysis/all/bins.tsv; contig_rules.bins.drop_rule"}
    cols_out.append(c)
    if c["column"] == "analysis_set":
        cols_out += [
            {"column": "analysis_set_exclusion_reason",
             "description": f"Why the bin is outside the analysis set: `{REASON_LOW}` (CheckM2 low quality) or "
             f"`{REASON_BLANK}` (contig rules v5 bin rule: >= 500 blank reads per Mb, an asm5 alignment to a blank "
             "contig and >= 10 % of its set B bases on blank-similar contigs); empty for bins in the set.",
             "source": "this table; config contig_rules.bins.drop_rule"},
            {"column": "blank_reads_per_mb",
             "description": "Extraction-blank reads (Blank2 + Blank3) aligned to the bin's contigs per Mb of bin "
             "sequence (set B, >= 1.5 kb).",
             "source": "docs/blank_similar_bins_check/drop_rules_all_bins.tsv `blank_reads_per_Mb`"},
            {"column": "blank_similar_bp_share",
             "description": "Share (0-1) of the bin's set B bases (>= 1.5 kb) on contigs flagged blank-similar; "
             "0 when the bin has no flagged contig.",
             "source": "results/blank_similar_contigs/contig_table.tsv.gz `bin_blank_similar_bp_share_b`"},
        ]
if [c["column"] for c in cols_out] != s4_out_fields:
    sys.exit("S4 column dictionary and table columns disagree")
write(out_s4_cols, ["column", "description", "source"], cols_out)

# ---------------------------------------------------------------- S1
s1_fields, s1 = rd(S["s1"])
by_run_all, by_run_bact = {}, {}
for r in s4:
    if r["analysis_set"] == "yes":
        by_run_all[r["run_accession"]] = by_run_all.get(r["run_accession"], 0) + 1
        if r["bacterial"] == "yes":
            by_run_bact[r["run_accession"]] = by_run_bact.get(r["run_accession"], 0) + 1
_, animal_rows = rd(S["blank_by_animal"])
share = {r["run_accession"]: float(r["flagged_mb"]) / float(r["mb"])
         for r in animal_rows if r["contig_set"] == S["blank_by_animal_contig_set"]}
for r in s1:
    run = r["run_accession"]
    if r["bins_analysis_set"] == "":
        # the blanks are not binned
        r["bins_bacterial_analysis_set"] = ""
    else:
        r["bins_analysis_set"] = str(by_run_all.get(run, 0))
        r["bins_bacterial_analysis_set"] = str(by_run_bact.get(run, 0))
    if r["group"] == "sample":
        if run not in share:
            sys.exit(f"{run}: no blank-similar share")
        r["blank_similar_bp_share"] = f"{share[run]:.4f}"
    else:
        r["blank_similar_bp_share"] = ""
s1_out_fields = insert_after(s1_fields, "bins_analysis_set", ["bins_bacterial_analysis_set"]) + [
    "blank_similar_bp_share"]
write(out_s1, s1_out_fields, s1)
if sum(int(r["bins_bacterial_analysis_set"] or 0) for r in s1) != EXPECTED_BINS:
    sys.exit("S1 bacterial analysis bins do not add up")

_, s1_cols = rd(S["s1_columns"])
cols_out = []
for c in s1_cols:
    if c["column"] == "bins_analysis_set":
        c = {**c, "description": "High + medium bins not dropped by the blank-similar bin rule: the analysis set "
             "(S4_bins_508 `analysis_set`), non-bacterial bins included.",
             "source": "supplement/S4_bins_508.tsv `analysis_set`"}
    cols_out.append(c)
    if c["column"] == "bins_analysis_set":
        cols_out.append({"column": "bins_bacterial_analysis_set",
                         "description": f"Bins of the bacterial analysis set ({EXPECTED_BINS} bins over all "
                         "animals) that every bin analysis uses; empty for the blanks.",
                         "source": "supplement/S4_bins_508.tsv `analysis_set` and `bacterial`"})
cols_out.append({"column": "blank_similar_bp_share",
                 "description": "Share (0-1) of the animal's set B bases (Kraken2 bacteria + unclassified contigs "
                 ">= 1.5 kb) on contigs flagged blank-similar; empty for the blanks.",
                 "source": "results/blank_similar_contigs/by_animal.tsv `flagged_mb` / `mb`, contig set "
                 f"{S['blank_by_animal_contig_set']}"})
if [c["column"] for c in cols_out] != s1_out_fields:
    sys.exit("S1 column dictionary and table columns disagree")
write(out_s1_cols, ["column", "description", "source"], cols_out)

# ---------------------------------------------------------------- S5a, S14, bin function table


def subset(src, out, expected_dropped):
    fields, rows = rd(src)
    kept = [r for r in rows if r["bin_id"] in set508]
    gone = sorted(r["bin_id"] for r in rows if r["bin_id"] not in set508)
    if gone != expected_dropped:
        sys.exit(f"{src}: rows outside the 508 set {gone}, expected {expected_dropped}")
    write(out, fields, kept)
    print(f"{src}: {len(rows)} -> {len(kept)} rows")
    return kept


if len(subset(S["s5a"], out_s5a, EXPECTED_DROPPED)) != EXPECTED_BINS:
    sys.exit("S5a does not cover the 508 set")
subset(S["s14"], out_s14, [])
if len(subset(S["bin_function_table"], out_bft, EXPECTED_DROPPED)) != EXPECTED_BINS:
    sys.exit("bin function table does not cover the 508 set")

# ---------------------------------------------------------------- bin counts
_, old_counts = rd(S["bin_counts"])
STEPS = [
    ("bins_all", lambda r: True),
    ("low_quality", lambda r: r["low_quality_flag"] == "yes"),
    ("blank_similar_bin_rule", lambda r: r["analysis_set_exclusion_reason"] == REASON_BLANK),
    ("analysis_set", lambda r: r["analysis_set"] == "yes"),
    ("non_bacterial", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "no"),
    ("bacterial_analysis_set", lambda r: r["analysis_set"] == "yes" and r["bacterial"] == "yes"),
]
counts = []
for hg in sorted({r["host_group"] for r in s4}) + ["all_hosts"]:
    sub = s4 if hg == "all_hosts" else [r for r in s4 if r["host_group"] == hg]
    counts.append({"host_group": hg, **{n: sum(1 for r in sub if f(r)) for n, f in STEPS}})
write(out_counts, ["host_group", *[n for n, _ in STEPS]], counts)
for old, new in zip(old_counts, counts):
    print(f"{new['host_group']}: analysis set {old['analysis_set']} -> {new['analysis_set']}, bacterial "
          f"{old['bacterial_analysis_set']} -> {new['bacterial_analysis_set']}")
print(f"dropped by the bin rule: {', '.join(dropped)}")
for b in dropped:
    r = next(x for x in s4 if x["bin_id"] == b)
    print(f"  {b}: {r['blank_reads_per_mb']} blank reads/Mb, blank-similar bp share {r['blank_similar_bp_share']}")
