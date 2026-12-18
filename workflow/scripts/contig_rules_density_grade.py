"""Contig rules v4/v5: the length-normalised blank grade and B-clean-density, as tables.

Reads the blank-similar contig table of 7b6bcd5 (unchanged) through `ContigRules` and writes, into
docs/contig_rules/:

  density_grade_contigs.tsv        every flagged contig (6,236) with `blank_reads_per_kb`, the
                                   `density_grade` at the config threshold, one yes/no column per
                                   report threshold, and the existing strong/weak `grade` beside it
  density_grade_thresholds.tsv     contigs and Mb each threshold removes over set B, primary tier,
                                   crossed with the strong/weak grade, beside B-clean-strong/-all
  density_grade_by_animal.tsv      contigs and Mb removed per animal under each threshold
  density_grade_cases.tsv          kept/removed per threshold for the cases of the mallard trace
                                   (7e5b956), the 13_denmark Pseudomonas_E bin and the two oqxB
                                   Pantoea contigs
  density_grade_case_summary.tsv   the same cases summed per threshold

v5: B-clean-density also applies the bin rule (`density_grade.apply_bin_rule`). Every removal count
is written twice: the contig filter alone (the v4 columns, unchanged) and `*_with_bin_rule`, which
also removes every set B contig, flagged or not, of a bin the bin rule drops from that version. The
`kept_<version>` columns of density_grade_contigs.tsv stay the contig filter; the final membership
is `kept_<version>` = yes and `bin_dropped_by_bin_rule` = no for every version the rule applies to.

Nothing is recomputed from reads: the density is the table's own `blank_read_total` (the rule_reads
count) over `contig_bp`. No existing table is changed and nothing under results/public_bats is
opened. Before writing, the script reproduces the published B-clean-strong and B-clean-all primary
tier totals (503,394 / 498,954 contigs) and the 7b6bcd5 grade of every flagged contig; any mismatch
is a hard failure.

Run from the repository root (inputs are the paths of the contig_rules block):

    python workflow/scripts/contig_rules_density_grade.py --config config/config.yaml \
        --out-dir docs/contig_rules
"""
import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import (ContigRules, PRIMARY_TIER, VERSION_B_CLEAN_ALL,  # noqa: E402
                                 VERSION_B_CLEAN_DENSITY, VERSION_B_CLEAN_STRONG, STRONG_BY_DENSITY)

TRACE = "docs/mallard_intrinsic_drop_trace/mallard_intrinsic_drop_trace.tsv"
MALLARD_BIN = "SRR31861009__bin.16"
PSEUDOMONAS_BIN = "SRR31861027__bin.2"
EXPECTED = {"B": (505190, 2544.9), VERSION_B_CLEAN_STRONG: (503394, 2533.9),
            VERSION_B_CLEAN_ALL: (498954, 2501.3)}
EXPECTED_FLAGS = (6236, 1796, 4440)
EXPECTED_CASES = {"mallard_trace_strong": 14, "mallard_trace_weak": 19, "oqxb_pantoea": 2}
# The v4 contig-filter removals (e6dcf59), reproduced before anything is written.
EXPECTED_V4 = {"density_0.5": 4712, "density_1.0": 3331, "density_2.0": 1851,
               VERSION_B_CLEAN_STRONG: 1796, VERSION_B_CLEAN_ALL: 6236}


def tlabel(t):
    return f"{t:.1f}"


def write(path, rows, fields):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n",
                           extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(r.get(k, "")) for k in fields})


def fmt(x):
    if isinstance(x, float):
        return f"{x:.4f}"
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--config", default="config/config.yaml")
    ap.add_argument("--out-dir", default="docs/contig_rules")
    args = ap.parse_args()
    config = yaml.safe_load(open(args.config))
    cr = ContigRules(config)
    cr.assert_not_public_write(args.out_dir)
    thresholds = cr.density_report_thresholds()
    chosen = cr.density_threshold()
    if chosen not in thresholds:
        raise SystemExit(f"the config threshold {chosen} must be one of the report thresholds")
    bs = cr.cfg["blank_similar"]
    flags = cr.blank_flags()

    # --- one pass over set B, primary tier ---------------------------------------------------------
    flagged_rows, animals = [], {}
    total = defaultdict(lambda: [0, 0])                      # version -> [contigs, bp]
    removed = defaultdict(lambda: defaultdict(lambda: [0, 0]))   # run -> key -> [contigs, bp]
    cross = defaultdict(lambda: [0, 0])                      # (key, grade) -> [contigs, bp]
    removed_wb = defaultdict(lambda: defaultdict(lambda: [0, 0]))  # the same, with the bin rule
    unflagged_wb = defaultdict(lambda: [0, 0])               # key -> unflagged contigs the bin rule takes
    total_wb = defaultdict(lambda: [0, 0])                   # version -> [contigs, bp], with the bin rule
    rule_versions = set(cr.bin_rule_versions())
    key_version = {f"density_{tlabel(t)}": VERSION_B_CLEAN_DENSITY for t in thresholds}
    key_version.update({VERSION_B_CLEAN_STRONG: VERSION_B_CLEAN_STRONG,
                        VERSION_B_CLEAN_ALL: VERSION_B_CLEAN_ALL})
    bin_dropped = {}
    grade_mismatch = 0
    with gzip.open(bs["table"], "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            run, contig, bp = row["run_accession"], row["contig"], int(row["contig_bp"])
            dom = row["contig_domain"]
            if not cr.in_set_b(dom) or cr.length_tier(bp) != PRIMARY_TIER:
                continue
            a = animals.setdefault(run, {"run_accession": run, "sample_id": row["sample_id"],
                                         "host": row["host"], "contigs_B": 0, "bp_B": 0})
            a["contigs_B"] += 1
            a["bp_B"] += bp
            for v in cr.versions():
                if cr.keep_contig(v, run, contig, dom, bp):
                    total[v][0] += 1
                    total[v][1] += bp
                if cr.keep_contig_in_version(v, run, contig, dom, bp, row["bin"]):
                    total_wb[v][0] += 1
                    total_wb[v][1] += bp
            b = row["bin"]
            if b not in bin_dropped:
                bin_dropped[b] = b not in ("", "NA") and cr.bin_dropped_by_rule(b)
            flagged = row[bs["flag_column"]] == "yes"
            gone_filter = set()
            if flagged:
                gone_filter = {f"density_{tlabel(t)}" for t in thresholds
                               if cr.density_grade(run, contig, t) == STRONG_BY_DENSITY}
                gone_filter |= {v for v in (VERSION_B_CLEAN_STRONG, VERSION_B_CLEAN_ALL)
                                if not cr.keep_contig(v, run, contig, dom, bp)}
            for key, v in key_version.items():
                if key in gone_filter or (bin_dropped[b] and v in rule_versions):
                    removed_wb[run][key][0] += 1
                    removed_wb[run][key][1] += bp
                    if not flagged:
                        unflagged_wb[key][0] += 1
                        unflagged_wb[key][1] += bp
            if not flagged:
                continue
            grade = row[bs["grade_column"]]
            n_rules, reads = int(row["n_rules"]), int(row["blank_read_total"] or 0)
            expect = "strong" if (n_rules >= bs["strong_min_rules"]
                                  or reads >= bs["strong_min_blank_reads"]) else "weak"
            grade_mismatch += expect != grade
            per_kb = cr.blank_reads_per_kb(run, contig)
            out = {k: row[k] for k in ("run_accession", "sample_id", "host", "contig", "contig_bp",
                                       "contig_domain", "depth", "bin", "in_analysis_bin",
                                       "kraken2_genus", "flagged_by", "n_rules", "blank_read_total",
                                       "blank_reads_by_blank", "acquired_genes")}
            out["blank_reads_per_kb"] = per_kb
            out["density_grade"] = cr.density_grade(run, contig)
            for t in thresholds:
                out[cr.density_threshold_column(t)] = (
                    "yes" if cr.density_grade(run, contig, t) == STRONG_BY_DENSITY else "no")
            out["grade"] = grade
            out["bin_dropped_by_bin_rule"] = "yes" if bin_dropped[b] else "no"
            for v in cr.versions():
                out[f"kept_{v}"] = "yes" if cr.keep_contig(v, run, contig, dom, bp) else "no"
            flagged_rows.append(out)
            keys = [f"density_{tlabel(t)}" for t in thresholds
                    if out[cr.density_threshold_column(t)] == "yes"]
            keys += [v for v in (VERSION_B_CLEAN_STRONG, VERSION_B_CLEAN_ALL)
                     if out[f"kept_{v}"] == "no"]
            for key in keys:
                removed[run][key][0] += 1
                removed[run][key][1] += bp
                cross[(key, grade)][0] += 1
                cross[(key, grade)][1] += bp

    # --- regression checks ---------------------------------------------------------------------
    n_strong = sum(r["grade"] == "strong" for r in flagged_rows)
    got_flags = (len(flagged_rows), n_strong, len(flagged_rows) - n_strong)
    problems = []
    if got_flags != EXPECTED_FLAGS:
        problems.append(f"flags {got_flags}, expected {EXPECTED_FLAGS}")
    if grade_mismatch:
        problems.append(f"{grade_mismatch} contigs whose 7b6bcd5 grade does not match its definition")
    for v, (n, mb) in EXPECTED.items():
        if total[v][0] != n or round(total[v][1] / 1e6, 1) != mb:
            problems.append(f"{v}: {total[v][0]} contigs / {total[v][1] / 1e6:.1f} Mb, expected {n} / {mb}")
    if len(animals) != 60:
        problems.append(f"{len(animals)} animals, expected 60")
    dens_col = cr.density_threshold_column(chosen)
    mism = sum((r["kept_B_clean_density"] == "no") != (r[dens_col] == "yes") for r in flagged_rows)
    if mism:
        problems.append(f"B_clean_density disagrees with the {chosen} per kb column on {mism} contigs")
    for key, n in EXPECTED_V4.items():
        got = sum(removed[r][key][0] for r in removed)
        if got != n:
            problems.append(f"{key}: contig filter removes {got}, v4 removed {n}")
    for v in cr.versions():
        n_wb = total["B"][0] - sum(removed_wb[r][k][0] for r in removed_wb for k, kv in key_version.items()
                                   if kv == v and (v != VERSION_B_CLEAN_DENSITY
                                                   or k == f"density_{tlabel(chosen)}"))
        if v != "B" and n_wb != total_wb[v][0]:
            problems.append(f"{v}: helper keeps {total_wb[v][0]} contigs with the bin rule, tables {n_wb}")
    if problems:
        raise SystemExit("refusing to write:\n  " + "\n  ".join(problems))

    os.makedirs(args.out_dir, exist_ok=True)
    tcols = [cr.density_threshold_column(t) for t in thresholds]
    contig_fields = (["run_accession", "sample_id", "host", "contig", "contig_bp", "contig_domain",
                      "depth", "bin", "in_analysis_bin", "kraken2_genus", "flagged_by", "n_rules",
                      "blank_read_total", "blank_reads_by_blank", "blank_reads_per_kb",
                      "density_grade"] + tcols + ["grade"]
                     + [f"kept_{v}" for v in cr.versions()]
                     + ["bin_dropped_by_bin_rule", "acquired_genes"])
    flagged_rows.sort(key=lambda r: (r["run_accession"], -r["blank_reads_per_kb"], r["contig"]))
    write(os.path.join(args.out_dir, "density_grade_contigs.tsv"), flagged_rows, contig_fields)

    # --- totals per threshold, crossed with strong/weak -------------------------------------------
    b_n, b_bp = total["B"]
    keys = [(f"density_{tlabel(t)}", f"B-clean-density at {tlabel(t)} per kb"
             + (" (config threshold)" if t == chosen else ""), t) for t in thresholds]
    keys += [(VERSION_B_CLEAN_STRONG, "B-clean-strong (existing)", None),
             (VERSION_B_CLEAN_ALL, "B-clean-all (existing)", None)]
    trows = []
    for key, label, t in keys:
        n = sum(removed[r][key][0] for r in removed)
        bp = sum(removed[r][key][1] for r in removed)
        row = {"version": label, "threshold_per_kb": tlabel(t) if t else "NA",
               "is_config_threshold": "yes" if t == chosen else "no",
               "contigs_removed": n, "mb_removed": bp / 1e6,
               "contigs_kept": b_n - n, "mb_kept": (b_bp - bp) / 1e6,
               "removed_of_strong_contigs": cross[(key, "strong")][0],
               "removed_of_strong_mb": cross[(key, "strong")][1] / 1e6,
               "removed_of_weak_contigs": cross[(key, "weak")][0],
               "removed_of_weak_mb": cross[(key, "weak")][1] / 1e6,
               "strong_kept_contigs": n_strong - cross[(key, "strong")][0],
               "animals_with_removals": sum(1 for r in removed if removed[r][key][0])}
        n_wb = sum(removed_wb[r][key][0] for r in removed_wb)
        bp_wb = sum(removed_wb[r][key][1] for r in removed_wb)
        row.update({"bin_rule_applied": "yes" if key_version[key] in rule_versions else "no",
                    "contigs_removed_with_bin_rule": n_wb, "mb_removed_with_bin_rule": bp_wb / 1e6,
                    "contigs_kept_with_bin_rule": b_n - n_wb,
                    "mb_kept_with_bin_rule": (b_bp - bp_wb) / 1e6,
                    "unflagged_contigs_removed_by_bin_rule": unflagged_wb[key][0],
                    "unflagged_mb_removed_by_bin_rule": unflagged_wb[key][1] / 1e6,
                    "animals_with_removals_with_bin_rule":
                    sum(1 for r in removed_wb if removed_wb[r][key][0])})
        trows.append(row)
    write(os.path.join(args.out_dir, "density_grade_thresholds.tsv"), trows, list(trows[0]))

    # --- per animal ----------------------------------------------------------------------------------
    arows = []
    order = [k for k, _, _ in keys]
    for run in sorted(animals, key=lambda r: (animals[r]["host"], animals[r]["sample_id"])):
        a = animals[run]
        row = {"run_accession": run, "sample_id": a["sample_id"], "host": a["host"],
               "contigs_B": a["contigs_B"], "mb_B": a["bp_B"] / 1e6}
        for k in order:
            n, bp = removed[run][k]
            row[f"contigs_removed_{k}"] = n
            row[f"mb_removed_{k}"] = bp / 1e6
            row[f"pct_mb_removed_{k}"] = 100.0 * bp / a["bp_B"]
        for k in order:
            n, bp = removed_wb[run][k]
            row[f"contigs_removed_{k}_with_bin_rule"] = n
            row[f"mb_removed_{k}_with_bin_rule"] = bp / 1e6
            row[f"pct_mb_removed_{k}_with_bin_rule"] = 100.0 * bp / a["bp_B"]
        arows.append(row)
    tot = {"run_accession": "ALL", "sample_id": "all 60 animals", "host": "all",
           "contigs_B": b_n, "mb_B": b_bp / 1e6}
    for k in order:
        n = sum(removed[r][k][0] for r in removed)
        bp = sum(removed[r][k][1] for r in removed)
        tot[f"contigs_removed_{k}"] = n
        tot[f"mb_removed_{k}"] = bp / 1e6
        tot[f"pct_mb_removed_{k}"] = 100.0 * bp / b_bp
    for k in order:
        n = sum(removed_wb[r][k][0] for r in removed_wb)
        bp = sum(removed_wb[r][k][1] for r in removed_wb)
        tot[f"contigs_removed_{k}_with_bin_rule"] = n
        tot[f"mb_removed_{k}_with_bin_rule"] = bp / 1e6
        tot[f"pct_mb_removed_{k}_with_bin_rule"] = 100.0 * bp / b_bp
    arows.append(tot)
    write(os.path.join(args.out_dir, "density_grade_by_animal.tsv"), arows, list(arows[0]))

    # --- the cases -----------------------------------------------------------------------------------
    by_key = {(r["run_accession"], r["contig"]): r for r in flagged_rows}
    trace = {}
    with open(TRACE) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            trace[(r["run_accession"], r["contig"])] = r["grade"]
    acquired = []
    with open(cr.cfg["acquired_review"]["table"]) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["acquired_genes"] == "oqxb":
                acquired.append((r["run_accession"], r["contig"]))
    cases = []
    for k, g in sorted(trace.items()):
        cases.append((f"mallard_trace_{g}", k,
                      "" if by_key[k]["bin"] == MALLARD_BIN else
                      "unbinned 7A_Kuopio contig: the 33rd contig of the 7e5b956 trace, not in bin.16"))
    for k, r in sorted(by_key.items()):
        if r["bin"] == MALLARD_BIN and k not in trace:
            cases.append(("mallard_bin16_other_flagged", k,
                          "flagged contig of bin.16 that carries no lost gene unit"))
    for k, r in sorted(by_key.items()):
        if r["bin"] == PSEUDOMONAS_BIN:
            cases.append(("13_denmark_pseudomonas_E_bin", k, ""))
    for k in acquired:
        cases.append(("oqxb_pantoea", k, "flagged acquired contig, author review list"))
    counts = defaultdict(int)
    for c, _, _ in cases:
        counts[c] += 1
    for c, n in EXPECTED_CASES.items():
        if counts[c] != n:
            raise SystemExit(f"case {c}: {counts[c]} contigs, expected {n}")

    crow_fields = (["case", "run_accession", "sample_id", "host", "contig", "contig_bp", "bin",
                    "kraken2_genus", "flagged_by", "n_rules", "blank_read_total",
                    "blank_reads_per_kb", "grade", "density_grade"]
                   + [f"at_{tlabel(t)}_per_kb" for t in thresholds]
                   + [f"at_{tlabel(t)}_per_kb_with_bin_rule" for t in thresholds]
                   + ["kept_B_clean_strong", "kept_B_clean_all", "bin_dropped_by_bin_rule",
                      "acquired_genes", "note"])
    crows, summ = [], defaultdict(lambda: defaultdict(lambda: [0, 0]))
    case_order = []
    for case, k, note in cases:
        r = by_key[k]
        if case not in case_order:
            case_order.append(case)
        bin_id = r["bin"]
        dropped_bin = bin_dropped[bin_id]
        row = {f: r.get(f, "") for f in crow_fields}
        row.update({"case": case, "note": note,
                    "bin_dropped_by_bin_rule": "yes (" + ", ".join(
                        cr.version_label(v) for v in cr.versions() if v in rule_versions) + ")"
                    if dropped_bin else "no"})
        bp = int(r["contig_bp"])
        for key, v in key_version.items():
            gone = (r[cr.density_threshold_column(float(key.split("_")[1]))] == "yes"
                    if key.startswith("density_") else r[f"kept_{v}"] == "no")
            gone_wb = gone or (dropped_bin and v in rule_versions)
            if key.startswith("density_"):
                row[f"at_{key[8:]}_per_kb"] = "removed" if gone else "kept"
                row[f"at_{key[8:]}_per_kb_with_bin_rule"] = "removed" if gone_wb else "kept"
            for suffix, g in (("", gone), ("_wb", gone_wb)):
                summ[case][key + suffix][0 if g else 1] += bp
                summ[case][f"{key}{suffix}_n"][0 if g else 1] += 1
        crows.append(row)
    write(os.path.join(args.out_dir, "density_grade_cases.tsv"), crows, crow_fields)

    srows = []
    for case in case_order:
        for key, label, t in keys:
            rem_bp, kept_bp = summ[case][key]
            rem_n, kept_n = summ[case][f"{key}_n"]
            rem_bp_wb, kept_bp_wb = summ[case][key + "_wb"]
            rem_n_wb, kept_n_wb = summ[case][f"{key}_wb_n"]
            srows.append({"case": case, "version": label,
                          "threshold_per_kb": tlabel(t) if t else "NA",
                          "contigs": rem_n + kept_n, "contigs_kept": kept_n,
                          "contigs_removed": rem_n, "kb_kept": kept_bp / 1e3,
                          "kb_removed": rem_bp / 1e3,
                          "contigs_kept_with_bin_rule": kept_n_wb,
                          "contigs_removed_with_bin_rule": rem_n_wb,
                          "kb_kept_with_bin_rule": kept_bp_wb / 1e3,
                          "kb_removed_with_bin_rule": rem_bp_wb / 1e3,
                          "note": "contigs_/kb_ columns: contig filter only; *_with_bin_rule: "
                                  "the version, bin rule included"})
    write(os.path.join(args.out_dir, "density_grade_case_summary.tsv"), srows, list(srows[0]))

    for r in trows:
        print(f"{r['version']:42s} removes {r['contigs_removed']:5d} contigs / "
              f"{r['mb_removed']:.3f} Mb (strong {r['removed_of_strong_contigs']}, "
              f"weak {r['removed_of_weak_contigs']}); with bin rule "
              f"{r['contigs_removed_with_bin_rule']} / {r['mb_removed_with_bin_rule']:.3f} Mb")
    return 0


if __name__ == "__main__":
    sys.exit(main())
