"""Cleaned data for all main-text numbers: the table steps that follow the cleaned read screens.

Denominator-only rule for the contig and bin levels: the numerators (contig depth sums, gene counts, bin counts)
stay exactly as published, because nothing was reassembled and nothing was binned again; only the bacterial cell
equivalents of the denominator change, so every per-cell value is the published one times cells_before/cells_after.
The read level is recomputed from the cleaned reads themselves.

usage: blank_read_removal_cleaned_tables.py <subcommand> <settings json> [args]
"""
import csv, json, os, shutil, sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import supplement_s10 as S10


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def sig(v, old):
    """Format a rescaled value with the number of significant digits the published one had."""
    s = str(old)
    if "e" in s or "E" in s:
        return f"{v:.6g}"
    digits = len(s.replace("-", "").replace(".", "").lstrip("0")) or 6
    return f"{v:.{digits}g}"


def cells_map(st):
    """run_accession -> (cells_before, cells_after) at full precision, from the per-run cells tables."""
    out = {}
    for run in st["animals"]:
        r = rd(f"{st['work_dir']}/runs/{st['method']}/{run}/cells.tsv")[0]
        out[run] = (float(r["cells_before"]), float(r["cells_after"]))
    return out


def tier_of(st, cells):
    for floor, name in st["tiers"]:
        if cells >= floor:
            return name
    return st["tiers"][-1][1]


# ----------------------------------------------------------------------------------- S1, cleaned and unfiltered
def s1(st, *_):
    sup, out = st["supplement"], []
    cm = cells_map(st)
    s3d = {r["run_accession"]: r for r in rd(f"{sup}/S3d_read_blank_removal.tsv")}
    for name in ("S1_samples", "S1_samples_508"):
        rows = rd(f"{sup}/{name}.tsv")
        cols = list(rows[0])
        shutil.copyfile(f"{sup}/{name}.tsv", f"{sup}/{name}_unfiltered.tsv")
        shutil.copyfile(f"{sup}/{name}.columns.tsv", f"{sup}/{name}_unfiltered.columns.tsv")
        changed = 0
        for r in rows:
            run = r["run_accession"]
            if run not in cm:          # the two blanks are not cleaned
                continue
            before, after = cm[run]
            d = s3d[run]
            r["host_free_pairs"] = d["pairs_after"]
            r["cell_equivalents"] = f"{after:.2f}"
            r["detection_limit_cpc"] = f"{1.5 / after:.4g}" if after else "NA"
            r["load_tier"] = tier_of(st, after)
            r["kraken2_bacterial_share"] = d["bacterial_share_after"]
            changed += 1
        wr(f"{sup}/{name}_cleaned.tsv", cols, rows)
        cdoc = rd(f"{sup}/{name}.columns.tsv")
        for c in cdoc:
            if c["column"] in ("host_free_pairs", "cell_equivalents", "detection_limit_cpc", "load_tier",
                               "kraken2_bacterial_share"):
                c["description"] += (" Cleaned version: computed on the blank-cleaned reads of rule "
                                     "blank_read_removal_cells_all / blank_read_removal_taxonomy.")
        wr(f"{sup}/{name}_cleaned.columns.tsv", list(cdoc[0]), cdoc)
        out.append((name, changed))
    print(out)


# ----------------------------------------------------------------- S3e (cleaned profiles) and the S3d version 2
def s3(st, *_):
    sup, flag_fraction = st["supplement"], st["flag_fraction"]
    rows = rd(f"{sup}/S3a_read_profiles_blank_removed.tsv")
    cols = list(rows[0])
    # The blank shares do not change (the blanks are not cleaned); the animal's share does, so the >10% flag is
    # recomputed on the cleaned profile.
    for r in rows:
        if r["blank_flag"] == "blank control":          # the blanks keep their own label
            continue
        share = num(r["share_of_bacterial_reads"]) or 0.0
        hit = [b for b in ("Blank2", "Blank3")
               if (num(r[f"{b}_share"]) or 0.0) > flag_fraction * share]
        r["blank_flag"] = ";".join(hit) if hit else "no"
    wr(f"{sup}/S3e_read_profiles_cleaned.tsv", cols, rows)
    cdoc = rd(f"{sup}/S3a_read_profiles_blank_removed.columns.tsv")
    for c in cdoc:
        if c["column"] == "blank_flag":
            c["description"] += (" Recomputed on the cleaned profile: the blanks are not cleaned, so their shares "
                                 "are unchanged and only the animal's own share moves.")
    wr(f"{sup}/S3e_read_profiles_cleaned.columns.tsv", list(cdoc[0]), cdoc)

    def flagged_share(path):
        """run -> share of the animal's bacterial species reads in flagged species."""
        out = defaultdict(float)
        for r in rd(path):
            if r["rank"] != "species" or r["blank_flag"] in ("no", "blank control"):
                continue
            out[r["run_accession"]] += num(r["share_of_bacterial_reads"]) or 0.0
        return out

    before = flagged_share(f"{sup}/S3a_read_profiles.tsv")
    after = flagged_share(f"{sup}/S3e_read_profiles_cleaned.tsv")
    s3d = rd(f"{sup}/S3d_read_blank_removal.tsv")
    cols = list(s3d[0])
    at = cols.index("blank_species_share_after") + 1
    cols[at:at] = ["flagged_species_share_before", "flagged_species_share_after"]
    for r in s3d:
        run = r["run_accession"]
        r["flagged_species_share_before"] = f"{before.get(run, 0.0):.6g}"
        r["flagged_species_share_after"] = f"{after.get(run, 0.0):.6g}"
    wr(f"{sup}/S3d_read_blank_removal_v2.tsv", cols, s3d)
    cdoc = rd(f"{sup}/S3d_read_blank_removal.columns.tsv")
    i = [c["column"] for c in cdoc].index("blank_species_share_after") + 1
    cdoc[i:i] = [
        {"column": "flagged_species_share_before",
         "description": ("Share of the animal's bacterial Bracken species reads in species flagged as blank-like "
                         f"by the species rule of commit 46c33d1: the species' share in Blank2 or Blank3 is above "
                         f"{flag_fraction:.0%} of its share in this animal. Computed on the unfiltered profile "
                         "(supplement/S3a_read_profiles.tsv)."),
         },
        {"column": "flagged_species_share_after",
         "description": ("The same share computed on the cleaned profile "
                         "(supplement/S3e_read_profiles_cleaned.tsv); the blanks are not cleaned, so only the "
                         "animal's own shares move."),
         },
    ]
    wr(f"{sup}/S3d_read_blank_removal_v2.columns.tsv", list(cdoc[0]), cdoc)
    print("S3e rows", len(rows), "S3d v2 rows", len(s3d))


# ------------------------------------------------------------------------------- per-cell values of S5, S6, S8
PERCELL = {
    "S5e_contig_marker_counts_final.tsv": [("depth_weighted_per_cell", "depth_weighted")],
    "S5f_contig_totals_final.tsv": [("cell_equivalents", None)],
    "S6a_contig_coverage_per_cell_final.tsv": [("cells", None), ("contig_coverage_per_cell", "contig_depth_sum"),
                                               ("contig_coverage_per_cell_old_S6a", None)],
    "S8a_contig_coverage_per_cell_final.tsv": [("cells", None), ("coverage_per_cell_contigs_headline", None),
                                               ("coverage_per_cell_contigs_v5", None)],
}


def percell(st, *_):
    sup, cm, report = st["supplement"], cells_map(st), []
    for name, specs in PERCELL.items():
        rows = rd(f"{sup}/{name}")
        cols = list(rows[0])
        shutil.copyfile(f"{sup}/{name}", f"{sup}/{name[:-4]}_unfiltered.tsv")
        n = 0
        for r in rows:
            run = r.get("run_accession")
            if run not in cm:
                continue
            before, after = cm[run]
            if before == after:
                continue
            for col, numerator in specs:
                v = num(r.get(col))
                if v is None:
                    continue
                if col in ("cells", "cell_equivalents"):
                    dec = len(r[col].split(".")[1]) if "." in r[col] else 0
                    r[col] = f"{after:.{dec}f}"
                elif numerator and num(r.get(numerator)) is not None:
                    r[col] = sig(num(r[numerator]) / after, r[col])
                else:
                    r[col] = sig(v * before / after, r[col])
                n += 1
        wr(f"{sup}/{name[:-4]}_cleaned.tsv", cols, rows)
        report.append((name, n))
    print(report)


# -------------------------------------------------------------- read layer of the 152 pathogen taxa
def pathogens(st, out_groups, out_summary):
    """The read side of pathogen_profile on the cleaned profiles. The bin side is unchanged, because nothing was
    assembled or binned again; only the read column and the read-only / absent split can move."""
    sup, pgp = st["supplement"], st["pathogen_profile"]
    threshold = float(pgp["min_read_share"])          # share of the classified bacterial reads, in percent

    def profile(path):
        """(run, rank, taxid) and (run, rank, taxon name) -> (reads, share in percent)."""
        out = {}
        for r in rd(path):
            share = num(r["share_of_bacterial_reads"])
            v = (num(r["reads"]), 100.0 * (share or 0.0))
            out[(r["run_accession"], r["rank"], r["taxid"])] = v
            out[(r["run_accession"], r["rank"], r["taxon"])] = v
        return out

    prof = {"unfiltered": profile(f"{sup}/S3a_read_profiles.tsv"),
            "cleaned": profile(f"{sup}/S3e_read_profiles_cleaned.tsv")}
    rows, reproduced, missing = [], 0, 0
    for r in rd(f"{st['source_results']}/pathogen_profile/pathogen_profile_reads.tsv"):
        if r["group"] != "sample":
            continue
        key = (r["run_accession"], r["rank"], r["ncbi_taxid"])
        out = dict(r)
        for v in ("unfiltered", "cleaned"):
            reads, share = prof[v].get(key, (None, None))
            out[f"bracken_reads_{v}"] = "" if reads is None else f"{reads:.0f}"
            out[f"share_pct_{v}"] = "" if share is None else f"{share:.5g}"
            out[f"at_or_above_threshold_{v}"] = "" if share is None else int(share >= threshold)
        if out["share_pct_unfiltered"] == "":
            missing += 1
        elif abs(float(out["share_pct_unfiltered"]) - float(r["share_of_bacterial_reads_pct"])) <= 5e-4 * max(
                1.0, float(r["share_of_bacterial_reads_pct"])):   # the published column is rounded to 4 digits
            reproduced += 1
        rows.append(out)
    cols = list(rows[0])
    wr(out_groups, cols, rows)

    # The three-level split of the master list: a bin, read-only at or above the threshold, or absent.
    groups = rd(f"{st['source_results']}/pathogen_profile/pathogen_profile.tsv")
    over = {v: set() for v in ("unfiltered", "cleaned")}
    for r in rows:
        for v in ("unfiltered", "cleaned"):
            if r[f"at_or_above_threshold_{v}"] == 1:
                over[v].add((r["label"], r["rank"], r["ncbi_taxid"]))
    summary, levels = [], {}
    for g in groups:
        key = (g["label"], g["rank"], g["ncbi_taxid"])
        row = {"label": g["label"], "rank": g["rank"], "ncbi_taxid": g["ncbi_taxid"], "bins": g["bins"]}
        for v in ("unfiltered", "cleaned"):
            lvl = "bin" if int(g["bins"] or 0) else ("reads_only" if key in over[v] else "absent")
            row[f"level_{v}"] = lvl
            levels.setdefault(v, defaultdict(int))[lvl] += 1
        row["level_changes"] = "yes" if row["level_unfiltered"] != row["level_cleaned"] else "no"
        summary.append(row)
    wr(out_summary, list(summary[0]), summary)

    # The other half of the master list: the read columns of the host-disease table S7j.
    s7j = rd(f"{sup}/S7j_host_disease_all.tsv")
    shutil.copyfile(f"{sup}/S7j_host_disease_all.tsv", f"{sup}/S7j_host_disease_all_unfiltered.tsv")
    cols7 = list(s7j[0])
    moved = 0
    for r in s7j:
        key = (r["run_accession"], r["rank"], r["taxon"])
        reads, share = prof["cleaned"].get(key, (None, None))
        if share is None:
            continue
        before = num(r["reads_share_of_bacterial_reads"])
        r["reads_share_of_bacterial_reads"] = f"{share / 100.0:.6g}"
        r["bracken_species_est_reads"] = "" if reads is None else f"{reads:.0f}"
        moved += int(before is not None and abs(before - share / 100.0) > 1e-9)
    wr(f"{sup}/S7j_host_disease_all_cleaned.tsv", cols7, s7j)

    print("S7j rows", len(s7j), "read cells moved", moved)
    print("taxa", len(summary), {v: dict(levels[v]) for v in levels},
          "per-animal rows", len(rows), "reproduced", reproduced, "not in the profile table", missing)


# ------------------------------------------------------- cleaned against unfiltered: every cell that really moves
FEEDS = [
    (("p_value", "p_holm", "p_holm_within_version", "p_holm_whole_table"), "p value of the row's test"),
    (("mark",), "significance mark of the row's test"),
    (("statistic",), "test statistic (Mann-Whitney U / Fisher)"),
    (("effect", "ci_low", "ci_high"), "effect size and its 95% interval"),
    (("load_tier", "blank_like_before", "blank_like_after", "level_cleaned", "level_unfiltered",
      "at_or_above_threshold_cleaned", "cleaned", "read_supported"), "a call"),
    (("mallard_summary", "bat_summary", "mallard_value", "bat_value"), "the median (and range) quoted in the text"),
]
CALLS = {"mark", "load_tier", "level_cleaned", "level_unfiltered", "at_or_above_threshold_cleaned", "cleaned",
         "read_supported", "blank_like_after"}
PVALS = {"p_value", "p_holm", "p_holm_within_version", "p_holm_whole_table"}
ROUNDING = 1e-6


def feeds(col):
    for cols, label in FEEDS:
        if col in cols:
            return label
    return "a reported value"


def comparison(st, pairs_file, out_cells, out_summary):
    """One row per cell that changes by more than rounding, and a summary per table."""
    cells, summary = [], []
    for line in open(pairs_file):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        label, unfiltered, cleaned, key = (line.split("\t") + [""])[:4]
        if not (os.path.exists(unfiltered) and os.path.exists(cleaned)):
            summary.append({"table": label, "status": "not built", "rows": 0, "cells_changed": 0,
                            "columns_changed": "", "p_values_changed": 0, "holm_crossings": 0, "calls_changed": 0,
                            "medians_changed": 0})
            continue
        a, b = rd(unfiltered), rd(cleaned)
        keys = key.split(",") if key else []
        if keys:
            index = {tuple(r[k] for k in keys): r for r in a}
            pairs = [(index.get(tuple(r[k] for k in keys)), r) for r in b]
        else:
            pairs = list(zip(a, b))
        cols = list(b[0])
        counts, pch, cross, callch, medch = defaultdict(int), 0, 0, 0, 0
        for x, y in pairs:
            if x is None:
                continue
            for c in cols:
                if c not in x:
                    continue
                u, v = x[c], y[c]
                if u == v:
                    continue
                fu, fv = num(u), num(v)
                if fu is not None and fv is not None:
                    if abs(fu - fv) <= ROUNDING * max(1.0, abs(fu)):
                        continue
                counts[c] += 1
                crossed = ""
                if c in PVALS and fu is not None and fv is not None:
                    pch += 1
                    if (fu < 0.05) != (fv < 0.05):
                        cross += 1
                        crossed = "yes"
                if c in CALLS:
                    callch += 1
                if c.endswith(("_summary", "_value")):
                    medch += 1
                cells.append({
                    "table": label, "row": " | ".join(str(y.get(k, "")) for k in (keys or list(y)[:2])),
                    "column": c, "unfiltered": u, "cleaned": v,
                    "relative_change": "" if not (fu and fv) else f"{(fv - fu) / fu:+.3g}",
                    "feeds": feeds(c), "crosses_0.05": crossed,
                })
        summary.append({
            "table": label, "status": "built", "rows": len(b), "cells_changed": sum(counts.values()),
            "columns_changed": ";".join(f"{c}:{n}" for c, n in sorted(counts.items())),
            "p_values_changed": pch, "holm_crossings": cross, "calls_changed": callch, "medians_changed": medch,
        })
    wr(out_cells, ["table", "row", "column", "unfiltered", "cleaned", "relative_change", "feeds", "crosses_0.05"],
       cells)
    wr(out_summary, list(summary[0]), summary)
    print("tables", len(summary), "changed cells", len(cells),
          "Holm crossings", sum(r["holm_crossings"] for r in summary),
          "calls changed", sum(r["calls_changed"] for r in summary))


# ------------------------------------------------------------------------- D8: the pipeline coverage audit rows
COVERAGE_RULE = {
    "supplement/S1_samples_cleaned": "blank_read_removal_cleaned_s1",
    "supplement/S1_samples_unfiltered": "blank_read_removal_cleaned_s1",
    "supplement/S1_samples_508_cleaned": "blank_read_removal_cleaned_s1",
    "supplement/S1_samples_508_unfiltered": "blank_read_removal_cleaned_s1",
    "supplement/S3e_read_profiles_cleaned": "blank_read_removal_cleaned_s3",
    "supplement/S3d_read_blank_removal_v2": "blank_read_removal_cleaned_s3",
    "supplement/S7j_host_disease_all_cleaned": "blank_read_removal_cleaned_pathogens",
    "supplement/S7j_host_disease_all_unfiltered": "blank_read_removal_cleaned_pathogens",
    "docs/cleaned_all_levels/read_derived_numbers": "none (hand-written audit, checked by the comparison step)",
    "docs/cleaned_all_levels/cleaned_vs_unfiltered": "blank_read_removal_cleaned_comparison",
    "docs/cleaned_all_levels/cleaned_vs_unfiltered_cells": "blank_read_removal_cleaned_comparison",
}


def coverage(st, commit, out_rows, *_):
    """Rows for docs/pipeline_coverage.tsv: one per file this step adds."""
    sup, docs = st["supplement"], st["docs"]
    rows = []

    def add(path, rule, note, kind="table"):
        rows.append({
            "file": path, "checkout": "birds-bat-s3b-1117/repo@stage3a-databases", "tracked": "yes", "kind": kind,
            "created_commit": commit, "last_commit": commit, "category": "a" if rule.startswith("blank_") else "doc",
            "rule": rule, "target": "blank_read_removal_cleaned_all",
            "rule_or_script": "workflow/rules/blank_read_removal.smk; "
                              "workflow/scripts/blank_read_removal_cleaned_tables.py"
                              if rule.startswith("blank_") else "",
            "script_committed": "yes" if rule.startswith("blank_") else "no",
            "snakemake_record": "yes" if rule.startswith("blank_") else "no", "input_checksum": "",
            "note": note,
            "reproducible_from_clean_clone":
                "no: the rule reads the cleaned reads and the per-run work directory of "
                ".resi/work/readblank-1126, which are outside the repository"
                if rule.startswith("blank_") else "n/a (hand-written)",
        })

    for base, rule in COVERAGE_RULE.items():
        for suffix in (".tsv", ".columns.tsv"):
            path = f"{base}{suffix}"
            root = sup if base.startswith("supplement/") else docs
            full = f"{root}/{os.path.basename(path)}"
            if os.path.exists(full):
                add(path, rule, "cleaned-data step of 2026-11-26 (new file)",
                    "doc" if base.startswith("docs/") else "table")
    for t in sorted(os.listdir(sup)):
        if t.endswith(("_cleaned.tsv", "_unfiltered.tsv")) and f"supplement/{t[:-4]}" not in COVERAGE_RULE:
            rule = ("blank_read_removal_cleaned_s10" if t.startswith("S10")
                    else "blank_read_removal_cleaned_percell")
            add(f"supplement/{t}", rule, "cleaned-data step of 2026-11-26 (new file)")
    work = st["work"]
    for sub, rule, note in (
            ("virulence/runs", "blank_read_removal_virulence_kma; blank_read_removal_virulence_reads",
             "KMA of the three virulence databases on the cleaned reads, and the PHI-base hits of the whole run "
             "minus the hits of the removed reads"),
            ("phibase_removed", "blank_read_removal_phibase_removed", "PHI-base hits of the removed reads"),
            ("phibase_check", "blank_read_removal_phibase_check",
             "full PHI-base run on the cleaned reads of two small animals, the subtraction check"),
            ("level_comparison", "blank_read_removal_cleaned_level_comparison",
             "reads, contigs and bins on the cleaned reads and cells, cleaned and unfiltered"),
            ("pathogens", "blank_read_removal_cleaned_pathogens", "read layer of the pathogen taxa"),
            ("counts", "blank_read_removal_cleaned_counts",
             "contig_function_counts on the cleaned and on the unfiltered cell equivalents"),
            ("s10", "blank_read_removal_cleaned_s10", "the S10 family, cleaned and unfiltered")):
        if os.path.isdir(f"{work}/{sub}"):
            add(f"results/blank_read_removal/cleaned_all/{sub}/", rule, note, kind="directory")
    wr(out_rows, list(rows[0]), rows)
    print("coverage rows", len(rows))


MAIN = {"s1": s1, "s3": s3, "percell": percell, "pathogens": pathogens, "comparison": comparison,
        "coverage": coverage}


def main():
    cmd = sys.argv[1]
    st = json.loads(sys.argv[2])
    MAIN[cmd](st, *sys.argv[3:])


if __name__ == "__main__":
    main()
