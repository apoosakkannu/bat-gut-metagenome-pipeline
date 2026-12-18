"""Audit follow-up, job 2: every acquired-gene count of every host group, from every source, side by side.

Nothing is recomputed and no result changes. The script only reads committed tables (and the untracked
`results/level_comparison` and `results/read_supported_acquired` tables the rules left) and writes:

- docs/audit_followup/acquired_counts_side_by_side.tsv: one row per source and host group, with the script, file,
  commit, gene unit, database rule, read rule, contig tier, blank version and bin set of the source, and its carrier,
  read, contig and bin counts with the gene lists.
- docs/audit_followup/acquired_gene_membership_final.tsv: one row per host group and gene unit, saying at which level
  and under which definition (final rules) the gene is counted, so every difference between the sources can be
  traced to named genes.

usage: audit_followup_acquired_counts.py REPO_ROOT RESULTS_DIR
"""
import csv
import os
import subprocess
import sys
from collections import defaultdict

HOSTS = ["Mallard", "Nathusius' bat", "Blackbird", "Wood pigeon", "All animals"]
NORM = {"mallard": "Mallard", "nathusius_bat": "Nathusius' bat", "blackbird": "Blackbird",
        "wood_pigeon": "Wood pigeon", "Nathusius’ bat": "Nathusius' bat", "all": "All animals"}
PRIMARY = "primary"
CLEAN = "_B_clean_density"

UNIT_HEADLINE = ("curated headline acquired layer: MEGARes/ResFinder hits that config/megares_curation.tsv puts in "
                 "category acquired, headline 1 (gene unit = ResFinder gene + its MEGARes group)")
UNIT_V5 = ("acquired genes v5: CARD (RGI Perfect/Strict) at >= 80% identity, or CARD absent and >= 2 of 4 supporting "
           "databases (ResFinder/MEGARes, AMRFinderPlus, SARG); mphB excluded")
READ_SUPPORTED = ("read-supported layer: headline acquired unit seen by BOTH ResFinder and MEGARes at the read rule "
                  "(KMA >= 90% identity, >= 5 reads, >= 50% of reference covered, reference >= 150 aa); carb and sfo "
                  "native in bats")
READ_FILTERED = "filtered read level: the same read rule, ONE database is enough (level_comparison `reads`)"
READ_UNFILTERED = "unfiltered read level: same identity, any read number and coverage (level_comparison `reads_unfiltered`)"


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def norm(h):
    return NORM.get(h, h)


def main():
    root, res = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/")
    shared = os.path.dirname(res)

    def commit(path, in_repo=True):
        p = subprocess.run(["git", "-C", shared, "log", "-1", "--format=%h", "--", path], capture_output=True, text=True)
        return p.stdout.strip()

    rows = []

    def add(source, script, file, comm, unit, db_rule, read_rule, tier, blank, bin_set, per_host, note=""):
        for h in HOSTS:
            v = per_host.get(h)
            if v is None:
                continue
            rows.append({"source": source, "script": script, "file": file, "commit": comm, "gene_unit": unit,
                         "database_rule": db_rule, "read_rule": read_rule, "contig_tier": tier,
                         "blank_version": blank, "bin_set": bin_set, "host_group": h,
                         "carriers": v.get("carriers", ""), "genes_reads": v.get("reads", ""),
                         "genes_contigs": v.get("contigs", ""), "genes_bins": v.get("bins", ""),
                         "gene_list_reads": v.get("lr", ""), "gene_list_contigs": v.get("lc", ""),
                         "gene_list_bins": v.get("lb", ""), "note": note})

    # ---- 1. manuscript as printed (manuscript_full_v1.md @ 2226148): text, Table 4, Table 10 (identical rows)
    ms = {"Mallard": ("9 of 13", 12, 12, 5), "Nathusius' bat": ("5 of 18", 3, 3, 1),
          "Blackbird": ("1 of 21", 7, 1, 0), "Wood pigeon": ("0 of 8", 0, 0, 0)}
    for src, note in (("manuscript text, Results 4 and 6", "carriers from Results 4 (also Abstract); gene counts from "
                       "Results 6 and the 'Which genes' paragraph (12 mallard contig genes)"),
                      ("manuscript Table 4 as printed", "Table 4 printed rows 'Carriers' and 'Distinct acquired genes: "
                       "read-supported / contig / bin'"),
                      ("manuscript Table 10 as printed", "Table 10 row 'Acquired genes: reads / contigs / bins'; "
                       "no carrier row")):
        per = {h: {"carriers": c if "Table 10" not in src else "", "reads": r, "contigs": co, "bins": b}
               for h, (c, r, co, b) in ms.items()}
        add(src, "none (hand-written text)", "docs/manuscript_assembly/manuscript_full_v1.md", "2226148",
            "reads: read-supported layer; contigs and bins: acquired v5", "as the matching sources below",
            READ_SUPPORTED, "primary (>= 1.5 kb)", "B_clean_density (stated)", "508", per, note)

    # ---- 2. Figure 5 B, set B (4ccc3d2) and the earlier 500 bp figure
    for f, comm_note, tier in (("results/manuscript/resistome_figure_set_b_b_counts.tsv", "", "primary (>= 1.5 kb)"),
                               ("results/manuscript/resistome_figure_b_counts.tsv", "earlier figure, 500 bp scope",
                                "all tiers (>= 500 bp)")):
        per = {}
        for r in rd(f"{root}/{f}"):
            per[norm(r["host_group"])] = {"reads": r["genes_reads"], "contigs": r["genes_contigs"],
                                          "bins": r["genes_bins"], "lr": r.get("gene_list_reads", ""),
                                          "lc": r.get("gene_list_contigs", ""), "lb": r.get("gene_list_bins", "")}
        script = "workflow/scripts/resistome_figure_set_b.py" if "set_b" in f else "workflow/scripts/resistome_figure.py"
        add("Figure 5 B" + (" (set B, current)" if "set_b" in f else " (earlier 500 bp version)"), script, f,
            commit(f), "reads: read-supported layer; contigs and bins: acquired v5", UNIT_V5, READ_SUPPORTED, tier,
            "B (blank cleaning changes no acquired call, 02a2e88)" if "set_b" in f else "none (bacteria-only)",
            "509 (= 508 for acquired genes)" if "set_b" in f else "509", per, comm_note)

    # ---- 3. level_comparison: 500 bp original, e2714fd B primary, 02a2e88 B_clean_density primary
    lc = defaultdict(dict)
    for r in rd(f"{res}/level_comparison/by_host_group.tsv"):
        if r["gene_set"] == "resistome_acquired" and r["host_group"] != "blank":
            lc[norm(r["host_group"])] = {"reads": r["genes_reads"], "contigs": r["genes_contigs_bacteria_only"],
                                         "bins": r["genes_bins_bacteria_only"]}
    lg = defaultdict(lambda: defaultdict(set))
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        if r["gene_set"] != "resistome_acquired" or r["host_group"] == "blank":
            continue
        h = norm(r["host_group"])
        for lvl, col in (("lr", "reads"), ("lc", "contigs_bacteria_only"), ("lb", "bins_bacteria_only")):
            if r[col] == "1":
                lg[h][lvl].add(r["gene"])
                lg["All animals"][lvl].add(r["gene"])
    for h in lg:
        lc.setdefault(h, {})
        for lvl in ("lr", "lc", "lb"):
            lc[h][lvl] = ";".join(sorted(lg[h][lvl]))
        if h == "All animals":
            lc[h].update({"reads": len(lg[h]["lr"]), "contigs": len(lg[h]["lc"]), "bins": len(lg[h]["lb"])})
    add("level_comparison (original, 500 bp)", "workflow/scripts/level_comparison.py",
        "results/level_comparison/by_host_group.tsv (+ genes.tsv for the lists)", commit("workflow/scripts/level_comparison.py"),
        "curated headline", UNIT_HEADLINE, READ_FILTERED, "all tiers (>= 500 bp), bacteria-only columns",
        "none", "517 analysis bins", lc, "results/ is untracked; commit = last commit of the script")
    for f, comm, ver, blank in (("docs/resistome_contig_rules/level_comparison_contig_rules.tsv", "e2714fd", "_B", "B"),
                                ("docs/resistome_b_clean_density/level_comparison_b_clean_density.tsv", "02a2e88",
                                 CLEAN, "B_clean_density")):
        per = {}
        for r in rd(f"{root}/{f}"):
            if r["gene_set"] == "acquired" and r["length_tier"] == PRIMARY:
                per[r["host_group"]] = {"reads": r["reads"], "contigs": r["contigs" + ver], "bins": r["bins_509" + ver]}
        add(f"level_comparison rebuild ({blank}, primary)",
            "workflow/scripts/resistome_contig_rules.py" if comm == "e2714fd" else
            "workflow/scripts/resistome_b_clean_density.py", f, comm, "curated headline", UNIT_HEADLINE, READ_FILTERED,
            "primary (>= 1.5 kb); reads have no tier", blank, "509 (= 508 for acquired genes)" if blank == "B" else "508",
            per)

    # ---- 4. Table 4 family
    for f, script, label, bins in (
            ("results/manuscript/table4_resistance_genes.tsv", "workflow/scripts/make_table4.py",
             "Table 4 (committed, original)", "517"),
            ("results/manuscript/table4_resistance_genes_508.tsv", "workflow/scripts/make_table4.py",
             "Table 4 (committed, 508)", "508"),
            ("results/manuscript/table4_v2.tsv", "workflow/scripts/make_table4_v2.py", "Table 4 v2 (committed)", "509"),
            ("results/manuscript/table4_v2_508.tsv", "workflow/scripts/make_table4_v2.py", "Table 4 v2 (committed, 508)",
             "508")):
        per = {}
        for r in rd(f"{root}/{f}"):
            vals = list(r.values())
            per[norm(vals[0])] = {"carriers": vals[2], "reads": vals[3], "contigs": vals[4], "bins": vals[5]}
        carrier = ("carriers = acquired gene in reads OR on contigs" if "v2" not in f else
                   "carriers = curated contig route only")
        add(label, script, f, commit(f), "reads: read-supported layer; contigs and bins: curated headline",
            UNIT_HEADLINE, READ_SUPPORTED, "all tiers (>= 500 bp), bacteria-only", "none", bins, per, carrier)
    per_v5 = {}
    for f, label, bins in (("results/manuscript/acquired_v5_by_host_group.tsv", "acquired v5 (committed, 500 bp)", "509"),
                           ("results/manuscript/acquired_v5_by_host_group_508.tsv", "acquired v5 (committed, 500 bp, 508)",
                            "508")):
        per = {}
        for r in rd(f"{root}/{f}"):
            bcol = [k for k in r if k.startswith("acquired_genes_bin_")][0]
            lb = [k for k in r if k.startswith("acquired_gene_list_bin_")][0]
            per[r["host_group"]] = {"carriers": r["carriers_v3_of_n"], "contigs": r["acquired_genes_contig"],
                                    "bins": r[bcol], "lc": r["acquired_gene_list_contig"], "lb": r[lb]}
        add(label, "workflow/scripts/acquired_genes_v3.py --version v5", f, commit(f), "acquired v5", UNIT_V5, "no read level",
            "all tiers (>= 500 bp), bacteria-only", "none", bins, per, "the source of the 500 bp S10d (6 of 18 bats)")
    t4 = {r["host_group"]: r for r in rd(f"{root}/docs/resistome_b_clean_density/table4_b_clean_density.tsv")
          if r["length_tier"] == PRIMARY}
    for unit, label, cc, gc, bc in (("acquired v5", "Table 4 rebuild, acquired v5 (B_clean_density, primary)",
                                     "acquired_v5_carriers", "acquired_v5_genes_contig", "acquired_v5_genes_bin_509"),
                                    ("curated headline", "Table 4 rebuild, curated headline (B_clean_density, primary)",
                                     "animals_with_acquired_gene_curated_contig", "acquired_genes_contig",
                                     "acquired_genes_bin_509")):
        per = {h: {"carriers": r[cc + CLEAN], "reads": r["acquired_genes_read_supported"], "contigs": r[gc + CLEAN],
                   "bins": r[bc + CLEAN]} for h, r in t4.items()}
        add(label, "workflow/scripts/resistome_b_clean_density.py",
            "docs/resistome_b_clean_density/table4_b_clean_density.tsv", "02a2e88",
            ("reads: read-supported layer; contigs and bins: " + unit), UNIT_V5 if unit == "acquired v5" else UNIT_HEADLINE,
            READ_SUPPORTED, "primary (>= 1.5 kb)", "B_clean_density", "508", per)

    # ---- 5. read-supported layer and S8
    per = {}
    for r in rd(f"{res}/read_supported_acquired/summary.tsv"):
        if r["host_group"] != "blank":
            per[norm(r["host_group"])] = {"carriers": f"{r['samples_with_read_supported_gene']} of {r['samples']}",
                                          "reads": r["genes"], "lr": r["gene_list"]}
    add("read-supported layer", "workflow/scripts/read_supported_acquired.py",
        "results/read_supported_acquired/summary.tsv", commit("workflow/scripts/read_supported_acquired.py"),
        "curated headline, read level", UNIT_HEADLINE, READ_SUPPORTED, "no contigs", "not applicable", "none", per,
        "carriers here = animals with a read-supported gene (not carriage)")
    for f, label, cmt, cols in (("supplement/S8b_acquired_by_host_group.tsv", "S8b (committed, 500 bp)", commit(
            "supplement/S8b_acquired_by_host_group.tsv"), ("samples_read_supported", "samples_contig", "samples_bin")),
                                ("supplement/S8b_acquired_by_host_group_final.tsv", "S8b final, curated headline",
                                 "d2e294f", ("samples_read_supported", "samples_contig_headline", "samples_bin_headline")),
                                ("supplement/S8b_acquired_by_host_group_final.tsv", "S8b final, acquired v5", "d2e294f",
                                 ("samples_read_supported", "samples_contig_v5", "samples_bin_v5"))):
        g = defaultdict(lambda: defaultdict(set))
        for r in rd(f"{root}/{f}"):
            h = norm(r["host_group"])
            for lvl, c in zip(("lr", "lc", "lb"), cols):
                if int(r[c]) > 0:
                    g[h][lvl].add(r["gene"])
                    g["All animals"][lvl].add(r["gene"])
        per = {h: {"reads": len(d["lr"]), "contigs": len(d["lc"]), "bins": len(d["lb"]),
                   "lr": ";".join(sorted(d["lr"])), "lc": ";".join(sorted(d["lc"])), "lb": ";".join(sorted(d["lb"]))}
               for h, d in g.items()}
        for h in HOSTS:
            per.setdefault(h, {"reads": 0, "contigs": 0, "bins": 0})
        final = "final" in f
        add(label, "workflow/scripts/supplement_s8.py" if not final else "workflow/scripts/audit_followup_final_tables.py",
            f, cmt, "reads: read-supported layer; contigs and bins: " + ("acquired v5" if "v5" in label else "curated headline"),
            UNIT_V5 if "v5" in label else UNIT_HEADLINE, READ_SUPPORTED,
            "primary (>= 1.5 kb)" if final else "all tiers (>= 500 bp), bacteria-only",
            "B_clean_density" if final else "none", "508" if final else "517", per)

    cols = list(rows[0].keys())
    out = f"{root}/docs/audit_followup/acquired_counts_side_by_side.tsv"
    if os.path.exists(out):
        sys.exit(f"refusing to overwrite {out}")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {out} ({len(rows)} rows)")

    # ---- membership: why the numbers differ, gene by gene (final rules + the 500 bp short-tier units)
    s8 = rd(f"{root}/supplement/S8a_acquired_three_levels_final.tsv")
    short = defaultdict(set)
    for r in rd(f"{root}/docs/resistome_b_clean_density/animal_genes.tsv"):
        if r["length_tier"] == "short" and r["in_acquired_set" + CLEAN] == "1":
            short[(norm(r["host_group"]), r["gene_unit"])].add(r["sample_id"])
    lvl_cols = ("reads_filtered_any_database", "read_supported", "contig_headline", "contig_v5", "bin_headline", "bin_v5")
    m = defaultdict(lambda: defaultdict(set))
    rules = defaultdict(set)
    for r in s8:
        h = norm(r["host_group"])
        for c in lvl_cols:
            if str(r[c]) == "1":
                m[(h, r["gene"])][c].add(r["sample_id"])
        if r["v5_rule"]:
            rules[(h, r["gene"])].add(r["v5_rule"])
    for k in short:
        m.setdefault(k, defaultdict(set))
    # the filtered read level as level_comparison itself reports it (S6a drops the two native bat calls carb/sfo)
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        if r["gene_set"] == "resistome_acquired" and r["host_group"] != "blank" and r["reads"] == "1":
            m[(norm(r["host_group"]), r["gene"])]["reads_filtered_level_comparison"].add(r["sample_id"])
    NATIVE = {"carb": "native CARB-7 of the V. cholerae that dominates BA05554F",
              "sfo": "native SFO-1 of Serratia fonticola in 10_7"}
    mrows = []
    order = {h: i for i, h in enumerate(HOSTS)}
    for (h, g), d in sorted(m.items(), key=lambda x: (order[x[0][0]], x[0][1])):
        why = []
        if g in NATIVE and d["reads_filtered_level_comparison"] and not d["read_supported"]:
            why.append(f"reads: {NATIVE[g]} (docs/read_supported_acquired); level_comparison still counts it, the "
                       "read-supported layer and Table 4 do not")
        if d["reads_filtered_any_database"] and not d["read_supported"]:
            why.append("reads: one database only, so filtered reads count it and the read-supported layer does not")
        if d["contig_v5"] and not d["contig_headline"]:
            why.append("contigs: acquired under v5 (" + ";".join(sorted(rules[(h, g)])) +
                       ") but not in the curated headline layer")
        if d["contig_headline"] and not d["contig_v5"]:
            why.append("contigs: curated headline only")
        if d["bin_v5"] and not d["bin_headline"]:
            why.append("bins: binned v5 call, not a headline call")
        if short.get((h, g)) and not (d["contig_v5"] or d["contig_headline"]):
            why.append("contigs: only on contigs of 500-1,499 bp (short tier), so 500 bp tables count it and the "
                       "final rules do not")
        row = {"host_group": h, "gene": g}
        row["reads_filtered_level_comparison"] = len(d["reads_filtered_level_comparison"])
        for c in lvl_cols:
            row[c] = len(d[c])
        row["short_tier_v5_animals"] = len(short.get((h, g), ()))
        row["v5_rule"] = ";".join(sorted(rules[(h, g)]))
        row["animals_any_level"] = ";".join(sorted(set().union(*d.values()) | short.get((h, g), set())))
        row["why_counts_differ"] = " | ".join(why)
        mrows.append(row)
    out = f"{root}/docs/audit_followup/acquired_gene_membership_final.tsv"
    if os.path.exists(out):
        sys.exit(f"refusing to overwrite {out}")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(mrows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(mrows)
    print(f"wrote {out} ({len(mrows)} rows)")


if __name__ == "__main__":
    main()
