"""S7p: plant-pathogen markers per bin, from the plant-pathogen marker search (hit_flags.tsv, search plant_pathogen).

One row per bin (sample + bin; the `bin` column alone repeats across samples) with:
  hrp_hrc_markers_distinct    distinct markers of the families t3ss_hrp and t3ss_hrc
  all_markers_distinct        distinct markers of every plant-pathogen family
  hits_hrp_hrc, hits_all      the hit counts behind them
  hrp_hrc_markers_final, all_markers_final, hits_removed_final
                              the same after the FINAL blank cleaning (B_clean_density: a contig goes if it has at
                              least 1.0 blank read per kb or two blank rules; docs/contig_rules/density_grade_contigs.tsv,
                              where a contig not listed was never flagged and is kept). This is what the main text shows.
  blank_flag_any_rule         yes / partly / no: the hit-level flag of the plant-marker search, which also counts the
                              genus rule on its own; it is NOT the final cleaning and is kept for reference only
Bins with no hit are left out; hits on no bin are summarised in one row per sample ("unbinned").

usage: plant_pathogen_markers_by_bin.py <hit_flags.tsv> <density_grade_contigs.tsv> <out tsv>
"""
import collections
import csv
import sys

hits_path, grade_path, out_path = sys.argv[1:4]
removed = {(r["sample_id"].replace("_shotgun", ""), r["contig"]) for r in csv.DictReader(open(grade_path), delimiter="\t")
           if r["kept_B_clean_density"] != "yes"}
HRP_HRC = {"t3ss_hrp", "t3ss_hrc"}

rows = [r for r in csv.DictReader(open(hits_path), delimiter="\t") if r["search"] == "plant_pathogen"]
by = collections.defaultdict(list)
for r in rows:
    b = r["bin"] if r["bin"] not in ("", "NA") else "unbinned"
    by[(r["sample_id"].replace("_shotgun", ""), r["host"], b)].append(r)

out = []
for (sample, host, b), hs in by.items():
    hh = [r for r in hs if r["family_id"] in HRP_HRC]
    flags = {r["blank_derived"] for r in hs}
    out.append({
        "sample_id": sample, "host": host, "bin": b,
        "bin_gtdb_genus": next((r["bin_gtdb_genus"] for r in hs if r["bin_gtdb_genus"] not in ("", "NA")), ""),
        "in_analysis_bin": hs[0]["in_analysis_bin"],
        "hrp_hrc_markers_distinct": len({r["marker"] for r in hh}),
        "all_markers_distinct": len({r["marker"] for r in hs}),
        "hits_hrp_hrc": len(hh), "hits_all": len(hs),
        "hrp_hrc_markers_final": len({r["marker"] for r in hh if (sample, r["contig"]) not in removed}),
        "all_markers_final": len({r["marker"] for r in hs if (sample, r["contig"]) not in removed}),
        "hits_removed_final": sum((sample, r["contig"]) in removed for r in hs),
        "blank_flag_any_rule": "yes" if flags == {"yes"} else ("partly" if "yes" in flags else "no"),
        "families": ";".join(sorted({r["family_id"] for r in hs})),
        "hrp_hrc_markers": ";".join(sorted({r["marker"] for r in hh})),
        "hrp_hrc_markers_final_list": ";".join(sorted({r["marker"] for r in hh if (sample, r["contig"]) not in removed})),
    })
out.sort(key=lambda r: (-r["hrp_hrc_markers_distinct"], -r["all_markers_distinct"], r["sample_id"], r["bin"]))
with open(out_path, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
top = [r for r in out if r["hrp_hrc_markers_final"] >= 5 and r["bin"] != "unbinned"]
print(f"S7p: {len(out)} rows; bins with >= 5 distinct hrp/hrc markers: "
      + ", ".join(f"{r['sample_id']} {r['bin']} ({r['hrp_hrc_markers_distinct']}/{r['all_markers_distinct']}, "
                  f"final {r['hrp_hrc_markers_final']}/{r['all_markers_final']}, {r['hits_removed_final']} hit(s) removed)" for r in top))
