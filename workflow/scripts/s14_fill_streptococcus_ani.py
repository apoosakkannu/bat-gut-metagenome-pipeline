"""S14 with the S. alactolyticus ANI filled from the Streptococcus genome check.

The six mallard S. alactolyticus bins of S14 have no `best_panel_ani_pct`. The Streptococcus check
(results/streptococcus_check/ani_summary.tsv, target mallard_faecavium) gives each bin's best ANI per reference group
in `best_per_group`; the S. alactolyticus reference genomes are the group `bovis_complex`. That value is written to
`best_panel_ani_pct`, and `nearest_panel_genome` names the group. Every other cell is copied unchanged; the script
refuses to overwrite a non-empty ANI.

usage: s14_fill_streptococcus_ani.py <S14 final tsv> <ani_summary.tsv> <species call> <group> <out tsv>
"""
import csv
import re
import sys

s14_path, ani_path, call, group, out_path = sys.argv[1:6]
best = {}
for r in csv.DictReader(open(ani_path), delimiter="\t"):
    m = re.search(rf"\b{re.escape(group)} ([0-9.]+)%", r.get("best_per_group", ""))
    if m:
        best[r["bin_id"]] = float(m.group(1))
rows = list(csv.DictReader(open(s14_path), delimiter="\t"))
filled = []
for r in rows:
    if r["final_species_call"] != call:
        continue
    if r["best_panel_ani_pct"]:
        sys.exit(f"{r['bin_id']}: best_panel_ani_pct already set ({r['best_panel_ani_pct']}); refusing to overwrite")
    if r["bin_id"] not in best:
        sys.exit(f"{r['bin_id']}: no {group} value in {ani_path}")
    r["best_panel_ani_pct"] = f"{best[r['bin_id']]:.2f}"
    r["nearest_panel_genome"] = f"S. alactolyticus genomes ({group} group of the Streptococcus check)"
    filled.append(best[r["bin_id"]])
with open(out_path, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"filled {len(filled)} bins of '{call}': {min(filled):.2f} to {max(filled):.2f}%")
