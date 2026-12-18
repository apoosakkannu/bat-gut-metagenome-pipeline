"""Table 3: the bins of pathogen species grouped into the rows of the Results table, built from S14.

config/table3_pathogen_groups.tsv names, for each printed row, the S14 final species calls it holds and carries the
printed prose (pathogen label, closest reference, finding). Everything countable is computed here from S14 and
checked against the printed cell: the number of bins and the range of the best panel ANI. A mismatch is written to
the check table, not silently corrected. S14 bins that no row claims are listed, so nothing drops out unseen.

usage: table3_pathogen_groups.py <S14 final tsv> <groups tsv> <out table tsv> <out check tsv>
"""
import csv
import re
import sys

s14_path, groups_path, out_table, out_check = sys.argv[1:5]


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


s14 = rd(s14_path)
groups = rd(groups_path)
claimed = set()
table, checks = [], []
WORD = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 10: "ten", 11: "eleven"}

for g in groups:
    calls = g["s14_final_species_calls"].split(" | ")
    missing = [c for c in calls if not any(r["final_species_call"] == c for r in s14)]
    if missing:
        sys.exit(f"row {g['row']}: S14 has no bin with the call(s) {missing}")
    bins = [r for r in s14 if r["final_species_call"] in calls]
    claimed |= {r["bin_id"] for r in bins}
    ani = [float(r["best_panel_ani_pct"]) for r in bins if r["best_panel_ani_pct"]]
    lo, hi = (min(ani), max(ani)) if ani else (None, None)
    hosts = sorted({r["host_group"] for r in bins})
    samples = sorted({r["sample_id"] for r in bins})
    table.append({
        "row": g["row"], "pathogen": g["pathogen"], "bins_n": len(bins),
        "host_groups": ";".join(hosts), "samples": ";".join(samples),
        "best_panel_ani_min_pct": "" if lo is None else f"{lo:.2f}",
        "best_panel_ani_max_pct": "" if hi is None else f"{hi:.2f}",
        "bins_printed": g["bins_printed"], "closest_reference_printed": g["closest_reference_printed"],
        "finding_printed": g["finding_printed"], "s14_final_species_calls": g["s14_final_species_calls"],
    })
    # Check 1: the bin count. The printed cell names the samples (one bin each) or gives "N ... bins".
    printed = g["bins_printed"]
    nums = [int(n) for n in re.findall(r"\b(\d+) [a-z ]*bins?\b", printed)]
    named = [s for s in samples if s.replace("_Mallard", "").replace("_wood", "") in printed or s in printed]
    n_printed = sum(nums) + (len(re.findall(r";", printed)) + 1 - len(nums) if nums and ";" in printed else 0)
    if not nums:
        n_printed = len(named)
    checks.append({"row": g["row"], "pathogen": g["pathogen"], "quantity": "bins",
                   "printed": printed, "pipeline": len(bins),
                   "equal": "yes" if n_printed == len(bins) else "CHECK"})
    # Check 2: every printed percentage must lie in the pipeline's ANI range (rounded as printed).
    pcts = [float(p) for p in re.findall(r"(\d+\.\d+)%", g["closest_reference_printed"])]
    for p in pcts:
        dec = len(str(p).split(".")[1])
        ok = lo is not None and round(lo, dec) - 10 ** -dec / 2 <= p <= round(hi, dec) + 10 ** -dec / 2
        checks.append({"row": g["row"], "pathogen": g["pathogen"], "quantity": "best panel ANI (%)",
                       "printed": p, "pipeline": "" if lo is None else f"{lo:.2f} to {hi:.2f}",
                       "equal": "yes" if ok else "CHECK"})

unclaimed = [r for r in s14 if r["bin_id"] not in claimed]
for r in unclaimed:
    checks.append({"row": "", "pathogen": r["final_species_call"], "quantity": "S14 bin in no Table 3 row",
                   "printed": "", "pipeline": f"{r['bin_id']} ({r['host_group']}, {r['category']})",
                   "equal": "not in Table 3"})

with open(out_table, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(table[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(table)
with open(out_check, "w", newline="") as fh:
    w = csv.DictWriter(fh, ["row", "pathogen", "quantity", "printed", "pipeline", "equal"], delimiter="\t",
                       lineterminator="\n")
    w.writeheader()
    w.writerows(checks)
n_bad = sum(c["equal"] == "CHECK" for c in checks)
print(f"Table 3: {len(table)} rows, {sum(t['bins_n'] for t in table)} bins; {len(unclaimed)} S14 bins in no row; "
      f"{n_bad} printed values differ")
