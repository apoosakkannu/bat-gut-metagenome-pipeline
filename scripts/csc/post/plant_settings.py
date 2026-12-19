"""Settings file of the first manuscript's plant_interaction_profile.py `tables` step for a CSC set.

The first manuscript's settings are config.yaml plant_interaction_profile (families, thresholds, panels) with its
own inputs and counts. Here the inputs are the set's: bin_table = the set's bin_function_table (patch 1),
bin_annotations = the set's function-job eggNOG table of the bins, samples = the set's sample view (run_accession,
group `sample`, host = host-group label); expected_bins / expected_animals are counted from those same files at run
time (they guarded the first manuscript's fixed 509 and 13/18/21/8). The panel counts (11 Erwiniaceae, 62
Escherichia) stay as configured: the reference panels are the first manuscript's (resources/csc_post/plant_interaction/).

usage: python -I plant_settings.py <settings json file (config block)> <bin_function_table.tsv> <bin eggNOG annotations>
                                    <sheet.tsv> <context.json> <out samples.tsv> <out settings.json>
"""
import csv
import json
import sys

base, bft, ann, sheet, ctx, out_samples, out_json = sys.argv[1:8]
S = json.load(open(base))
c = json.load(open(ctx))
with open(bft, newline="") as h:
    n_bins = sum(1 for r in csv.DictReader(h, delimiter="\t") if r.get("bin_id"))
rows = []
with open(sheet, newline="") as h:
    for r in csv.DictReader(h, delimiter="\t"):
        if r["group"] == "control":
            continue
        rows.append({"run_accession": r["run_accession"], "sample_id": r["sample_id"], "group": "sample",
                     "host": c["labels"][r["host"]]})
with open(out_samples, "w", newline="") as h:
    w = csv.DictWriter(h, ["run_accession", "sample_id", "group", "host"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
S.update({"bin_table": bft, "bin_annotations": ann, "samples": out_samples, "expected_bins": n_bins,
          "expected_animals": {c["labels"][g]: sum(1 for r in rows if r["host"] == c["labels"][g]) for g in c["groups"]}})
S.pop("erwiniaceae_entries", None)
with open(out_json, "w") as h:
    json.dump(S, h, separators=(",", ":"))
print(f"{n_bins} bins, animals per host group {S['expected_animals']}")
