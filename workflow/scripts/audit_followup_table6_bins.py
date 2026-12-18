"""Audit follow-up, job 3: the bins behind the Table 6 "bins flagged" counts, under both sources.

Sources (nothing recomputed):
- final rules: docs/virulence_b_clean_density/lens_bin_flags.tsv (e38d766), primary tier, B_clean_density;
- table6_host_lens_508 route: results/stage3f_virulence_lens/virulence_lens_by_bin.tsv, column
  `lens_flag_bacteria_only` (what make_table6.py counts), without SRR31861027__bin.2 as in the 508 rebuild.

Flag rule in both (config `virulence_lens.bin_flag`): a bin is flagged for a lens when its Kraken2 majority genus is
in that lens's genus list and it carries >= 3 diagnostic hits of the lens under the lens's own filter.

Writes docs/audit_followup/table6_flagged_bins.tsv (one row per bin flagged anywhere) and
docs/audit_followup/table6_flag_counts.tsv (per host group: human, animal, human-or-animal, plant, both sources).

usage: audit_followup_table6_bins.py REPO_ROOT RESULTS_DIR
"""
import csv
import os
import sys
from collections import defaultdict

DROPPED = "SRR31861027__bin.2"
HOSTS = ["Mallard", "Nathusius' bat", "Blackbird", "Wood pigeon"]
OLD_HOST = {"Mallard": "Mallard", "Nathusius bat": "Nathusius' bat", "Black bird": "Blackbird",
            "Wood pigeon": "Wood pigeon"}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows):
    if os.path.exists(path):
        sys.exit(f"refusing to overwrite {path}")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main():
    root, res = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/")
    new = {r["bin_id"]: r for r in rd(f"{root}/docs/virulence_b_clean_density/lens_bin_flags.tsv")
           if r["length_tier"] == "primary"}
    old = {}
    for r in rd(f"{res}/stage3f_virulence_lens/virulence_lens_by_bin.tsv"):
        old[f"{r['run_accession']}__{r['bin']}"] = r
    s4 = {r["bin_id"]: r for r in rd(f"{root}/supplement/S4_bins_508.tsv")}

    rows = []
    for bid in sorted(set(new) | set(old), key=lambda b: (b.split("__")[0], int(b.split(".")[-1]))):
        n, o = new.get(bid), old.get(bid)
        fn = set((n or {}).get("lens_flag_B_clean_density", "").split(";")) - {""}
        fo = set((o or {}).get("lens_flag_bacteria_only", "").split(";")) - {""}
        fb = set((n or {}).get("lens_flag_B", "").split(";")) - {""}
        if not (fn or fo or fb):
            continue
        host = (n or {}).get("host_group") or OLD_HOST.get(o["host_group_bacteria_only"], o["host_group_bacteria_only"])
        hits_old = dict(zip((o or {}).get("lens_flag_bacteria_only", "").split(";"),
                            (o or {}).get("lens_flag_hits_bacteria_only", "").split(";"))) if o else {}
        in508 = bid != DROPPED and (s4.get(bid, {}).get("analysis_set") == "yes")
        rows.append({
            "bin_id": bid, "host_group": host, "sample_id": (n or o)["sample_id"],
            "gtdb_genus": (n or {}).get("gtdb_genus") or s4.get(bid, {}).get("gtdb_genus", ""),
            "kraken2_majority_genus": (n or o)["kraken2_majority_genus"], "in_508_bins": "yes" if in508 else "no",
            "flag_final_rules": ";".join(sorted(fn)),
            "flag_table6_host_lens_508_route": ";".join(sorted(fo)) if in508 else "(bin not in the 508 set)",
            "human_hits_final": (n or {}).get("human_diagnostic_hits_B_clean_density", ""),
            "animal_hits_final": (n or {}).get("animal_diagnostic_hits_B_clean_density", ""),
            "plant_hits_final": (n or {}).get("plant_diagnostic_hits_B_clean_density", ""),
            "flag_hits_old_route": ";".join(f"{k}:{v}" for k, v in hits_old.items()),
            "counted_in_human": "yes" if "human" in fn else "no",
            "counted_in_animal": "yes" if "animal" in fn else "no",
            "counted_in_human_or_animal": "yes" if fn & {"human", "animal"} else "no",
            "rule": "Kraken2 majority genus in the lens genus list AND >= 3 diagnostic hits of that lens "
                    "(virulence_lens.bin_flag); human and animal hits under the commensal filter, plant under all",
            "note": ("dropped by the bin rule (blank-like); flagged plant under B / 500 bp only" if bid == DROPPED else
                     ("not human-flagged: " + str((n or {}).get("human_diagnostic_hits_B_clean_density")) +
                      " human hit(s) < 3" if fn == {"animal"} else
                      ("not animal-flagged: " + str((n or {}).get("animal_diagnostic_hits_B_clean_density")) +
                       " animal hit(s) < 3" if fn == {"human"} else ""))),
        })
    write(f"{root}/docs/audit_followup/table6_flagged_bins.tsv", rows)

    counts = []
    for h in HOSTS + ["All animals"]:
        sel = [r for r in rows if (h == "All animals" or r["host_group"] == h) and r["in_508_bins"] == "yes"]
        o = [set(r["flag_table6_host_lens_508_route"].split(";")) - {""} for r in sel]
        f = [set(r["flag_final_rules"].split(";")) - {""} for r in sel]
        n_bins = sum(1 for b in s4.values() if b["analysis_set"] == "yes" and b["bacterial"] == "yes"
                     and (h == "All animals" or {"mallard": "Mallard", "nathusius_bat": "Nathusius' bat",
                                                 "blackbird": "Blackbird", "wood_pigeon": "Wood pigeon"}[b["host_group"]] == h))
        counts.append({
            "host_group": h, "bins_508": n_bins,
            "final_human": sum("human" in x for x in f), "final_animal": sum("animal" in x for x in f),
            "final_human_or_animal": sum(bool(x & {"human", "animal"}) for x in f),
            "final_plant": sum("plant" in x for x in f),
            "table6_508_route_human": sum("human" in x for x in o),
            "table6_508_route_animal": sum("animal" in x for x in o),
            "table6_508_route_human_or_animal": sum(bool(x & {"human", "animal"}) for x in o),
            "table6_508_route_plant": sum("plant" in x for x in o),
            "bins_human_or_animal": ";".join(r["bin_id"] for r, x in zip(sel, f) if x & {"human", "animal"}),
        })
    write(f"{root}/docs/audit_followup/table6_flag_counts.tsv", counts)


if __name__ == "__main__":
    main()
