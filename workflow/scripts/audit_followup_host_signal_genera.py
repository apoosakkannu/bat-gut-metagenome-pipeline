"""Audit follow-up, job 4: host-signal test on the pruned 508-bin tree, and the bins behind "seven genera".

Part 1 compares two runs of workflow/scripts/bin_phylogeny_host_structure.py (unchanged code, settings
`bin_phylogeny.host_structure`): HS509 on the published inputs (must reproduce supplement/S9_phylogeny/*.tsv) and
HS508 on the pruned 508 inputs (selected_bins_508, clusters_508, bin_phylogeny.rooted_508.nwk, analysis bins without
SRR31861027__bin.2). It writes supplement/S9_phylogeny/host_signal_508.tsv (new) and
docs/audit_followup/host_signal_508_vs_509.tsv, and checks that the rerun reproduces the existing
cluster_host_composition_508.tsv and cluster_host_summary_508.tsv (6c2a484) byte for byte.

Part 2 lists the bins of the seven strain-sharing genera (config strain_sharing.genera) under the two matching
rules: GTDB genus with the alphabet suffix stripped (Serratia_A/_J -> Serratia, Pseudomonas_E -> Pseudomonas; the
rule of strain_sharing.py select, c44363d) and the exact GTDB genus name (S4_bins_508). Writes
docs/audit_followup/seven_genera_bins.tsv.

usage: audit_followup_host_signal_genera.py REPO_ROOT HS509_DIR HS508_DIR
"""
import csv
import filecmp
import os
import re
import shutil
import sys

GENERA = ["Erwinia", "Pantoea", "Rahnella", "Serratia", "Lonsdalea", "Pseudomonas", "Asaia"]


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
    root, hs509, hs508 = (a.rstrip("/") for a in sys.argv[1:4])
    s9 = f"{root}/supplement/S9_phylogeny"
    for f in ("host_signal", "cluster_host_composition", "cluster_host_summary", "permanova", "weighted_unifrac",
              "sample_bins"):
        if not filecmp.cmp(f"{hs509}/{f}.tsv", f"{s9}/{f}.tsv", shallow=False):
            sys.exit(f"regression: the 509 rerun does not reproduce supplement/S9_phylogeny/{f}.tsv")
    for f in ("cluster_host_composition", "cluster_host_summary", "permanova", "weighted_unifrac", "sample_bins"):
        if not filecmp.cmp(f"{hs508}/{f}.tsv", f"{s9}/{f}_508.tsv", shallow=False):
            sys.exit(f"the 508 rerun does not reproduce the committed supplement/S9_phylogeny/{f}_508.tsv")
    print("checks passed: 509 rerun == published S9; 508 rerun == committed S9 _508 files")
    dst = f"{s9}/host_signal_508.tsv"
    if os.path.exists(dst):
        sys.exit(f"refusing to overwrite {dst}")
    shutil.copyfile(f"{hs508}/host_signal.tsv", dst)
    print(f"wrote {dst}")

    a = {(r["tree_set"], r["statistic"], r["permute"]): r for r in rd(f"{hs509}/host_signal.tsv")}
    b = {(r["tree_set"], r["statistic"], r["permute"]): r for r in rd(f"{hs508}/host_signal.tsv")}
    rows = []
    for k in a:
        for tag, r in (("509", a[k]), ("508", b[k])):
            obs, mean = float(r["observed"]), float(r["null_mean"])
            rows.append({"bin_set": tag, "tree_set": k[0], "statistic": k[1],
                         "null_model": {"bins": "host labels permuted over bins",
                                        "samples": "host labels permuted over whole samples (a sample's bins move together)"}[k[2]],
                         "observed": r["observed"], "expected_null_mean": f"{mean:.2f}", "null_sd": f"{float(r['null_sd']):.2f}",
                         "null_range": f"{r['null_min']}-{r['null_max']}", "p_value": r["p_value"],
                         "permutations": r["permutations"], "observed_over_expected": f"{obs / mean:.3f}",
                         "n_tips": r["n_tips"], "n_mallard_bins": r["n_mallard_bins"],
                         "n_nathusius_bat_bins": r["n_nathusius_bat_bins"], "n_samples": r["n_samples"],
                         "identical_508_vs_509": "yes" if a[k] == b[k] else "no"})
    write(f"{root}/docs/audit_followup/host_signal_508_vs_509.tsv", rows)

    # ---------------------------------------------------------------- part 2: the seven genera
    ss = {r["genome_id"]: r for r in rd(f"{root}/docs/strain_sharing_public_bats_23/bins_selected.tsv")
          if r["cohort"] == "animals"}
    out = []
    for r in rd(f"{root}/supplement/S4_bins_508.tsv"):
        g = r["gtdb_genus"]
        stripped = re.sub(r"_[A-Z]+$", "", g)
        if stripped not in GENERA and r["bin_id"] not in ss:
            continue
        s = ss.get(r["bin_id"], {})
        out.append({
            "bin_id": r["bin_id"], "animal": r["run_accession"], "sample_id": r["sample_id"],
            "host_group": r["host_group"], "gtdb_genus": g, "genus_suffix_stripped": stripped,
            "gtdb_species": r["gtdb_species"], "quality": r["quality"],
            "checkm2_completeness": r["checkm2_completeness"], "analysis_set_508": r["analysis_set"],
            "bacterial": r["bacterial"],
            "matches_exact_genus_rule": "yes" if g in GENERA else "no",
            "matches_suffix_stripped_rule": "yes" if stripped in GENERA else "no",
            "in_strain_sharing_c44363d": "yes" if s.get("included") == "yes" else ("excluded" if s else "no"),
            "strain_sharing_note": s.get("reason", ""),
            "counted_in_34": "yes" if (s.get("included") == "yes") else "no",
            "counted_in_25": "yes" if (g in GENERA and r["analysis_set"] == "yes" and r["bacterial"] == "yes") else "no",
        })
    order = {g: i for i, g in enumerate(GENERA)}
    out.sort(key=lambda r: (r["counted_in_34"] != "yes", order.get(r["genus_suffix_stripped"], 99), r["gtdb_genus"],
                            r["sample_id"], r["bin_id"]))
    n34 = sum(r["counted_in_34"] == "yes" for r in out)
    n25 = sum(r["counted_in_25"] == "yes" for r in out)
    n34b = sum(r["matches_suffix_stripped_rule"] == "yes" and r["analysis_set_508"] == "yes" and r["bacterial"] == "yes"
               for r in out)
    if (n34, n25, n34b) != (34, 25, 34):
        sys.exit(f"expected 34 / 25 / 34 bins, got {n34} / {n25} / {n34b}")
    print("check passed: c44363d selection = 34 = suffix-stripped rule on the 508 analysis bins; exact rule = 25")
    write(f"{root}/docs/audit_followup/seven_genera_bins.tsv", out)


if __name__ == "__main__":
    main()
