"""Bin phylogeny, step 1: which bins enter the tree.

Reads tables that already exist (nothing is recomputed):
- results/bin_domain_check/bin_domain_check.tsv: GTDB domain, the `domain_call` and the eukaryotic-contig flag that
  keep non-bacterial and eukaryotic bins out, plus CheckM2 completeness;
- results/funcgen/funcgen_bins.tsv: GTDB taxonomy, host group, sample and size.

Kept: GTDB domain Bacteria, `domain_call` not `not_bacterial`, no eukaryotic-contig flag, and CheckM2 completeness at
least `min_completeness`. The bin FASTA of every kept bin is listed for skani.

usage: bin_phylogeny_select.py <bin_domain_check.tsv> <funcgen_bins.tsv> <binning analysis dir> <settings json>
                               <out selected.tsv> <out bins.list> <out excluded.tsv>
"""
import csv
import json
import os
import sys

dom_path, fg_path, bina, settings_json, out_sel, out_list, out_exc = sys.argv[1:8]
S = json.loads(settings_json)
MIN_COMPLETENESS = float(S["min_completeness"])


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


dom = {r["bin_id"]: r for r in rd(dom_path)}
fg = {r["bin_id"]: r for r in rd(fg_path)}
if set(dom) != set(fg):
    sys.exit("bin_domain_check and funcgen_bins cover different bins")

RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")

selected, excluded = [], []
for bin_id in sorted(dom):
    d, f = dom[bin_id], fg[bin_id]
    completeness = float(d["checkm2_completeness"])
    reasons = []
    if d["gtdb_domain"] != "Bacteria":
        reasons.append(f"gtdb_domain_{d['gtdb_domain']}")
    if d["domain_call"] == "not_bacterial":
        reasons.append("domain_call_not_bacterial")
    if d["eukaryotic_flag"] == "yes":
        reasons.append("eukaryotic_contigs")
    if completeness < MIN_COMPLETENESS:
        reasons.append(f"completeness_lt_{MIN_COMPLETENESS:g}")

    fa = f"{bina}/runs/{f['run_accession']}/refined_bins/{f['bin']}.fa"
    row = {
        "bin_id": bin_id,
        "host_group": f["host_group"],
        "run_accession": f["run_accession"],
        "sample_id": f["sample_id"],
        "bin": f["bin"],
        "quality": f["quality"],
        "checkm2_completeness": d["checkm2_completeness"],
        "checkm2_contamination": d["checkm2_contamination"],
        "size_bp": f["size_bp"],
        "contigs": f["contigs"],
        "gtdb_classification": f["gtdb_classification"],
        **{f"gtdb_{rank}": f.get(f"gtdb_{rank}", "") for rank in RANKS},
        "gtdb_closest_reference": f.get("gtdb_closest_reference", ""),
        "has_species_match": "yes" if f.get("gtdb_species", "").strip() not in ("", "s__") else "no",
        "fasta": fa,
    }
    if reasons:
        excluded.append({**row, "exclusion_reasons": ";".join(reasons)})
        continue
    if not os.path.exists(fa):
        sys.exit(f"missing bin FASTA for {bin_id}: {fa}")
    selected.append(row)

fields = ["bin_id", "host_group", "run_accession", "sample_id", "bin", "quality", "checkm2_completeness",
          "checkm2_contamination", "size_bp", "contigs", "gtdb_classification",
          *[f"gtdb_{rank}" for rank in RANKS], "gtdb_closest_reference", "has_species_match", "fasta"]
write(out_sel, selected, fields)
write(out_exc, excluded, fields + ["exclusion_reasons"])
with open(out_list, "w") as handle:
    for row in selected:
        handle.write(os.path.abspath(row["fasta"]) + "\n")

no_species = sum(1 for r in selected if r["has_species_match"] == "no")
print(f"bins read: {len(dom)}")
print(f"selected: {len(selected)} (without a GTDB species match: {no_species})")
print(f"excluded: {len(excluded)}")
