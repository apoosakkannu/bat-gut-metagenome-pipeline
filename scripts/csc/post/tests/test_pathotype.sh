#!/usr/bin/env bash
# scripts/csc/post/pathotype.py and scripts/csc/post/pathogen_bins.py on a small built tree: the bin gene roll-up,
# the marker patterns of every spelling the five sources use, the pathotype calls, the Escherichia scope, and the
# pathogen list's grain column. Standard library, nothing downloaded.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cd "$TOP"

# Patch 7's merged contig table. b1 is an EHEC-shaped bin (stx + eae), b2 a typical EPEC (eae + bfpA), b3 an ExPEC
# by two systems, b4 an aerobactin-only bin (one system, so no call), b5 aatA alone (not EAEC), b6 an Enterococcus
# bin carrying hylA (which must not match hlyA) and an eae-shaped gene in a non-Escherichia genus.
{ printf 'run_accession\tsample_id\thost_group\tcontig\tbin\tbacteria_only\tmerged_call\tmain_call\tmain_databases\tmain_genes\tvirulencefinder\tvirulencefinder_only\tvirulencefinder_databases\tvirulencefinder_species_groups\tvirulencefinder_genes\n'
  printf 'S1\tA\tbat\tc1\tbin.1\t1\t1\t1\tvfdb\tstx2A\t0\t0\t\t\t\n'
  printf 'S1\tA\tbat\tc2\tbin.1\t1\t1\t0\t\t\t1\t1\tvirulence_ecoli\tEscherichia coli\teae-a01-alpha_1\n'
  printf 'S1\tA\tbat\tc3\tbin.2\t1\t1\t1\tecoli_vf\teae;bfpA\t0\t0\t\t\t\n'
  printf 'S2\tB\tbat\tc4\tbin.1\t1\t1\t1\tvfdb;victors\tIuta;papC\t0\t0\t\t\t\n'
  printf 'S2\tB\tbat\tc5\tbin.2\t1\t1\t1\tvfdb\tiucC\t1\t0\tvirulence_ecoli\tEscherichia coli\tiutA\n'
  printf 'S2\tB\tbat\tc6\tbin.3\t1\t1\t1\tvfdb\taatA\t0\t0\t\t\t\n'
  printf 'S3\tC\tbird\tc7\tbin.1\t1\t1\t1\tvictors\thylA;eaeH\t0\t0\t\t\t\n'
  printf 'S3\tC\tbird\tc8\tbin.2\t1\t1\t1\tvfdb\teae;hlyA;papA_F19\t0\t0\t\t\t\n'; } > "$W"/merged_contigs.tsv

# S4: bin_id, the GTDB names and the analysis-set flags the call needs.
{ printf 'bin_id\trun_accession\tsample_id\thost\thost_group\tbin\tquality\tcheckm2_completeness\tcheckm2_contamination\tsize_bp\tcontigs\tgtdb_genus\tgtdb_species\thas_gtdb_species\tbacterial\tanalysis_set\n'
  printf 'S1__bin.1\tS1\tA\tNathusius\tbat\tbin.1\thigh\t98\t1\t5000000\t100\tg__Escherichia\ts__Escherichia coli\tyes\tyes\tyes\n'
  printf 'S1__bin.2\tS1\tA\tNathusius\tbat\tbin.2\thigh\t97\t1\t5000000\t100\tg__Escherichia\ts__Escherichia coli\tyes\tyes\tyes\n'
  printf 'S2__bin.1\tS2\tB\tNathusius\tbat\tbin.1\thigh\t96\t1\t5000000\t100\tg__Escherichia\ts__Escherichia flexneri\tyes\tyes\tyes\n'
  printf 'S2__bin.2\tS2\tB\tNathusius\tbat\tbin.2\tmedium\t80\t2\t4000000\t200\tg__Escherichia_C\ts__\tno\tyes\tyes\n'
  printf 'S2__bin.3\tS2\tB\tNathusius\tbat\tbin.3\thigh\t95\t1\t4500000\t120\tg__Escherichia\ts__Escherichia coli\tyes\tyes\tyes\n'
  printf 'S3__bin.1\tS3\tC\tmallard\tbird\tbin.1\thigh\t95\t1\t3000000\t80\tg__Enterococcus_B\ts__Enterococcus faecium\tyes\tyes\tyes\n'
  printf 'S3__bin.2\tS3\tC\tmallard\tbird\tbin.2\tlow\t40\t1\t3000000\t80\tg__Escherichia\ts__Escherichia coli\tyes\tyes\tno\n'
  printf 'S4__bin.1\tS4\tD\tmallard\tbird\tbin.1\thigh\t99\t0\t4600000\t60\tg__Yersinia\ts__Yersinia entomophaga\tyes\tyes\tyes\n'
  printf 'S4__bin.2\tS4\tD\tmallard\tbird\tbin.2\thigh\t92\t1\t1900000\t90\tg__Bartonella_A\ts__\tno\tyes\tyes\n'; } > "$W"/S4_bins.tsv

$PY -I scripts/csc/post/pathotype.py "$W"/merged_contigs.tsv config/csc/post/pathotype_markers.tsv \
    "$W"/S4_bins.tsv '{}' "$W"/out
$PY - "$W"/out <<'PY'
import csv, sys
out = sys.argv[1]
def rd(name, key):
    return {r[key]: r for r in csv.DictReader(open(f"{out}/{name}"), delimiter="\t")}

p = rd("pathotype_bins.tsv", "bin_id")
# S3__bin.2 is not in the analysis set and S3__bin.1 is not Escherichia, so neither is a row here. S2__bin.2 is,
# because `Escherichia_C` is the genus once the GTDB suffix is removed, even though GTDB gave it no species.
assert sorted(p) == ["S1__bin.1", "S1__bin.2", "S2__bin.1", "S2__bin.2", "S2__bin.3"], sorted(p)
assert p["S1__bin.1"]["pathotypes"] == "STEC;EHEC", p["S1__bin.1"]["pathotypes"]
assert p["S1__bin.1"]["marker_stx2"] == "1" and p["S1__bin.1"]["marker_eae"] == "1"
assert p["S1__bin.2"]["pathotypes"] == "typical EPEC", p["S1__bin.2"]["pathotypes"]
assert p["S2__bin.1"]["pathotypes"] == "ExPEC", p["S2__bin.1"]["pathotypes"]
assert p["S2__bin.1"]["expec_systems"] == "2"                  # pap + aerobactin (Victors `Iuta`)
assert p["S2__bin.1"]["shigella_name"] == "yes"                # GTDB keeps Shigella inside Escherichia
assert p["S2__bin.3"]["pathotypes"] == "", p["S2__bin.3"]["pathotypes"]   # aatA alone is not EAEC
assert p["S2__bin.3"]["eaec_accessory_markers"] == "1"
assert p["S2__bin.2"]["pathotypes"] == "" and p["S2__bin.2"]["expec_systems"] == "1"   # aerobactin alone

s = rd("virulence_bin_gene_summary.tsv", "bin_id")
# S2__bin.2 is Escherichia_C: the GTDB suffix is removed, so it is in the genus, but it has no marker.
assert s["S2__bin.2"]["escherichia"] == "yes", s["S2__bin.2"]
assert s["S2__bin.2"]["marker_systems"] == "aerobactin"        # iucC + iutA, one system
assert s["S1__bin.1"]["gene_names"] == "eae-a01-alpha_1;stx2A", s["S1__bin.1"]["gene_names"]
assert s["S3__bin.1"]["escherichia"] == "no"
assert s["S3__bin.1"]["marker_genes"] == "", s["S3__bin.1"]    # hylA is not hlyA and eaeH is not eae

g = {(r["bin_id"], r["gene"]): r for r in csv.DictReader(open(f"{out}/virulence_bin_genes.tsv"), delimiter="\t")}
assert g[("S1__bin.1", "eae-a01-alpha_1")]["sources"] == "virulencefinder"
assert g[("S1__bin.1", "stx2A")]["databases"] == "vfdb"
assert g[("S2__bin.2", "iutA")]["sources"] == "virulencefinder"

o = {(r["bin_id"], r["gene"]) for r in csv.DictReader(open(f"{out}/pathotype_markers_other_bins.tsv"), delimiter="\t")}
# The markers of the low-quality Escherichia bin are not here (it is Escherichia); S3__bin.1 has no marker at all.
assert o == set(), o

k = rd("pathotype_samples.tsv", "run_accession")
assert k["S1"]["escherichia_bins"] == "2" and k["S1"]["escherichia_bins_with_a_call"] == "2"
assert k["S2"]["escherichia_bins"] == "3" and k["S2"]["escherichia_bins_with_a_call"] == "1"
print("pathotype.py ok")
PY

# A lower EAEC threshold must call S2__bin.3 without anything being re-run.
$PY -I scripts/csc/post/pathotype.py "$W"/merged_contigs.tsv config/csc/post/pathotype_markers.tsv \
    "$W"/S4_bins.tsv '{"eaec_accessory_min": 1}' "$W"/out1 > /dev/null
grep -q $'S2__bin.3\t' "$W"/out1/pathotype_bins.tsv
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="pathotypes") c=i} $1=="S2__bin.3"{exit ($c=="EAEC")?0:1}' "$W"/out1/pathotype_bins.tsv

$PY -I scripts/csc/post/pathogen_bins.py config/csc/post/pathogen_taxa_second_paper.tsv "$W"/S4_bins.tsv "$W"/pg
$PY - "$W"/pg <<'PY'
import csv, sys
out = sys.argv[1]
t = {r["label"]: r for r in csv.DictReader(open(f"{out}/pathogen_taxa_bins.tsv"), delimiter="\t")}
# Y. entomophaga is on no species row, so the Yersinia bin is no longer a pathogen match.
assert all(t[f"Yersinia {s}"]["bins"] == "0" for s in ("enterocolitica", "pseudotuberculosis", "pestis", "ruckeri"))
assert "Yersinia" not in t
# Bartonella_A keeps the genus match, and the table says the call is genus level only.
assert t["Bartonella"]["bins"] == "1" and t["Bartonella"]["grain"] == "genus_fallback"
assert t["Bartonella"]["species_named_bins"] == "0" and t["Bartonella"]["genus_level_only"] == "yes"
assert t["Escherichia coli"]["bins"] == "3", t["Escherichia coli"]   # the low-quality bin is not in the set
assert t["Shigella"]["bins"] == "1" and t["Shigella"]["gtdb_species_seen"] == "Escherichia flexneri"
assert t["Enterococcus faecium"]["bins"] == "1"                          # Enterococcus_B suffix removed
b = [r for r in csv.DictReader(open(f"{out}/pathogen_bins.tsv"), delimiter="\t")]
# S2__bin.2 is Escherichia_C with no species name, so it matches the genus rows but no species row.
assert {r["bin_id"] for r in b if r["label"] == "Escherichia coli"} == {"S1__bin.1", "S1__bin.2", "S2__bin.3"}
e = [r for r in csv.DictReader(open(f"{out}/pathogen_bins_excluded.tsv"), delimiter="\t")]
assert {r["bin_id"] for r in e} == {"S3__bin.2"}, e
print("pathogen_bins.py ok")
PY
echo OK
