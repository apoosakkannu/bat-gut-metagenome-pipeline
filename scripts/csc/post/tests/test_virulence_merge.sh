#!/usr/bin/env bash
# scripts/csc/post/virulence_merge.py on a small built tree: the five sources' rules, the VirulenceFinder-only
# contigs, the bin roll-up, the per-sample counts, and the two merged tables. Standard library, nothing downloaded.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
S3F=$W/stage3f; BINW=$W/binning
mkdir -p "$S3F"/runs/S1/{blastn_vfdb,blastn_victors,blastn_ecoli_vf,phibase_genes,virulencefinder} \
         "$S3F"/runs/S2/{blastn_vfdb,virulencefinder} "$BINW"/runs/S1/refined_bins

# S1: c1 vfdb pass; c2 vfdb fail (coverage 0.5) + VirulenceFinder pass -> VirulenceFinder only; c3 PHI-base only;
#     c4 VirulenceFinder fail only -> not called; c5 victors pass + VirulenceFinder pass.
printf 'c1\tx~~~fimH~~~y\t95\t900\t0\t1000\t0\t0\t0\t0\t0\t0\n' | gzip > "$S3F"/runs/S1/blastn_vfdb/hits.tsv.gz
printf 'c2\tx~~~espA~~~y\t99\t500\t0\t1000\t0\t0\t0\t0\t0\t0\n' | gzip >> "$S3F"/runs/S1/blastn_vfdb/hits.tsv.gz
printf 'c5\tx~~~hlyA~~~y\t91\t800\t0\t1000\t0\t0\t0\t0\t0\t0\n' | gzip > "$S3F"/runs/S1/blastn_victors/hits.tsv.gz
: | gzip > "$S3F"/runs/S1/blastn_ecoli_vf/hits.tsv.gz
printf 'c3_7\tPHI:123#x\t85\t80\t0\t0\t0\t0\t0\t0\t0\t0\n' | gzip > "$S3F"/runs/S1/phibase_genes/hits.tsv.gz
printf 'c1_2\tPHI:999#x\t85\t40\t0\t0\t0\t0\t0\t0\t0\t0\n' | gzip >> "$S3F"/runs/S1/phibase_genes/hits.tsv.gz
{ printf 'contig\tstart\tend\tdatabase\tspecies_group\tgene\tidentity_pct\tcoverage_pct\taccession\tprotein_function\tpasses_identity90_coverage80\n'
  printf 'c2\t1\t900\tvirulence_ecoli\tEscherichia coli\tgad\t97.0\t100.0\tA1\tf\t1\n'
  printf 'c4\t1\t900\tvirulence_ecoli\tEscherichia coli\tterC\t97.0\t55.0\tA2\tf\t0\n'
  printf 'c5\t1\t900\tvirulence_ent\tEnterococcus\tebpA\t93.0\t88.0\tA3\tf\t1\n'; } > "$S3F"/runs/S1/virulencefinder/hits.tsv
# S2 has no virulencefinder/hits.tsv table at all (screens job without the step)
printf 'd1\tx~~~iutA~~~y\t95\t900\t0\t1000\t0\t0\t0\t0\t0\t0\n' | gzip > "$S3F"/runs/S2/blastn_vfdb/hits.tsv.gz
rmdir "$S3F"/runs/S2/virulencefinder
printf 'run_accession\tbin\tquality\nS1\tbin.1\thigh\n' > "$BINW"/runs/S1/bins.tsv
printf '>c1\nAC\n>c2\nAC\n' > "$BINW"/runs/S1/refined_bins/bin.1.fa
printf 'run_accession\tsample_id\thost\nS1\tA\tbat\nS2\tB\tbat\n' > "$W"/sheet.tsv
printf 'S1\nS2\n' > "$W"/runs.txt
{ printf 'run\tcontig\tdomain\n'; printf 'S1\tc5\teukaryota\n'; } | gzip > "$W"/labels.tsv.gz

cd "$TOP"
$PY -I scripts/csc/post/virulence_merge.py calls "$S3F" "$W"/runs.txt "$W"/sheet.tsv "$BINW" "$W"/labels.tsv.gz "$W"/out
$PY - "$W"/out <<'PY'
import csv, sys
out = sys.argv[1]
def rd(n):
    return {tuple(r[k] for k in r if k in ("run_accession", "contig", "bin")): r
            for r in csv.DictReader(open(f"{out}/{n}"), delimiter="\t")}
c = rd("virulence_merged_contigs.tsv")
got = sorted(k[1] for k in c)
assert got == ["c1", "c2", "c3", "c5", "d1"], got                      # c4 fails the rule, so it is not called
assert c[("S1", "c1", "bin.1")]["main_databases"] == "vfdb"            # the 40 aa PHI-base hit is below 60 aa
assert c[("S1", "c2", "bin.1")]["main_call"] == "0"                    # vfdb hit covers 50 % of the reference
assert c[("S1", "c2", "bin.1")]["virulencefinder_only"] == "1"
assert c[("S1", "c2", "bin.1")]["virulencefinder_species_groups"] == "Escherichia coli"
assert c[("S1", "c3", "")]["main_databases"] == "phibase"
assert c[("S1", "c5", "")]["main_databases"] == "victors"
assert c[("S1", "c5", "")]["virulencefinder_databases"] == "virulence_ent"
assert c[("S1", "c5", "")]["bacteria_only"] == "0"                     # Kraken2 eukaryotic
assert c[("S2", "d1", "")]["virulencefinder"] == "0"
b = rd("virulence_merged_bins.tsv")
assert list(b) == [("S1", "bin.1")], list(b)
assert b[("S1", "bin.1")]["main_call"] == "1" and b[("S1", "bin.1")]["virulencefinder"] == "1"
assert b[("S1", "bin.1")]["virulencefinder_only"] == "0" and b[("S1", "bin.1")]["contigs_merged"] == "2"
k = {r["run_accession"]: r for r in csv.DictReader(open(f"{out}/virulence_merged_counts.tsv"), delimiter="\t")}
assert [k["S1"][x] for x in ("contigs_main", "contigs_virulencefinder", "contigs_virulencefinder_only",
                             "contigs_merged")] == ["3", "2", "1", "4"], k["S1"]
assert [k["S1"][x] for x in ("contigs_main_bacteria_only", "contigs_merged_bacteria_only")] == ["2", "3"]
assert [k["S1"][x] for x in ("bins_main", "bins_virulencefinder", "bins_merged")] == ["1", "1", "1"]
assert k["S2"]["virulencefinder_table"] == "0" and k["S1"]["virulencefinder_table"] == "1"
print("calls ok")
PY

# lens: an existing contig gains the columns, a VirulenceFinder-only contig is added as a row
{ printf 'run_accession\tcontig\tbin\tvfdb_genes\n'; printf 'S1\tc1\tbin.1\t1\n'; } > "$W"/lens_contigs.tsv
$PY -I scripts/csc/post/virulence_merge.py lens "$W"/out/virulence_merged_contigs.tsv "$W"/lens_contigs.tsv "$W"/lens_merged.tsv
$PY - "$W"/lens_merged.tsv <<'PY'
import csv, sys
rows = {r["contig"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
assert sorted(rows) == ["c1", "c2"], sorted(rows)   # c3/c5 have a main call, so the lens table owns their rows
assert rows["c1"]["vfdb_genes"] == "1" and rows["c1"]["virulencefinder_call"] == "0"
assert rows["c2"]["virulencefinder_only"] == "1" and rows["c2"]["virulencefinder_genes"] == "gad"
assert rows["c2"]["bin"] == "bin.1" and rows["c2"]["vfdb_genes"] == ""
print("lens ok")
PY


# families: the first manuscript's table is keyed family_id; VirulenceFinder's is family x host group with `all`
{ printf 'family_id\tgene_names\n'; printf 'F1\tfimH\n'; } > "$W"/families.tsv
{ printf 'family\thost_group\tvirulencefinder_genes\tsamples\tcontigs\tcontigs_bacteria_only\n'
  printf 'F1\tall\tgad\t1\t1\t1\n'; printf 'F1\tbat\tgad\t1\t1\t1\n'
  printf 'F9\tall\tebpA\t1\t2\t0\n'; printf 'F9\tmallard\tebpA\t1\t2\t0\n'; } > "$W"/vf_families.tsv
$PY -I scripts/csc/post/virulence_merge.py families "$W"/families.tsv "$W"/vf_families.tsv "$W"/fam_merged.tsv
$PY - "$W"/fam_merged.tsv <<'PYF'
import csv, sys
rows = {r["family_id"]: r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
assert sorted(rows) == ["F1", "F9"], sorted(rows)
assert "family" not in rows["F1"], "the first manuscript's key column must be kept"
assert rows["F1"]["gene_names"] == "fimH" and rows["F1"]["virulencefinder_genes"] == "gad"
assert rows["F1"]["virulencefinder_only"] == "0" and rows["F1"]["virulencefinder_host_groups"] == "bat"
assert rows["F9"]["gene_names"] == "" and rows["F9"]["virulencefinder_only"] == "1"
assert rows["F9"]["virulencefinder_contigs"] == "2" and rows["F9"]["virulencefinder_host_groups"] == "mallard"
assert rows["F9"]["virulencefinder_samples"] == "1"                      # the pooled `all` row, counted once
print("families ok")
PYF
echo "test_virulence_merge.sh: all checks passed"
