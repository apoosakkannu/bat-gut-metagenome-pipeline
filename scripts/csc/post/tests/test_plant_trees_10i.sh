#!/usr/bin/env bash
# scripts/csc/post/plant_trees_10i.py on a small built tree: the panel query leaves the decoys out, one reference
# copy per genome and marker is the best hit, the bin of a left-out taxon is not used, the bat protein is the gene of
# best_contig with the highest bitscore, a marker of fewer than four sequences is skipped and says why, and the
# nearest and second nearest reference come from the alignment columns where both sequences have a residue.
# Standard library only, nothing downloaded, no CSC file and no read-level file read.
#
#   bash scripts/csc/post/tests/test_plant_trees_10i.sh
#   bash scripts/csc/post/tests/test_plant_trees_10i.sh --reference-check   # also: do the 16 first-manuscript
#       markers of docs/plant_marker_gene_trees/tree_members.tsv get exactly their genomes back? Needs DIAMOND and
#       resources/plant_marker_gene_trees/references (scripts/csc/fetch_plant_tree_references.sh).
#   bash scripts/csc/post/tests/test_plant_trees_10i.sh --amsa <post>/plant_trees_10i   # the pilot's amsA values
#       on a finished run (docs/csc/post/p10i_plant_trees.md, "What amsA has to come out as").
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
cd "$TOP"
ok=0
fail=0
check() {  # check <name> <got> <want>
  if [ "$2" = "$3" ]; then ok=$((ok + 1)); else fail=$((fail + 1)); echo "FAIL $1: got '$2', want '$3'" >&2; fi
}

# ---------------------------------------------------------------- the pilot's amsA values on a finished run
if [ "${1:-}" = --amsa ]; then
  P=${2:?usage: --amsa <post set>/plant_trees_10i}
  b=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA"' "$P/tree_build.tsv" | cut -f5)
  g=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA"' "$P/tree_build.tsv" | cut -f7)
  check "amsA bat sequences" "$b" "10"
  check "amsA reference genomes" "$g" "17"
  n=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA" && $14 == "Erwinia aphidicola" && $16 + 0 >= 99.2' \
      "$P/nearest_reference.tsv" | wc -l)
  check "amsA bat sequences nearest E. aphidicola at >= 99.2 %" "$n" "9"
  p=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA" && $14 ~ /piriflorinigrans/' "$P/nearest_reference.tsv" \
      | wc -l)
  check "amsA bat sequences nearest E. piriflorinigrans" "$p" "1"
  d=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA" && $8 != "insect"' "$P/nearest_reference.tsv" | wc -l)
  check "amsA bat sequences from animals that are not insect eating" "$d" "0"
  r=$(awk -F'\t' 'NR > 1 && $3 == "plant_pathogen__amsA"' "$P/tree_build.tsv" | cut -f13)
  check "amsA rooting" "$r" "outgroup Pantoea and Duffyella"
  echo "amsA: $ok checks passed, $fail failed"
  [ "$fail" = 0 ] || exit 1
  exit 0
fi

W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
S=$W/standin
mkdir -p "$S/refs" "$S/runs" "$S/out"

# ---------------------------------------------------------------- the panel query: decoys stay out
cat > "$S/ppm.faa" <<'EOF'
>markA|P1
MAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD
>markB|P2
MBBBBBBBBBBKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD
>decoyX|P3
MCCCCCCCCCCKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD
EOF
{ printf 'marker\tdecoy\taccession\n'
  printf 'markA\tfalse\tP1\n'
  printf 'markB\tfalse\tP2\n'
  printf 'decoyX\ttrue\tP3\n'; } > "$S/ppm.tsv"
cat > "$S/pam.faa" <<'EOF'
>markC|P4 a plant-association marker
MDDDDDDDDDDKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD
>decoyY|P5 a decoy
MEEEEEEEEEEKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD
EOF
{ printf 'marker\trole\taccession\n'
  printf 'markC\tmarker\tP4\n'
  printf 'decoyY\tdecoy\tP5\n'; } > "$S/pam.tsv"

# ---------------------------------------------------------------- two reference genomes
mkdir -p "$S/refs/genomes/GCF_000000001.1" "$S/refs/genomes/GCF_000000002.1"
printf '>WP_1\nMAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD\n>WP_2\nMAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDE\n' \
  > "$S/refs/genomes/GCF_000000001.1/protein.faa"
printf '>WP_3\nMBBBBBBBBBBKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD\n' > "$S/refs/genomes/GCF_000000002.1/protein.faa"
{ printf 'accession\torganism\tsource\tprotein_faa\tproteins\tsha256\tbytes\n'
  printf 'GCF_000000001.1\tPantoea agglomerans\ttest\tgenomes/GCF_000000001.1/protein.faa\t2\tx\t0\n'
  printf 'GCF_000000002.1\tErwinia aphidicola\ttest\tgenomes/GCF_000000002.1/protein.faa\t1\tx\t0\n'; } \
  > "$S/refs/provenance.tsv"

# ---------------------------------------------------------------- one animal with two bins, one of them left out
mkdir -p "$S/runs/A1/genes/long" "$S/runs/A2/genes/long"
printf '>A1__c1_1\nMAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD\n>A1__c1_2\nMAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDE\n' \
  > "$S/runs/A1/genes/long/A1.faa"
printf '>A2__c9_1\nMAAAAAAAAAAKKKKKKKKKKLLLLLLLLLLDDDDDDDDDD\n' > "$S/runs/A2/genes/long/A2.faa"
mk_hits() {  # mk_hits <sample> <file> <rows...>
  local s=$1 f=$2; shift 2
  { printf 'qseqid\tsseqid\tpident\tlength\tqlen\tslen\tqcovhsp\tscovhsp\tevalue\tbitscore\n'
    printf '%s\n' "$@"; } | gzip -n > "$S/runs/$s/$f"
}
# A1: both genes of contig c1 hit markA; gene _2 has the higher bitscore, so it is the one that is taken.
mk_hits A1 hits_pathogen.tsv.gz \
  "$(printf 'A1__c1_1\tmarkA|P1\t90\t41\t41\t41\t100\t100\t1e-20\t100')" \
  "$(printf 'A1__c1_2\tmarkA|P1\t95\t41\t41\t41\t100\t100\t1e-25\t180')"
mk_hits A1 hits_association.tsv.gz
mk_hits A2 hits_pathogen.tsv.gz "$(printf 'A2__c9_1\tmarkA|P1\t90\t41\t41\t41\t100\t100\t1e-20\t150')"
mk_hits A2 hits_association.tsv.gz
touch "$S/runs/A1/.sample_done" "$S/runs/A2/.sample_done"

{ printf 'batch\tpanel\ttier\tsample\tbin\tgtdb_name\tgtdb_genus\tgtdb_lowest_rank\tquality\tcompleteness\t'
  printf 'contamination\tin_analysis_set\tmarker\tfamily_id\tspecific\tgenes\tbest_contig\t'
  printf 'reference_accession\tidentity\tquery_cover\tsubject_cover\tevalue\tbitscore\n'
  printf 'T\tplant_pathogen\tprimary\tA1\tbin.1\tErwinia aphidicola\tErwinia\tspecies\thigh\t97\t1\tyes\tmarkA\t'
  printf 'f\tyes\t1\tc1\tP1\t95\t100\t100\t1e-25\t180\n'
  printf 'T\tplant_pathogen\tprimary\tA2\tbin.9\tBradyrhizobium sp.\tBradyrhizobium\tgenus\thigh\t95\t1\tyes\t'
  printf 'markA\tf\tyes\t1\tc9\tP1\t90\t100\t100\t1e-20\t150\n'
  printf 'T\tplant_pathogen\tprimary\tA1\tbin.2\tErwinia aphidicola\tErwinia\tspecies\tmedium\t80\t2\tyes\tmarkA\t'
  printf 'f\tyes\t1\tc1\tP1\t95\t100\t100\t1e-25\t180\n'; } > "$S/markers_by_bin.tsv"
{ printf 'sample\tbatch\tstudy\tdiet\n'; printf 'A1\tT\tPRJ1\tinsect\n'; printf 'A2\tT\tPRJ1\tinsect\n'; } \
  > "$S/samples.tsv"
{ printf 'sample\tbin\ttaxon\trule\n'; printf 'A2\tbin.9\tBradyrhizobium\tA\n'; } > "$S/excluded.tsv"

CFG=$($PY -I -c '
import json, sys
s = sys.argv[1]
print(json.dumps({"tier": "primary", "min_sequences": 4, "min_columns": 10, "bootstrap": 1000,
                  "outgroup_genera": ["Pantoea", "Duffyella"],
                  "excluded_bins": f"{s}/excluded.tsv", "ppm_faa": f"{s}/ppm.faa",
                  "ppm_reference_tsv": f"{s}/ppm.tsv", "pam_faa": f"{s}/pam.faa",
                  "pam_panel_tsv": f"{s}/pam.tsv", "reference_dir": f"{s}/refs",
                  "markers_by_bin": f"{s}/markers_by_bin.tsv", "samples_tsv": f"{s}/samples.tsv",
                  "runs_dir": f"{s}/runs"}, separators=(",", ":")))' "$S")
O=$S/out

$PY -I "$HERE/../plant_trees_10i.py" query "$CFG" "$O/panel_markers.faa" 2> "$W/query.log"
check "panel query proteins (3 markers, no decoy)" "$(grep -c '^>' "$O/panel_markers.faa")" "3"
check "no decoy in the query" "$(grep -c 'decoy' "$O/panel_markers.faa" || true)" "0"

$PY -I "$HERE/../plant_trees_10i.py" reffaa "$CFG" "$O/reference_proteins.faa" "$O/reference_genomes_all.tsv" \
  2> "$W/reffaa.log"
check "reference proteins" "$(grep -c '^>' "$O/reference_proteins.faa")" "3"
check "labelled with accession, protein and organism" \
  "$(grep -c '^>GCF_000000001.1|WP_1|Pantoea_agglomerans$' "$O/reference_proteins.faa")" "1"

# A hit table as DIAMOND writes it. Genome 1 has two markA copies; the one with the higher bitscore is kept.
{ printf 'plant_pathogen|markA|P1\tGCF_000000001.1|WP_1|Pantoea_agglomerans\t100\t41\t100\t100\t85\n'
  printf 'plant_pathogen|markA|P1\tGCF_000000001.1|WP_2|Pantoea_agglomerans\t97.6\t41\t100\t100\t80\n'
  printf 'plant_pathogen|markA|P1\tGCF_000000002.1|WP_3|Erwinia_aphidicola\t75.6\t41\t100\t100\t60\n'
  printf 'plant_pathogen|markB|P2\tGCF_000000002.1|WP_3|Erwinia_aphidicola\t100\t41\t100\t100\t85\n'; } \
  > "$O/reference_hits.tsv"
$PY -I "$HERE/../plant_trees_10i.py" refs "$CFG" "$O/reference_hits.tsv" "$O" 2> "$W/refs.log"
check "one reference copy per genome and marker" "$(($(wc -l < "$O/reference_copies.tsv") - 1))" "3"
check "the kept markA copy of genome 1 is the best hit" \
  "$(awk -F'\t' '$4 == "GCF_000000001.1" && $2 == "markA" {print $6}' "$O/reference_copies.tsv")" "WP_1"
check "markA reference FASTA" "$(grep -c '^>' "$O/refs/plant_pathogen__markA.faa")" "2"
check "markC has no reference copy" "$([ -e "$O/refs/plant_association__markC.faa" ] && echo yes || echo no)" "no"
check "genomes carrying markA, in reference_genomes.tsv" \
  "$(awk -F'\t' '$1 == "GCF_000000001.1" {print $5}' "$O/reference_genomes.tsv")" "1"

$PY -I "$HERE/../plant_trees_10i.py" collect "$CFG" "$O" 2> "$W/collect.log"
check "bat sequences (the left-out bin is not among them)" "$(($(wc -l < "$O/bat_hits.tsv") - 1))" "2"
check "the left-out bin is gone" "$(grep -c 'bin.9' "$O/bat_hits.tsv" || true)" "0"
check "the gene taken is the one with the higher bitscore" \
  "$(awk -F'\t' '$5 == "A1" && $9 == "bin.1" {print $18}' "$O/bat_hits.tsv")" "A1__c1_2"
check "markA is skipped: 2 bat + 2 reference sequences is under four" \
  "$(awk -F'\t' '$2 == "markA" {print $10}' "$O/markers.tsv")" "yes"
check "markB has no bat sequence and no tree" \
  "$(awk -F'\t' '$2 == "markB" {print $10"/"$11}' "$O/markers.tsv")" "no/no bat sequence"
check "trees to build" "$(cat "$O/trees_to_build.txt")" "plant_pathogen__markA"

# The alignment of the markA tree, by hand: the first reference shares 10 columns with the hits and the second
# shares 9, which is under min_columns, so the second cannot be the nearest reference.
mkdir -p "$O/trees" "$O/figures"
cat > "$O/trees/plant_pathogen__markA.aln.faa" <<'EOF'
>bat_A1_bin.1_Erwinia_aphidicola_high
MAAAAAAAAA
>bat_A1_bin.2_Erwinia_aphidicola_medium
MAAAAAAAAK
>ref_Pantoea_agglomerans_GCF_000000001.1_WP_1
MAAAAAAAAA
>ref_Erwinia_aphidicola_GCF_000000002.1_WP_3
-AAAAAAAAA
EOF
printf 'Best-fit model according to BIC: Q.plant+I+G4\n' > "$O/trees/plant_pathogen__markA.iqtree"
{ printf 'tree_key\tpanel\tmarker\trooting\tpng\n'
  printf 'plant_pathogen__markA\tplant_pathogen\tmarkA\toutgroup\tx.png\n'; } > "$O/figures/figures.tsv"
$PY -I "$HERE/../plant_trees_10i.py" tables "$CFG" "$O/trees" "$O" 2> "$W/tables.log"
check "one row per bat sequence" "$(($(wc -l < "$O/nearest_reference.tsv") - 1))" "2"
check "nearest reference of the identical sequence" \
  "$(awk -F'\t' '$5 == "A1" && $9 == "bin.1" {print $14"/"$16"/"$17}' "$O/nearest_reference.tsv")" \
  "Pantoea agglomerans/100.0/10"
check "the sequence that differs in one column" \
  "$(awk -F'\t' '$9 == "bin.2" {print $16}' "$O/nearest_reference.tsv")" "90.0"
check "a reference under min_columns is not reported" \
  "$(awk -F'\t' '$9 == "bin.1" {print $18}' "$O/nearest_reference.tsv")" "NA"
check "the model comes from the IQ-TREE report" \
  "$(awk -F'\t' '$3 == "plant_pathogen__markA" {print $11}' "$O/tree_build.tsv")" "Q.plant+I+G4"
check "aligned columns" "$(awk -F'\t' '$3 == "plant_pathogen__markA" {print $10}' "$O/tree_build.tsv")" "10"
check "the rooting is the one the drawing used" \
  "$(awk -F'\t' '$3 == "plant_pathogen__markA" {print $13}' "$O/tree_build.tsv")" "outgroup Pantoea and Duffyella"
check "the skipped markers stay in marker_summary.tsv" \
  "$(($(wc -l < "$O/marker_summary.tsv") - 1))" "3"

# ---------------------------------------------------------------- the first manuscript's 16 markers, if asked
if [ "${1:-}" = --reference-check ]; then
  if ! command -v diamond > /dev/null || [ ! -s resources/plant_marker_gene_trees/references/provenance.tsv ]; then
    echo "--reference-check skipped: no diamond, or no resources/plant_marker_gene_trees/references" >&2
  else
    R=$W/refcheck; mkdir -p "$R/work"
    C2=$($PY -I -c '
import json, sys
print(json.dumps({"ppm_faa": "resources/plant_pathogen_markers/marker_proteins.faa",
                  "ppm_reference_tsv": "resources/plant_pathogen_markers/reference_proteins.tsv",
                  "pam_faa": "resources/plant_association_markers/plant_association_panel.faa",
                  "pam_panel_tsv": "resources/plant_association_markers/plant_association_panel.tsv",
                  "reference_dir": "resources/plant_marker_gene_trees/references"}, separators=(",", ":")))')
    $PY -I "$HERE/../plant_trees_10i.py" query "$C2" "$R/query.faa" 2>> "$W/refcheck.log"
    $PY -I "$HERE/../plant_trees_10i.py" reffaa "$C2" "$R/reference_proteins.faa" \
      "$R/reference_genomes_all.tsv" 2>> "$W/refcheck.log"
    diamond makedb --in "$R/reference_proteins.faa" --db "$R/work/refs.dmnd" --quiet
    diamond blastp --query "$R/query.faa" --db "$R/work/refs.dmnd" --out "$R/reference_hits.tsv" \
      --outfmt 6 qseqid sseqid pident length qcovhsp scovhsp bitscore --more-sensitive --id 60 \
      --query-cover 80 --subject-cover 80 --max-target-seqs 5000 --evalue 1e-10 --tmpdir "$R/work" --quiet
    $PY -I "$HERE/../plant_trees_10i.py" refs "$C2" "$R/reference_hits.tsv" "$R" 2>> "$W/refcheck.log"
    differ=$($PY -I - "$R/reference_copies.tsv" <<'PYCODE'
import csv, sys
mine = {}
for r in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if r["panel"] == "plant_pathogen":
        mine.setdefault(r["marker"], set()).add(r["accession"])
first = {}
for r in csv.DictReader(open("docs/plant_marker_gene_trees/tree_members.tsv"), delimiter="\t"):
    if r["accession"].startswith("GC"):
        first.setdefault(r["marker"], set()).add(r["accession"])
print(sum(1 for m in first if mine.get(m, set()) != first[m]))
PYCODE
)
    check "first-manuscript markers whose reference genomes differ" "$differ" "0"
  fi
fi

echo "plant trees 10i: $ok checks passed, $fail failed"
[ "$fail" = 0 ]
