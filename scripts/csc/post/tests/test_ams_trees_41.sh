#!/usr/bin/env bash
# Patch 41 (amsH and amsI with the bat sequences of both settings) on built inputs: standard library, no CSC file,
# no network, nothing of the paper read or written.
#   (a) the fixture: two markers, two tiers, seven animals, genera above and below the sample size
#   (b) collect: every main-rule bin is a tip, whatever its genus and its rank
#   (c) collect: the full genera go on whole, every other genus gives five bins, highest identity first
#   (d) collect: ties are broken by bin name
#   (e) collect: patch 10i's filters (left-out taxon, in_analysis_set, no protein recovered)
#   (f) collect: the tier, the selection, the label and the display string of figure_labels.tsv
#   (g) sampling: bins_left_out, min_identity_on_tree and max_identity_left_out
#   (h) genera: the marker grain and the family grain, both tiers, on the same bins
#   (i) genera: the Kraken2 fallback genus for a bin GTDB-Tk did not name
#   (j) checks: the hand counts are compared, a disagreement is reported and does not stop the step
#   (k) checks: the genera the hand list does not name are listed
#   (l) build: the model and the aligned columns of a finished tree
#   (m) the shipped rule file, the numbering, the expected-counts file and the resources rows
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
S=$P/ams_trees_41.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
cell() { awk -F'\t' -v o="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} '"$3"'{print $h[o]}' "$1"; }
nrow() { awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} '"$2"'{n++} END{print n+0}' "$1"; }

# ---- (a) the fixture -------------------------------------------------------------------------------------------
mkdir -p "$W"/runs
cat > "$W"/samples.tsv <<'EOF'
sample	study	batch	species	diet
A1	PRJ1	b1	Bat one	fruit
A2	PRJ1	b1	Bat two	insect
A3	PRJ1	b1	Bat three	insect
A4	PRJ2	b1	Bat four	blood
A5	PRJ2	b1	Bat five	nectar
A6	PRJ2	b1	Bat six	meat
A7	PRJ2	b1	Bat seven	fish
EOF
cat > "$W"/loose.tsv <<'EOF'
marker	family_id	family	specific	role	reference_proteins
amsH	amylovoran	amylovoran	yes	marker	1
amsI	amylovoran	amylovoran	yes	marker	1
hrpL	t3ss_hrp	hrp regulators	yes	marker	1
decoyX	decoyfam	decoys	no	decoy	1
EOF
printf 'sample\tbin\treason\nA7\tbin.1\tleft out taxon\n' > "$W"/excluded.tsv
BC="panel	tier	sample	bin	gtdb_name	gtdb_genus	gtdb_lowest_rank	quality	completeness	contamination	in_analysis_set	marker	family_id	specific	genes	best_contig	reference_accession	identity	query_cover	subject_cover	evalue	bitscore"
brow() { # tier sample bin gtdb_genus marker identity [in_analysis_set]
  local gname="$4 sp." rank=genus ias=${7:-yes}
  [ "$4" = "NA" ] && { gname=NA; rank=family; }
  printf 'plant_pathogen\t%s\t%s\t%s\t%s\t%s\t%s\thigh\t95\t1\t%s\t%s\tamylovoran\tyes\t1\tc%s\tWP_1\t%s\t90.0\t90.0\t1e-40\t%s\n' \
    "$1" "$2" "$3" "$gname" "$4" "$rank" "$ias" "$5" "${3//./}" "$6" "${6%%.*}"
}
{
  printf '%s\n' "$BC"
  # main rule (primary): Erwinia x2 and Pantoea x1 for amsH, Erwinia x1 for amsI
  brow primary A1 bin.1 Erwinia amsH 92.0
  brow primary A1 bin.2 Erwinia amsH 88.0
  brow primary A2 bin.1 Pantoea amsH 85.0
  brow primary A1 bin.1 Erwinia amsI 91.0
  # a main-rule bin of a genus that is NOT one of the full genera and would NOT make the top five at 60 %
  brow primary A6 bin.9 Escherichia amsH 81.0
  # the same bins at 60 % (the tier contains the primary one)
  brow sens60 A1 bin.1 Erwinia amsH 92.0
  brow sens60 A1 bin.2 Erwinia amsH 88.0
  brow sens60 A2 bin.1 Pantoea amsH 85.0
  brow sens60 A1 bin.1 Erwinia amsI 91.0
  brow sens60 A6 bin.9 Escherichia amsH 81.0
  # 60 % only: a full genus (Gibbsiella, 3 bins) -> all three on the tree
  brow sens60 A3 bin.1 Gibbsiella amsH 70.0
  brow sens60 A3 bin.2 Gibbsiella amsH 69.0
  brow sens60 A4 bin.1 Gibbsiella amsH 68.0
  # 60 % only: Escherichia, seven more bins -> five taken, two left out; two of them tie at 75.0
  brow sens60 A4 bin.2 Escherichia amsH 79.0
  brow sens60 A4 bin.3 Escherichia amsH 78.0
  brow sens60 A5 bin.1 Escherichia amsH 77.0
  brow sens60 A5 bin.2 Escherichia amsH 76.0
  brow sens60 A5 bin.3 Escherichia amsH 75.0
  brow sens60 A5 bin.4 Escherichia amsH 75.0
  brow sens60 A6 bin.1 Escherichia amsH 61.0
  # 60 % only: a bin GTDB-Tk did not name -> the Kraken2 genus of its contigs
  brow sens60 A6 bin.5 NA amsH 66.0
  # the three filters of patch 10i
  brow sens60 A7 bin.1 Erwinia amsH 90.0              # left-out taxon
  brow sens60 A7 bin.2 Erwinia amsH 89.0 no           # not in the analysis set
  brow sens60 A7 bin.3 Erwinia amsH 87.0              # no protein recovered (no hit row below)
  # amsI at 60 %, so the second tree has sequences enough to be built
  brow sens60 A3 bin.1 Gibbsiella amsI 71.0
  brow sens60 A4 bin.2 Escherichia amsI 74.0
  brow sens60 A5 bin.1 Escherichia amsI 73.0
  # a second family, so the family grain of S17u has more than one row
  printf 'plant_pathogen\tsens60\tA2\tbin.5\tErwinia sp.\tErwinia\tgenus\thigh\t95\t1\tyes\thrpL\tt3ss_hrp\tyes\t1\tcbin5\tWP_2\t72.0\t90.0\t90.0\t1e-30\t120\n'
} > "$W"/markers_by_bin.tsv
# the proteins and the hit table of every animal; A7 bin.3 is the one with no protein
HC="qseqid	sseqid	pident	length	qcovhsp	scovhsp	evalue	bitscore"
for s in A1 A2 A3 A4 A5 A6 A7; do
  mkdir -p "$W"/runs/$s/genes/long "$W"/runs/$s/genes/short
  : > "$W"/runs/$s/genes/short/$s.faa
  : > "$W"/hits.$s
  awk -F'\t' -v s="$s" 'NR>1 && $3==s {print $16"\t"$12}' "$W"/markers_by_bin.tsv | sort -u | while read -r c m; do
    [ "$s/$c" = "A7/cbin3" ] && continue
    printf '>%s__%s_1\nMKAVILSTGEWQ\n' "$s" "$c" >> "$W"/runs/$s/genes/long/$s.faa
    printf '%s__%s_1\t%s|WP_1\t90.0\t12\t90.0\t90.0\t1e-40\t200\n' "$s" "$c" "$m" >> "$W"/hits.$s
  done
  { printf '%s\n' "$HC"; cat "$W"/hits.$s; } | gzip -n > "$W"/runs/$s/hits_pathogen.tsv.gz
  touch "$W"/runs/$s/.sample_done
done
# the per-animal contig table, only read for the animals with an unnamed bin (A6)
CC="panel	tier	sample	contig	contig_bp	domain	kraken2_genus	length_class	bin	gtdb_name	gtdb_genus	gene	marker	family_id	specific	identity"
for t in primary sens60; do
  { printf '%s\n' "$CC"
    printf 'plant_pathogen\t%s\tA6\tcbin5\t2000\tbacteria\tKlebsiella\tlong\tbin.5\tNA\tNA\tA6__cbin5_1\tamsH\tamylovoran\tyes\t66.0\n' "$t"
  } | gzip -n > "$W"/runs/A6/markers_by_contig_plant_pathogen_$t.tsv.gz
done
cat > "$W"/reference_copies.tsv <<'EOF'
panel	marker	tree_key	accession	organism	protein_id	panel_protein	identity_to_panel	query_cover	subject_cover	bitscore	label
plant_pathogen	amsH	plant_pathogen__amsH	GCF_1	Erwinia amylovora	P1	WP_1	100.0	100	100	500	ref_Erwinia_amylovora_GCF_1_P1
plant_pathogen	amsH	plant_pathogen__amsH	GCF_2	Pantoea agglomerans	P2	WP_1	82.0	100	100	400	ref_Pantoea_agglomerans_GCF_2_P2
plant_pathogen	amsI	plant_pathogen__amsI	GCF_1	Erwinia amylovora	P3	WP_1	100.0	100	100	500	ref_Erwinia_amylovora_GCF_1_P3
plant_pathogen	amsI	plant_pathogen__amsI	GCF_2	Pantoea agglomerans	P4	WP_1	80.0	100	100	380	ref_Pantoea_agglomerans_GCF_2_P4
EOF
cat > "$W"/expected.tsv <<'EOF'
marker	tier	scope	key	expected	note
amsH	main	genus	Erwinia	2	fixture, right
amsH	main	genus	Pantoea	7	fixture, wrong on purpose
amsH	sens60	genera_total	NA	5	fixture
amsH	sens60	genera_named	NA	2	fixture
amsH	sens60	genus	Escherichia	9	fixture
amsH	sens60	genus	Gibbsiella	3	fixture
EOF
ST=$($PY - "$W" <<'EOF'
import json, sys
w = sys.argv[1]
print(json.dumps({"markers": ["amsH", "amsI"], "main_tier": "primary", "sens_tier": "sens60",
                  "full_genera": ["Erwinia", "Pantoea", "Lonsdalea", "Gibbsiella", "Rahnella"],
                  "sample_per_genus": 5, "min_sequences": 4, "bootstrap": 1000,
                  "outgroup_genera": ["Pantoea", "Duffyella"],
                  "excluded_bins": f"{w}/excluded.tsv", "markers_by_bin": f"{w}/markers_by_bin.tsv",
                  "samples_tsv": f"{w}/samples.tsv", "runs_dir": f"{w}/runs",
                  "reference_copies": f"{w}/reference_copies.tsv", "panel_tsv": f"{w}/loose.tsv",
                  "expected_tsv": f"{w}/expected.tsv"}, separators=(",", ":")))
EOF
)
mkdir -p "$W"/out
$PY -I "$S" collect "$ST" "$W"/out > "$W"/collect.log 2>&1 || { cat "$W"/collect.log; echo "FAIL collect ran"; exit 1; }
$PY -I "$S" genera "$ST" "$W"/out > "$W"/genera.log 2>&1 || { cat "$W"/genera.log; echo "FAIL genera ran"; exit 1; }
T=$W/out/tips.tsv; SP=$W/out/sampling.tsv; G=$W/out/genus_by_marker.tsv; SU=$W/out/genus_summary.tsv
K=$W/out/ams_checks.tsv; CK=$W/out/collect_checks.tsv; L=$W/out/figure_labels.tsv

# ---- (b) every main-rule bin is a tip --------------------------------------------------------------------------
ok "(b) the five main-rule bins are tips" '[ "$(nrow "$T" "\$h[\"tier\"]==\"main\"")" = 5 ]'
ok "(b) the Escherichia main-rule bin is a tip although 60 % has better ones" \
   '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A6__bin.9\" && \$h[\"marker\"]==\"amsH\"")" = 1 ]'
ok "(b) that bin is labelled main, not sens60" \
   '[ "$(cell "$T" tier "\$h[\"bin_id\"]==\"A6__bin.9\" && \$h[\"marker\"]==\"amsH\"")" = main ]'

# ---- (c) the full genera whole, every other genus five ---------------------------------------------------------
ok "(c) all three Gibbsiella bins are tips" \
   '[ "$(nrow "$T" "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Gibbsiella\"")" = 3 ]'
ok "(c) Escherichia gives five bins beside the main-rule one" \
   '[ "$(nrow "$T" "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Escherichia\"")" = 6 ]'
ok "(c) the lowest-identity Escherichia bin is not a tip" \
   '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A6__bin.1\"")" = 0 ]'

# ---- (d) ties broken by bin name -------------------------------------------------------------------------------
ok "(d) of the two bins tied at 75.0 the first bin name is taken" \
   '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A5__bin.3\"")" = 1 ] && [ "$(nrow "$T" "\$h[\"bin_id\"]==\"A5__bin.4\"")" = 0 ]'

# ---- (e) patch 10i's filters -----------------------------------------------------------------------------------
ok "(e) the left-out taxon is not a tip" '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A7__bin.1\"")" = 0 ]'
ok "(e) the bin outside the analysis set is not a tip" '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A7__bin.2\"")" = 0 ]'
ok "(e) the bin with no protein is not a tip" '[ "$(nrow "$T" "\$h[\"bin_id\"]==\"A7__bin.3\"")" = 0 ]'
ok "(e) collect_checks counts the three of them" \
   'grep -q "left_out_taxon:1" "$CK" && grep -q "not_in_analysis_set:1" "$CK" && grep -q "no_protein_recovered:1" "$CK"'

# ---- (f) tier, selection, label, display string ----------------------------------------------------------------
ok "(f) a 60 %-only bin of a full genus is sens60_all_genus" \
   '[ "$(cell "$T" selection "\$h[\"marker\"]==\"amsH\" && \$h[\"bin_id\"]==\"A3__bin.1\"")" = sens60_all_genus ]'
ok "(f) a 60 %-only bin of a sampled genus is sens60_top5" \
   '[ "$(cell "$T" selection "\$h[\"marker\"]==\"amsH\" && \$h[\"bin_id\"]==\"A4__bin.2\"")" = sens60_top5 ]'
ok "(f) the label carries the animal, the bin, the genus and the tier" \
   '[ "$(cell "$T" label "\$h[\"marker\"]==\"amsH\" && \$h[\"bin_id\"]==\"A4__bin.2\"")" = bat_A4_bin.2_Escherichia_sens60 ]'
ok "(f) figure_labels puts genus, setting and diet in gtdb_name" \
   '[ "$(cell "$L" gtdb_name "\$h[\"marker\"]==\"amsH\" && \$h[\"label\"]==\"bat_A4_bin.2_Escherichia_sens60\"")" = "Escherichia, 60 %, blood" ]'
ok "(f) a main-rule tip says main rule in that column" \
   '[ "$(cell "$L" gtdb_name "\$h[\"label\"]==\"bat_A2_bin.1_Pantoea_main\"")" = "Pantoea, main rule, insect" ]'
ok "(f) the bat FASTA has one sequence per amsH tip" \
   '[ "$(grep -c "^>" "$W"/out/bat/plant_pathogen__amsH.faa)" = "$(nrow "$T" "\$h[\"marker\"]==\"amsH\"")" ]'
ok "(f) markers.tsv says both trees are built" '[ "$(nrow "$W"/out/markers.tsv "\$h[\"tree_built\"]==\"yes\"")" = 2 ]'

# ---- (g) the sample, and what it leaves out --------------------------------------------------------------------
ok "(g) two Escherichia bins are left out of the amsH tree" \
   '[ "$(cell "$SP" bins_left_out "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Escherichia\"")" = 2 ]'
ok "(g) no Gibbsiella bin is left out" \
   '[ "$(cell "$SP" bins_left_out "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Gibbsiella\"")" = 0 ]'
ok "(g) the rule column names the two rules" \
   '[ "$(cell "$SP" rule "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Gibbsiella\"")" = all_bins ] && [ "$(cell "$SP" rule "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Escherichia\"")" = top5_by_identity ]'
ok "(g) max_identity_left_out is below min_identity_on_tree here" \
   '[ "$(cell "$SP" max_identity_left_out "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Escherichia\"")" = 75.0 ]'
ok "(g) bins_main and bins_sens60 are both counted" \
   '[ "$(cell "$SP" bins_main "\$h[\"marker\"]==\"amsH\" && \$h[\"genus\"]==\"Erwinia\"")" = 2 ]'

# ---- (h) the two grains ----------------------------------------------------------------------------------------
ok "(h) amsH has a marker row at both tiers" \
   '[ "$(nrow "$G" "\$h[\"grain\"]==\"marker\" && \$h[\"key\"]==\"amsH\" && \$h[\"tier\"]==\"main\"")" -ge 1 ] && [ "$(nrow "$G" "\$h[\"grain\"]==\"marker\" && \$h[\"key\"]==\"amsH\" && \$h[\"tier\"]==\"sens60\"")" -ge 1 ]'
ok "(h) the family grain has both families at 60 %" \
   '[ "$(nrow "$SU" "\$h[\"grain\"]==\"family\" && \$h[\"tier\"]==\"sens60\"")" = 2 ]'
ok "(h) the amylovoran family is marked specific" \
   '[ "$(cell "$SU" specific "\$h[\"grain\"]==\"family\" && \$h[\"key\"]==\"amylovoran\" && \$h[\"tier\"]==\"sens60\"")" = yes ]'
ok "(h) the family row counts a bin once however many markers it carries" \
   '[ "$(cell "$G" bins "\$h[\"grain\"]==\"family\" && \$h[\"key\"]==\"amylovoran\" && \$h[\"tier\"]==\"main\" && \$h[\"genus\"]==\"Erwinia\"")" = 2 ]'
ok "(h) S17v counts the genera of amsH at 60 %" \
   '[ "$(cell "$SU" genera "\$h[\"grain\"]==\"marker\" && \$h[\"key\"]==\"amsH\" && \$h[\"tier\"]==\"sens60\"")" = 5 ]'
ok "(h) the left-out taxon and the bin outside the analysis set are out of S17u too" \
   '! grep -q "A7__bin.1" "$G" && ! grep -q "A7__bin.2" "$G"'
ok "(h) the bin with no protein IS in S17u (only the tree needs a protein)" 'grep -q "A7__bin.3" "$G"'

# ---- (i) the Kraken2 fallback ----------------------------------------------------------------------------------
ok "(i) the unnamed bin is counted under its contigs' Kraken2 genus" \
   '[ "$(cell "$T" genus "\$h[\"bin_id\"]==\"A6__bin.5\"")" = Klebsiella ]'
ok "(i) genus_source says so" '[ "$(cell "$T" genus_source "\$h[\"bin_id\"]==\"A6__bin.5\"")" = kraken2_contigs ]'
ok "(i) S17v counts it in bins_kraken2_contigs" \
   '[ "$(cell "$SU" bins_kraken2_contigs "\$h[\"grain\"]==\"marker\" && \$h[\"key\"]==\"amsH\" && \$h[\"tier\"]==\"sens60\"")" = 1 ]'

# ---- (j) the hand counts ---------------------------------------------------------------------------------------
ok "(j) a hand count that is right agrees" \
   '[ "$(cell "$K" agree "\$h[\"scope\"]==\"genus\" && \$h[\"key\"]==\"Erwinia\" && \$h[\"tier\"]==\"main\"")" = yes ]'
ok "(j) a hand count that is wrong disagrees and keeps both numbers" \
   '[ "$(cell "$K" agree "\$h[\"scope\"]==\"genus\" && \$h[\"key\"]==\"Pantoea\" && \$h[\"tier\"]==\"main\"")" = no ] && [ "$(cell "$K" observed "\$h[\"scope\"]==\"genus\" && \$h[\"key\"]==\"Pantoea\" && \$h[\"tier\"]==\"main\"")" = 1 ]'
ok "(j) a disagreement does not stop the step" '[ -s "$SU" ]'
ok "(j) genera_total is compared" \
   '[ "$(cell "$K" observed "\$h[\"scope\"]==\"genera_total\" && \$h[\"marker\"]==\"amsH\"")" = 5 ]'
ok "(j) genera_named counts the hand list itself" \
   '[ "$(cell "$K" observed "\$h[\"scope\"]==\"genera_named\" && \$h[\"marker\"]==\"amsH\"")" = 2 ]'
ok "(j) the step says how many disagree" 'grep -q "hand counts disagree" "$W"/genera.log'

# ---- (k) the genera the hand list does not name ----------------------------------------------------------------
ok "(k) the unnamed genera are listed for amsH at 60 %" \
   '[ "$(nrow "$K" "\$h[\"scope\"]==\"genera_not_named_by_hand\" && \$h[\"marker\"]==\"amsH\" && \$h[\"tier\"]==\"sens60\"")" = 1 ]'
ok "(k) and they name Erwinia and Pantoea with their counts" \
   'cell "$K" detail "\$h[\"scope\"]==\"genera_not_named_by_hand\" && \$h[\"marker\"]==\"amsH\" && \$h[\"tier\"]==\"sens60\"" | grep -q "Erwinia:"'

# ---- (l) the build record --------------------------------------------------------------------------------------
mkdir -p "$W"/trees
for k in plant_pathogen__amsH plant_pathogen__amsI; do
  printf '>a\nMKAV\n>b\nMKAW\n' > "$W"/trees/$k.aln.faa
  printf 'Input data: 2 sequences with 4 amino-acid sites\nBest-fit model according to BIC: Q.insect+I+G4\n' \
    > "$W"/trees/$k.iqtree
done
$PY -I "$S" build "$ST" "$W"/trees "$W"/out > "$W"/build.log 2>&1 || { cat "$W"/build.log; echo "FAIL build ran"; exit 1; }
B=$W/out/tree_build_41.tsv
ok "(l) both trees are in the build record" '[ "$(nrow "$B" "1")" = 2 ]'
ok "(l) the model is read from the .iqtree file" \
   '[ "$(cell "$B" model "\$h[\"marker\"]==\"amsH\"")" = "Q.insect+I+G4" ]'
ok "(l) the aligned columns come from the alignment" '[ "$(cell "$B" aligned_columns "\$h[\"marker\"]==\"amsH\"")" = 4 ]'
ok "(l) Table S17b is not written here" '! ls "$W"/out | grep -q "^tree_build.tsv$"'

# ---- (m) what is shipped ---------------------------------------------------------------------------------------
R=$P/rules/p41_ams_trees.smk
N=$C/paper_numbering_patch41.tsv
E=$C/ams_expected_41.tsv
RES=$C/resources_41_ams_trees.tsv
ok "(m) the rule file is there" '[ -s "$R" ]'
ok "(m) it adds no rule that rebuilds patch 10i" '! grep -qE "^rule post_plant_trees_10i" "$R"'
ok "(m) it reuses patch 10i's reference rule" 'grep -q "post_plant_trees_10i_refs" "$R"'
ok "(m) it runs the two drawing scripts unchanged" \
   'grep -q "plant_tree_figure_10i.py" "$R" && grep -q "figure3_16.py" "$R"'
ok "(m) the numbering file has the four next free letters" \
   '[ "$(awk -F"\t" "/^S17/{print \$4}" "$N" | tr "\n" " ")" = "S17s S17t S17u S17v " ]'
ok "(m) none of those numbers is used in another numbering file" \
   '[ -z "$(grep -ho "^S17[s-v]" $C/paper_numbering_patch1*.tsv $C/paper_numbering_patch[2-4]*.tsv $C/paper_numbering_patch9.tsv 2>/dev/null | grep -v -f <(grep -ho "^S17[s-v]" "$N") || true)" ] && [ "$(cat $C/paper_numbering_*.tsv | grep -c "^S17[s-v]")" = 4 ]'
ok "(m) every numbered source is a file the rules write" \
   '[ "$(awk -F"\t" "\$0!~/^#/ && \$1!=\"item\"{print \$6}" "$N" | sort -u | tr "\n" " ")" = "genus_by_marker.tsv genus_summary.tsv sampling.tsv tips.tsv " ]'
ok "(m) the hand counts are shipped and cover both markers" \
   '[ -s "$E" ] && grep -q "^amsH" "$E" && grep -q "^amsI" "$E"'
ok "(m) the hand counts of item 2 are there" \
   'grep -qP "^amsH\tsens60\tgenus\tEscherichia\t70" "$E" && grep -qP "^amsI\tsens60\tgenus\tSerratia\t21" "$E"'
ok "(m) the resources file has a row for every target of the rule file" \
   '[ "$(grep -c "^post_ams_trees_41" "$RES")" = "$(grep -cE "^rule post_ams_trees_41" "$R")" ]'
ok "(m) the tree target asks for more memory than patch 10i's" \
   '[ "$(awk -F"\t" "\$1==\"post_ams_trees_41_tree\"{print \$3}" "$RES")" -ge 16 ]'
ok "(m) the documentation is there" '[ -s docs/csc/post/p41_ams_trees.md ]'
ok "(m) no existing file of patch 10i, 16 or 40 is changed" \
   '[ -z "$(cd "$TOP" && git diff --name-only HEAD -- "$P/plant_trees_10i.py" "$P/plant_tree_figure_10i.py" "$P/figure3_16.py" "$P/rules/p10i_plant_trees.smk" "$P/rules/p16b_methods_figures.smk" "$P/rules/p40_plant_combined.smk")" ]'

echo
[ "$fail" = 0 ] && echo "all checks passed" || echo "some checks FAILED"
exit $fail
