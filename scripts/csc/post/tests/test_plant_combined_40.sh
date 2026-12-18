#!/usr/bin/env bash
# Patch 40 (the plant-pathogen markers as one panel) on built inputs: standard library, no CSC file, no network,
# nothing of the paper read or written.
#   (a) the fixture: two panels, five animals of four diets, three tiers, two of the animals in both panels
#   (b) animals: the union over the panels, the two marker sets, the three animal sets and the per-animal table
#   (c) animals: the Kruskal-Wallis block and its Benjamini-Hochberg family (8 tests per tier and animal set)
#   (d) families: every family of both panels is a row, with the specific flag of its own panel file
#   (e) families: a specific flag that disagrees with the screens stops the step
#   (f) noninsect: only the animals outside the insect-eating group, one row per gene, with the contig's genus
#   (g) bins: both panels together, the two denominators of S17g, the animals column
#   (h) identity: animals per genus and family at 80, 85 and 90 %, by contig genus and by bin genus
#   (i) compare: the four reasons a bin of S17g is not in S17e, and `unexplained` when none applies
#   (j) multifamily: the family count per bin at 60 %, the flag, and the genus summary
#   (k) contigs: markers per animal and contig genus at 60 %, both marker sets, the per-contig maximum
#   (l) the shipped rule file, numbering and resources rows
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
C=config/csc/post
S=$P/plant_combined_40.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
cell() { awk -F'\t' -v a="$2" -v b="$3" -v o="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} '"$5"'{print $h[o]}' "$1"; }

# ---- (a) the fixture -----------------------------------------------------------------------------------------------
mkdir -p "$W"/old "$W"/ext "$W"/tab
cat > "$W"/samples.tsv <<'EOF'
sample	study	batch	species	diet
A1	PRJ1	b1	Bat sp.	fruit
A2	PRJ1	b1	Bat sp.	insect
A3	PRJ1	b1	Bat sp.	insect
A4	PRJ2	b1	Bat sp.	blood
A5	PRJ2	b1	Bat sp.	meat
A6	PRJ2	b1	Bat sp.	nectar
EOF
# the existing panel's families (loose-tier panel layout: role + specific yes/no)
cat > "$W"/loose.tsv <<'EOF'
marker	family_id	family	specific	role	reference_proteins
hrcC	t3ss_hrc	hrc core	no	marker	2
hrpL	t3ss_hrp	hrp regulators	yes	marker	1
amsA	amylovoran	amylovoran	yes	marker	1
decoyX	decoyfam	decoys	no	decoy	1
EOF
# the extension's families (reference_proteins layout: decoy + specific true/false)
cat > "$W"/ext.tsv <<'EOF'
marker	family_id	family	specific	decoy	source	reference	accession	organism	length_aa	sha256
gumF	eps	exopolysaccharide	true	false	phibase	PHI:1	Q1	Xanthomonas campestris	300	x
xopL	effector	type III effectors	false	false	phibase	PHI:2	Q2	Xanthomonas campestris	400	y
EOF
CC="panel	tier	sample	cohort	host_species	diet	diet_group	study	low_set_b_yield	contig	contig_bp	domain	kraken2_genus	length_class	partial_gene	bin	gtdb_name	gtdb_genus	bin_quality	bin_completeness	gene	marker	family_id	specific	excluded_marker	reference_accession	identity	query_cover	subject_cover	evalue	bitscore"
row() { # panel tier sample marker family specific excluded genus bin bingenus identity
  printf '%s\t%s\t%s\tcsc\tBat sp.\tx\tother\tPRJ1\tno\tc_%s_%s\t2000\tbacteria\t%s\tlong\tno\t%s\t%s sp.\t%s\thigh\t95\tg_%s_%s\t%s\t%s\t%s\t%s\tWP_1\t%s\t90.0\t90.0\t1e-40\t200\n' \
    "$1" "$2" "$3" "$4" "$2" "$8" "$9" "${10}" "${10}" "$4" "$2" "$4" "$5" "$6" "$7" "${11}"
}
mk() { # dir panel sample tier ... writes the gz
  local d=$1 panel=$2 s=$3 t=$4; shift 4
  mkdir -p "$d/$s"
  { printf '%s\n' "$CC"; cat; } | gzip -n > "$d/$s/markers_by_contig_${panel}_${t}.tsv.gz"
}
# A1 fruit: old hrcC (Erwinia, binned) + old amsA at 86 % + ext gumF  -> both panels
{ row plant_pathogen primary A1 hrcC t3ss_hrc no no Erwinia bin.1 Erwinia 92.0
  row plant_pathogen primary A1 amsA amylovoran yes yes Erwinia bin.1 Erwinia 86.0
} | mk "$W"/old plant_pathogen A1 primary
{ row plant_pathogen_ext primary A1 gumF eps yes no Erwinia bin.1 Erwinia 95.0; } \
  | mk "$W"/ext plant_pathogen_ext A1 primary
# A2 insect: old hrcC only (unbinned contig, Pantoea), 82 %
{ row plant_pathogen primary A2 hrcC t3ss_hrc no no Pantoea "" NA 82.0; } | mk "$W"/old plant_pathogen A2 primary
: | mk "$W"/ext plant_pathogen_ext A2 primary
# A3 insect: nothing in either panel
: | mk "$W"/old plant_pathogen A3 primary
: | mk "$W"/ext plant_pathogen_ext A3 primary
# A4 blood: ext xopL only (not specific)
: | mk "$W"/old plant_pathogen A4 primary
{ row plant_pathogen_ext primary A4 xopL effector no no Xanthomonas bin.2 Xanthomonas 88.0; } \
  | mk "$W"/ext plant_pathogen_ext A4 primary
# A5 meat: old amsA only -> drops out of the second marker set
{ row plant_pathogen primary A5 amsA amylovoran yes yes Erwinia bin.3 Erwinia 91.0; } \
  | mk "$W"/old plant_pathogen A5 primary
: | mk "$W"/ext plant_pathogen_ext A5 primary
# A6 nectar (= plant diet): old hrpL, specific
{ row plant_pathogen primary A6 hrpL t3ss_hrp yes no Erwinia bin.4 Erwinia 84.0; } \
  | mk "$W"/old plant_pathogen A6 primary
: | mk "$W"/ext plant_pathogen_ext A6 primary
# the two sensitivity tiers: empty, so the tables have rows for them without changing the primary numbers
for s in A1 A2 A3 A4 A5 A6; do
  for t in sens60 sens40; do
    : | mk "$W"/old plant_pathogen "$s" "$t"
    : | mk "$W"/ext plant_pathogen_ext "$s" "$t"
  done
done
# markers_by_sample of both panels (set_b_mb and the per-panel marker counts the step cross-checks)
{ printf 'panel\ttier\tmarker_set\tsample\tset_b_mb\tgenes\tmarkers\n'
  for s in A1 A2 A3 A4 A5 A6; do
    mb=40; [ "$s" = A3 ] && mb=10
    for t in primary sens60 sens40; do
      for ms in all no_hrpR_hrpS_ams; do
        n=0
        if [ "$t" = primary ]; then
          case "$s$ms" in
            A1all) n=2;; A1no_hrpR_hrpS_ams) n=1;;
            A2all|A2no_hrpR_hrpS_ams) n=1;;
            A5all) n=1;; A5no_hrpR_hrpS_ams) n=0;;
            A6all|A6no_hrpR_hrpS_ams) n=1;;
          esac
        fi
        printf 'plant_pathogen\t%s\t%s\t%s\t%s\t%s\t%s\n' "$t" "$ms" "$s" "$mb" "$n" "$n"
      done
    done
  done
} > "$W"/tab/markers_by_sample.tsv
{ printf 'panel\ttier\tmarker_set\tsample\tset_b_mb\tgenes\tmarkers\n'
  for s in A1 A2 A3 A4 A5 A6; do
    mb=40; [ "$s" = A3 ] && mb=10
    for t in primary sens60 sens40; do
      n=0
      if [ "$t" = primary ]; then case "$s" in A1|A4) n=1;; esac; fi
      printf 'plant_pathogen_ext\t%s\tall\t%s\t%s\t%s\t%s\n' "$t" "$s" "$mb" "$n" "$n"
    done
  done
} > "$W"/ext_markers_by_sample.tsv

settings() {
  cat <<EOF
{"panels":[
 {"panel_id":"plant_pathogen","runs_dir":"$W/old","markers_by_sample":"$W/tab/markers_by_sample.tsv",
  "markers_by_bin":"$W/tab/markers_by_bin.tsv","reference_tsv":"$W/loose.tsv","families_tsv":"$W/loose.tsv"},
 {"panel_id":"plant_pathogen_ext","runs_dir":"$W/ext","markers_by_sample":"$W/ext_markers_by_sample.tsv",
  "markers_by_bin":"$W/ext_markers_by_bin.tsv","reference_tsv":"$W/ext.tsv"}],
 "tiers":["primary","sens60","sens40"],"marker_sets":["all","no_hrpR_hrpS_ams"],
 "family_tier":"primary","family_marker_set":"all","insect_diet":"insect","identity_cutoffs":[80,85,90],
 "specific_check_tier":"primary","specific_check_panel":"plant_pathogen_combined",
 "specific_check_bins":[["Erwinia",3],["Pantoea",7]],
 "multifamily_tier":"sens60","multifamily_min_markers":5,"multifamily_min_families":3,
 "multifamily_min_specific":1,
 "multifamily_control_genera":["Enterobacter","Serratia"],
 "contig_tier":"sens60","contig_min_markers":5,
 "samples_tsv":"$W/samples.tsv","min_set_b_mb":20,"studies":["PRJ1"],"qualities":["high","medium"],
 "s4_bins":"$W/S4_bins.tsv","bat_hits":"$W/bat_hits.tsv","bat_hits_missing":"$W/bat_missing.tsv",
 "excluded_bins":"$W/excluded_bins.tsv","compare_tier":"primary","compare_panel":"plant_pathogen"}
EOF
}
ST=$(settings | tr -d '\n')

# ---- (b) animals ---------------------------------------------------------------------------------------------------
$PY -I "$S" animals "$ST" "$W"/outA > "$W"/animals.log 2>&1
A=$W/outA
ok "animals: by_diet.tsv written" "[ -s $A/by_diet.tsv ]"
ok "animals: four diets have rows for the all-animals set" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\" && \$4==\"all\" && \$5!=\"all_diets\"' $A/by_diet.tsv | wc -l) -eq 4 ]"
pick() { awk -F'\t' -v d="$1" -v ms="${2:-all}" -v o="$3" \
  'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["animal_set"]=="all" && $h["tier"]=="primary" && $h["marker_set"]==ms && $h["diet"]==d {print $h[o]}' "$A/by_diet.tsv"; }
ok "animals: the plant diet has two animals, both with a marker" "[ \"\$(pick plant all animals)\" = 2 ] && [ \"\$(pick plant all animals_with_marker)\" = 2 ]"
ok "animals: insect 1 of 2 animals carry a marker" "[ \"\$(pick insect all animals)\" = 2 ] && [ \"\$(pick insect all animals_with_marker)\" = 1 ]"
ok "animals: blood carries only an extension marker" "[ \"\$(pick blood all animals_with_marker)\" = 1 ]"
ok "animals: meat carries only an ams marker in the all-marker set" "[ \"\$(pick meat all animals_with_marker)\" = 1 ]"
ok "animals: meat loses it in the second marker set" "[ \"\$(pick meat no_hrpR_hrpS_ams animals_with_marker)\" = 0 ]"
ok "animals: both plant-diet animals carry a specific marker" "[ \"\$(pick plant all animals_with_specific_marker)\" = 2 ]"
ok "animals: the insect animal's hrcC is not specific" "[ \"\$(pick insect all animals_with_specific_marker)\" = 0 ]"
ok "animals: blood's extension effector is not specific" "[ \"\$(pick blood all animals_with_specific_marker)\" = 0 ]"
ok "animals: one animal carries markers of both panels" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\" && \$4==\"all\" && \$5!=\"all_diets\"{s+=\$15} END{print s}' $A/by_diet.tsv) -eq 1 ]"
ok "animals: by_animal has a row per animal" "[ \$(tail -n +2 $A/by_animal.tsv | wc -l) -eq 6 ]"
ok "animals: A1 has two markers of the combined panel at the primary tier" \
   "[ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} \$1==\"A1\"{print \$h[\"primary__all__markers\"]}' $A/by_animal.tsv)\" = 3 ]"
ok "animals: A1's marker list is keyed panel__marker" \
   "grep -q 'plant_pathogen_ext__gumF' $A/by_animal.tsv"
ok "animals: the low-megabase animal is out of the set_b_20mb set" \
   "[ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} \$1==\"A3\"{print \$h[\"in_set_b_20mb\"]}' $A/by_animal.tsv)\" = no ]"
ok "animals: the two_studies set is PRJ1" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"two_studies\" && \$2==\"primary\" && \$4==\"all\" && \$5!=\"all_diets\"{s+=\$6} END{print s+0}' $A/by_diet.tsv) -eq 3 ]"
ok "animals: genes_per_mb uses the panels' shared set_b_mb" \
   "[ \"\$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[\$i]=i;next} \$1==\"A1\"{print \$h[\"primary__all__genes_per_mb\"]}' $A/by_animal.tsv)\" = 0.075 ]"
ok "animals: the checks table reports the excluded_marker genes" \
   "grep -q 'excluded_marker' $A/animal_checks.tsv"
ok "animals: the excluded_marker check counts the two ams genes" \
   "[ \"\$(awk -F'\t' '\$1 ~ /excluded_marker/{print \$2}' $A/animal_checks.tsv)\" = 2 ]"
ok "animals: no marker disagrees with markers_by_sample.tsv" \
   "[ \"\$(awk -F'\t' '\$1 ~ /disagreeing/{print \$2}' $A/animal_checks.tsv)\" = 0 ]"

# ---- (c) the test block --------------------------------------------------------------------------------------------
ok "animals: tests.tsv has 8 tests per tier and animal set" \
   "[ \$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\"' $A/tests.tsv | wc -l) -eq 8 ]"
ok "animals: bh_tests says 8" \
   "[ \"\$(awk -F'\t' 'NR>1 && \$1==\"all\" && \$2==\"primary\"{print \$13; exit}' $A/tests.tsv)\" = 8 ]"
ok "animals: the four measures are there" \
   "[ \$(awk -F'\t' 'NR>1{print \$5}' $A/tests.tsv | sort -u | wc -l) -eq 4 ]"
ok "animals: every q is a number or NA" \
   "! awk -F'\t' 'NR>1 && \$12!=\"NA\" && \$12+0!=\$12 {print}' $A/tests.tsv | grep -q ."
ok "animals: three animal sets are tested" "[ \$(awk -F'\t' 'NR>1{print \$1}' $A/tests.tsv | sort -u | wc -l) -eq 3 ]"

# ---- (d) families --------------------------------------------------------------------------------------------------
$PY -I "$S" families "$ST" "$W"/outF > "$W"/families.log 2>&1
F=$W/outF
ok "families: every family of both panels is a row" \
   "[ \$(awk -F'\t' 'NR>1{print \$1\"/\"\$2}' $F/by_family_diet.tsv | sort -u | wc -l) -eq 5 ]"
ok "families: the decoy family is not a row" "! grep -q decoyfam $F/by_family_diet.tsv"
ok "families: the extension's eps family is specific" \
   "[ \"\$(awk -F'\t' '\$1==\"plant_pathogen_ext\" && \$2==\"eps\"{print \$4; exit}' $F/by_family_diet.tsv)\" = yes ]"
ok "families: the extension's effector family is not specific" \
   "[ \"\$(awk -F'\t' '\$1==\"plant_pathogen_ext\" && \$2==\"effector\"{print \$4; exit}' $F/by_family_diet.tsv)\" = no ]"
ok "families: the existing panel's amylovoran family is specific" \
   "[ \"\$(awk -F'\t' '\$1==\"plant_pathogen\" && \$2==\"amylovoran\"{print \$4; exit}' $F/by_family_diet.tsv)\" = yes ]"
ok "families: specific_by_diet has both numerators" \
   "head -1 $F/specific_by_diet.tsv | grep -q 'animals_with_marker' && head -1 $F/specific_by_diet.tsv | grep -q 'animals_with_specific_family'"
ok "families: both plant-diet animals have a marker and a specific family" \
   "[ \"\$(awk -F'\t' '\$5==\"plant\"{print \$7\"/\"\$9}' $F/specific_by_diet.tsv)\" = 2/2 ]"
ok "families: the blood animal has a marker but no specific family" \
   "[ \"\$(awk -F'\t' '\$5==\"blood\"{print \$7\"/\"\$9}' $F/specific_by_diet.tsv)\" = 1/0 ]"
ok "families: three tests with q over three" \
   "[ \$(tail -n +2 $F/specific_tests.tsv | wc -l) -eq 3 ] && [ \"\$(awk -F'\t' 'NR==2{print \$13}' $F/specific_tests.tsv)\" = 3 ]"
ok "families: the flag sources are both panel files" \
   "[ \"\$(awk -F'\t' '\$1 ~ /sources/{print \$2}' $F/family_checks.tsv)\" = 2 ]"
ok "families: no flag disagrees with the screens" \
   "[ \"\$(awk -F'\t' '\$1 ~ /disagrees/{print \$2}' $F/family_checks.tsv)\" = 0 ]"

# ---- (e) a disagreeing specific flag stops the step ------------------------------------------------------------
cp -r "$W"/old "$W"/old_bad
{ row plant_pathogen primary A6 hrpL t3ss_hrp no no Erwinia bin.4 Erwinia 84.0; } | mk "$W"/old_bad plant_pathogen A6 primary
BAD=${ST//"$W/old\"/"/"$W/old_bad\"/"}
BAD=$(settings | tr -d '\n' | sed "s#\"$W/old\"#\"$W/old_bad\"#")
ok "families: a specific flag that disagrees with the screens stops the step" \
   "! $PY -I $S families \"\$BAD\" $W/outFbad > $W/fbad.log 2>&1"
ok "families: and says which family" "grep -q 't3ss_hrp' $W/fbad.log"

# ---- (f) noninsect -------------------------------------------------------------------------------------------------
$PY -I "$S" noninsect "$ST" "$W"/outN > "$W"/noninsect.log 2>&1
N=$W/outN/markers_outside_insect.tsv
ok "noninsect: written" "[ -s $N ]"
ok "noninsect: no insect-eating animal is in it" "! awk -F'\t' 'NR>1 && \$4==\"insect\"' $N | grep -q ."
ok "noninsect: one row per marker gene of the other animals" "[ \$(tail -n +2 $N | wc -l) -eq 6 ]"
ok "noninsect: the contig's genus is a column" "head -1 $N | grep -q kraken2_genus"
ok "noninsect: A1's extension gumF row is there with its family" \
   "awk -F'\t' '\$1==\"A1\" && \$6==\"gumF\"{print \$7}' $N | grep -q eps"
ok "noninsect: the amylovoran rows carry excluded_marker yes" \
   "[ \$(awk -F'\t' 'NR>1 && \$7==\"amylovoran\" && \$10==\"yes\"' $N | wc -l) -eq 2 ]"
ok "noninsect: an unbinned gene would say none" "head -1 $N | grep -q 'bin'"

# ---- (g) bins ------------------------------------------------------------------------------------------------------
BINCOLS="panel	tier	sample	bin	gtdb_name	gtdb_genus	gtdb_lowest_rank	quality	completeness	contamination	in_analysis_set	marker	family_id	specific	genes	best_contig	reference_accession	identity	query_cover	subject_cover	evalue	bitscore"
binrow() { printf '%s\tprimary\t%s\t%s\t%s sp.\t%s\tgenus\t%s\t95\t1\t%s\t%s\t%s\tno\t1\tc1\tWP_1\t%s\t90.0\t90.0\t1e-40\t200\n' "$1" "$2" "$3" "$4" "$4" "$5" "$6" "$7" "$8" "$9"; }
{ printf '%s\n' "$BINCOLS"
  binrow plant_pathogen A1 bin.1 Erwinia high yes hrcC t3ss_hrc 92.0
  binrow plant_pathogen A5 bin.3 Erwinia low yes amsA amylovoran 91.0
  binrow plant_pathogen A6 bin.4 Erwinia high no hrpL t3ss_hrp 84.0
} > "$W"/tab/markers_by_bin.tsv
{ printf '%s\n' "$BINCOLS"
  binrow plant_pathogen_ext A1 bin.1 Erwinia high yes gumF eps 95.0
  binrow plant_pathogen_ext A4 bin.2 Xanthomonas high yes xopL effector 88.0
} > "$W"/ext_markers_by_bin.tsv
{ printf 'bin_id\trun_accession\tbin\tquality\tanalysis_set\tgtdb_genus\tgtdb_species\n'
  printf 'A1__bin.1\tA1\tbin.1\thigh\tyes\tErwinia\tErwinia sp.\n'
  printf 'A4__bin.2\tA4\tbin.2\thigh\tyes\tXanthomonas\tXanthomonas sp.\n'
  printf 'A5__bin.3\tA5\tbin.3\tlow\tno\tErwinia\tErwinia sp.\n'
  printf 'A6__bin.4\tA6\tbin.4\thigh\tyes\tErwinia\tErwinia sp.\n'
  printf 'A2__bin.9\tA2\tbin.9\thigh\tyes\tErwinia\tErwinia sp.\n'
} > "$W"/S4_bins.tsv
$PY -I "$S" bins "$ST" "$W"/outB > "$W"/bins.log 2>&1
B=$W/outB/bins_by_genus.tsv
gen() { awk -F'\t' -v p="$1" -v g="$2" -v o="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["panel"]==p && $h["tier"]=="primary" && $h["gtdb_genus"]==g{print $h[o]}' "$B"; }
ok "bins: the combined panel is a panel of its own" "[ -n \"\$(gen plant_pathogen_combined Erwinia bins_s4)\" ]"
ok "bins: Erwinia has four bins in Table S4" "[ \"\$(gen plant_pathogen_combined Erwinia bins_s4)\" = 4 ]"
ok "bins: three of them are high or medium" "[ \"\$(gen plant_pathogen_combined Erwinia bins_hq_mq)\" = 3 ]"
ok "bins: three Erwinia bins carry a marker of the combined panel" "[ \"\$(gen plant_pathogen_combined Erwinia bins_with_marker)\" = 3 ]"
ok "bins: two of those are high or medium" "[ \"\$(gen plant_pathogen_combined Erwinia bins_with_marker_hq_mq)\" = 2 ]"
ok "bins: the animals column is there" "[ \"\$(gen plant_pathogen_combined Erwinia animals_with_marker)\" = 3 ]"
ok "bins: the existing panel alone has three Erwinia bins" "[ \"\$(gen plant_pathogen Erwinia bins_with_marker)\" = 3 ]"
ok "bins: the extension alone has one" "[ \"\$(gen plant_pathogen_ext Erwinia bins_with_marker)\" = 1 ]"
ok "bins: a genus with no marker is still a row" "[ \"\$(gen plant_pathogen_combined Xanthomonas bins_s4)\" = 1 ]"
ok "bins: marker keys are panel__marker" "grep -q 'plant_pathogen_ext__gumF' $B"
# Anbu, 17 December: the specific-marker columns. hrcC and xopL are not specific; amsA, hrpL and gumF are.
ok "bins: three Erwinia bins carry a marker of a specific family" \
   "[ \"\$(gen plant_pathogen_combined Erwinia bins_with_specific_marker)\" = 3 ]"
ok "bins: two of those are high or medium" \
   "[ \"\$(gen plant_pathogen_combined Erwinia bins_with_specific_marker_hq_mq)\" = 2 ]"
ok "bins: the animals with a specific marker are counted" \
   "[ \"\$(gen plant_pathogen_combined Erwinia animals_with_specific_marker)\" = 3 ]"
ok "bins: the bin whose only marker is not specific is not counted" \
   "[ \"\$(gen plant_pathogen_combined Xanthomonas bins_with_marker)\" = 1 ] && [ \"\$(gen plant_pathogen_combined Xanthomonas bins_with_specific_marker)\" = 0 ]"
ok "bins: each panel keeps its own specific flag" \
   "[ \"\$(gen plant_pathogen Erwinia bins_with_specific_marker)\" = 2 ] && [ \"\$(gen plant_pathogen_ext Erwinia bins_with_specific_marker)\" = 1 ]"
ok "bins: the specific marker list names them" \
   "gen plant_pathogen_combined Erwinia specific_marker_list | grep -q 'plant_pathogen__amsA' "
ok "bins: specific_markers counts them" \
   "[ \"\$(gen plant_pathogen_combined Erwinia specific_markers)\" = 3 ]"
ok "bins: the hand count that is right agrees" \
   "grep -P 'bins_with_specific_marker Erwinia\thand 3 / table 3\tagree' $W/outB/bins_checks.tsv"
ok "bins: the hand count that is wrong disagrees and keeps both numbers" \
   "grep -P 'bins_with_specific_marker Pantoea\thand 7 / table NA\tDISAGREE: the genus is not a row of Table S4' $W/outB/bins_checks.tsv"
ok "bins: a disagreement does not stop the step" "[ -s $B ]"
ok "bins: the genera the hand list does not name are listed" \
   "grep -q 'genera_with_a_specific_marker_not_named_by_hand' $W/outB/bins_checks.tsv"

# ---- (h) identity cut-offs -----------------------------------------------------------------------------------------
I=$W/outB/animals_by_genus_family_identity.tsv
idc() { awk -F'\t' -v src="$1" -v g="$2" -v f="$3" -v o="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["genus_source"]==src && $h["genus"]==g && $h["family_id"]==f{print $h[o]}' "$I"; }
ok "identity: the table is written beside the bin table" "[ -s $I ]"
ok "identity: the three cut-offs are columns" "head -1 $I | grep -q animals_ge80 && head -1 $I | grep -q animals_ge85 && head -1 $I | grep -q animals_ge90"
ok "identity: Erwinia amylovoran has two animals at 80 %" "[ \"\$(idc contig_kraken2 Erwinia amylovoran animals_ge80)\" = 2 ]"
ok "identity: both are still there at 85 %" "[ \"\$(idc contig_kraken2 Erwinia amylovoran animals_ge85)\" = 2 ]"
ok "identity: one at 90 %" "[ \"\$(idc contig_kraken2 Erwinia amylovoran animals_ge90)\" = 1 ]"
ok "identity: the 84 % hrpL animal is gone at 85 %" "[ \"\$(idc contig_kraken2 Erwinia t3ss_hrp animals_ge85)\" = 0 ]"
ok "identity: the contig genus covers the unbinned Pantoea contig" "[ \"\$(idc contig_kraken2 Pantoea t3ss_hrc animals_ge80)\" = 1 ]"
ok "identity: the bin genus does not" "! awk -F'\t' '\$1==\"bin_gtdb\" && \$2==\"Pantoea\"' $I | grep -q ."
ok "identity: the specific flag is carried" "[ \"\$(idc contig_kraken2 Erwinia eps specific)\" = yes ]"

# ---- (i) compare ---------------------------------------------------------------------------------------------------
{ printf 'panel\tmarker\tsample\tbin\tgtdb_name\tgtdb_genus\tquality\tin_analysis_set\n'
  printf 'plant_pathogen\thrcC\tA1\tbin.1\tErwinia sp.\tErwinia\thigh\tyes\n'
  printf 'plant_association\tpqqE\tA4\tbin.2\tXanthomonas sp.\tXanthomonas\thigh\tyes\n'
} > "$W"/bat_hits.tsv
printf 'sample\tpanel\tmarker\tbin\tbest_contig\nA6\tplant_pathogen\thrpL\tbin.4\tc1\n' > "$W"/bat_missing.tsv
printf 'sample\tbin\ttaxon\nA5\tbin.3\tSomething\n' > "$W"/excluded_bins.tsv
$PY -I "$S" compare "$ST" "$W"/outC > "$W"/compare.log 2>&1
CMP=$W/outC/s17e_vs_s17g.tsv
why() { awk -F'\t' -v b="$1" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["bin_id"]==b{print $h["reasons"]}' "$CMP"; }
ok "compare: written" "[ -s $CMP ]"
ok "compare: the shared bin is in both tables" \
   "[ \"\$(awk -F'\t' 'NR>1 && \$1==\"A1__bin.1\"{print \$10}' $CMP)\" = both ]"
ok "compare: the left-out taxon is named" "echo \"\$(why A5__bin.3)\" | grep -q left_out_taxon"
ok "compare: a bin outside the analysis set says so" "echo \"\$(why A6__bin.4)\" | grep -q not_in_analysis_set"
ok "compare: the bin with no protein says so too" "echo \"\$(why A6__bin.4)\" | grep -q no_protein_recovered"
ok "compare: nothing is unexplained" \
   "[ \"\$(awk -F'\t' '\$1 ~ /no reason/{print \$2}' $W/outC/s17e_vs_s17g_checks.tsv)\" = 0 ]"
ok "compare: the plant-association bin of S17e is not counted as a difference" \
   "! awk -F'\t' 'NR>1 && \$1==\"A4__bin.2\" && \$10==\"s17e_only\"' $CMP | grep -q ."
ok "compare: a missing Table S17e stops the step with an instruction" \
   "! $PY -I $S compare \"\$(settings | tr -d '\n' | sed 's#$W/bat_hits.tsv#$W/nope.tsv#')\" $W/outCbad > $W/cbad.log 2>&1; grep -q 'read by path' $W/cbad.log"

# ---- (j) multifamily -----------------------------------------------------------------------------------------------
mfrow() { # sample bin gtdb_name gtdb_genus marker family specific identity [panel]
  printf '%s\tsens60\t%s\t%s\t%s\t%s\tspecies\thigh\t95\t1\tyes\t%s\t%s\t%s\t1\tc1\tWP_1\t%s\t90.0\t90.0\t1e-20\t100\n' \
    "${9:-plant_pathogen}" "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8"
}
{ printf '%s\n' "$BINCOLS"
  # Lonsdalea: five markers of three families, one family specific -> both flags
  mfrow A1 bin.7 'Lonsdalea britannica' Lonsdalea hrcC t3ss_hrc no 65.0
  mfrow A1 bin.7 'Lonsdalea britannica' Lonsdalea hrcJ t3ss_hrc no 65.0
  mfrow A1 bin.7 'Lonsdalea britannica' Lonsdalea amsA amylovoran yes 66.0
  mfrow A1 bin.7 'Lonsdalea britannica' Lonsdalea amsB amylovoran yes 66.0
  mfrow A1 bin.7 'Lonsdalea britannica' Lonsdalea hrpL t3ss_hrp yes 64.0
  # Cedecea: five markers but no specific family -> reaches the marker count, not the flag
  for mk in hrcC hrcJ hrcQ hrcR hrcS; do mfrow A2 bin.8 'Cedecea sp.' Cedecea "$mk" t3ss_hrc no 62.0; done
  # Enterobacter: one marker only, and the bin GTDB-Tk did not name
  mfrow A3 bin.9 NA NA amsA amylovoran yes 61.0
} >> "$W"/tab/markers_by_bin.tsv
{ mfrow A2 bin.8 'Cedecea sp.' Cedecea gumF eps true 63.0 plant_pathogen_ext
} >> "$W"/ext_markers_by_bin.tsv
# the Kraken2 fallback for the unnamed bin: a sens60 contig row that places bin.9 in Serratia
{ row plant_pathogen sens60 A3 amsA amylovoran yes yes Serratia bin.9 NA 61.0; } | mk "$W"/old plant_pathogen A3 sens60
$PY -I "$S" multifamily "$ST" "$W"/outM > "$W"/multi.log 2>&1
M=$W/outM/bins_by_family_count.tsv
G=$W/outM/multi_family_by_genus.tsv
mf() { awk -F'\t' -v sc="$1" -v b="$2" -v o="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["panel_scope"]==sc && $h["bin_id"]==b{print $h[o]}' "$M"; }
gf() { awk -F'\t' -v sc="$1" -v g="$2" -v o="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["panel_scope"]==sc && $h["genus"]==g{print $h[o]}' "$G"; }
ck() { awk -F'\t' -v k="$1" '$1==k{print $2}' "$W"/outM/multi_family_checks.tsv; }
ok "multifamily: the bin table is written" "[ -s $M ]"
ok "multifamily: three panel scopes" "[ \$(awk -F'\t' 'NR>1{print \$1}' $M | sort -u | wc -l) -eq 3 ]"
ok "multifamily: the Lonsdalea bin has five markers" "[ \"\$(mf plant_pathogen A1__bin.7 markers)\" = 5 ]"
ok "multifamily: of three families" "[ \"\$(mf plant_pathogen A1__bin.7 families)\" = 3 ]"
ok "multifamily: two of them specific" "[ \"\$(mf plant_pathogen A1__bin.7 specific_families)\" = 2 ]"
ok "multifamily: it is a multi-marker bin" "[ \"\$(mf plant_pathogen A1__bin.7 multi_marker_bin)\" = yes ]"
ok "multifamily: and a multi-family bin" "[ \"\$(mf plant_pathogen A1__bin.7 multi_family_bin)\" = yes ]"
ok "multifamily: its genus comes from GTDB-Tk" "[ \"\$(mf plant_pathogen A1__bin.7 genus_source)\" = gtdbtk ]"
ok "multifamily: the five-marker bin with no specific family is not flagged" \
   "[ \"\$(mf plant_pathogen A2__bin.8 markers)\" = 5 ] && [ \"\$(mf plant_pathogen A2__bin.8 multi_marker_bin)\" = no ]"
ok "multifamily: the extension gives it a specific family, so the combined scope flags it" \
   "[ \"\$(mf plant_pathogen_combined A2__bin.8 multi_marker_bin)\" = yes ]"
ok "multifamily: the unnamed bin takes the Kraken2 genus of its contigs" \
   "[ \"\$(mf plant_pathogen A3__bin.9 genus)\" = Serratia ] && [ \"\$(mf plant_pathogen A3__bin.9 genus_source)\" = kraken2_contigs ]"
ok "multifamily: the animal and its diet are carried" \
   "[ \"\$(mf plant_pathogen A1__bin.7 sample)\" = A1 ] && [ \"\$(mf plant_pathogen A1__bin.7 diet)\" = plant ]"
ok "multifamily: only the 60 % tier is read" "! awk -F'\t' 'NR>1 && \$6!=\"sens60\"' $M | grep -q ."
ok "multifamily: the genus table counts the flagged bins" "[ \"\$(gf plant_pathogen Lonsdalea multi_marker_bins)\" = 1 ]"
ok "multifamily: it gives the animal and diet of the flagged bin" \
   "[ \"\$(gf plant_pathogen Lonsdalea multi_marker_animal_diets)\" = 'A1(plant)' ]"
ok "multifamily: the marker-count distribution is there" \
   "head -1 $G | grep -q bins_with_1_markers && head -1 $G | grep -q bins_with_5_or_more_markers"
ok "multifamily: the one-marker bin lands in the 1 bucket" "[ \"\$(gf plant_pathogen Serratia bins_with_1_markers)\" = 1 ]"
ok "multifamily: the Lonsdalea bin lands in the 5-or-more bucket" \
   "[ \"\$(gf plant_pathogen Lonsdalea bins_with_5_or_more_markers)\" = 1 ]"
ok "multifamily: Cedecea reaches five markers but no flag" \
   "[ \"\$(gf plant_pathogen Cedecea bins_with_min_markers)\" = 1 ] && [ \"\$(gf plant_pathogen Cedecea multi_marker_bins)\" = 0 ]"
ok "multifamily: the checks separate the two counts for the existing panel" \
   "[ \"\$(ck 'plant_pathogen: bins with at least 5 markers')\" = 2 ] && [ \"\$(ck 'plant_pathogen: multi-marker bins (>= 5 markers, >= 1 specific)')\" = 1 ]"
ok "multifamily: and name the bins that miss the flag" \
   "grep -q 'A2__bin.8(Cedecea)' $W/outM/multi_family_checks.tsv"
ok "multifamily: the commensal control genera are counted" "grep -q 'Enterobacter: ' $W/outM/multi_family_checks.tsv"

# ---- (k) contigs ---------------------------------------------------------------------------------------------------
# A1 (plant diet) at sens60: six markers on one Erwinia contig, five of them ams, plus one hrpL (specific) on a
# second contig; A2 (insect) five hrc markers of Pantoea, none specific.
{ row plant_pathogen sens60 A1 hrcC t3ss_hrc no no Erwinia bin.1 Erwinia 65.0
  row plant_pathogen sens60 A1 amsA amylovoran yes yes Erwinia bin.1 Erwinia 65.0
  row plant_pathogen sens60 A1 amsB amylovoran yes yes Erwinia bin.1 Erwinia 65.0
  row plant_pathogen sens60 A1 amsC amylovoran yes yes Erwinia bin.1 Erwinia 65.0
  row plant_pathogen sens60 A1 amsD amylovoran yes yes Erwinia bin.1 Erwinia 65.0
  row plant_pathogen sens60 A1 hrpL t3ss_hrp yes no Erwinia bin.1 Erwinia 65.0
} | awk -F'\t' -v OFS='\t' '{$10="c_shared"; print}' | mk "$W"/old plant_pathogen A1 sens60
{ for m in hrcC hrcJ hrcQ hrcR hrcS; do row plant_pathogen sens60 A2 "$m" t3ss_hrc no no Pantoea "" NA 62.0; done
} | mk "$W"/old plant_pathogen A2 sens60
$PY -I "$S" contigs "$ST" "$W"/outT > "$W"/contigs.log 2>&1
T=$W/outT/animal_genus_markers.tsv
GS=$W/outT/genus_summary.tsv
ag() { awk -F'\t' -v sc="$1" -v ms="$2" -v s="$3" -v g="$4" -v o="$5" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["panel_scope"]==sc && $h["marker_set"]==ms && $h["sample"]==s && $h["kraken2_genus"]==g{print $h[o]}' "$T"; }
gs() { awk -F'\t' -v sc="$1" -v ms="$2" -v g="$3" -v o="$4" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["panel_scope"]==sc && $h["marker_set"]==ms && $h["kraken2_genus"]==g{print $h[o]}' "$GS"; }
ok "contigs: the per-animal table is written" "[ -s $T ]"
ok "contigs: both marker sets are rows" "[ \$(awk -F'\t' 'NR>1{print \$2}' $T | sort -u | wc -l) -eq 2 ]"
ok "contigs: A1 has six Erwinia markers on the whole panel" "[ \"\$(ag plant_pathogen all A1 Erwinia markers)\" = 6 ]"
ok "contigs: and is flagged" "[ \"\$(ag plant_pathogen all A1 Erwinia multi_marker_animal_genus)\" = yes ]"
ok "contigs: without the ams genes only two are left" "[ \"\$(ag plant_pathogen no_hrpR_hrpS_ams A1 Erwinia markers)\" = 2 ]"
ok "contigs: so the flag goes" "[ \"\$(ag plant_pathogen no_hrpR_hrpS_ams A1 Erwinia multi_marker_animal_genus)\" = no ]"
ok "contigs: the largest number of markers on one contig is reported" \
   "[ \"\$(ag plant_pathogen all A1 Erwinia max_markers_on_one_contig)\" = 6 ]"
ok "contigs: the six markers sit on one contig" "[ \"\$(ag plant_pathogen all A1 Erwinia contigs)\" = 1 ]"
ok "contigs: and falls with the ams genes removed" \
   "[ \"\$(ag plant_pathogen no_hrpR_hrpS_ams A1 Erwinia max_markers_on_one_contig)\" = 2 ]"
ok "contigs: A2 reaches five markers but none is specific, so no flag" \
   "[ \"\$(ag plant_pathogen all A2 Pantoea markers)\" = 5 ] && [ \"\$(ag plant_pathogen all A2 Pantoea multi_marker_animal_genus)\" = no ]"
ok "contigs: the unbinned Pantoea contigs are counted" "[ \"\$(ag plant_pathogen all A2 Pantoea genes)\" = 5 ]"
ok "contigs: the bat species is carried" "[ \"\$(ag plant_pathogen all A1 Erwinia host_species)\" = 'Bat sp.' ]"
ok "contigs: the genus summary flags one Erwinia animal" "[ \"\$(gs plant_pathogen all Erwinia flagged_animals)\" = 1 ]"
ok "contigs: and counts it under the plant diet" "[ \"\$(gs plant_pathogen all Erwinia flagged_plant_eating)\" = 1 ]"
ok "contigs: Pantoea has an animal with markers but none flagged" \
   "[ \"\$(gs plant_pathogen all Pantoea animals_with_markers)\" = 1 ] && [ \"\$(gs plant_pathogen all Pantoea flagged_animals)\" = 0 ]"
ok "contigs: the any_genus roll-up counts the animal once" "[ \"\$(gs plant_pathogen all any_genus flagged_animals)\" = 1 ]"
ok "contigs: the roll-up carries the per-contig maximum" "[ \"\$(gs plant_pathogen all any_genus max_markers_on_one_contig)\" = 6 ]"
ok "contigs: the checks give the flagged animals per diet" "grep -q 'plant-eating 1' $W/outT/contig_checks.tsv"
ok "contigs: and the rule" "grep -q '5 different markers' $W/outT/contig_checks.tsv"

# ---- (l) the shipped files -----------------------------------------------------------------------------------------
SMK=$P/rules/p40_plant_combined.smk
NUM=$C/paper_numbering_patch40.tsv
RES=$C/resources_40_plant_combined.tsv
ok "shipped: the rule file is there" "[ -s $SMK ]"
ok "shipped: it defines the target" "grep -q '^rule post_plant_combined_40:' $SMK"
ok "shipped: every rule of the patch is a local rule" \
   "[ \$(grep -c '^rule post_plant_combined_40' $SMK) -eq 8 ]"
ok "shipped: Table S4 is only ever a params entry, never a rule input" \
   "! grep -n 'S4_bins.tsv' $SMK | grep -vE 'bin_gtdb=|\"s4_bins\":|^[0-9]+:( *-|#)' | grep -q ."
ok "shipped: patch 10i's bat_hits is read by path" "grep -q 'bat_hits=f\"{PT}/bat_hits.tsv\"' $SMK"
ok "shipped: the extension combine is a declared input" "grep -q 'rules.post_plant_ext_37_combine.output' $SMK"
ok "shipped: the plant-association panel is not read" "! grep -q 'plant_association' $SMK"
ok "numbering: fifteen tables" "[ \$(grep -vc '^#' $NUM) -eq 16 ]"
ok "numbering: the new letters are S16j-q and S17l-r" \
   "[ \"\$(awk -F'\t' 'NR>1{print \$4}' <(grep -v '^#' $NUM) | tr '\n' ' ')\" = 'S16j S16k S16l S16m S16n S16o S16p S16q S17l S17m S17n S17o S17p S17q S17r ' ]"
ok "numbering: no number of patch 10h, 10i or 37 is reused" \
   "! comm -12 <(awk -F'\t' 'NR>1{print \$4}' <(grep -v '^#' $NUM) | sort) <(cat $C/paper_numbering_patch10h.tsv $C/paper_numbering_patch10i.tsv $C/paper_numbering_patch37.tsv | grep -v '^#' | awk -F'\t' 'NR>1{print \$4}' | sort) | grep -q ."
ok "numbering: every source is an output of the patch" \
   "! awk -F'\t' 'NR>1{print \$6}' <(grep -v '^#' $NUM) | while read -r s; do grep -q \"\$(basename \$s)\" $SMK || echo \$s; done | grep -q ."
ok "numbering: every caption is one line" "[ \$(grep -vc '^#' $NUM) -eq \$(grep -v '^#' $NUM | wc -l) ]"
ok "numbering: every row names the one target" \
   "[ \$(awk -F'\t' 'NR>1 && \$7==\"post_plant_combined_40\"' <(grep -v '^#' $NUM) | wc -l) -eq 15 ]"
ok "resources: a row for every rule of the patch" \
   "[ \$(grep -vc '^#' $RES) -eq 8 ]"
ok "resources: whole hours only" "! awk -F'\t' '!/^#/ && \$4+0!=\$4' $RES | grep -q ."
ok "docs: the patch is documented" "[ -s docs/csc/post/p40_plant_combined.md ]"
ok "docs: the excluded_marker question is answered there" "grep -q 'excluded_marker' docs/csc/post/p40_plant_combined.md"
ok "script: standard library only" \
   "! grep -E '^(import|from) ' $S | grep -vE 'collections|csv|gzip|importlib|json|os|sys' | grep -q ."
ok "script: nothing of patch 10h or 37 is rewritten" "! grep -q 'plant_diet_10h.py\"' <(grep -n 'open(' $S)"

echo
[ "$fail" = 0 ] && echo "all checks passed" || echo "FAILURES"
exit "$fail"
