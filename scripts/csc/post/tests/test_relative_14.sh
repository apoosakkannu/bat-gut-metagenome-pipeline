#!/usr/bin/env bash
# scripts/csc/post/relative_14.py on a small built tree: six animals in three diets with set B and assembly sizes and a lens table of kept
# bins. Standard library, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/relative_14.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# row FILE COL=VAL [COL=VAL ...] -> print column $OUT of the matching row
row() { local f=$1; shift; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s," "); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\t6\nA2\tA2\tP1\tsp2\tnectar\t6\nA3\tA3\tP1\tsp3\tinsect\t6\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\t6\nA5\tA5\tP1\tsp4\tblood\t6\nA6\tA6\tP2\tsp4\tblood\t6\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
# Assemblies (total_bp): 250, 100, 200, 50, 25, 10 Mb.
for x in A1:250000000 A2:100000000 A3:200000000 A4:50000000 A5:25000000 A6:10000000; do
  mkdir -p "$W"/samples/${x%%:*}; printf 'run\ttotal_bp\tcontigs\n%s\t%s\t1\n' ${x%%:*} ${x#*:} > "$W"/samples/${x%%:*}/summary.tsv; done
SET='{"min_mb":20,"n_perm":999,"seed":1,"lens_filter":{}}'
O="$W"/out
# Lens: kept bins A1 x2, A3 x1, A5 x1; A2 A4 A6 none.
L='bin_id\trun_accession\tsample_id\tbin\tvfdb_hits\tvictors_hits\tecoli_vf_hits\thuman_diagnostic_hits\tanimal_diagnostic_hits\tbacterial_human_diagnostic_hits\tbacterial_animal_diagnostic_hits'
LB=$(printf '%s' "$L" | sed 's/\\t/\n/g' | tail -n +5 | sed 's/$/_bacteria_only/' | paste -sd'\t')
{ printf "$L\t%s\n" "$LB"
  printf 'SRR1__b1\tSRR1\tA1\tb1\t10\t1\t0\t2\t0\t2\t0\t5\t1\t0\t1\t0\t1\t0\n'
  printf 'SRR1__b2\tSRR1\tA1\tb2\t20\t0\t0\t0\t0\t0\t0\t15\t0\t0\t0\t0\t0\t0\n'
  printf 'A3__b1\tA3\tA3\tb1\t4\t0\t0\t0\t1\t0\t1\t4\t0\t0\t0\t1\t0\t1\n'
  printf 'A5__b1\tA5\tA5\tb1\t5\t0\t0\t0\t0\t0\t0\t5\t0\t0\t0\t0\t0\t0\n'; } > "$W"/lens.tsv
$PY -I $S lens "$W"/lens.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$O" > "$W"/lens.log
OUT=sum ok "plant vfdb sum 30 (as S14h), bacteria-only 20" '[ "$(row $O/lens_relative_by_diet.tsv diet=plant measure=vfdb_hits)" = 30 ] && [ "$(row $O/lens_relative_by_diet.tsv diet=plant measure=vfdb_hits_bacteria_only)" = 20 ]'
OUT=per_animal_median ok "plant vfdb per animal: median 15 (A1 30, A2 0)" '[ "$(row $O/lens_relative_by_diet.tsv diet=plant measure=vfdb_hits)" = 15 ]'
OUT=per_mb_max ok "blood vfdb per Mb of set B: max 5/21 = 0.2381; per assembly Mb max 5/25 = 0.2" '[ "$(row $O/lens_relative_by_diet.tsv diet=blood measure=vfdb_hits)" = 0.2381 ] && [ "$(OUT=per_assembly_mb_max row $O/lens_relative_by_diet.tsv diet=blood measure=vfdb_hits)" = 0.2 ]'
OUT=per_bin_median ok "plant vfdb per bin: median 15 of bins 10 and 20; all-diet row has 4 bins" '[ "$(row $O/lens_relative_by_diet.tsv diet=plant measure=vfdb_hits)" = 15 ] && [ "$(OUT=bins row $O/lens_relative_by_diet.tsv diet=all measure=vfdb_hits)" = 4 ]'
OUT=animals_with_a_kept_bin ok "insect: 1 of 2 animals with a kept bin" '[ "$(row $O/lens_relative_by_diet.tsv diet=insect measure=vfdb_hits)" = 1 ]'
[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }
