#!/usr/bin/env bash
# scripts/csc/post/resistance_v3_tables.py on a small built results tree (set T): six animals, three diets, two studies,
# set B Mb from S16c and total_bp from summary.tsv. Checks the per-Mb columns and rows of S15n / S15o (patch 14c).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
row() { local f=$1; shift; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }
R="$W"/results/public_bats_csc; P="$R"/post/T; A="$P"/excluded_bins/contigs_only
mkdir -p "$R"/tables/T "$A"/acquired_tables "$A"/paper_10g "$P"/plant_diet_10h/paper_10h
{ printf 'sample\tstudy\tdiet\n'; printf 'A1\tPRJNA1185808\tfruit\nA2\tPRJNA1185808\tnectar\nA3\tPRJNA1185808\tinsect\n'
  printf 'A4\tPRJNA954561\tinsect\nA5\tPRJNA954561\tblood\nA6\tPRJNA954561\tblood\n'; } > "$R"/tables/T/samples.tsv
printf 'sample\tbin\tquality\tgtdb_classification\nA1\tbin.1\thigh\td__Bacteria;s__Escherichia coli\n' > "$R"/tables/T/bins.tsv
# Genes on contigs: A1 2, A2 0, A3 4, A4 0, A5 1, A6 2 (host_group as on CSC: Fruit, Nectar, Insect, Blood).
{ printf 'host_group\trun_accession\tsample_id\tgene_unit\tclass\tacquired_v3\tcontigs\tbins_509\n'
  printf 'Fruit\tA1\tA1\tg1\ttetracycline\t1\tc1\tA1__bin.1\nFruit\tA1\tA1\tg2\tbeta-lactam\t1\tc2\t\n'
  for g in g1 g2 g3 g4; do printf 'Insect\tA3\tA3\t%s\ttetracycline\t1\tc%s\t\n' $g $g; done
  printf 'Blood\tA5\tA5\tg1\ttetracycline\t1\tc9\t\nBlood\tA6\tA6\tg1\ttetracycline\t1\tc7\t\nBlood\tA6\tA6\tg5\tsulfonamide\t1\tc8\t\n'; } > "$A"/acquired_tables/acquired_v3_animal_genes.tsv
{ printf 'host_group\trun_accession\tsample_id\tcarrier_v3\tacquired_genes_contig_n\tacquired_genes_bin_n\n'
  printf 'Fruit\tA1\tA1\t1\t2\t1\nNectar\tA2\tA2\t0\t0\t0\nInsect\tA3\tA3\t1\t4\t0\nInsect\tA4\tA4\t0\t0\t0\n'
  printf 'Blood\tA5\tA5\t1\t1\t0\nBlood\tA6\tA6\t1\t2\t0\n'; } > "$A"/paper_10g/Additional_file_15_Table_S15g.tsv
{ printf 'sample\tset_b_mb\tin_set_b_20mb\n'; printf 'A1\t200\tyes\nA2\t100\tyes\nA3\t150\tyes\nA4\t50\tyes\nA5\t21\tyes\nA6\t10\tno\n'; } \
  > "$P"/plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv
for x in A1:250000000 A2:100000000 A3:200000000 A4:50000000 A5:25000000 A6:10000000; do
  mkdir -p "$R"/samples/${x%%:*}; printf 'run\ttotal_bp\n%s\t%s\n' ${x%%:*} ${x#*:} > "$R"/samples/${x%%:*}/summary.tsv; done
(cd "$W" && $PY -I "$TOP"/scripts/csc/post/resistance_v3_tables.py T > "$W"/run.log)
O="$P"/pathogens_extended/two_groups
OUT=genes_per_mb ok "per animal: A1 2 / 200 Mb of set B = 0.01" '[ "$(row $O/resistance_v3_per_mb_by_animal.tsv "run_accession=A1")" = 0.01 ]'
OUT=genes_per_assembly_mb ok "per animal: A1 2 / 250 Mb of assembly = 0.008 (comparison)" '[ "$(row $O/resistance_v3_per_mb_by_animal.tsv "run_accession=A1")" = 0.008 ]'
OUT=median_genes_on_contigs ok "S15n raw columns unchanged: plant median 1.0 (fruit and nectar together)" '[ "$(row $O/resistance_v3_by_diet.tsv "diet=plant|animal_set=all animals")" = 1.0 ]'
OUT=median_genes_per_mb ok "S15n per Mb: blood (1/21 + 2/10)/2 = 0.1238" '[ "$(row $O/resistance_v3_by_diet.tsv "diet=blood|animal_set=all animals")" = 0.1238 ]'
OUT=animals ok "S15n 20 Mb rows: blood 1 animal (A6 out)" '[ "$(row $O/resistance_v3_by_diet.tsv "diet=blood|animal_set=animals with at least 20 Mb of screened contigs")" = 1 ]'
OUT=H ok "S15o: raw H 0.23 and per Mb H 3.60 (scipy 1.16 kruskal: 0.2273, 3.603)" '[ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_on_contigs")" = 0.23 ] && [ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_per_mb")" = 3.60 ]'
OUT=p_kruskal_wallis ok "S15o: asymptotic p 0.8926 / 0.1651 (scipy), df 2" '[ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_on_contigs")" = 0.8926 ] && [ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_per_mb")" = 0.1651 ] && [ "$(OUT=df row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_per_mb")" = 2 ]'
OUT=q_bh ok "S15o: BH over the two measures of a comparison: 0.8926 / 0.3301" '[ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_on_contigs")" = 0.8926 ] && [ "$(row $O/resistance_v3_diet_test.tsv "comparison=all animals|measure=genes_per_mb")" = 0.3301 ]'
OUT=animals ok "S15o: 20 Mb rows for both measures, 5 animals; the original four raw rows come first" '[ "$(row $O/resistance_v3_diet_test.tsv "comparison=animals with at least 20 Mb of screened contigs|measure=genes_per_mb")" = 5 ] && [ "$(awk -F"\t" "NR>=2&&NR<=5{print \$6}" $O/resistance_v3_diet_test.tsv | sort -u)" = genes_on_contigs ]'
[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }
