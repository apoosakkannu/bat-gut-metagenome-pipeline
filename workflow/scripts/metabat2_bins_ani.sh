#!/bin/bash
# Stage 3g, one run: ANIb of every bin against the reference genome of its ANI job (the ad-hoc Stage 3g ani_one.sh).
# Hard time limit per comparison; jobs with no taxid keep their reason. One line per bin:
# bin_id, taxid, ANIb, aligned fraction, fragments, status.
# usage: metabat2_bins_ani.sh <ani_jobs.tsv> <bins dir> <refs dir> <anib.py> <tmp dir> <timeout s> <threads> <out>
set -euo pipefail
jobs=$1 bins=$2 refs=$3 anib=$4 tmp=$5 timeout=$6 threads=$7 out=$8
blastn=$(command -v blastn)
mkdir -p $tmp/res
one() {
  b=$1 t=$2 bn=${1#*_}
  if [ ! -s $refs/$t.fna ]; then printf '%s\t%s\t\t\t\tno reference genome\n' $b $t > $tmp/res/$b.tsv; return 0; fi
  set +e
  v=$(timeout $timeout python -I $anib $bins/$bn.fa $refs/$t.fna $blastn $tmp/$b); rc=$?
  set -e
  if [ $rc -eq 124 ]; then printf '%s\t%s\t\t\t\ttimed out (%s s)\n' $b $t $timeout
  elif [ $rc -ne 0 ]; then printf '%s\t%s\t\t\t\tfailed rc=%s\n' $b $t $rc
  else printf '%s\t%s\t%s\tok\n' $b $t "$v"; fi > $tmp/res/$b.tsv
  rm -rf $tmp/$b
}
export -f one; export bins refs anib tmp timeout blastn
awk -F'\t' '$2!=""{print $1, $2}' $jobs | xargs -r -P $threads -n 2 bash -c 'one "$@"' _
awk -F'\t' -v OFS='\t' '$2==""{print $1, "", "", "", "", $4}' $jobs > $tmp/res/_none.tsv
cat $tmp/res/*.tsv | sort -t$'\t' -k1,1V > $out
rm -rf $tmp
