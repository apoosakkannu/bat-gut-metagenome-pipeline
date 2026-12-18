#!/bin/bash
set -u
W=WORKDIR/vfcheck-1204
export PATH=WORKDIR/birds-bat-s3a-1117/envs/blast/bin:$PATH
PUB=WORKDIR/birds-bat-s3b-1117/repo/results/public_bats
# One query stream: every refined bin contig, renamed <sample>__<bin>__<contig>.
for f in $PUB/*/bins/refined_bins/*.fa; do
  s=$(basename $(dirname $(dirname $(dirname $f))))
  b=$(basename $f .fa)
  nice -n 19 awk -v p="${s}__${b}__" '/^>/{print ">" p substr($1,2); next}{print}' "$f"
done | nice -n 19 blastn -db $W/db/vfdb_cge -query - -perc_identity 90 -evalue 1e-20 \
  -num_threads 4 -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
  -out $W/work/bins.blast.tsv
echo "bins rc=$? hits=$(wc -l < $W/work/bins.blast.tsv)" >> $W/work/progress.log
