#!/bin/bash
set -u
W=WORKDIR/vfcheck-1204
export PATH=WORKDIR/birds-bat-s3a-1117/envs/blast/bin:$PATH
PUB=WORKDIR/birds-bat-s3b-1117/repo/results/public_bats
: > $W/work/setb_sizes.tsv
for s in $(ls $PUB | grep -v '\.tsv$'); do
  echo "$(date -u +%H:%M:%S) $s" >> $W/work/progress.log
  nice -n 19 python3 -I $W/setb.py $s 2>>$W/work/setb_sizes.tsv \
    | nice -n 19 blastn -db $W/db/vfdb_cge -query - -perc_identity 90 -evalue 1e-20 \
      -num_threads 6 -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
      -out $W/work/$s.blast.tsv
  echo "$s rc=$? hits=$(wc -l < $W/work/$s.blast.tsv)" >> $W/work/progress.log
done
echo ALLDONE >> $W/work/progress.log
