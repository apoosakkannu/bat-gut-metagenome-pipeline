#!/bin/bash
# READ-ONLY scan of existing Stage 3f PHI-base results. Emits per (sample,route,protein_id) strong-hit counts.
set -uo pipefail
W=WORKDIR/birds-bat-plantpath-1119
S=WORKDIR/birds-bat-s3f-vf-1119
PID=$W/db/plant_all.txt
cat $W/db/plant_in_db.txt $W/db/both_in_db.txt | sort -u > $PID
out=$W/out/hits_counts.tsv
printf "sample\troute\tprotein_id\tn_hits\n" > $out
for d in $S/out/*/; do
  r=$(basename $d)
  # reads route
  if [ -f $d/phibase_reads/.done ]; then
    cat $d/phibase_reads/${r}.phibase_1.tsv $d/phibase_reads/${r}.phibase_2.tsv 2>/dev/null |
      awk -F'\t' -v OFS='\t' -v r="$r" 'NR==FNR{keep[$1]=1;next}
        $3+0>=80 { split($2,a,"#"); p=a[1]; if(p in keep) c[p]++ }
        END{for(p in c) print r,"reads",p,c[p]}' $PID - >> $out
  fi
  # contig-gene route
  if [ -f $d/phibase_genes/.done ]; then
    zcat $d/phibase_genes/hits.tsv.gz 2>/dev/null |
      awk -F'\t' -v OFS='\t' -v r="$r" 'NR==FNR{keep[$1]=1;next}
        $3+0>=80 { split($2,a,"#"); p=a[1]; if(p in keep) c[p]++ }
        END{for(p in c) print r,"genes",p,c[p]}' $PID - >> $out
  fi
  echo "$(date -u +%FT%TZ) $r done" >> $W/out/scan.log
done
echo "$(date -u +%FT%TZ) SCAN COMPLETE" >> $W/out/scan.log
