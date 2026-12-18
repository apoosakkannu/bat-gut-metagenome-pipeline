#!/bin/bash
# Stage 3b ARGs-OAP 3.2.4 on one run's host-free reads, with the settings of the original Stage 3b drivers.
# Reads above <chunk bytes> (mate 1, gzip) are split into <chunks> parts with seqkit split2; stage one runs per part
# (step dirs args_oap_split, args_oap_c001..), the parts' extracted reads and metadata are merged, then stage two runs
# once (step dir args_oap, out/mode.txt = chunked_<n>). Smaller runs go through stage one and two in one step.
#
# usage: reads_args_oap.sh <run dir> <run> <r1> <r2> <db dir> <threads> <chunk bytes> <chunks> <seqkit env> <timed_step.sh>
# (the args_oap environment must be active)
set -euo pipefail
O=$1 r=$2 r1=$3 r2=$4 DB=$5 T=$6 LIMIT=$7 NCH=$8 SEQKIT=$9/bin/seqkit STEP=${10}
C=$O/chunks
ST="$DB/sarg_argsoap/sarg.fasta --structure1 $DB/sarg_argsoap/single-component_structure.txt --structure2 $DB/sarg_argsoap/two-component_structure.txt --structure3 $DB/sarg_argsoap/multi-component_structure.txt"
rm -rf $O/args_oap_split $O/args_oap_c* $C
if [ $(stat -L -c %s $r1) -gt $LIMIT ]; then
  bash $STEP $O/args_oap_split $r args_oap_split $T tool "rm -rf $C && mkdir -p $C && $SEQKIT split2 -1 $r1 -2 $r2 -p $NCH -j \$T -O $C && ls $C > files.txt"
  for i in $(seq -f %03g 1 $NCH); do
    bash $STEP $O/args_oap_c$i $r args_oap_c$i $T tool "mkdir -p in && ln -sf $C/${r}_hostfree_1.part_$i.fastq.gz in/${r}_1.fq.gz && ln -sf $C/${r}_hostfree_2.part_$i.fastq.gz in/${r}_2.fq.gz && args_oap stage_one -i in -o out -f fq.gz -t \$T --database $DB/sarg_argsoap/sarg.fasta && rm -f $C/${r}_hostfree_?.part_$i.fastq.gz"
  done
  bash $STEP $O/args_oap $r args_oap $T tool "mkdir -p out && cat $O/args_oap_c*/out/extracted.fa > out/extracted.fa && awk -F'\t' 'FNR==1{h=\$0; next} {n+=\$2; s+=\$3; c+=\$4; id=\$1} END{print h; printf \"%s\t%d\t%s\t%s\n\", id, n, s, c}' $O/args_oap_c*/out/metadata.txt > out/metadata.txt && args_oap stage_two -i out -t \$T --database $ST && gzip -f out/extracted.fa && echo chunked_$NCH > out/mode.txt && rm -rf $C"
else
  bash $STEP $O/args_oap $r args_oap $T tool "mkdir -p in && ln -sf $r1 in/${r}_1.fq.gz && ln -sf $r2 in/${r}_2.fq.gz && args_oap stage_one -i in -o out -f fq.gz -t \$T --database $DB/sarg_argsoap/sarg.fasta && args_oap stage_two -i out -t \$T --database $ST && gzip -f out/extracted.fa"
fi
