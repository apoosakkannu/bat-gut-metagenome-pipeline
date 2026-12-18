#!/usr/bin/env bash
# Stage 3m: metaWRAP bin_refinement for one run.
# usage: binning_refinement.sh <metabat2 dir> <maxbin2 dir> <concoct dir> <work dir> <out bins dir> <out stats> \
#        <checkm1 data> <completeness> <contamination> <threads>
# Bins are copied as *.fa (metaWRAP sizes bins by file size, so symlinks are skipped; MaxBin2 writes .fasta), with each
# header cut to the contig name: metaWRAP pairs and dereplicates bins by the WHOLE header line, and MetaBAT2 2.18 writes
# `>contig<TAB>total_depth=..<TAB>sample_depths=..` (2.17 wrote the name only). With those headers no MetaBAT2 bin was
# matched with its refined versions or dereplicated against them, so the CSC refined bins overlapped (12 Dec 2026).
# The refined bins are checked at the end: no contig may be in two of them.
# Only bins metaWRAP accepts (over 50,000 and under 20,000,000 bytes) are copied; a bin set with none of them is left out
# (metaWRAP stops when a given set is empty). With no bins at all the outputs are empty. The work folder is removed at
# the end.
# metaWRAP 1.3.0 cannot finish with only one bin set: it still loops over binsB (`mv: cannot move .../tmp.fa to
# .../binsB/*`) and after CheckM of binsA it re-runs CheckM on a binsO it never made (`OSError: 'binsO'`). That case, like
# no bin passing -c/-x, gives an empty refined set (no bins; SRR14860638, 2026-12-07); the log says how many bins of
# the one set passed -c/-x in metaWRAP's CheckM of binsA.
set -euo pipefail
A=$1; B=$2; C=$3; W=$4; OUT=$5; STATS=$6; DATA=$7; COMP=$8; CONT=$9; T=${10}
checkm data setRoot "$DATA"
rm -rf "$W" "$OUT"; mkdir -p "$W/in" "$OUT"
args=(); k=0
for src in "$A:fa" "$B:fasta" "$C/bins:fa"; do
  d=${src%:*}; ext=${src##*:}
  n=$(find "$d" -maxdepth 1 -name "*.$ext" 2>/dev/null | wc -l)
  ok=$(find "$d" -maxdepth 1 -name "*.$ext" -size +50000c -size -20000000c 2>/dev/null | wc -l)
  if [ "$ok" -eq 0 ]; then echo "left out $d ($n bins, none between 50 kb and 20 Mb)"; continue; fi
  flag=$(echo ABC | cut -c$((k + 1))); k=$((k + 1))
  mkdir -p "$W/in/$flag"
  for f in "$d"/*."$ext"; do awk '/^>/ {print $1; next} {print}' "$f" > "$W/in/$flag/$(basename "$f" ."$ext").fa"; done
  args+=("-$flag" "$W/in/$flag")
  echo "set $flag = $d ($n bins, $ok between 50 kb and 20 Mb)"
done
S=$W/out/metawrap_${COMP}_${CONT}_bins
# CheckM 1.0.12 with the reduced tree (metaWRAP --quick) loops forever for a bin placed at g__Campylobacter (UID3097):
# its selected marker set UID3076 is not on the reduced-tree lineage and maps to itself in selected_marker_sets.tsv
# (MarkerSet.setLineageSpecificSelectedMarkerSet). The log then stops growing. When the log is unchanged for STALL_MIN
# minutes (default 30) the run is stopped and repeated with the full CheckM tree (no --quick; pplacer ~40 GB).
refine() {  # $1 = mode (quick|full); returns 0 ok, 1 metaWRAP error, 2 stalled
  local mode=$1 log=$W/metawrap.$1.log extra=() pid last size idle=0
  [ "$mode" = quick ] && extra=(--quick)
  rm -rf "$W/out"
  setsid metawrap bin_refinement -o "$W/out" -t "$T" "${args[@]}" -c "$COMP" -x "$CONT" "${extra[@]}" > "$log" 2>&1 &
  pid=$!; last=-1
  while kill -0 $pid 2>/dev/null; do
    sleep 60
    size=$(stat -c %s "$log")
    if [ "$size" -eq "$last" ]; then idle=$((idle + 1)); else idle=0; last=$size; fi
    if [ $idle -ge "${STALL_MIN:-30}" ]; then
      echo "metaWRAP ($mode) log unchanged for $idle min: stopping it"
      kill -TERM -- -$pid 2>/dev/null; sleep 30; kill -KILL -- -$pid 2>/dev/null || true
      wait $pid 2>/dev/null || true; cat "$log"; return 2
    fi
  done
  local rc=0; wait $pid || rc=$?
  cat "$log"; echo "metaWRAP ($mode) exit code $rc"
  [ $rc -eq 0 ] && return 0 || return 1
}
if [ $k -gt 0 ]; then
  rc=0; mode=reduced; refine quick || rc=$?
  if [ $rc -eq 2 ]; then rc=0; mode=full; refine full || rc=$?; fi
  echo "$mode" > "$OUT/checkm1_tree.txt"
  [ $rc -eq 2 ] && { echo "metaWRAP stalled with the full tree as well"; exit 1; }
  # metaWRAP exits with an error when no bin passes -c/-x (CheckM then finds no bins in binsO): a valid empty result.
  # With one bin set it always exits with an error after CheckM of binsA (binsA.stats written): no refined bins.
  if [ $rc -ne 0 ]; then
    if [ -d "$W/out/binsO" ] && ! ls "$W/out/binsO"/*.fa > /dev/null 2>&1; then echo "no bin passed -c $COMP -x $CONT"
    elif [ $k -eq 1 ] && [ -s "$W/out/binsA.stats" ]; then
      good=$(awk -v c="$COMP" -v x="$CONT" 'NR>1 && $2>=c && $2<=100 && $3>=0 && $3<=x' "$W/out/binsA.stats" | wc -l)
      echo "only one bin set: metaWRAP cannot refine it, no refined bins ($good of its bins passed -c $COMP -x $CONT in CheckM, not kept)"
      rm -rf "$W/out"
    else exit 1; fi
  fi
fi
if [ -d "$S" ] && ls "$S"/*.fa > /dev/null 2>&1; then
  cp "$S"/*.fa "$OUT"/; cp "$S.stats" "$STATS"
  dup=$(grep -h '^>' "$OUT"/*.fa | awk '{print $1}' | sort | uniq -d | wc -l)
  [ "$dup" -eq 0 ] || { echo "refined bins share $dup contigs: metaWRAP did not dereplicate them"; exit 1; }
else
  printf 'bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tbinner\n' > "$STATS"
  rm -f "$OUT/checkm1_tree.txt"
  echo "no refined bins"
fi
rm -rf "$W"
