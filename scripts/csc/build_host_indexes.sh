#!/usr/bin/env bash
# Build ONLY the host indexes the sample sheet needs and that are not built yet (Roihu login node).
#   bash scripts/csc/build_host_indexes.sh --dry             list every index of the sheet: built or missing, genome and
#                                                            mitogenomes downloaded or not, samples; submits nothing
#   bash scripts/csc/build_host_indexes.sh --download-only   download the genomes of the missing indexes only (login node,
#                                                            internet; no Slurm job, no CPU BU); possible before Monday
#   bash scripts/csc/build_host_indexes.sh                   download what is missing, then one build job per missing
#                                                            index (needs the compute nodes)
# A thin wrapper around `setup_databases.sh host_genomes host_index` with HOST_IDS = the missing indexes: the same
# downloads (NCBI md5 checked, sha256 recorded, mitogenome length checked), the same jobs (build_host_index.sh,
# INDEX_CORES / INDEX_MEM / INDEX_HOURS of route.env: 16 cores, 32 GB, 4 h limit, ~1.2 h expected, 12 BU/h) and the
# same budget guard. An index counts as built when <DB_ROOT>/host_index/<id>/.done exists. UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
source "$TOP/scripts/csc/host_genomes.sh"
MODE=build
for x in "$@"; do case $x in --dry) MODE=dry ;; --download-only) MODE=download ;; *) die "unknown option $x" ;; esac; done
cs=$(sheet_col host_index)
missing=(); n=0
printf '%-17s  %-8s  %-8s  %-7s  %-40s  %s\n' index status genome samples species 'mitogenomes added ((dl) = to download)'
for a in $(hg_indexes_of_sheet); do
  n=$((n + 1))
  if [ -e "$HI_ROOT/$a/.done" ]; then st=built; else st=missing; missing+=("$a"); fi
  [ -e "$HG_ROOT/$a/.done" ] && g=have || g=download
  m=$(for x in $(hg_mitos "$a"); do [ -s "$HG_ROOT/mito/$x.fasta" ] && echo "$x" || echo "$x(dl)"; done | paste -sd, -)
  ns=$(awk -F'\t' -v c="$cs" -v a="$a" 'NR>1 && $c==a' "$SHEET" | wc -l)
  sp=$(awk -F'\t' -v i="$a" -v ci="$(hg_col index_id)" 'NR>1 && $ci==i {print $1}' "$HG_TSV" | paste -sd, -)
  printf '%-17s  %-8s  %-8s  %-7s  %-40s  %s\n' "$a" "$st" "$g" "$ns" "$sp" "${m:--}"
done
r=$(rate_bu "$INDEX_CORES" "${INDEX_MEM%G}" 0)
echo "$n indexes in the sheet: $((n - ${#missing[@]})) built, ${#missing[@]} missing${missing[*]:+: ${missing[*]}}"
[ ${#missing[@]} -gt 0 ] || { echo "nothing to build"; exit 0; }
awk -v k="${#missing[@]}" -v r="$r" -v h="$INDEX_HOURS" -v c="$INDEX_CORES" -v m="$INDEX_MEM" 'BEGIN {
  printf "to build: %d job(s), each %d cores, %s, %d h limit, ~1.2 h expected; ~%.0f CPU BU expected, at most %.0f\n", k, c, m, h, k * 1.2 * r, k * h * r }'
case $MODE in
  dry) echo "dry run: nothing downloaded or submitted"
       echo "the build would run: HOST_IDS=\"${missing[*]}\" bash scripts/csc/setup_databases.sh host_genomes host_index"
       echo "--- DRY=1 setup_databases.sh host_index (budget check and sbatch lines):"
       HOST_IDS="${missing[*]}" DRY=1 bash "$TOP/scripts/csc/setup_databases.sh" host_index ;;
  download) HOST_IDS="${missing[*]}" bash "$TOP/scripts/csc/setup_databases.sh" host_genomes ;;
  build) HOST_IDS="${missing[*]}" bash "$TOP/scripts/csc/setup_databases.sh" host_genomes host_index ;;
esac
