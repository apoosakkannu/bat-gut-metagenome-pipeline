#!/usr/bin/env bash
# Move the outputs made from the overlapping refined bins out of results/ before the refinement rerun (fix 8427e92,
# docs/csc/refine_rerun.md), so that no later step reads a stale file. `mv` within /scratch: no copy, no new files,
# no extra bytes; the moved folders stay as the backup (record of the overlap run) until you delete them.
#   bash scripts/csc/move_overlap_outputs.sh --survey    files (inodes, what the quota counts) and bytes per top folder
#   bash scripts/csc/move_overlap_outputs.sh --dry       DEFAULT: what would move, files and bytes per item and per kind
#   bash scripts/csc/move_overlap_outputs.sh --apply     move (refuses while any pbcsc_* job is pending or running)
#   bash scripts/csc/move_overlap_outputs.sh --restore   move everything in the backup's manifest back (if the place is free)
# Backup folder: OVERLAP_BACKUP (default /scratch/<project>/public_bats_csc/backup_overlap_20261212), outside the
# repository, so no glob of the workflow sees it; paths inside keep their place relative to the repository top.
# Moved (kind: what):
#   refined_bins    results/public_bats_csc/samples/<s>/bins/refined_bins/
#   checkm_tables   samples/<s>/bins/refined_bins.checkm1.tsv, refined_bins.checkm2.tsv
#   sample_gtdbtk   samples/<s>/gtdbtk/                      (per-sample GTDB-Tk tables of the set run)
#   function_bins   function/runs/<s>/bins/                  (bin gene calls; the contig function tables stay)
#   bench_logs      benchmarks/public_bats_csc/samples/<s>.{metawrap,checkm2}.tsv and logs/.../<s>.{metawrap,checkm2}.log
#                   (the rerun writes the same paths; submit_refine.sh reads the old times from the backup)
#   gtdbtk_set      gtdbtk_set/ALL* (ALL, ALL_gNN, ALL_old_job, ...: each entry on its own line)
#   function_set    function/sets/ALL*
#   tables          tables/ALL/
#   post_stage3m    post/stage3m_binning/                    (per-sample bin tables and analysis views, shared by sets)
#   post_set        post/ALL/* EXCEPT read_supported_taxonomy/ and stage3d_reads_profile/ (patch 5 reads; kept)
# Kept in place: binner folders, assemblies, coverage, Kraken2, screens, plant hits, contig function tables, kept reads,
# post/stage3d_reads_profile, post/plant_taxa_contigs, post/plant_taxa_refs, post/lens_refs, post/kraken2_pluspf_*.
set -euo pipefail
source "$(dirname "$0")/common.sh"
MODE=${1:---dry}
BACKUP=${OVERLAP_BACKUP:-/scratch/$PROJECT/public_bats_csc/backup_overlap_20261212}
R=$RESULTS; BL=benchmarks/public_bats_csc/samples; LL=logs/public_bats_csc/samples
cd "$TOP"
count() { local n b; n=$(find "$1" 2>/dev/null | wc -l); b=$(du -sb "$1" 2>/dev/null | cut -f1); echo "$n ${b:-0}"; }
items() {  # kind <TAB> path (relative to TOP), existing paths only
  local s p e
  for d in "$R"/samples/*/; do s=$(basename "$d")
    for p in "kind=refined_bins:$R/samples/$s/bins/refined_bins" "kind=checkm_tables:$R/samples/$s/bins/refined_bins.checkm1.tsv" \
             "kind=checkm_tables:$R/samples/$s/bins/refined_bins.checkm2.tsv" "kind=sample_gtdbtk:$R/samples/$s/gtdbtk" \
             "kind=function_bins:$R/function/runs/$s/bins" \
             "kind=bench_logs:$BL/$s.metawrap.tsv" "kind=bench_logs:$BL/$s.checkm2.tsv" \
             "kind=bench_logs:$LL/$s.metawrap.log" "kind=bench_logs:$LL/$s.checkm2.log"; do
      p=${p#kind=}; [ -e "${p#*:}" ] && printf '%s\t%s\n' "${p%%:*}" "${p#*:}"
    done
  done
  for e in "$R"/gtdbtk_set/ALL*; do [ -e "$e" ] && printf 'gtdbtk_set\t%s\n' "$e"; done
  for e in "$R"/function/sets/ALL*; do [ -e "$e" ] && printf 'function_set\t%s\n' "$e"; done
  [ -e "$R/tables/ALL" ] && printf 'tables\t%s\n' "$R/tables/ALL"
  [ -e "$R/post/stage3m_binning" ] && printf 'post_stage3m\t%s\n' "$R/post/stage3m_binning"
  if [ -d "$R/post/ALL" ]; then
    for e in "$R"/post/ALL/* "$R"/post/ALL/.[!.]*; do
      [ -e "$e" ] || continue
      case $(basename "$e") in read_supported_taxonomy|stage3d_reads_profile) continue ;; esac
      printf 'post_set\t%s\n' "$e"
    done
  fi
  return 0
}
case $MODE in
--survey)
  echo -e "files\tbytes\tfolder"
  { for d in "$R"/*/ "$R"/gtdbtk_set/*/ "$R"/post/*/ "$R"/post/ALL/*/ "$R"/function/*/ "$R"/tables/*/ \
             "$WORK_ROOT" "$KEEP_READS" "$SRA_CACHE" "$DB_ROOT" logs benchmarks .snakemake "$BACKUP"; do
      [ -e "$d" ] || continue; read -r n b <<< "$(count "$d")"; printf '%s\t%s\t%s\n' "$n" "$b" "${d%/}"; done
  } | sort -t$'\t' -k1,1nr
  echo "(files = inodes incl. folders, as the quota counts them; nested folders are also inside their parent's line)"
  ;;
--dry|--apply)
  if [ "$MODE" = --apply ]; then
    q=$(squeue -h -u "${USER:-$(id -un)}" -o '%i %j %T' 2>/dev/null | awk '$2 ~ /^pbcsc_/' || true)
    [ -z "$q" ] || { echo "$q"; die "pbcsc_* jobs are pending or running: nothing moved (wait for them or cancel them first)"; }
    mkdir -p "$BACKUP"; M=$BACKUP/manifest.tsv
    [ -s "$M" ] || echo -e "time\tkind\tpath\tfiles\tbytes" > "$M"
  fi
  tot_n=0; tot_b=0; declare -A kn kb kc
  while IFS=$'\t' read -r kind p; do
    read -r n b <<< "$(count "$p")"
    kn[$kind]=$(( ${kn[$kind]:-0} + n )); kb[$kind]=$(( ${kb[$kind]:-0} + b )); kc[$kind]=$(( ${kc[$kind]:-0} + 1 ))
    tot_n=$((tot_n + n)); tot_b=$((tot_b + b))
    case $kind in refined_bins|checkm_tables|sample_gtdbtk|function_bins|bench_logs) ;; *) printf '  %-13s %9s files %15s bytes  %s\n' "$kind" "$n" "$b" "$p" ;; esac
    if [ "$MODE" = --apply ]; then
      dst=$BACKUP/$p; [ -e "$dst" ] && die "backup already holds $dst: nothing more moved (see $M)"
      mkdir -p "$(dirname "$dst")"; mv "$p" "$dst"
      echo -e "$(date -u +%FT%TZ)\t$kind\t$p\t$n\t$b" >> "$M"
    fi
  done < <(items)
  echo "per kind (items, files, bytes):"
  for k in refined_bins checkm_tables sample_gtdbtk function_bins bench_logs gtdbtk_set function_set tables post_stage3m post_set; do
    printf '  %-13s %6s items %9s files %15s bytes\n' "$k" "${kc[$k]:-0}" "${kn[$k]:-0}" "${kb[$k]:-0}"; done
  printf 'TOTAL %s files, %s bytes (%s GiB) %s %s\n' "$tot_n" "$tot_b" "$(awk -v b="$tot_b" 'BEGIN{printf "%.1f", b/2^30}')" \
    "$([ "$MODE" = --apply ] && echo 'moved to' || echo 'would move to')" "$BACKUP"
  [ "$MODE" = --apply ] || echo "dry run: nothing moved; run with --apply to move"
  ;;
--restore)
  M=$BACKUP/manifest.tsv; [ -s "$M" ] || die "no $M"
  tail -n +2 "$M" | while IFS=$'\t' read -r _t kind p _n _b; do
    if [ -e "$p" ]; then echo "in place already, left in the backup: $p"; continue; fi
    [ -e "$BACKUP/$p" ] || { echo "not in the backup: $p"; continue; }
    mkdir -p "$(dirname "$p")"; mv "$BACKUP/$p" "$p"; echo "restored $p"
  done
  ;;
*) die "usage: move_overlap_outputs.sh [--survey|--dry|--apply|--restore]" ;;
esac
