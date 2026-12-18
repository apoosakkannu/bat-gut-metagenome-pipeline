#!/usr/bin/env bash
# The whole redo after the refinement fix (8427e92) as one chain of Slurm jobs with dependencies (patch R2, 12 Dec
# 2026; docs/csc/redo_parallel.md). Run move_overlap_outputs.sh --apply first. Plan: scripts/csc/redo_plan.py;
# checks: scripts/csc/redo_check.py.
#   bash scripts/csc/submit_redo.sh --i-approve ALL --replay ~/replay_out --dry          plan only, nothing submitted
#   bash scripts/csc/submit_redo.sh --i-approve ALL --replay ~/replay_out --dry --plan   + the refinement plan of the
#        longest animal (snakemake -n on the login node; must hold only the allowed rules)
#   bash scripts/csc/submit_redo.sh --i-approve ALL --replay ~/replay_out                submit the chain
#   bash scripts/csc/submit_redo.sh --cancel                                             scancel every job of the last chain
# Options: --groups N (GTDB-Tk groups, default 24); --split small=A,medium=B,longrun=C (animals per partition; default:
#   one longrun wave of cores_cap/8 longest animals, the rest over small and medium by their running-job limits and
#   submit room); --iqtree (P2c, IQ-TREE last); --files-free N (instead of free_files.sh).
# Jobs (all --account=$PROJECT, afterok, --kill-on-invalid-dep=yes, so a failure cancels everything after it):
#   R_<partition>_t<h>  arrays of refinement tasks (run_refine_task.sh: refinement, CheckM2, summary, plant tables,
#                       bin gene calls), longest animals first, work folder $TMPDIR (estimate <= REDO_TMPDIR_MAX_GB,
#                       default 25: write test, job 3939277) or scratch (larger; waits while fewer than
#                       REDO_MIN_FREE_FILES files are free)
#   TR                  read-level tables (read_tables.sh ALL), no bin input: starts at once
#   G01..Gnn            GTDB-Tk groups (run_redo_group.sh: check A, then run_gtdbtk.sh ALL_gNN --set), each after
#                       its own animals' tasks
#   C                   check B (redo_check.py gtdbtk) after all groups
#   T, F                bin/contig/plant tables; function set (32 cores, eggNOG 32 threads), both after C
#   P0                  post_plant_diet_10h after T
#   P1                  the 11 bin post targets in ONE Snakemake call (run_post_targets.sh) after T, F, TR
#   P2a, P2b            10f + 10g; 10i; each first runs check D (redo_check.py join), after P1
#   P2c                 (--iqtree) post_bin_phylogeny_iqtree, after P2a and P2b, in small (2c/16G/72h, the shape
#                       submit_post.sh used for it; longrun refused it)
# Refuses (real run) or lists as WOULD REFUSE (--dry) when: a pbcsc_* job is in the queue; an animal has no finished
# sample job, or still has refined_bins.checkm2.tsv / function/runs/<s>/bins (move not applied); a GTDB-Tk set folder
# ALL*, function/sets/ALL*, tables/ALL, post/stage3m_binning or post/ALL entries other than the patch 5 read folders
# exist; the 10i reference proteins are not downloaded; a partition would go over its MaxSubmit; the free files cannot be
# read or are too few for the scratch tasks; sbatch --test-only refuses a job shape. Before every sbatch the
# partition's submitted count (squeue -r, array tasks one by one) is read again.
# Partitions: REDO_PARTITIONS="name:max_submit:max_jobs:cores_cap,..." (default
# small:200:100:0,medium:200:100:0,longrun:200:100:192: project_XXXXXXX, 12 Dec 2026). UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
REPLAY=""; GROUPS_N=24; SPLIT=""; IQTREE=false; DRY=0; PLAN=0; CANCEL=0; FILES_FREE=""
parse_common_args "$@"
i=0; while [ $i -lt ${#EXTRA[@]} ]; do x=${EXTRA[$i]}; v=${EXTRA[$((i + 1))]:-}
  case $x in
    --replay) REPLAY=${v%/}; i=$((i + 1)) ;; --groups) GROUPS_N=$v; i=$((i + 1)) ;; --split) SPLIT=$v; i=$((i + 1)) ;;
    --files-free) FILES_FREE=$v; i=$((i + 1)) ;; --iqtree) IQTREE=true ;; --dry) DRY=1 ;; --plan) PLAN=1 ;;
    --cancel) CANCEL=1 ;; *) die "unknown option $x" ;;
  esac; i=$((i + 1)); done
cd "$TOP"
if [ $CANCEL -eq 1 ]; then
  last=$(ls -d "$RESULTS"/run/redo_*/ 2>/dev/null | sort | tail -1)
  [ -n "$last" ] && [ -s "$last/chain_jobs.tsv" ] || die "no submitted chain (results/.../run/redo_*/chain_jobs.tsv)"
  ids=$(cut -f2 "$last/chain_jobs.tsv" | tr '\n' ' '); echo "scancel $ids ($last)"; scancel $ids; exit 0
fi
check_batch ALL "${APPROVALS[@]}"
[ -n "$REPLAY" ] && [ -s "$REPLAY/replay_bins.tsv" ] || die "--replay <dir with replay_bins.tsv> is required"
[[ $GROUPS_N =~ ^[1-9][0-9]*$ ]] || die "--groups must be a positive number"
[ $PLAN -eq 0 ] || [ $DRY -eq 1 ] || die "--plan goes with --dry"
PY=python3; [ -x "$ENV_ROOT/snakemake/bin/python" ] && PY=$ENV_ROOT/snakemake/bin/python
BACKUP=${OVERLAP_BACKUP:-/scratch/$PROJECT/public_bats_csc/backup_overlap_20261212}
MIN_FREE=${REDO_MIN_FREE_FILES:-40000}
PARTS=${REDO_PARTITIONS:-small:200:100:0,medium:200:100:0,longrun:200:100:192}
problems=()
have_slurm() { command -v squeue > /dev/null && command -v sbatch > /dev/null; }
submitted_in() { squeue -h -r -u "${USER:-$(id -un)}" -p "$1" -o '%i' 2>/dev/null | grep -c . || true; }

# ---- preflight ----
if have_slurm; then
  q=$(squeue -h -u "${USER:-$(id -un)}" -o '%j' 2>/dev/null | grep -c '^pbcsc_' || true)
  [ "$q" -eq 0 ] || problems+=("$q pbcsc_* job(s) in the queue")
else
  [ $DRY -eq 1 ] || die "no squeue/sbatch here"; echo "NOTE: no squeue/sbatch here: queue counts taken as 0"
fi
mapfile -t SAMPLES < <(batch_samples ALL)
for s in "${SAMPLES[@]}"; do
  D=$RESULTS/samples/$s
  [ -s "$D/summary.tsv" ] && [ -d "$D/bins/metabat2" ] || problems+=("$s: no finished sample job (summary.tsv, bins/metabat2)")
  [ -e "$D/bins/refined_bins.checkm2.tsv" ] && problems+=("$s: refined_bins.checkm2.tsv still in place (move_overlap_outputs.sh --apply)")
  [ -e "$RESULTS/function/runs/$s/bins" ] && problems+=("$s: function/runs/$s/bins still in place")
done
for e in "$RESULTS"/gtdbtk_set/ALL* "$RESULTS"/function/sets/ALL* "$RESULTS/tables/ALL" "$RESULTS/post/stage3m_binning"; do
  [ -e "$e" ] && problems+=("$e exists (move it aside)"); done
for e in "$RESULTS"/post/ALL/* "$RESULTS"/post/ALL/.[!.]*; do
  [ -e "$e" ] || continue
  case $(basename "$e") in read_supported_taxonomy|stage3d_reads_profile) ;; *) problems+=("$e exists (move it aside)") ;; esac
done
[ -s resources/plant_marker_gene_trees/references/provenance.tsv ] \
  || problems+=("10i reference proteins missing (bash scripts/csc/fetch_plant_tree_references.sh --i-approve): P2b would stop")
if [ -z "$FILES_FREE" ]; then FILES_FREE=$(bash scripts/csc/free_files.sh 2> /dev/null || true); fi
[[ $FILES_FREE =~ ^[0-9]+$ ]] || FILES_FREE=""

# ---- plan ----
if [ $DRY -eq 1 ]; then PD=$(mktemp -d "${TMPDIR:-/tmp}/redo_dry.XXXXXX")
else PD=$TOP/$RESULTS/run/redo_$(date -u +%Y%m%dT%H%M%SZ); mkdir -p "$PD"; fi
PJSON=""; IFS=, read -r -a PL <<< "$PARTS"
for p in "${PL[@]}"; do IFS=: read -r n ms mj cc <<< "$p"; qn=0; have_slurm && qn=$(submitted_in "$n")
  PJSON+="${PJSON:+,}\"$n\": {\"max_submit\": $ms, \"max_jobs\": $mj, \"cores_cap\": $cc, \"queued\": $qn}"; done
printf '%s\n' "${SAMPLES[@]}" > "$PD/sample_list.txt"
cat > "$PD/settings.json" <<J
{"top": "$TOP", "results": "$RESULTS", "backup": "$BACKUP", "replay_bins": "$REPLAY/replay_bins.tsv",
 "samples": $("$PY" -I -c 'import json,sys; print(json.dumps(open(sys.argv[1]).read().split()))' "$PD/sample_list.txt"),
 "groups": $GROUPS_N, "partitions": {$PJSON}, "split": "$SPLIT",
 "tmpdir_max_gb": ${REDO_TMPDIR_MAX_GB:-25}, "work_factor": ${REDO_WORK_FACTOR:-10}, "min_free_files": $MIN_FREE,
 "guesses": {"tables_h": ${REDO_GUESS_TABLES_H:-1}, "function_h": ${REDO_GUESS_FUNCTION_H:-0.75},
             "p1_h": ${REDO_GUESS_P1_H:-5}, "p2a_h": ${REDO_GUESS_P2A_H:-2}, "p2b_h": ${REDO_GUESS_P2B_H:-2}},
 "iqtree": $IQTREE, "gtdbtk": {"fixed_min": 13, "min_per_bin": 0.53}, "env_root": "$ENV_ROOT",
 "free_files": ${FILES_FREE:-null}}
J
"$PY" -I scripts/csc/redo_plan.py "$PD/settings.json" "$PD"
read -r OVER SCRATCH BU <<< "$("$PY" -I -c 'import json,sys; d=json.load(open(sys.argv[1])); print(",".join(d["over"]) or "-", d["scratch_animals"], d["expected_bu"])' "$PD/summary.json")"
[ "$OVER" = - ] || problems+=("over MaxSubmit in: $OVER (use --split, or wait for queued jobs)")
if [ "$SCRATCH" -gt 0 ]; then
  if [ -z "$FILES_FREE" ]; then problems+=("$SCRATCH scratch task(s) but the free file count cannot be read (free_files.sh; set REDO_FREE_FILES_CMD or --files-free)")
  elif [ "$FILES_FREE" -lt $((MIN_FREE + 20000)) ]; then problems+=("only $FILES_FREE files free (< $MIN_FREE + 20000 margin)"); fi
fi
if have_slurm; then  # one test of each job shape per partition (sbatch --test-only submits nothing)
  while IFS=$'\t' read -r key name part cores mem hours array ntasks deps bu wrap; do
    [ "$key" = key ] && continue; sig="$part:$cores:$mem:$hours"; [[ " ${seen:-} " == *" $sig "* ]] && continue; seen="${seen:-} $sig"
    msg=$(sbatch --test-only --account="$PROJECT" --partition="$part" --nodes 1 --ntasks 1 --cpus-per-task "$cores" \
      --mem "${mem}G" --time "$hours:00:00" --wrap true 2>&1) \
      || problems+=("sbatch --test-only refuses $part ${cores}c/${mem}G/${hours}h ($key): $(tr '\n' ' ' <<< "$msg")")
  done < "$PD/jobs.tsv"
fi
if [ $PLAN -eq 1 ]; then
  s=$(awk -F'\t' 'NR > 1 {print $8 "\t" $1}' "$PD/samples.tsv" | sort -k1,1nr | head -1 | cut -f2)
  echo; echo "== refinement plan of $s (REFINE_DRY=1 run_refine.sh, snakemake -n)"
  REFINE_DRY=1 bash scripts/csc/run_refine.sh "$s" "$PD/plan_work" > "$PD/refine_plan.txt" 2>&1 || problems+=("refinement dry run of $s failed ($PD/refine_plan.txt)")
  # the rules are read from the "Job stats:" tables only (one per Snakemake call: "job count", dashes, one row per
  # rule, "total"); the job blocks above them also have two-field lines such as "jobid: 3" and "threads: 8"
  rules=$(awk '/^Job stats:/ {f = 1; next} f && $1 == "total" {f = 0} f && NF == 2 && $2 ~ /^[0-9]+$/ {print $1}' \
    "$PD/refine_plan.txt" | sort -u | tr '\n' ' ')
  [ -n "$rules" ] || problems+=("no Job stats table in the refinement dry run ($PD/refine_plan.txt)")
  echo "rules: $rules"
  for r in $rules; do case $r in public_bats_binning_refinement|public_bats_binning_checkm2|public_bats_summary_base|csc_public_bats_summary|public_bat_plant_tables|csc_function_bin_genes) ;;
    *) problems+=("refinement plan holds $r") ;; esac; done
fi
echo
if [ ${#problems[@]} -gt 0 ]; then
  printf '%s\n' "${problems[@]/#/$([ $DRY -eq 1 ] && echo 'WOULD REFUSE: ' || echo 'REFUSED: ')}"
  [ $DRY -eq 1 ] || { rm -rf "$PD"; die "nothing submitted"; }
fi
if [ $DRY -eq 1 ]; then
  echo "dry run: nothing submitted; plan files in $PD (jobs.tsv has every wrap command)"; exit 0
fi

# ---- submit ----
budget_guard "$BU" "redo chain"
mkdir -p "$TOP/logs/public_bats_csc/slurm"
declare -A ID MAXS
for p in "${PL[@]}"; do IFS=: read -r n ms _ <<< "$p"; MAXS[$n]=$ms; done
: > "$PD/chain_jobs.tsv"
while IFS=$'\t' read -r key name part cores mem hours array ntasks deps bu wrap; do
  [ "$key" = key ] && continue
  now=$(submitted_in "$part")
  [ $((now + ntasks)) -le "${MAXS[$part]}" ] \
    || die "$key: $part has $now submitted + $ntasks > ${MAXS[$part]}; stopped (jobs so far: $PD/chain_jobs.tsv; cancel: submit_redo.sh --cancel)"
  dep=()
  if [ "$deps" != - ]; then
    d=""; IFS=, read -r -a DL <<< "$deps"
    for x in "${DL[@]}"; do
      if [[ $x == *"["* ]]; then k=${x%%[*}; t=${x#*[}; t=${t%]}; d+=":${ID[$k]}_$t"; else d+=":${ID[$x]}"; fi
    done
    dep=(--dependency="afterok$d")
  fi
  arr=(); out="$TOP/logs/public_bats_csc/slurm/%x_%j.out"
  [ "$array" != - ] && { arr=(--array "$array"); out="$TOP/logs/public_bats_csc/slurm/%x_%A_%a.out"; }
  cmd=(sbatch --parsable --job-name "$name" --account="$PROJECT" --partition="$part" --nodes 1 --ntasks 1
       --cpus-per-task "$cores" --mem "${mem}G" --time "$hours:00:00" "${arr[@]}" "${dep[@]}" --kill-on-invalid-dep=yes
       --output "$out" --wrap "$wrap")
  id=$("${cmd[@]}"); id=${id%%;*}; ID[$key]=$id
  printf '%s\t%s\n' "$key" "$id" >> "$PD/chain_jobs.tsv"
  record redo "$key" "$part" "$id" "$hours" "$mem" 0; record_sbatch "$id" redo "$key" "${cmd[@]}"
  echo "submitted $key ($name, $part$([ "$array" = - ] || echo ", array $array")): job $id"
done < "$PD/jobs.tsv"
echo "chain submitted: $(wc -l < "$PD/chain_jobs.tsv") sbatch calls; plan and job ids in $PD"
