#!/usr/bin/env bash
# Shared helpers for scripts/csc/*.sh: settings, batch approval and the sample sheet.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TOP=$(cd "$HERE/../.." && pwd)
# shellcheck source=/dev/null
source "$TOP/config/csc/route.env"
SHEET=$TOP/config/csc/samples.tsv
ALL_BATCHES="old23 A B C N F G H J"

die() { echo "ERROR: $*" >&2; exit 1; }

# check_batch <batch> <approvals...>: the batch must exist and be approved. old23 and A are approved in route.env;
# B, C, N (the first manuscript's Nathusius' bats), F, G, H and J also need `--i-approve <batch>` on the command line. ALL (every sample of the sheet, one job set) needs
# `--i-approve ALL` AND config/csc/tests_passed.txt, which Anbu creates after RAE_8 and KM1902 have passed.
check_batch() {
  local b=$1; shift
  if [ "$b" = ALL ]; then
    local a ok=0; for a in "$@"; do [ "$a" = ALL ] && ok=1; done
    [ $ok -eq 1 ] || die "ALL is not approved: pass --i-approve ALL (and create $TESTS_PASSED_FILE after the two tests)"
    [ -f "$TOP/$TESTS_PASSED_FILE" ] || die "ALL refused: $TESTS_PASSED_FILE does not exist (Anbu creates it after RAE_8 and KM1902 passed)"
    return 0
  fi
  [[ " $ALL_BATCHES " == *" $b "* ]] || die "unknown batch '$b' (one of: $ALL_BATCHES)"
  if [[ " $APPROVED_BATCHES " == *" $b "* ]]; then return 0; fi
  local a; for a in "$@"; do [ "$a" = "$b" ] && return 0; done
  die "batch $b is not approved: add it to APPROVED_BATCHES in config/csc/route.env or pass --i-approve $b"
}

# sheet_col <name>: the column number of a sample-sheet header field.
sheet_col() { awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n){print i; exit}}' "$SHEET"; }

# batch_samples <batch> [all]: sample names of one batch (ALL = every sample), in sheet order; without `all`, samples
# with left_out = yes (config/csc/left_out_runs.tsv) are not listed.
batch_samples() {
  local cb cl; cb=$(sheet_col batch); cl=$(sheet_col left_out)
  awk -F'\t' -v c="$cb" -v l="${cl:-0}" -v b="$1" -v a="${2:-}" 'NR>1 && ($c==b || b=="ALL") && (a=="all" || l==0 || $l!="yes") {print $1}' "$SHEET"
}

# sample_field <sample> <column>
sample_field() {
  local c; c=$(sheet_col "$2")
  awk -F'\t' -v c="$c" -v s="$1" 'NR>1 && $1==s {print $c}' "$SHEET"
}

# parse_common_args: --i-approve <batch> (repeatable) and --sample <name> (repeatable) after the batch name, and for the
# submit scripts that set PLACE_OK=1 --partition <name> and --work-dir <folder> (job_place_info below; elsewhere they stay
# in EXTRA, so those scripts refuse them as unknown options).
APPROVALS=(); ONLY=(); EXTRA=(); JOB_PARTITION=$PARTITION; JOB_WORK_DIR=""; PLACE_ARGS=()
parse_common_args() {
  while [ $# -gt 0 ]; do
    case $1 in
      --i-approve) APPROVALS+=("$2"); shift 2 ;;
      --sample) ONLY+=("$2"); shift 2 ;;
      --partition|--work-dir) [ "${PLACE_OK:-0}" = 1 ] || { EXTRA+=("$1"); shift; continue; }
        [ -n "${2:-}" ] || die "$1 needs a value"
        if [ "$1" = --partition ]; then JOB_PARTITION=$2; else JOB_WORK_DIR=${2%/}; fi; PLACE_ARGS+=("$1" "$2"); shift 2 ;;
      *) EXTRA+=("$1"); shift ;;
    esac
  done
}

# selected_samples <batch>: the batch's samples, or only those given with --sample (each must be in the batch).
selected_samples() {
  local all; all=$(batch_samples "$1")
  [ -n "$all" ] || die "no samples for batch $1 in $SHEET"
  if [ ${#ONLY[@]} -eq 0 ]; then echo "$all"; return; fi
  local s; for s in "${ONLY[@]}"; do
    batch_samples "$1" all | grep -qx "$s" || die "sample $s is not in batch $1"
    grep -qx "$s" <<< "$all" || echo "NOTE: $s is left out ($(sample_field "$s" left_out_reason)); used because it is named with --sample" >&2
    echo "$s"
  done
}

# ---- The whole set (ALL), cost, budget guard, throttle and the submission record (Anbu, 2026-12-03) ----
SUBMITTED=$TOP/logs/public_bats_csc/slurm/submitted.tsv     # one line per sbatch: time kind name mode jobid hours mem disk
OVERRIDES=$TOP/logs/public_bats_csc/slurm/overrides.tsv     # resubmit_failed.sh: sample hours mem_gb disk_gb

# sort_by_size: sample names on stdin -> smallest first (gbp of the sheet); samples with deep_last = yes (sheet column,
# if present) after all others, smallest of them first
sort_by_size() {
  local cg cd; cg=$(sheet_col gbp); cd=$(sheet_col deep_last)
  awk -F'\t' -v c="$cg" -v d="${cd:-0}" 'NR==FNR { if (FNR > 1) { g[$1] = $c; l[$1] = (d > 0 && $d == "yes") ? 1 : 0 }; next }
    { print l[$1] "\t" g[$1] "\t" $1 }' "$SHEET" - | sort -t$'\t' -k1,1n -k2,2g -k3,3 | cut -f3
}

# rate_bu <cores> <mem GiB> <bb disk GiB>: CPU BU per hour on Roihu small
rate_bu() { awk -v c="$1" -v m="$2" -v d="$3" 'BEGIN { a = 0.75 * c; b = 0.375 * m; printf "%.3f", (a > b ? a : b) + 0.02 * d }'; }

# sample_request <sample>: "hours mem_gb disk_gb" (sheet values, or overrides.tsv after a limit failure)
sample_request() {
  local h m d o
  h=$(sample_field "$1" job_hours); d=$(sample_field "$1" local_disk_gb); m=${SAMPLE_MEM%G}
  if [ -s "$OVERRIDES" ]; then
    o=$(awk -F'\t' -v s="$1" '$1==s {v=$2"\t"$3"\t"$4} END{print v}' "$OVERRIDES")
    [ -n "$o" ] && IFS=$'\t' read -r h m d <<< "$o"
  fi
  # never below SAMPLE_MEM (128 GiB for Kraken2 PlusPF), even if an older override asked for less
  [ "$m" -lt "${SAMPLE_MEM%G}" ] && m=${SAMPLE_MEM%G}
  echo "$h $m $d"
}

# sample_expected_bu <sample>: expected hours x rate. Expected hours = 1.5 x (workstation hours + 0.1 h/Gbp host removal),
# workstation hours = measured for the 23 of the first run, else the fit over those 23 runs (0.73 + 0.622 h per Gbp).
# Plus K2_LOAD_HOURS (route.env) inside the 1.5 x: reading Kraken2's hash.k2d (PlusPF, 103.4 GiB) once per job.
# (job_hours, the time LIMIT, uses the higher envelope 0.5 + 1.05 h/Gbp instead.)
sample_expected_bu() {
  local ws g src req; g=$(sample_field "$1" gbp); src=$(sample_field "$1" ws_hours_source); req=($(sample_request "$1"))
  if [[ $src == measured* ]]; then ws=$(sample_field "$1" ws_hours); else ws=$(awk -v g="$g" 'BEGIN{print 0.73 + 0.622 * g}'); fi
  awk -v w="$ws" -v g="$g" -v k="${K2_LOAD_HOURS:-0}" -v r="$(rate_bu "$SAMPLE_CORES" "${req[1]}" "${req[2]}")" 'BEGIN { printf "%.1f", 1.5 * (w + 0.1 * g + k) * r }'
}

# remaining_cpu_bu: the project's remaining CPU BU from csc-projects (scripts/csc/budget.py); stops if unreadable
remaining_cpu_bu() {
  local py; py=$(command -v python3); [ -x "$ENV_ROOT/snakemake/bin/python" ] && py=$ENV_ROOT/snakemake/bin/python
  "$py" -I "$TOP/scripts/csc/budget.py" remaining --project "$PROJECT" --command "$CSC_PROJECTS_CMD" \
    || die "could not read the remaining CPU BU of $PROJECT from '$CSC_PROJECTS_CMD' (see above); nothing submitted"
}

# budget_guard <expected BU> <what>: stop unless remaining >= BUDGET_FACTOR x expected; prints the numbers used
budget_guard() {
  local exp=$1 what=$2 rem need
  rem=$(remaining_cpu_bu) || exit 1
  need=$(awk -v e="$exp" -v f="$BUDGET_FACTOR" 'BEGIN { printf "%.0f", e * f }')
  echo "budget: $what expected ${exp} CPU BU; x $BUDGET_FACTOR = $need needed; $PROJECT has $rem CPU BU left"
  awk -v r="$rem" -v n="$need" 'BEGIN { exit !(r >= n) }' \
    || die "not enough CPU BU: $rem left < $need needed for $what; nothing submitted"
}

# active_sample_jobs: names (pbcsc_s_<sample>[_nohost]) of this user's sample jobs pending or running
active_sample_jobs() { squeue -h -u "$USER" -o '%j' 2>/dev/null | grep '^pbcsc_s_' || true; }

# active_sample_ids: job ids of the same jobs, in queue order
active_sample_ids() { squeue -h -u "$USER" -o '%i %j' 2>/dev/null | awk '$2 ~ /^pbcsc_s_/ {print $1}' || true; }

# queued_job_id <job name>: id of a pending or running job with that name (empty if none)
queued_job_id() { squeue -h -u "$USER" -n "$1" -o '%i' 2>/dev/null | head -1; }

# gtdbtk_queued_ids <batch> [tag]: ids (colon-joined) of the batch's GTDB-Tk jobs still in the queue: the set job
# (pbcsc_gtdbtk_set_<batch>), the deep_last set job (pbcsc_gtdbtk_set_<batch>_deep_last) and the per-batch job
gtdbtk_queued_ids() {
  local n id ids=()
  for n in "pbcsc_gtdbtk_set_$1${2:-}" "pbcsc_gtdbtk_set_${1}_deep_last${2:-}" "pbcsc_gtdbtk_$1${2:-}"; do
    id=$(queued_job_id "$n"); [ -n "$id" ] && ids+=("$id")
  done
  (IFS=:; echo "${ids[*]}")
}

# ---- Partition and work folder of the submitted jobs (Anbu 2026-12-07: the small queue did not reach our jobs, so
# sample jobs ran by hand in longrun: same nodes, billed per core, at most 192 cores per user, one node per job, a
# shared scratch work folder instead of node disk) ----
#   --partition <name>  sbatch --partition (default PARTITION of route.env, small). Not small: no --bb local disk, so
#                       sample jobs need --work-dir or --no-local-disk. The budget guard still uses the small rate
#                       (max of cores and memory), which overestimates a job billed per core.
#   --work-dir <folder> sample jobs: <folder>/<sample><tag> is the work folder (as --no-local-disk with WORK_ROOT);
#                       screens, GTDB-Tk and function jobs: TMPDIR = <folder>/<job name>_<job id>, removed at the end.
# Every sbatch line goes to SBATCH_LINES (time, job id, kind, name, partition, work folder, the full command).
SBATCH_LINES=$TOP/logs/public_bats_csc/slurm/sbatch_lines.tsv
job_place_info() {
  [ "$JOB_PARTITION" = small ] || echo "partition $JOB_PARTITION${JOB_WORK_DIR:+, work folder $JOB_WORK_DIR}; budget check at the small rate (may overestimate)"
  [ -z "$JOB_WORK_DIR" ] || case $JOB_WORK_DIR in /*) ;; *) die "--work-dir must be an absolute path (got $JOB_WORK_DIR)" ;; esac
}
# job_tmp_wrap <job name> <command>: the --wrap text; with --work-dir, TMPDIR in its own folder under it, removed after
job_tmp_wrap() {
  if [ -z "$JOB_WORK_DIR" ]; then echo "$2"; return; fi
  local d="$JOB_WORK_DIR/$1_\${SLURM_JOB_ID}"
  echo "mkdir -p $d && export TMPDIR=$d && $2; rc=\$?; rm -rf $d; exit \$rc"
}
# record_sbatch <jobid> <kind> <name> <sbatch command...>
record_sbatch() {
  local id=$1 kind=$2 name=$3; shift 3
  mkdir -p "$(dirname "$SBATCH_LINES")"
  [ -s "$SBATCH_LINES" ] || echo -e "time\tjobid\tkind\tname\tpartition\twork_dir\tcommand" > "$SBATCH_LINES"
  echo -e "$(date -u +%FT%TZ)\t$id\t$kind\t$name\t$JOB_PARTITION\t${JOB_WORK_DIR:--}\t$(printf '%q ' "$@" | sed 's/ $//')" >> "$SBATCH_LINES"
}

# record <kind> <name> <mode> <jobid> <hours> <mem> <disk>
record() {
  mkdir -p "$(dirname "$SUBMITTED")"
  [ -s "$SUBMITTED" ] || echo -e "time\tkind\tname\tmode\tjobid\thours\tmem_gb\tdisk_gb" > "$SUBMITTED"
  echo -e "$(date -u +%FT%TZ)\t$1\t$2\t$3\t$4\t$5\t$6\t$7" >> "$SUBMITTED"
}
