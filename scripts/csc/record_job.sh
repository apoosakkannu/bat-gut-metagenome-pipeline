#!/usr/bin/env bash
# Record a job that was submitted by hand (not by a submit_*.sh script) in logs/public_bats_csc/slurm/submitted.tsv and
# sbatch_lines.tsv, so resubmit_failed.sh and the cost checks see it (Anbu 2026-12-07: sample jobs started by hand in
# longrun since 7 Dec are not in submitted.tsv). Partition, time limit, memory and, where Slurm keeps it, the sbatch
# line come from sacct. Run on a login node; writes two lines, starts nothing.
#   bash scripts/csc/record_job.sh <sample|screens|gtdbtk|function|function_set> <name> <job id> [--mode M] [--work-dir DIR]
#   bash scripts/csc/record_job.sh sample RAE_8 3741234 --work-dir /scratch/project_XXXXXXX/public_bats_csc/work
# --mode: the submitted.tsv mode column (default samples; samples_nohost / samples_masked as the submit scripts write it).
set -euo pipefail
source "$(dirname "$0")/common.sh"
[ $# -ge 3 ] || die "usage: record_job.sh <sample|screens|gtdbtk|function|function_set> <name> <job id> [--mode M] [--work-dir DIR]"
KIND=$1 NAME=$2 ID=$3; shift 3; MODE=samples
while [ $# -gt 0 ]; do case $1 in --mode) MODE=$2; shift 2 ;; --work-dir) JOB_WORK_DIR=${2%/}; shift 2 ;; *) die "unknown option $1" ;; esac; done
case $KIND in sample|screens*|gtdbtk|function|function_set) ;; *) die "unknown kind $KIND" ;; esac
[[ $ID =~ ^[0-9]+$ ]] || die "job id must be a number (got $ID)"
if [ -s "$SUBMITTED" ] && awk -F'\t' -v i="$ID" '$5==i {f=1} END{exit !f}' "$SUBMITTED"; then die "job $ID is in $SUBMITTED already"; fi
line=$(sacct -j "$ID" -X -n -P -o JobName,Partition,Timelimit,ReqMem 2>/dev/null | head -1 || true)
[ -n "$line" ] || die "sacct knows no job $ID"
IFS='|' read -r jname JOB_PARTITION tl rm <<< "$line"
# time limit [D-]HH:MM:SS -> whole hours (rounded up); memory 128G / 131072M -> GB
hours=$(awk -v t="$tl" 'BEGIN { d = 0; if (index(t, "-")) { split(t, a, "-"); d = a[1]; t = a[2] } n = split(t, b, ":");
  h = (n == 3) ? b[1] + b[2] / 60 + b[3] / 3600 : b[1] / 60 + b[2] / 3600; h += 24 * d; print (h == int(h)) ? h : int(h) + 1 }')
mem=$(awk -v m="$rm" 'BEGIN { u = substr(m, length(m)); v = m + 0; if (u == "M") v = v / 1024; if (u == "T") v = v * 1024; printf "%d", v + 0.5 }')
sub=$(sacct -j "$ID" -X -n -P -o SubmitLine 2>/dev/null | head -1 || true)
[ -n "$sub" ] || sub="(submitted by hand; this Slurm keeps no SubmitLine)"
case $KIND in sample) want=pbcsc_s_$NAME ;; *) want="" ;; esac
[ -z "$want" ] || [ "$jname" = "$want" ] || echo "NOTE: job name $jname, the submit scripts would use $want (resubmit_failed.sh and the queue checks look for that name)"
record "$KIND" "$NAME" "$MODE" "$ID" "$hours" "$mem" 0
mkdir -p "$(dirname "$SBATCH_LINES")"
[ -s "$SBATCH_LINES" ] || echo -e "time\tjobid\tkind\tname\tpartition\twork_dir\tcommand" > "$SBATCH_LINES"
echo -e "$(date -u +%FT%TZ)\t$ID\t$KIND\t$NAME\t$JOB_PARTITION\t${JOB_WORK_DIR:--}\t$sub" >> "$SBATCH_LINES"
echo "recorded $KIND $NAME: job $ID ($JOB_PARTITION, $hours h, $mem GB, job name $jname)"
