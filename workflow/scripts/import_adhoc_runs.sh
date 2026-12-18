#!/bin/bash
# One-off migration of per-run outputs made by the ad-hoc Stage 3b/3c drivers (before these stages were Snakemake
# rules) into the rule paths, so the rules only build what is missing (the tables) instead of recomputing hours of
# KMA/ARGs-OAP/MEGAHIT/geNomad. 3b/3f files are hard links (no extra disk); 3c files are copies, because Stage 3m,
# 3g and the contig-level rules read the ad-hoc 3c folder directly and a shared inode would pass the new mtime on to
# them (2026-11-22: a hard-linked import re-dated the ad-hoc Kraken2 tables and scheduled Stage 3m tables again).
# Every imported file gets the same new mtime, newer
# than the run's Stage 3d inputs.tsv (the md5 record of the host-free reads the rules depend on); without that,
# Snakemake's mtime check would schedule a rerun. 3c: the MEGAHIT contigs and the BAM/BAI are symlinks instead (their
# own mtime is the new one), because Stage 3m binning reads those ad-hoc files directly and must not see them change. 3b: every tool step of the rules must carry its .done (the mallard drivers wrote no .sample_done; it is written
# here); 3c: the run's status must say done.
#
# The rules reproduce these outputs: tested on SRR31860990 (Blank2) and SRR31861047 (bat) - identical files except
# logs and timings (MEGAHIT given the original thread count; see the stage 3b/3c commit message).
#
# 3f: every step of the virulence screen must carry its .done; .sample_done is written here.
#
# usage: import_adhoc_runs.sh <3b|3c|3f> <ad-hoc out dir> <run> [<run> ...]   (from the repository root)
set -euo pipefail
stage=$1 src=$2; shift 2
case $stage in
  3b) dst=results/stage3b_reads/runs marker=.sample_done ;;
  3c) dst=results/stage3c_assembly/runs marker=status ;;
  3f) dst=results/stage3f_virulence/runs marker=.sample_done ;;
  *) echo "stage must be 3b, 3c or 3f" >&2; exit 1 ;;
esac
mkdir -p $dst
now=$(date +%s)  # one timestamp for every imported file, so no step looks newer than the next
for r in "$@"; do
  s=$(readlink -f $src/$r)
  if [ $stage = 3b ]; then
    for t in kma_resfinder kma_card kma_amrfinderplus kma_megares3 kma_megares4 kma_resfinderfg kma_abricate_ncbi \
             kma_abricate_argannot bacmet_diamond args_oap args_oap_positions; do
      [ -e $s/$t/.done ] || { echo "$r: $t not done in $s, not imported" >&2; exit 1; }
    done
  elif [ $stage = 3f ]; then
    for t in kma_vfdb kma_victors kma_ecoli_vf blastn_vfdb blastn_victors blastn_ecoli_vf phibase_reads phibase_genes; do
      [ -e $s/$t/.done ] || { echo "$r: $t not done in $s, not imported" >&2; exit 1; }
    done
  else
    [ "$(cat $s/status 2>/dev/null)" = done ] || { echo "$r: status not done in $s, not imported" >&2; exit 1; }
  fi
  if [ -e $dst/$r ]; then echo "$r: already in $dst, skipped"; continue; fi
  if [ $stage = 3c ]; then cp -r --preserve=mode $s $dst/$r; else cp -al $s $dst/$r; fi
  { [ $stage = 3b ] || [ $stage = 3f ]; } && touch $dst/$r/.sample_done
  find $dst/$r -exec touch -h -d "@$now" {} +
  if [ $stage = 3c ]; then  # back to the original mtimes (the step's timing.tsv end time), then link
    for f in megahit/asm/$r.contigs.fa map/$r.bam map/$r.bam.bai; do
      # the BAMs were deleted from the ad-hoc folder to free disk (2026-11-20): the link is made all the same
      step=${f%%/*}; [ -e $s/$f ] && touch -d "$(tail -1 $s/$step/timing.tsv | cut -f6)" $s/$f
      rm -f $dst/$r/$f; ln -s $s/$f $dst/$r/$f; touch -h -d "@$now" $dst/$r/$f
    done
  fi
  echo "$r: imported from $s"
done
