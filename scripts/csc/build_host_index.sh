#!/usr/bin/env bash
# Slurm job (submitted by `setup_databases.sh host_index`): build ONE combined bowtie2 index for host read removal.
# usage (inside the job): build_host_index.sh <index id = bat nuclear accession>
# Sequence names get a group prefix that scripts/csc/host_counts.awk counts by: bat_nuc__ (bat nuclear assembly),
# bat_mt__ (a mitochondrion inside the assembly, found by "mitochondri" in its FASTA header, and the added bat
# mitochondrial genomes), human_nuc__ (GCF_009914755.1) and human_mt__ (NC_012920.1).
# Writes <DB_ROOT>/host_index/<id>/: index.*.bt2l, sequences.tsv (name, length, group), RECORD.tsv, .done.
# bowtie2-build --large-index through modtool (module purge + bio-apps + bowtie2 only). UNTESTED on CSC.
set -euo pipefail
source "$(dirname "$0")/common.sh"
source "$TOP/scripts/csc/host_genomes.sh"
ID=$1; cd "$TOP"; source scripts/csc/env_setup.sh
O=$HI_ROOT/$ID; mkdir -p "$O"; rm -f "$O/.done"
[ -e "$HG_ROOT/$ID/.done" ] && [ -e "$HG_ROOT/$HUMAN/.done" ] || die "genomes of $ID or human not downloaded (setup_databases.sh host_genomes)"
FA=$O/combined.fa
{
  zcat "$HG_ROOT/$ID"/*_genomic.fna.gz | awk '/^>/{split(substr($0,2),w," "); g=(tolower($0) ~ /mitochondri/) ? "bat_mt" : "bat_nuc"; print ">" g "__" w[1]; next} {print}'
  for m in $(hg_mitos "$ID"); do awk '/^>/{split(substr($0,2),w," "); print ">bat_mt__" w[1]; next} {print}' "$HG_ROOT/mito/$m.fasta"; done
  zcat "$HG_ROOT/$HUMAN"/*_genomic.fna.gz | awk '/^>/{split(substr($0,2),w," "); print ">human_nuc__" w[1]; next} {print}'
  awk '/^>/{split(substr($0,2),w," "); print ">human_mt__" w[1]; next} {print}' "$HG_ROOT/mito/$HUMAN_MT.fasta"
} > "$FA"
awk '/^>/{if(n) print n"\t"l"\t"g; n=substr($0,2); g=substr(n,1,index(n,"__")-1); l=0; next} {l+=length($0)} END{print n"\t"l"\t"g}' "$FA" \
  | sort > "$O/sequences.tsv"
awk -F'\t' '{b[$3]+=$2; n[$3]++} END{for(g in b) print "group", g, n[g], "sequences", b[g], "bp"}' "$O/sequences.tsv"
[ "$(awk -F'\t' '$3=="bat_mt"' "$O/sequences.tsv" | wc -l)" -ge 1 ] || die "$ID: no bat mitochondrial sequence"
[ "$(awk -F'\t' '$3=="human_mt"' "$O/sequences.tsv" | wc -l)" -eq 1 ] || die "$ID: not exactly one human mitochondrion"
SEED=$(awk '/^seeds:/{f=1} f && /global:/{print $2; exit}' config/config.yaml)
echo -e "file\tsha256" > "$O/RECORD.tsv"
for f in "$HG_ROOT/$ID"/*_genomic.fna.gz "$HG_ROOT/$HUMAN"/*_genomic.fna.gz \
         $(for m in $(hg_mitos "$ID") "$HUMAN_MT"; do echo "$HG_ROOT/mito/$m.fasta"; done); do
  echo -e "$(basename "$f")\t$(sha256sum "$f" | cut -d' ' -f1)" >> "$O/RECORD.tsv"
done
t0=$(date +%s)
bowtie2-build --large-index --threads "${SLURM_CPUS_PER_TASK:-16}" --seed "$SEED" "$FA" "$O/index" > "$O/build.log" 2>&1
echo -e "build_seconds\t$(( $(date +%s) - t0 ))\nindex_bytes\t$(du -cb "$O"/index.*.bt2l | tail -1 | cut -f1)" >> "$O/RECORD.tsv"
rm -f "$FA"; touch "$O/.done"
echo "index $ID ready: $O"
