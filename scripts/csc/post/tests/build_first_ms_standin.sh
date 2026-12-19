#!/usr/bin/env bash
# Build a stand-in CSC results tree from the first manuscript's 62 runs (60 animals + 2 blanks), so the set-level
# rules can be run here and compared with the first manuscript's own set-level results. Nothing is downloaded.
# Workstation only: reads the first manuscript's results in birds-bat-s3b-1117 / s3c-1117 (paths below).
set -euo pipefail
W=${W:?set W to a work folder that holds tree/ (a checkout of csc-latest)}
R=/home/resi/workspace/.resi/work/birds-bat-s3b-1117/repo
ASM=/home/resi/workspace/.resi/work/birds-bat-s3c-1117/out
S=$W/sim/repo
rm -rf $S; cp -a $W/tree $S
RR=$S/results/public_bats_csc; mkdir -p $RR
# sample sheet: sample = run accession, sample_id = the first manuscript's, diet = host group (blanks: control)
python3 - "$R/resources/samples.tsv" "$S/config/csc/samples.tsv" <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
with open(sys.argv[2], "w") as o:
    o.write("sample\tsample_id\tstudy\tbatch\tspecies\tdiet\n")
    for r in rows:
        ctrl = r["group"] == "control"
        o.write(f"{r['run_accession']}\t{r['sample_id']}\tfirst_ms\t{'control' if ctrl else r['batch']}\t{r['host']}\t{'control' if ctrl else r['batch']}\n")
PY
for run in $(awk -F'\t' 'NR>1{print $2}' $R/resources/samples.tsv); do
  mkdir -p $RR/samples/$run $RR/stage3b_reads/runs $RR/stage3c_assembly/runs $RR/stage3f_virulence/runs $RR/stage2_cells
  printf 'x\n1\n' > $RR/samples/$run/summary.tsv
  [ -d $R/results/stage3m_binning/runs/$run ] && ln -s $R/results/stage3m_binning/runs/$run $RR/samples/$run/bins
  ln -s $R/results/stage3b_reads/runs/$run $RR/stage3b_reads/runs/$run
  ln -s $ASM/$run $RR/stage3c_assembly/runs/$run
  ln -s $R/results/stage3f_virulence/runs/$run $RR/stage3f_virulence/runs/$run
  for d in /home/resi/workspace/.resi/work/birds-bat-s3{b-1117,c-1117,d-1118}/stage2_runs; do
    [ -s $d/$run/cells.tsv ] && { ln -sfn $d/$run $RR/stage2_cells/$run; break; }; done
done
ln -s $R/results/stage3f_virulence/phibase $RR/stage3f_virulence/phibase
F=$RR/function/sets/SIM; mkdir -p $F
ln -s $R/results/funcgen/runs $F/runs; ln -s $R/results/funcgen/eggnog $F/eggnog; ln -s $R/results/funcgen/kegg $F/kegg
ln -s $R/results/funcgen/gtdbtk/gtdbtk.summary.tsv $F/gtdbtk.summary.tsv
mkdir -p $RR/gtdbtk_set/SIM; ln -s $R/results/funcgen/gtdbtk/out $RR/gtdbtk_set/SIM/out
# per-set read tables, as scripts/csc/read_tables.sh builds them (reads_resistance_tables.py, same tools list)
T=$RR/tables/SIM/stage3b_reads; V=$W/sim/rtview; rm -rf $V; mkdir -p $V/out $V/stage2_runs $T
printf 'run_accession\tsample_id\tgroup\n' > $V/samples.tsv
awk -F'\t' 'NR>1{print $2"\t"$1"\t"$8}' $R/resources/samples.tsv >> $V/samples.tsv
for run in $(awk -F'\t' 'NR>1{print $2}' $R/resources/samples.tsv); do
  ln -s $RR/stage3b_reads/runs/$run $V/out/$run; ln -s $(readlink -f $RR/stage2_cells/$run) $V/stage2_runs/$run; done
( cd $S && BIRDS_BAT_DB_DIR=/home/resi/workspace/.resi/work/birds-bat-s3a-1117/db S3B_SET_LABEL=SIM S3B_SAMPLES_TSV=$V/samples.tsv S3B_RUN_PREFIX="" \
  S3B_TOOLS=resfinder,card,amrfinderplus,megares3,megares4,resfinderfg,abricate_ncbi,abricate_argannot,bacmet,args_oap \
  python3 -I workflow/scripts/reads_resistance_tables.py $V $S $T > $W/sim/read_tables.log 2>&1 )
gzip -n -f $T/grid.tsv $T/grid_card_internal.tsv
# tool shims for the rule shells (CSC_BIN): python = the first manuscript's Snakemake Python, samtools/diamond/blastp
B=$W/sim/bin; rm -rf $B; mkdir -p $B
ln -s /home/resi/workspace/.resi/work/birds-bat-local/driver/bin/python $B/python
ln -s $R/.snakemake/conda/0415d7d53daaec2152ef17ef958eb574_/bin/samtools $B/samtools
ln -s $R/.snakemake/conda/231bae94e24a9cb1e83113d6b218da0a_/bin/diamond $B/diamond
ln -s $R/.snakemake/conda/32b88e499ec06f2dcbe70f6ac4a7aa91_/bin/blastp $B/blastp
echo built $S
