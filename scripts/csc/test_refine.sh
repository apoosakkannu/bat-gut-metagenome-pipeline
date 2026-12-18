#!/usr/bin/env bash
# Sandbox test of the refinement rerun (fix 8427e92; docs/csc/refine_rerun.md) with stub tools and tiny synthetic
# samples: no real data, no Slurm job; a few minutes on a login node or in the `test` partition.
#   1. move_overlap_outputs.sh --dry / --apply: the overlap outputs move to the backup, patch 5 read folders stay
#   2. run_refine.sh with REFINE_DRY=1: the plan holds only the allowed rules, although conda_envs/samtools.path is newer
#      than every sample file (the mtime trap that pulls mapping and binning back into a normal plan)
#   3. run_refine.sh: refined bins remade on the job's work folder, no contig in two bins, summary.tsv rewritten, the
#      plant marker tables and the bin gene calls (function/runs/<s>/bins) remade, the MetaBAT2 header text gone;
#      nothing else ran
#   4. a metaWRAP that leaves a contig in two bins (stub STUB_OVERLAP=1): the job fails
#   5. submit_refine.sh --dry: time limit from the first run's benchmark in the backup, --bb local disk
# The stub metaWRAP keeps the best copy of each contig keyed by the WHOLE header line, as metaWRAP 1.3.0's
# dereplicate_contigs_in_bins.py does, so case 3 also checks that the headers reach it cut to the contig name.
# usage: bash scripts/csc/test_refine.sh [<sandbox dir>]
#   SNAKEMAKE=<path> to use another Snakemake 8 (default: scripts/csc/bin/snakemake, the Tykky one of the jobs)
set -euo pipefail
source "$(dirname "$0")/common.sh"
SB=${1:-${TMPDIR:-/tmp}/csc_refine_test}
SNK=${SNAKEMAKE:-$TOP/scripts/csc/bin/snakemake}
rm -rf "$SB"; mkdir -p "$SB/repo" "$SB/stubs" "$SB/backup" "$SB/db/checkm1"
tar -C "$TOP" --exclude=./results --exclude=./logs --exclude=./benchmarks --exclude=./.snakemake --exclude=./.git \
  -cf - . | tar -C "$SB/repo" -xf -
cd "$SB/repo"
fail() { echo "FAIL: $*" >&2; exit 1; }
# route.env of the sandbox: databases and work folders inside it; stubs in scripts/csc/bin (first on PATH in the jobs)
sed -i -e "s|^DB_ROOT=.*|DB_ROOT=$SB/db|" -e "s|^ENV_ROOT=.*|ENV_ROOT=$SB/envs|" -e "s|^WORK_ROOT=.*|WORK_ROOT=$SB/work_root|" \
  -e "s|^REPO=.*|REPO=$SB/repo|" config/csc/route.env
# scripts/csc/bin/python runs ENV_ROOT/snakemake/bin/python outside a container: the sandbox's is this machine's python3
mkdir -p "$SB/envs/snakemake/bin" "$SB/envs/pyrodigal/bin"; ln -s "$(command -v python3)" "$SB/envs/snakemake/bin/python"
ln -s "$(command -v python3)" "$SB/envs/pyrodigal/bin/python"   # hostexec runs the bin gene calls' python there
BIN=scripts/csc/bin
rm -f $BIN/snakemake $BIN/metawrap $BIN/checkm $BIN/checkm2
ln -s "$SNK" $BIN/snakemake
cat > $BIN/metawrap <<'S'
#!/usr/bin/env bash
# stub metaWRAP bin_refinement: every bin of every set, then each contig only in the bin with the higher score,
# contigs keyed by the WHOLE header line (as metaWRAP 1.3.0); STUB_OVERLAP=1 skips that step
shift; o=""; c=""; x=""; sets=()
while [ $# -gt 0 ]; do case $1 in -o) o=$2; shift 2;; -c) c=$2; shift 2;; -x) x=$2; shift 2;; -A|-B|-C) sets+=("$2"); shift 2;; *) shift;; esac; done
d=$o/metawrap_${c}_${x}_bins; mkdir -p "$d"; printf 'bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tbinner\n' > "$d.stats"
i=0; for s in "${sets[@]}"; do for f in "$s"/*.fa; do i=$((i+1)); cp "$f" "$d/bin.$i.fa"
  printf 'bin.%s\t%s\t2\t0.5\tstub\t1000\t60000\tbins%s\n' $i $((90 - i)) "$(basename "$s")" >> "$d.stats"; done; done
[ "${STUB_OVERLAP:-0}" = 1 ] && exit 0
awk 'FNR==1{b=FILENAME} /^>/{ if (!($0 in seen)) seen[$0]=b; else drop[b"\t"$0]=1 } END{for(k in drop) print k}' $(ls "$d"/*.fa | sort -V) > "$o/drop.tsv"
for f in "$d"/*.fa; do awk -F'\t' -v f="$f" 'NR==FNR{ if ($1==f) dr[$2]=1; next } /^>/{keep=!($0 in dr)} keep' "$o/drop.tsv" "$f" > "$f.t"; mv "$f.t" "$f"
  grep -q '^>' "$f" || rm "$f"; done   # a bin left without contigs is removed, as by metaWRAP
S
printf '#!/usr/bin/env bash\necho "STUB checkm $*"\n' > $BIN/checkm
cat > $BIN/checkm2 <<'S'
#!/usr/bin/env bash
i=""; o=""; while [ $# -gt 0 ]; do case $1 in -i) i=$2; shift 2;; -o) o=$2; shift 2;; *) shift;; esac; done
mkdir -p "$o"; printf 'Name\tCompleteness\tContamination\tGenome_Size\n' > "$o/quality_report.tsv"
for f in "$i"/*.fa; do printf '%s\t80.0\t2.0\t60000\n' "$(basename "$f" .fa)" >> "$o/quality_report.tsv"; done
S
chmod +x $BIN/metawrap $BIN/checkm $BIN/checkm2
# --- one finished sample (RAE_8) as the first run left it: overlapping refined bins, MetaBAT2 2.18 headers
R=results/public_bats_csc; D=$R/samples/RAE_8; S=RAE_8
mkdir -p "$D/bins/metabat2" "$D/bins/maxbin2" "$D/bins/concoct/bins" "$D/bins/refined_bins" "$D/gtdbtk"
seq_() { awk -v n="$1" -v seed="$2" 'BEGIN{srand(seed); s=""; for(i=0;i<n;i++){s=s substr("ACGT",int(rand()*4)+1,1); if(length(s)==80){print s; s=""}} if(s!="") print s}'; }
contig() { echo ">$1${2:-}"; seq_ 30000 "${1#c}"; }   # contig <name> [header text]
{ contig c1 $'\ttotal_depth=12.5\tsample_depths=12.5'; contig c2 $'\ttotal_depth=9.1\tsample_depths=9.1'; } > "$D/bins/metabat2/bin.1.fa"
{ contig c1; contig c2; } > "$D/bins/maxbin2/bin.001.fasta"
{ contig c3; contig c4; } > "$D/bins/concoct/bins/7.fa"
cp "$D/bins/metabat2/bin.1.fa" "$D/bins/refined_bins/bin.1.fa"; cp "$D/bins/maxbin2/bin.001.fasta" "$D/bins/refined_bins/bin.2.fa"
printf 'bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tbinner\nbin.1\t80\t2\t0.5\tx\t1\t1\tbinsA\nbin.2\t85\t2\t0.5\tx\t1\t1\tbinsB\n' > "$D/bins/refined_bins.checkm1.tsv"
printf 'Name\tCompleteness\tContamination\nbin.1\t80\t2\nbin.2\t85\t2\n' > "$D/bins/refined_bins.checkm2.tsv"
printf 'method\tbins_found\tbins_50kb_20mb\tused_in_refinement\tstatus\nmetabat2\t1\t1\tyes\tok\nmaxbin2\t1\t1\tyes\tok\nconcoct\t1\t1\tyes\tok\n' > "$D/bins/binners_status.tsv"
printf 'user_genome\tclassification\nRAE_8__bin.1\td__Bacteria\n' > "$D/gtdbtk/gtdbtk.summary.tsv"
printf 'sample\trun\tsra_file\tsra_bytes\n%s\tSRR0\tSRR0.sra\t1000\n' $S > "$D/download.tsv"
echo '{"summary": {"before_filtering": {"total_reads": 2000000, "total_bases": 300000000}, "after_filtering": {"total_reads": 1900000, "total_bases": 280000000}}}' > "$D/fastp.json"
{ contig c1; contig c2; contig c3; contig c4; } > "$D/$S.contigs.fa"
printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\nc1\t30000\t0\tno\n' | gzip -n > "$D/contig_labels.tsv.gz"
echo "1000000 + 0 primary mapped (52.63% : N/A)" > "$D/flagstat.txt"
printf 'reads_in\tbases_in\treads_bat_nuc\treads_bat_mt\treads_human_nuc\treads_human_mt\treads_bat_nuc_mapq10\treads_bat_mt_mapq10\treads_human_nuc_mapq10\treads_human_mt_mapq10\treads_unknown_reference\treads_unaligned_mate\treads_hostfree\tbases_hostfree\n1900000\t280000000\t1000\t50\t20\t5\t900\t50\t10\t5\t0\t10\t1898915\t279000000\n' > "$D/host_removal_counts.tsv"
echo old > "$D/summary_base.tsv"; printf 'sample\tbins\nRAE_8\t2\n' > "$D/summary.tsv"
# plant screens of the sample (inputs of public_bat_plant_tables; the stub plant_screens.py below writes its outputs)
P=$R/plant_screens/runs/$S; mkdir -p "$P/work" "$P/genes/long" "$P/genes/short"
for f in work/genes.tsv.gz work/denom.tsv work/protein_sources.tsv hits_pathogen.tsv.gz hits_association.tsv.gz \
         genes/long/$S.faa genes/short/$S.faa; do echo x > "$P/$f"; done
echo old > "$P/markers_by_bin.tsv"; date -u > "$P/.sample_done"
cat > scripts/csc/plant_screens.py <<'S'
import os, sys
# stub of `plant_screens.py tables SETTINGS SAMPLE OUT_DIR`: rewrites every output of rule public_bat_plant_tables;
# markers_by_bin.tsv lists the sample's refined bins (read by path, as the real script does)
s, out = sys.argv[3], sys.argv[4]
rb = f"results/public_bats_csc/samples/{s}/bins/refined_bins"
open(f"{out}/markers_by_bin.tsv", "w").write("bin\n" + "".join(f"{b[:-3]}\n" for b in sorted(os.listdir(rb))))
for n in ("markers_by_sample.tsv", "tier_summary.tsv", "protein_sources.tsv", "panels.txt"):
    open(f"{out}/{n}", "w").write("stub\n")
for panel in ("plant_association", "plant_pathogen"):
    for tier in ("primary", "sens60", "sens40"):
        open(f"{out}/markers_by_contig_{panel}_{tier}.tsv.gz", "wb").write(b"")
S
for panel in plant_association plant_pathogen; do for tier in primary sens60 sens40; do echo x > "$P/markers_by_contig_${panel}_$tier.tsv.gz"; done; done
cat > workflow/scripts/funcgen_genes.py <<'S'
import os, sys
# stub of funcgen_genes.py (no pyrodigal here): one protein per refined bin, the bin table left as bintable wrote it
run, bin_dir, table, _, _, faa, genes, gff, _ = sys.argv[1:]
bins = sorted(f[:-3] for f in os.listdir(bin_dir) if f.endswith(".fa"))
open(faa, "w").write("".join(f">{run}__{b}__c_1\nM\n" for b in bins))
open(genes, "w").write("gene\tbin\n" + "".join(f"{run}__{b}__c_1\t{b}\n" for b in bins))
open(gff, "w").write("##gff-version 3\n")
S
for f in markers_by_sample.tsv tier_summary.tsv protein_sources.tsv panels.txt; do echo old > "$P/$f"; done
# patch 5 read folders and other post outputs of the set
mkdir -p $R/post/ALL/read_supported_taxonomy $R/post/ALL/stage3d_reads_profile $R/post/ALL/funcgen $R/post/stage3m_binning/runs/$S \
  $R/gtdbtk_set/ALL_g01/out $R/gtdbtk_set/ALL_old_job $R/function/sets/ALL $R/function/runs/$S/bins $R/function/runs/$S/contigs $R/tables/ALL
for f in post/ALL/read_supported_taxonomy/runs.txt post/ALL/stage3d_reads_profile/summary.tsv post/ALL/funcgen/funcgen_bins.tsv \
  post/ALL/.runs_linked post/stage3m_binning/runs/$S/bins.tsv gtdbtk_set/ALL_g01/out/x gtdbtk_set/ALL_old_job/x \
  function/sets/ALL/x function/runs/$S/bins/genes.tsv function/runs/$S/contigs/totals_by_animal.tsv tables/ALL/samples.tsv; do echo x > $R/$f; done
mkdir -p benchmarks/public_bats_csc/samples logs/public_bats_csc/samples
printf 's\th:m:s\n5400.0\t1:30:00\n' > benchmarks/public_bats_csc/samples/$S.metawrap.tsv
printf 's\th:m:s\n120.0\t0:02:00\n' > benchmarks/public_bats_csc/samples/$S.checkm2.tsv
echo old > logs/public_bats_csc/samples/$S.metawrap.log
find results -exec touch -h -d '-3 hours' {} +
mkdir -p $R/conda_envs; echo /x > $R/conda_envs/samtools.path        # newer than every sample file: the mtime trap
export OVERLAP_BACKUP=$SB/backup
echo "== 1. move_overlap_outputs.sh --dry, --apply"
bash scripts/csc/move_overlap_outputs.sh --dry > "$SB/move_dry.txt"; tail -12 "$SB/move_dry.txt"
[ -d $D/bins/refined_bins ] || fail "--dry moved something"
bash scripts/csc/move_overlap_outputs.sh --apply > "$SB/move_apply.txt"
for p in $D/bins/refined_bins $D/bins/refined_bins.checkm2.tsv $D/gtdbtk $R/gtdbtk_set/ALL_g01 $R/gtdbtk_set/ALL_old_job \
         $R/post/ALL/funcgen $R/post/ALL/.runs_linked $R/post/stage3m_binning $R/function/sets/ALL $R/function/runs/$S/bins $R/tables/ALL \
         benchmarks/public_bats_csc/samples/$S.metawrap.tsv; do
  [ -e "$p" ] && fail "not moved: $p"; [ -e "$SB/backup/$p" ] || fail "not in the backup: $p"; done
for p in $R/post/ALL/read_supported_taxonomy/runs.txt $R/post/ALL/stage3d_reads_profile/summary.tsv \
         $R/function/runs/$S/contigs/totals_by_animal.tsv $D/bins/metabat2/bin.1.fa; do [ -e "$p" ] || fail "moved but must stay: $p"; done
echo "move: overlap outputs in the backup, patch 5 read folders and contig function tables in place"
WORKD=$SB/jobwork
echo "== 2. dry run of the job (plan)"
REFINE_DRY=1 bash scripts/csc/run_refine.sh $S "$WORKD" > "$SB/plan.txt" 2>&1 || { tail -30 "$SB/plan.txt"; fail "dry run failed"; }
rules=$(sed -n '/^Job stats/,/^total/p' "$SB/plan.txt" | awk 'NF==2 && $2 ~ /^[0-9]+$/ && $1 != "total" {print $1}' | sort -u | tr '\n' ' ')
[ "$rules" = "csc_function_bin_genes csc_public_bats_summary public_bat_plant_tables public_bats_binning_checkm2 public_bats_binning_refinement public_bats_summary_base " ] \
  || fail "unexpected plan: $rules"
echo "plan: only the 6 allowed rules (samtools.path newer than everything did not pull mapping or binning in)"
echo "== 3. run"
find results -type f | sort > "$SB/before.txt"
bash scripts/csc/run_refine.sh $S "$WORKD" > "$SB/run.txt" 2>&1 || { tail -40 "$SB/run.txt"; fail "run failed"; }
tail -1 "$SB/run.txt"
n=$(ls $D/bins/refined_bins/*.fa | wc -l); [ "$n" -ge 1 ] || fail "no refined bins"
dup=$(cat $D/bins/refined_bins/*.fa | grep '^>' | awk '{print $1}' | sort | uniq -d | wc -l); [ "$dup" -eq 0 ] || fail "$dup shared contigs"
grep -q total_depth $D/bins/refined_bins/*.fa && fail "MetaBAT2 header text reached the refined bins"
[ "$(grep -c . $D/bins/refined_bins.checkm2.tsv)" -eq $((n + 1)) ] || fail "CheckM2 table rows != bins"
[ "$(cat $D/summary_base.tsv)" != old ] || fail "summary_base.tsv not rewritten"
grep -q '^bin' $R/plant_screens/runs/$S/markers_by_bin.tsv || fail "markers_by_bin.tsv not rewritten"
[ -e $D/bins/refined_bins.checkm1.tsv ] || fail "no checkm1 table"
[ "$(tail -n +2 $R/function/runs/$S/bins/bins.tsv | wc -l)" -eq "$n" ] || fail "bin gene calls (function/runs/$S/bins) not remade for the $n bins"
ls "$WORKD" > /dev/null || fail "no work folder"
find results -type f | sort > "$SB/after.txt"
new=$(comm -13 "$SB/before.txt" "$SB/after.txt" | grep -v -E "^$D/bins/refined_bins(/|\.checkm[12]\.tsv)|^$R/function/runs/$S/bins/|^$R/run/|^$R/versions" || true)
[ -z "$new" ] || { echo "$new"; fail "files outside the refinement outputs were created"; }
echo "run: $n refined bins, 0 shared contigs, no header text, CheckM2 + summary + markers_by_bin + bin gene calls remade, nothing else written"
echo "== 4. a refinement that leaves a contig in two bins must fail"
if STUB_OVERLAP=1 bash scripts/csc/run_refine.sh $S "$WORKD" > "$SB/overlap.txt" 2>&1; then fail "overlap was accepted"; fi
grep -q "share .* contigs: metaWRAP did not dereplicate them" "$SB/overlap.txt" || { tail -20 "$SB/overlap.txt"; fail "no overlap message"; }
echo "overlap: job failed with 'refined bins share N contigs'"
echo "== 5. submit_refine.sh --dry"
mv $D/bins/refined_bins.checkm2.tsv "$SB/ck2.keep"
bash scripts/csc/submit_refine.sh old23 --sample $S --max-active 3 --dry > "$SB/submit.txt" 2>&1 || { cat "$SB/submit.txt"; fail "submit --dry failed"; }
grep -q -- "--time 5:00:00" "$SB/submit.txt" || { cat "$SB/submit.txt"; fail "time limit not from the backup benchmark (5520 s -> 5 h)"; }
grep -q "storagesize=40G" "$SB/submit.txt" || fail "no --bb local disk"
grep -q -F "run_refine.sh\\ $S\\ /sbf/data/work" "$SB/submit.txt" || fail "work folder not on the local disk"
echo "submit: 5 h from the first run's benchmark (backup), --bb 40G, work /sbf/data/work"
echo "ALL REFINE CHECKS PASS (sandbox $SB)"
