#!/usr/bin/env bash
# Simulated test of the "no bins is not a failure" rule, with stub tools and tiny synthetic inputs (no real data, no
# Slurm job; runs in a few minutes on a login node or in the `test` partition). Three cases:
#   1. RAE_8: MetaBAT2 gives 0 bins, MaxBin2 2 and CONCOCT 1 -> refinement with 2 methods, summary.tsv written
#   2. RAE_6: all three binners give 0 bins -> empty refined set, CheckM2 and GTDB-Tk write header-only tables,
#      summary.tsv written with no_bins = yes
#   3. RAE_8: MetaBAT2 crashes (exit 139) -> the rule fails, Snakemake stops with an error (a crash is not "no bins")
# usage: bash scripts/csc/test_empty_binners.sh [<sandbox dir>]     needs the Tykky snakemake (or any snakemake 8.30)
set -euo pipefail
source "$(dirname "$0")/common.sh"
SB=${1:-${TMPDIR:-/tmp}/csc_empty_binners_test}
rm -rf "$SB"; mkdir -p "$SB/stubs" "$SB/work/checkm1" "$SB/work/host_index/GCA_014176215.2"
touch "$SB/work/host_index/GCA_014176215.2/.done"
mkdir -p "$SB/repo"
tar -C "$TOP" --exclude=./results --exclude=./logs --exclude=./benchmarks --exclude=./.snakemake --exclude=./.git \
  -cf - . | tar -C "$SB/repo" -xf -
cd "$SB/repo"
SNK=$TOP/scripts/csc/bin/snakemake   # Tykky Snakemake with the hostexec broker (as in the jobs)
# --- stubs
cat > "$SB/stubs/metawrap" <<'S'
#!/usr/bin/env bash
shift; o=""; c=""; x=""; sets=()
while [ $# -gt 0 ]; do case $1 in -o) o=$2; shift 2;; -c) c=$2; shift 2;; -x) x=$2; shift 2;; -A|-B|-C) sets+=("$2"); shift 2;; *) shift;; esac; done
echo "STUB metawrap: There are ${#sets[@]} bin sets!"
d=$o/metawrap_${c}_${x}_bins; mkdir -p "$d"; printf 'bin\tcompleteness\tcontamination\tGC\tlineage\tN50\tsize\tbinner\n' > "$d.stats"
i=0; for s in "${sets[@]}"; do for f in "$s"/*.fa; do i=$((i+1)); cp "$f" "$d/bin.$i.fa"; printf 'bin.%s\t80\t2\t0.5\tstub\t1000\t60000\tstub\n' $i >> "$d.stats"; done; done
S
printf '#!/usr/bin/env bash\necho "STUB checkm $*"\n' > "$SB/stubs/checkm"
cat > "$SB/stubs/checkm2" <<'S'
#!/usr/bin/env bash
i=""; o=""; while [ $# -gt 0 ]; do case $1 in -i) i=$2; shift 2;; -o) o=$2; shift 2;; *) shift;; esac; done
mkdir -p "$o"; printf 'Name\tCompleteness\tContamination\tGenome_Size\n' > "$o/quality_report.tsv"
for f in "$i"/*.fa; do printf '%s\t80.0\t2.0\t60000\n' "$(basename "$f" .fa)" >> "$o/quality_report.tsv"; done
S
printf '#!/usr/bin/env bash\necho "STUB gtdbtk must not be called without bins" >&2; exit 1\n' > "$SB/stubs/gtdbtk"
printf '#!/usr/bin/env bash\necho "STUB metabat2: Segmentation fault" >&2; exit 139\n' > "$SB/stubs/metabat2"
chmod +x "$SB/stubs/"*
# --- synthetic per-sample inputs (what the steps before binning would have written)
seqfa() { awk -v n="$2" -v seed="$3" 'BEGIN{srand(seed); print ">c" seed; s=""; for(i=0;i<n;i++){s=s substr("ACGT",int(rand()*4)+1,1); if(length(s)==80){print s; s=""}} if(s!="") print s}' > "$1"; }
for s in RAE_8 RAE_6; do
  D=results/public_bats_csc/samples/$s; mkdir -p "$D/bins/metabat2" "$D/bins/maxbin2" "$D/bins/concoct/bins"
  printf 'sample\trun\tsra_file\tsra_bytes\n%s\tSRR0\tSRR0.sra\t1000\n' "$s" > "$D/download.tsv"
  echo '{"summary": {"before_filtering": {"total_reads": 2000000, "total_bases": 300000000}, "after_filtering": {"total_reads": 1900000, "total_bases": 280000000}}}' > "$D/fastp.json"
  seqfa "$D/$s.contigs.fa" 3000 1
  printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\nc1\t3000\t0\tno\n' | gzip -n > "$D/contig_labels.tsv.gz"
  echo "1000000 + 0 primary mapped (52.63% : N/A)" > "$D/flagstat.txt"
  printf 'reads_in\tbases_in\treads_bat_nuc\treads_bat_mt\treads_human_nuc\treads_human_mt\treads_bat_nuc_mapq10\treads_bat_mt_mapq10\treads_human_nuc_mapq10\treads_human_mt_mapq10\treads_unknown_reference\treads_unaligned_mate\treads_hostfree\tbases_hostfree\n1900000\t280000000\t1000\t50\t20\t5\t900\t50\t10\t5\t0\t10\t1898915\t279000000\n' > "$D/host_removal_counts.tsv"
done
B=results/public_bats_csc/samples/RAE_8/bins
seqfa "$B/maxbin2/bin.001.fasta" 60000 11; seqfa "$B/maxbin2/bin.002.fasta" 60000 12; seqfa "$B/concoct/bins/3.fa" 60000 13
find results -type f -exec touch -d '-2 hours' {} +; find results -mindepth 4 -maxdepth 5 -type d -path '*/bins/*' -exec touch -d '-1 hour' {} +
cat > "$SB/rt.yaml" <<Y
public_bats: {results_name: samples, work_dir: $SB/work/w, run_samples: [RAE_8, RAE_6]}
binning: {checkm1_data: $SB/work/checkm1, checkm2_db: $SB/work/none.dmnd}
reads_profile: {kraken2_db: /none}
funcgen: {gtdbtk_data_dir: /none, eggnog_data_dir: /none}
csc_host: {enabled: true, index_root: $SB/work/host_index}
Y
C=(--workflow-profile config/csc/profile --configfile config/config.yaml config/csc/csc.yaml "$SB/rt.yaml" --cores 2)
T=(results/public_bats_csc/samples/RAE_8/summary.tsv results/public_bats_csc/samples/RAE_6/summary.tsv
   results/public_bats_csc/samples/RAE_6/gtdbtk/gtdbtk.summary.tsv)
AR=(--allowed-rules csc_binning_status public_bats_binning_refinement public_bats_binning_checkm2
    public_bats_summary_base csc_public_bats_summary public_bats_gtdbtk)
export PATH=$SB/stubs:$TOP/scripts/csc/bin:$PATH
echo "== dry run"; "$SNK" -s scripts/csc/Snakefile -n "${T[@]}" "${AR[@]}" "${C[@]}" > "$SB/dry.txt" 2>&1 || { cat "$SB/dry.txt"; die "dry run failed"; }
sed -n '/^Job stats/,/^total/p' "$SB/dry.txt" | head -12
echo "== simulated run (cases 1 and 2)"; STALL_MIN=5 "$SNK" -s scripts/csc/Snakefile "${T[@]}" "${AR[@]}" "${C[@]}" > "$SB/run.txt" 2>&1 \
  || { tail -40 "$SB/run.txt"; die "simulated run failed"; }
for s in RAE_8 RAE_6; do
  awk -F'\t' -v s="$s" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next}
    {printf "%s: bins %s, metabat2 %s, maxbin2 %s, concoct %s, methods used %s, no_bins %s\n", s, $h["bins"],
     $h["bins_metabat2"], $h["bins_maxbin2"], $h["bins_concoct"], $h["refinement_methods_used"], $h["no_bins"]}' \
    "results/public_bats_csc/samples/$s/summary.tsv"
done
[ "$(wc -l < results/public_bats_csc/samples/RAE_6/gtdbtk/gtdbtk.summary.tsv)" -eq 1 ] || die "RAE_6 GTDB-Tk table not header-only"
echo "RAE_6 GTDB-Tk: header only (gtdbtk not called)"
echo "== case 3: MetaBAT2 crash"
mv "$B/metabat2" "$B/metabat2.keep"; seqfa "$B/contigs.fa" 3000 1; printf 'contigName\tcontigLen\ttotalAvgDepth\n' > "$B/depth.txt"
if "$SNK" -s scripts/csc/Snakefile "$B/metabat2" --allowed-rules public_bats_binning_metabat2 "${C[@]}" > "$SB/crash.txt" 2>&1; then
  die "a crashing binner did not stop the run"
fi
grep -q "Error in rule public_bats_binning_metabat2" "$SB/crash.txt" || die "no error report for the crash"
echo "crash: rule public_bats_binning_metabat2 failed and Snakemake stopped with an error (as required)"
echo "ALL EMPTY-BINNER CHECKS PASS (sandbox $SB)"
