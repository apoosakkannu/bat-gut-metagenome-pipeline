#!/usr/bin/env bash
# scripts/csc/post/excluded_view.py on a small built set: the filtered view (bins, bin FASTA folders, contig labels,
# contig hit tables of the assembly and of the virulence screens), the rerun folders that cannot write into the set,
# the Stage 3m summary recount and the S11a recount, each checked against the unfiltered file first.
# Standard library, nothing downloaded, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
O=$W/post/SET; F=$W/stage3f; X=$W/excluded; mkdir -p $O $F/runs $X
printf 'sample\truns\tdiet\nA1\tSRR1\tfruit\nA2\tSRR2\tinsect\n' > $W/samples.tsv     # A1 is SRR1 in S4 / the hits

# Stage 3m: SRR1 has bin.1 (left out, high) and bin.2 (kept, medium); SRR2 has bin.1 (kept, high).
for part in all analysis/all; do mkdir -p $O/stage3m_binning/$part
  { printf 'run_accession\tsample_id\thost\tbatch\tbin\tcontigs\tsize_bp\tquality\n'
    printf 'SRR1\tA1\th\tfruit\tbin.1\t2\t3000\thigh\nSRR1\tA1\th\tfruit\tbin.2\t1\t1000\tmedium\nSRR2\tA2\th\tinsect\tbin.1\t1\t5000\thigh\n'
  } > $O/stage3m_binning/$part/bins.tsv
  { printf 'run_accession\tsample_id\thost\tbatch\tbins\thigh_quality_bins\tmedium_quality_bins\tlow_quality_bins\tbinned_bp\tbinned_bp_high_quality\truntime_s\n'
    printf 'SRR1\tA1\th\tfruit\t2\t1\t1\t0\t4000\t3000\t7\nSRR2\tA2\th\tinsect\t1\t1\t0\t0\t5000\t5000\t9\n'; } > $O/stage3m_binning/$part/summary.tsv; done
touch $O/stage3m_binning/analysis/.runs_linked
for run in SRR1 SRR2; do d=$W/runs_real/$run; mkdir -p $d/refined_bins
  printf '>%s_c1\nAAAA\n>%s_c2\nCCCC\n' $run $run > $d/refined_bins/bin.1.fa
  [ $run = SRR1 ] && printf '>SRR1_c3\nGGGG\n' > $d/refined_bins/bin.2.fa
  cp $O/stage3m_binning/all/bins.tsv $d/bins.tsv
  mkdir -p $O/stage3m_binning/analysis/runs; ln -s $d $O/stage3m_binning/analysis/runs/$run; done
# contig labels, assembly hits (+ one host-group split), bin tables, context, an untouched folder
mkdir -p $O/contig_domain $O/stage3c_assembly $O/stage3c_assembly_fruit $O/bin_function_table $O/funcgen $O/other
printf 'run_accession\tcontig\tdomain\nSRR1\tSRR1_c1\tbacteria\nSRR1\tSRR1_c3\tbacteria\nSRR2\tSRR2_c1\tbacteria\n' | gzip > $O/contig_domain/contig_domain_labels.tsv.gz
printf 'run_accession\tsample_id\tcontig\tgene\nSRR1\tA1\tSRR1_c1\tblaX\nSRR1\tA1\tSRR1_c3\ttetY\nSRR2\tA2\tSRR2_c1\tblaX\n' > $O/stage3c_assembly/hits_card_internal.tsv
head -3 $O/stage3c_assembly/hits_card_internal.tsv > $O/stage3c_assembly_fruit/hits_card_internal.tsv
printf 'x\n' > $O/stage3c_assembly/assembly_stats.tsv
printf 'bin_id\tgtdb_domain\nSRR1__bin.1\tBacteria\nSRR1__bin.2\tBacteria\nSRR2__bin.1\tBacteria\n' > $O/bin_function_table/bin_function_table.tsv
cp $O/bin_function_table/bin_function_table.tsv $O/funcgen/funcgen_bins.tsv; printf 'k\n' > $O/funcgen/ko_counts.tsv
printf 'x\n' > $O/other/keep.tsv
printf '{"set": "SET", "bin_function_table": "%s/bin_function_table/bin_function_table.tsv", "level_comparison_genes": "%s/level_comparison/genes.tsv"}\n' $O $O > $O/context.json
mkdir -p $O/level_comparison; printf 'old\n' > $O/level_comparison/genes.tsv   # a rerun folder of the set: must stay untouched
# virulence screens: headerless BLAST tables, PHI-base by gene (<contig>_<n>)
for run in SRR1 SRR2; do mkdir -p $F/runs/$run/blastn_vfdb $F/runs/$run/phibase_genes $F/runs/$run/kma_vfdb
  printf '%s_c1\tref\t99\t100\t100\t100\t1\t100\t1\t100\t0\t200\n%s_c9\tref\t99\t100\t100\t100\t1\t100\t1\t100\t0\t200\n' $run $run | gzip > $F/runs/$run/blastn_vfdb/hits.tsv.gz
  printf '%s_c1_3\tP1#x\t90\t100\t100\t100\t1\t100\t1\t100\t0\t200\n' $run | gzip > $F/runs/$run/phibase_genes/hits.tsv.gz
  touch $F/runs/$run/.sample_done; done
mkdir -p $F/phibase
# the excluded list (patch 10's files): SRR1 bin.1 and its two contigs
printf 'sample\trun_accession\tbin\ttaxon\nA1\tSRR1\tbin.1\tT\n' > $X/excluded_bins.tsv
printf 'sample\trun_accession\tbin_id\tbin\tcontig\tlength\ttaxon\nA1\tSRR1\tSRR1__bin.1\tbin.1\tSRR1_c1\t4\tT\nA1\tSRR1\tSRR1__bin.1\tbin.1\tSRR1_c2\t4\tT\n' | gzip > $X/excluded_contigs.tsv.gz
printf 'taxon\trule\nT\tA\n' > $X/excluded_taxa.tsv

$PY -I scripts/csc/post/excluded_view.py view $O $F $X $W/samples.tsv $W/view > $W/view.log
cat $W/view.log

# S11a / S11b: A1 has bin.1 (left out) and bin.2.
{ printf 'sample\tbin_id\tbin\tquality\tin_analysis_set\tmimag_high\tgtdb_name\tgtdb_genus\n'
  printf 'A1\tA1__bin.1\tbin.1\thigh\tyes\tyes\tg__Brady\tBrady\nA1\tA1__bin.2\tbin.2\tmedium\tyes\tno\ts__E coli\tEscherichia\nA2\tA2__bin.1\tbin.1\tlow\tno\tno\tg__X\tX\n'; } > $W/S11b.tsv
grep -v 'A1__bin.1' $W/S11b.tsv > $W/S11b_f.tsv
{ printf 'sample\tproject\tbins\tbins_high\tbins_medium\tbins_low\tbins_mimag_high\tbin_gtdb_genera\tbin_gtdb_names\tother\n'
  printf 'A1\tP\t2\t1\t1\t0\t1\tBrady; Escherichia\tbin.1 g__Brady; bin.2 s__E coli\tz\n'
  printf 'A2\tP\t1\t0\t0\t1\t0\t\t\tz\n'; } > $W/S11a.tsv
$PY -I scripts/csc/post/excluded_view.py s11a $W/S11a.tsv $W/S11b.tsv $W/S11b_f.tsv $W/S11a_f.tsv
# the self-check: an S11a that the unfiltered S11b does not reproduce must stop the step
sed 's/^A2\tP\t1/A2\tP\t5/' $W/S11a.tsv > $W/S11a_bad.tsv
if $PY -I scripts/csc/post/excluded_view.py s11a $W/S11a_bad.tsv $W/S11b.tsv $W/S11b_f.tsv $W/x.tsv 2> $W/bad.log; then
  echo "FAIL: s11a accepted an S11a it does not reproduce"; exit 1; fi

$PY - "$W" <<'PY'
import csv, gzip, json, os, sys
W = sys.argv[1]; V = f"{W}/view/O"; O = f"{W}/post/SET"
ok = True
def check(label, got, want):
    global ok
    if str(got) != str(want):
        print(f"FAIL {label}: got {got!r}, want {want!r}"); ok = False
    else:
        print(f"ok   {label}: {got}")
def rd(p):
    op = gzip.open if p.endswith(".gz") else open
    return list(csv.DictReader(op(p, "rt"), delimiter="\t"))
def lines(p):
    return gzip.open(p, "rt").read().splitlines()

# bins and bin FASTA folders
check("all bins: left-out bin gone", [(r["run_accession"], r["bin"]) for r in rd(f"{V}/stage3m_binning/all/bins.tsv")],
      [("SRR1", "bin.2"), ("SRR2", "bin.1")])
check("refined_bins of SRR1: only the kept bin", sorted(os.listdir(f"{V}/stage3m_binning/analysis/runs/SRR1/refined_bins")), ["bin.2.fa"])
check("refined_bins symlink points at the real FASTA", os.path.realpath(f"{V}/stage3m_binning/analysis/runs/SRR1/refined_bins/bin.2.fa"),
      os.path.realpath(f"{W}/runs_real/SRR1/refined_bins/bin.2.fa"))
check("untouched run is a symlink", os.path.islink(f"{V}/stage3m_binning/analysis/runs/SRR2"), True)
s = {r["run_accession"]: r for r in rd(f"{V}/stage3m_binning/all/summary.tsv")}
check("summary recount SRR1", (s["SRR1"]["bins"], s["SRR1"]["high_quality_bins"], s["SRR1"]["binned_bp"],
                               s["SRR1"]["binned_bp_high_quality"], s["SRR1"]["runtime_s"]), ("1", "0", "1000", "0", "7"))
check("summary SRR2 unchanged", s["SRR2"]["bins"], 1)
# contigs: labels, assembly hits (both), virulence screens (BLAST by contig, PHI-base by gene)
check("labels", [l.split("\t")[1] for l in gzip.open(f"{V}/contig_domain/contig_domain_labels.tsv.gz", "rt").read().splitlines()[1:]],
      ["SRR1_c3", "SRR2_c1"])
check("assembly hits", [r["contig"] for r in rd(f"{V}/stage3c_assembly/hits_card_internal.tsv")], ["SRR1_c3", "SRR2_c1"])
check("host-group split hits", [r["contig"] for r in rd(f"{V}/stage3c_assembly_fruit/hits_card_internal.tsv")], ["SRR1_c3"])
check("assembly_stats is a symlink", os.path.islink(f"{V}/stage3c_assembly/assembly_stats.tsv"), True)
check("blastn SRR1", [l.split("\t")[0] for l in lines(f"{W}/view/stage3f/runs/SRR1/blastn_vfdb/hits.tsv.gz")], ["SRR1_c9"])
check("phibase_genes SRR1 (gene of a left-out contig)", lines(f"{W}/view/stage3f/runs/SRR1/phibase_genes/hits.tsv.gz"), [])
check("kma (reads) is a symlink", os.path.islink(f"{W}/view/stage3f/runs/SRR1/kma_vfdb"), True)
check("SRR2 screens are a symlink", os.path.islink(f"{W}/view/stage3f/runs/SRR2"), True)
check("bin function table", [r["bin_id"] for r in rd(f"{V}/bin_function_table/bin_function_table.tsv")], ["SRR1__bin.2", "SRR2__bin.1"])
check("ko_counts is a symlink", os.path.islink(f"{V}/funcgen/ko_counts.tsv"), True)
# context and the rerun folders
ctx = json.load(open(f"{V}/context.json"))
check("context points into the view", ctx["bin_function_table"].startswith(os.path.abspath(V)), True)
for d in ("resistome_curated", "level_comparison", "acquired_tables", "intrinsic_genes_card", "virulence_families"):
    check(f"{d} is an empty real folder", (os.path.islink(f"{V}/{d}"), os.listdir(f"{V}/{d}")), (False, []))
check("the set's own level_comparison untouched", open(f"{O}/level_comparison/genes.tsv").read(), "old\n")
check("other folders are symlinks", os.path.islink(f"{V}/other"), True)
# S11a
a = {r["sample"]: r for r in rd(f"{W}/S11a_f.tsv")}
check("S11a A1 bins", (a["A1"]["bins"], a["A1"]["bins_high"], a["A1"]["bins_medium"], a["A1"]["bins_mimag_high"]), ("1", "0", "1", "0"))
check("S11a A1 genera / names", (a["A1"]["bin_gtdb_genera"], a["A1"]["bin_gtdb_names"]), ("Escherichia", "bin.2 s__E coli"))
check("S11a A2 unchanged", (a["A2"]["bins"], a["A2"]["bins_low"], a["A2"]["other"]), ("1", "1", "z"))
sys.exit(0 if ok else 1)
PY
echo "PASS: test_excluded_view.sh"
