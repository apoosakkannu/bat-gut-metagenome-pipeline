#!/usr/bin/env bash
# scripts/csc/post/excluded_view_10c.py on a small built set: the function folder without the eggNOG rows of the
# left-out bins (fns), the VirulenceFinder hits without the left-out contigs (vf), and the table comparison (compare).
# Standard library, nothing downloaded, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
FNS=$W/function; F=$W/stage3f; X=$W/excluded; mkdir -p $FNS/eggnog $FNS/runs/SRR1 $FNS/kegg $F/runs $X
printf 'sample\truns\tdiet\nA1\tSRR1\tfruit\nA2\tSRR2\tinsect\n' > $W/samples.tsv     # A1 is SRR1 in the tables

# the excluded list (patch 10's files): SRR1 bin.1 and its two contigs
printf 'sample\trun_accession\tbin\ttaxon\nA1\tSRR1\tbin.1\tT\n' > $X/excluded_bins.tsv
printf 'sample\trun_accession\tbin_id\tbin\tcontig\tlength\ttaxon\nA1\tSRR1\tSRR1__bin.1\tbin.1\tSRR1_c1\t4\tT\nA1\tSRR1\tSRR1__bin.1\tbin.1\tSRR1_c2\t4\tT\n' | gzip > $X/excluded_contigs.tsv.gz
printf 'taxon\trule\nT\tA\n' > $X/excluded_taxa.tsv

# function folder: eggNOG rows of SRR1 bin.1 (left out), SRR1 bin.10 (kept: not a prefix match), SRR2 bin.1 (kept)
{ printf '## emapper\n#query\tKEGG_ko\n'
  printf 'SRR1__bin.1__SRR1_c1_1\tko:K1\nSRR1__bin.1__SRR1_c2_1\t-\nSRR1__bin.10__SRR1_c7_1\tko:K2\nSRR2__bin.1__SRR2_c1_1\tko:K1\n'
  printf '## done\n'; } > $FNS/eggnog/eggnog.annotations.tsv
printf 'x\n' > $FNS/eggnog/eggnog.seed_orthologs; printf 'g\n' > $FNS/runs/SRR1/genes.tsv; printf 'm\n' > $FNS/kegg/module_completeness.tsv

# virulence screens view: SRR1 has VirulenceFinder hits on a left-out contig and a kept one; SRR2 is untouched
for run in SRR1 SRR2; do mkdir -p $F/runs/$run/virulencefinder $F/runs/$run/blastn_vfdb
  { printf 'contig\tstart\tend\tdatabase\tgene\n'; printf '%s_c1\t1\t9\tvirulence_ecoli\tgad\n%s_c3\t1\t9\tvirulence_ecoli\tiss\n' $run $run; } > $F/runs/$run/virulencefinder/hits.tsv
  printf 'r\n' > $F/runs/$run/virulencefinder/results.json; printf 'b\n' | gzip > $F/runs/$run/blastn_vfdb/hits.tsv.gz
  touch $F/runs/$run/.sample_done; done
mkdir -p $F/phibase

$PY -I scripts/csc/post/excluded_view_10c.py fns $FNS $X $W/samples.tsv $W/out/function
$PY -I scripts/csc/post/excluded_view_10c.py vf $F $X $W/samples.tsv $W/out/stage3f
# run twice: the folders are rebuilt from scratch, not appended to
$PY -I scripts/csc/post/excluded_view_10c.py vf $F $X $W/samples.tsv $W/out/stage3f > /dev/null
printf 'same\t%s\t%s\ndiffers\t%s\t%s\n' $FNS/kegg/module_completeness.tsv $W/out/function/kegg/module_completeness.tsv \
  $FNS/eggnog/eggnog.annotations.tsv $W/out/function/eggnog/eggnog.annotations.tsv > $W/pairs.tsv
$PY -I scripts/csc/post/excluded_view_10c.py compare $W/pairs.tsv $W/changes.tsv

$PY - "$W" <<'PY'
import csv, os, sys
W = sys.argv[1]; F = f"{W}/stage3f"; O = f"{W}/out"
ok = True
def check(label, got, want):
    global ok
    if str(got) != str(want):
        print(f"FAIL {label}: got {got!r}, want {want!r}"); ok = False
    else:
        print(f"ok   {label}: {got}")
lines = open(f"{O}/function/eggnog/eggnog.annotations.tsv").read().splitlines()
check("eggNOG: left-out bin gone, bin.10 and SRR2 kept, comment lines kept",
      [l.split("\t")[0] for l in lines],
      ["## emapper", "#query", "SRR1__bin.10__SRR1_c7_1", "SRR2__bin.1__SRR2_c1_1", "## done"])
check("eggNOG count", open(f"{O}/function/fns_filtered.tsv").read().splitlines()[1], "eggnog/eggnog.annotations.tsv\t4\t2")
check("function: other entries are symlinks", [os.path.islink(f"{O}/function/{p}") for p in
      ("runs", "kegg", "eggnog/eggnog.seed_orthologs")], [True, True, True])
check("function: the filtered table is a real file", os.path.islink(f"{O}/function/eggnog/eggnog.annotations.tsv"), False)
check("the source eggNOG table is untouched", len(open(f"{W}/function/eggnog/eggnog.annotations.tsv").read().splitlines()), 7)
v1 = [l.split("\t")[0] for l in open(f"{O}/stage3f/runs/SRR1/virulencefinder/hits.tsv").read().splitlines()]
check("VirulenceFinder SRR1: left-out contig gone", v1, ["contig", "SRR1_c3"])
check("VirulenceFinder SRR1: other entries symlinked", [os.path.islink(f"{O}/stage3f/runs/SRR1/{p}") for p in
      ("virulencefinder/results.json", "blastn_vfdb", ".sample_done")], [True, True, True])
check("SRR2 untouched (one symlink, SRR2_c1 is not a left-out contig of A2)", os.path.islink(f"{O}/stage3f/runs/SRR2"), True)
check("top-level entries symlinked", os.path.islink(f"{O}/stage3f/phibase"), True)
check("vf count", open(f"{O}/stage3f/vf_filtered.tsv").read().splitlines()[1:],
      ["stage3f/runs/SRR1/virulencefinder/hits.tsv\t2\t1"])
check("the source hits are untouched", len(open(f"{F}/runs/SRR1/virulencefinder/hits.tsv").read().splitlines()), 3)
ch = {r["table"]: r for r in csv.DictReader(open(f"{W}/changes.tsv"), delimiter="\t")}
check("compare: identical", ch["same"]["identical"], "yes")
check("compare: differs", (ch["differs"]["identical"], ch["differs"]["rows_only_unfiltered"],
                           ch["differs"]["rows_only_filtered"]), ("no", "2", "0"))
sys.exit(0 if ok else 1)
PY
echo "PASS: test_excluded_view_10c.sh"
