#!/usr/bin/env bash
# scripts/csc/contig_tables.py `call_rule` / `passes_call_rule` on a small built tree: the contig table and
# scripts/csc/post/virulence_merge.py must agree on what a call is, in both directions. PHI-base is the only
# source with its own rule (identity >= 80 % over >= 60 aa), and the two cases below are exactly the two
# disagreements the 90 / 80 flag alone produced. Standard library, nothing downloaded.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../.." && pwd)
PY=${PY:-python3}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
mkdir -p "$W"/config/csc "$W"/s/S1/kraken2 "$W"/asm/runs/S1/megahit/asm \
         "$W"/vir/runs/S1/phibase_genes "$W"/vir/runs/S1/blastn_vfdb "$W"/out

printf 'sample\tbatch\tstudy\tspecies\tncbi_species\tdiet\twild_captive\tcountry\tsample_id\tleft_out\n' \
       > "$W"/config/csc/samples.tsv
printf 'S1\tB1\tstudy\tspecies\tncbi\tdiet\twild\tFI\tA\tno\n' >> "$W"/config/csc/samples.tsv
{ printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\n'
  printf 'c1\t1000\t562\tno\n'; printf 'c2\t1000\t562\tno\n'; } | gzip > "$W"/s/S1/contig_labels.tsv.gz
printf ' 10.0\t100\t100\tS\t562\t  Escherichia coli\n' > "$W"/s/S1/kraken2/report.txt
{ printf 'U\tc1\t0\t1000\t\n'; printf 'C\tc2\t562\t1000\t\n'; } | gzip > "$W"/s/S1/kraken2/contigs.tsv.gz

# c1: 85 % identity over 70 aa of an 80 aa reference -> a PHI-base call (80 / 60 aa), but 87.5 % coverage at
#     85 % identity fails 90 / 80. Before `passes_call_rule` the contig table hid a call the merged table makes.
# c2: 95 % identity over 50 aa of a 55 aa reference -> not a PHI-base call (under 60 aa), but it passes 90 / 80.
#     Before `passes_call_rule` the contig table showed a call the merged table does not make.
printf 'c1_1\tPHI:1#x\t85\t70\t100\t80\t0\t0\t0\t0\t1e-9\t100\n' | gzip > "$W"/vir/runs/S1/phibase_genes/hits.tsv.gz
printf 'c2_3\tPHI:2#x\t95\t50\t100\t55\t0\t0\t0\t0\t1e-9\t100\n' | gzip >> "$W"/vir/runs/S1/phibase_genes/hits.tsv.gz
printf 'c2\tx~~~fimH~~~y\t95\t900\t1000\t1000\t0\t0\t0\t0\t1e-9\t100\n' | gzip > "$W"/vir/runs/S1/blastn_vfdb/hits.tsv.gz

cd "$W"
$PY -I "$TOP"/scripts/csc/contig_tables.py ALL "$W"/s "$W"/asm "$W"/no_si "$W"/out "$W"/vir
$PY - "$W"/out/contig_screens_ge500.tsv <<'PY'
import csv, sys
rows = {(r["database"], r["contig"]): r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
phi1, phi2, vfdb = rows[("phibase", "c1")], rows[("phibase", "c2")], rows[("vfdb", "c2")]
assert phi1["call_rule"] == "identity >= 80 % over >= 60 aa", phi1["call_rule"]
assert phi1["passes_identity90_coverage80"] == "0" and phi1["passes_call_rule"] == "1", phi1
assert phi2["passes_identity90_coverage80"] == "1" and phi2["passes_call_rule"] == "0", phi2
# Every other virulence source keeps the 90 / 80 rule, so the two columns say the same thing.
assert vfdb["call_rule"] == "identity >= 90 %, reference coverage >= 80 %", vfdb["call_rule"]
assert vfdb["passes_call_rule"] == vfdb["passes_identity90_coverage80"] == "1", vfdb
print("contig_tables.py call_rule ok")
PY
