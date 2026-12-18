#!/usr/bin/env bash
# Sandbox test of the parallel redo (patch R2, docs/csc/redo_parallel.md): stub tools and a stub Slurm (sbatch, squeue
# record and answer from files), six tiny synthetic animals; no real data, no real job. A few minutes on a login node.
#   1. submit_redo.sh --dry before the move: WOULD REFUSE lines, nothing submitted (only sbatch --test-only calls)
#   2. --dry after the move: no refusal; per-partition counts against MaxSubmit; every animal in exactly one array task
#      and one GTDB-Tk group; each group waits for exactly its animals' tasks
#   3. a partition limit too small for the plan: refused, nothing submitted
#   4. real submission (stub sbatch): the dependency of every job uses the job ids of its keys (array tasks as
#      <id>_<task>), --kill-on-invalid-dep=yes everywhere, P1 after T, F and TR, P2c (--iqtree) last
#   5. the array tasks run here (run_refine_task.sh, stub metaWRAP/CheckM2): tmpdir and scratch mode, refined bins, bin
#      gene calls, work folders removed; the scratch task waits for free files and gives up after REDO_GUARD_MAX_WAIT
#   6. check A passes on the result and fails on a contig put into a second bin
#   7. check B passes on stand-in GTDB-Tk groups and fails on: an analysis bin missing from the alignment, a genome in
#      two groups, an unplanned ALL_gNN folder
#   8. check D passes on a join of the expected size and fails on one sequence less
# usage: bash scripts/csc/test_redo.sh [<sandbox dir>]     SNAKEMAKE=<snakemake 8> as for test_refine.sh (its python
#        needs PyYAML)
set -euo pipefail
source "$(dirname "$0")/common.sh"
SB=${1:-${TMPDIR:-/tmp}/csc_redo_test}
SNK=${SNAKEMAKE:-$TOP/scripts/csc/bin/snakemake}
rm -rf "$SB"; mkdir -p "$SB/repo" "$SB/backup" "$SB/db/checkm1" "$SB/slurm" "$SB/replay" "$SB/tmp"
tar -C "$TOP" --exclude=./results --exclude=./logs --exclude=./benchmarks --exclude=./.snakemake --exclude=./.git \
  -cf - . | tar -C "$SB/repo" -xf -
cd "$SB/repo"
fail() { echo "FAIL: $*" >&2; exit 1; }
sed -i -e "s|^DB_ROOT=.*|DB_ROOT=$SB/db|" -e "s|^ENV_ROOT=.*|ENV_ROOT=$SB/envs|" -e "s|^WORK_ROOT=.*|WORK_ROOT=$SB/work_root|" \
  -e "s|^REPO=.*|REPO=$SB/repo|" -e "s|^CSC_PROJECTS_CMD=.*|CSC_PROJECTS_CMD=$SB/slurm/csc-projects|" config/csc/route.env
mkdir -p "$SB/envs/snakemake/bin" "$SB/envs/pyrodigal/bin"
# the jobs' python (ENV_ROOT/snakemake/bin/python) needs PyYAML for redo_check.py: the one beside Snakemake, else python3
SPY=$(dirname "$(readlink -f "$SNK")")/python; [ -x "$SPY" ] || SPY=$(command -v python3)
ln -s "$SPY" "$SB/envs/snakemake/bin/python"; ln -s "$(command -v python3)" "$SB/envs/pyrodigal/bin/python"
BIN=scripts/csc/bin
rm -f $BIN/snakemake $BIN/metawrap $BIN/checkm $BIN/checkm2; ln -s "$SNK" $BIN/snakemake
# the stub tools of test_refine.sh (metaWRAP keyed by the whole header line, CheckM2 80/2 for every bin)
sed -n "/^cat > \$BIN\/metawrap <<'S'/,/^S\$/p" scripts/csc/test_refine.sh | sed '1d;$d' > $BIN/metawrap
sed -n "/^cat > \$BIN\/checkm2 <<'S'/,/^S\$/p" scripts/csc/test_refine.sh | sed '1d;$d' > $BIN/checkm2
printf '#!/usr/bin/env bash\necho "STUB checkm $*"\n' > $BIN/checkm
sed -n "/^cat > workflow\/scripts\/funcgen_genes.py <<'S'/,/^S\$/p" scripts/csc/test_refine.sh | sed '1d;$d' > workflow/scripts/funcgen_genes.py
sed -n "/^cat > scripts\/csc\/plant_screens.py <<'S'/,/^S\$/p" scripts/csc/test_refine.sh | sed '1d;$d' > scripts/csc/plant_screens.py
chmod +x $BIN/metawrap $BIN/checkm $BIN/checkm2
[ -s $BIN/metawrap ] && [ -s workflow/scripts/funcgen_genes.py ] || fail "could not take the stubs from test_refine.sh"
# stub Slurm: sbatch records its arguments, gives ids from 5001 and puts the job (array tasks one by one) in queue.tsv;
# squeue answers -o '%j', '%i %j' and -p <partition> -r from queue.tsv
SL=$SB/slurm; : > $SL/queue.tsv; echo 5000 > $SL/next
cat > $SL/sbatch <<S
#!/usr/bin/env bash
printf '%s\x1f' "\$@" >> $SL/sbatch.log; echo >> $SL/sbatch.log
for a in "\$@"; do [ "\$a" = --test-only ] || continue
  for b in "\$@"; do [ -n "\${STUB_REFUSE:-}" ] && [ "\$b" = "--partition=\$STUB_REFUSE" ] && { echo "sbatch: error: stub refusal of \$STUB_REFUSE" >&2; exit 1; }; done
  exit 0; done
p=""; n=""; arr=""; while [ \$# -gt 0 ]; do case \$1 in --partition=*) p=\${1#*=};; --job-name) n=\$2; shift;; --array) arr=\$2; shift;; esac; shift; done
id=\$(( \$(cat $SL/next) + 1 )); echo \$id > $SL/next
k=1; if [ -n "\$arr" ]; then r=\${arr%%%*}; k=\$(( \${r#*-} - \${r%-*} + 1 )); fi
for i in \$(seq 1 \$k); do printf '%s\t%s\t%s\n' "\$id" "\$n" "\$p" >> $SL/queue.tsv; done
echo "\$id"
S
cat > $SL/squeue <<S
#!/usr/bin/env bash
p=""; o=""; while [ \$# -gt 0 ]; do case \$1 in -p) p=\$2; shift;; -o) o=\$2; shift;; esac; shift; done
awk -F'\t' -v p="\$p" -v o="\$o" 'p == "" || \$3 == p { if (o == "%j") print \$2; else if (o == "%i") print \$1; else print \$1, \$2 }' $SL/queue.tsv
S
printf '#!/usr/bin/env bash\necho "scancel $*" >> %s/scancel.log\n' "$SL" > $SL/scancel
printf '#!/bin/sh\nprintf "Project: project_XXXXXXX\\nBilling units      Budget        Used      Remain\\nCPU BU:            999999           4      999995\\n"\n' > $SL/csc-projects
chmod +x $SL/sbatch $SL/squeue $SL/scancel $SL/csc-projects
export PATH=$SL:$PATH
# six animals of the sheet, as batch old23 (ALL lists them); ALL approved for the test
head -1 config/csc/samples.tsv > "$SB/sheet.tsv"; awk -F'\t' 'NR > 1 && NR <= 7' config/csc/samples.tsv >> "$SB/sheet.tsv"
cp "$SB/sheet.tsv" config/csc/samples.tsv; touch "$TESTS_PASSED_FILE"
mapfile -t SS < <(awk -F'\t' 'NR > 1 {print $1}' config/csc/samples.tsv)
R=results/public_bats_csc
seq_() { awk -v n="$1" -v seed="$2" 'BEGIN{srand(seed); s=""; for(i=0;i<n;i++){s=s substr("ACGT",int(rand()*4)+1,1); if(length(s)==80){print s; s=""}} if(s!="") print s}'; }
k=0
printf 'sample\tbin\tbinner\tcheckm2_tier_now\tcheckm1_score\tbp\tbp_kept\tbp_kept_share\tstatus\tnote\n' > "$SB/replay/replay_bins.tsv"
for S in "${SS[@]}"; do
  k=$((k + 1)); D=$R/samples/$S
  mkdir -p "$D/bins/metabat2" "$D/bins/maxbin2" "$D/bins/concoct/bins"
  c() { echo ">k${k}_$1${2:-}"; seq_ $((20000 + 5000 * k)) "$k$1"; }
  if [ $k -lt 6 ]; then   # the sixth animal has no bins at all, as the 9 animals without bins of the first run
    { c 1 $'\ttotal_depth=12.5'; c 2 $'\ttotal_depth=9.1'; } > "$D/bins/metabat2/bin.1.fa"
    { c 1; c 2; } > "$D/bins/maxbin2/bin.001.fasta"; { c 3; c 4; } > "$D/bins/concoct/bins/7.fa"
  fi
  printf 'method\tbins_found\tbins_50kb_20mb\tused_in_refinement\tstatus\nmetabat2\t1\t1\tyes\tok\nmaxbin2\t1\t1\tyes\tok\nconcoct\t1\t1\tyes\tok\n' > "$D/bins/binners_status.tsv"
  printf 'sample\trun\tsra_file\tsra_bytes\n%s\tSRR0\tSRR0.sra\t1000\n' "$S" > "$D/download.tsv"
  echo '{"summary": {"before_filtering": {"total_reads": 2000000, "total_bases": 300000000}, "after_filtering": {"total_reads": 1900000, "total_bases": 280000000}}}' > "$D/fastp.json"
  { c 1; c 2; c 3; c 4; } > "$D/$S.contigs.fa"
  printf 'contig\tlength\tkraken2_taxid\thost_eukaryotic\nk%s_1\t30000\t0\tno\n' "$k" | gzip -n > "$D/contig_labels.tsv.gz"
  echo "1000000 + 0 primary mapped (52.63% : N/A)" > "$D/flagstat.txt"
  printf 'reads_in\tbases_in\treads_bat_nuc\treads_bat_mt\treads_human_nuc\treads_human_mt\treads_bat_nuc_mapq10\treads_bat_mt_mapq10\treads_human_nuc_mapq10\treads_human_mt_mapq10\treads_unknown_reference\treads_unaligned_mate\treads_hostfree\tbases_hostfree\n1900000\t280000000\t1000\t50\t20\t5\t900\t50\t10\t5\t0\t10\t1898915\t279000000\n' > "$D/host_removal_counts.tsv"
  echo old > "$D/summary_base.tsv"; printf 'sample\tbins\n%s\t2\n' "$S" > "$D/summary.tsv"
  # the stub metaWRAP keeps bin.1 (MetaBAT2) and bin.3 (CONCOCT): two high-quality bins per animal
  [ $k -lt 6 ] && printf '%s\tbin.1\tbinsA\thigh\t70\t1\t1\t1\tunchanged\t\n%s\tbin.3\tbinsC\thigh\t70\t1\t1\t1\tunchanged\t\n' "$S" "$S" >> "$SB/replay/replay_bins.tsv"
  mkdir -p "$SB/backup/benchmarks/public_bats_csc/samples"
  printf 's\th:m:s\n%s.0\tx\n' $((1800 * k)) > "$SB/backup/benchmarks/public_bats_csc/samples/$S.metawrap.tsv"
done
mkdir -p $R/post/ALL/read_supported_taxonomy $R/function/runs resources/plant_marker_gene_trees/references
echo x > resources/plant_marker_gene_trees/references/provenance.tsv
find results -exec touch -h -d '-3 hours' {} +
export OVERLAP_BACKUP=$SB/backup REDO_FREE_FILES_CMD="echo 100000"
SUB=(bash scripts/csc/submit_redo.sh --i-approve ALL --replay "$SB/replay" --groups 3)
REDO_PARTITIONS="small:200:100:0,medium:200:100:0,longrun:200:100:16"; export REDO_PARTITIONS

echo "== 1. --dry before the move"
mkdir -p $R/gtdbtk_set/ALL_g01/out $R/tables/ALL; echo x > $R/samples/${SS[0]}/bins/refined_bins.checkm2.tsv
"${SUB[@]}" --dry > "$SB/dry1.txt" 2>&1 || { cat "$SB/dry1.txt"; fail "--dry exited non-zero"; }
for w in "gtdbtk_set/ALL_g01 exists" "tables/ALL exists" "${SS[0]}: refined_bins.checkm2.tsv still in place"; do
  grep -q "WOULD REFUSE: .*$w" "$SB/dry1.txt" || { cat "$SB/dry1.txt"; fail "no refusal: $w"; }; done
[ ! -s $SL/queue.tsv ] || fail "--dry submitted something"
grep -v -q -- --test-only $SL/sbatch.log && fail "--dry called sbatch without --test-only"
echo "dry before the move: 3 refusals listed, only sbatch --test-only called"
rm -rf $R/gtdbtk_set $R/tables/ALL $R/samples/${SS[0]}/bins/refined_bins.checkm2.tsv

echo "== 2. --dry after the move"
"${SUB[@]}" --dry --plan --iqtree > "$SB/dry2.txt" 2>&1 || { cat "$SB/dry2.txt"; fail "--dry failed"; }
rl=$(sed -n 's/^rules: //p' "$SB/dry2.txt")
[ "$rl" = "csc_function_bin_genes csc_public_bats_summary public_bats_binning_checkm2 public_bats_binning_refinement public_bats_summary_base " ] \
  || { cat "$SB/dry2.txt"; fail "--plan read the rules as '$rl'"; }
echo "--plan: rules read from the Job stats table only: $rl"
grep -q "WOULD REFUSE" "$SB/dry2.txt" && { cat "$SB/dry2.txt"; fail "refusal after the move"; }
PD=$(sed -n 's/^dry run: nothing submitted; plan files in \(.*\) (jobs.tsv.*/\1/p' "$SB/dry2.txt")
[ -s "$PD/jobs.tsv" ] || fail "no plan dir in the --dry output"
grep -E "^  (small|medium|longrun) " "$SB/dry2.txt"
python3 - "$PD" <<'P' || fail "plan structure"
import csv, sys
pd = sys.argv[1]
rd = lambda p: list(csv.DictReader(open(f"{pd}/{p}"), delimiter="\t"))
jobs, smp, grp = rd("jobs.tsv"), rd("samples.tsv"), rd("groups.tsv")
tasks = {}
for j in jobs:
    if j["array"] != "-":
        lines = open(f"{pd}/tasks_{j['key']}.tsv").read().split("\n")[:-1]
        assert int(j["ntasks"]) == len(lines), j
        for i, l in enumerate(lines):
            s = l.split("\t")[0]
            assert s not in tasks, f"{s} in two tasks"
            tasks[s] = f"{j['key']}[{i}]"
assert set(tasks) == {r["sample"] for r in smp}, "not every animal has one task"
ing = [s for g in grp for s in g["samples"].split(",")]
assert sorted(ing) == sorted(tasks), "not every animal in exactly one group"
for g in grp:
    j = next(x for x in jobs if x["key"] == g["key"])
    assert sorted(j["deps"].split(",")) == sorted(tasks[s] for s in g["samples"].split(",")), g["key"]
key = {j["key"]: j for j in jobs}
assert sorted(key["P1"]["deps"].split(",")) == ["F", "T", "TR"] and key["TR"]["deps"] == "-"
assert key["C"]["deps"].split(",") == [g["key"] for g in grp]
assert sorted(key["P2c"]["deps"].split(",")) == ["P2a", "P2b"] and key["P2c"]["partition"] == "small"
print(f"plan: {len(tasks)} animals in {sum(j['array'] != '-' for j in jobs)} arrays, {len(grp)} groups, "
      f"each group waits for exactly its animals' tasks; P1 <- T,F,TR; P2c last (small)")
P

echo "== 3. a partition limit too small"
REDO_PARTITIONS="small:10:100:0,medium:200:100:0,longrun:200:100:16" "${SUB[@]}" > "$SB/over.txt" 2>&1 \
  && fail "accepted a plan over MaxSubmit"
grep -q "REFUSED: over MaxSubmit in: small" "$SB/over.txt" || { cat "$SB/over.txt"; fail "no MaxSubmit refusal"; }
[ ! -s $SL/queue.tsv ] || fail "something was submitted"
echo "over MaxSubmit: refused before any sbatch"
STUB_REFUSE=medium "${SUB[@]}" --dry > "$SB/testonly.txt" 2>&1
grep -q "WOULD REFUSE: sbatch --test-only refuses medium 8c/48G/[0-9]*h (R_medium_t[0-9]*): sbatch: error: stub refusal of medium" "$SB/testonly.txt" \
  || { grep REFUSE "$SB/testonly.txt"; fail "test-only refusal without Slurm's message"; }
echo "sbatch --test-only refusal: listed with Slurm's own message"

echo "== 4. real submission (stub sbatch)"
: > $SL/sbatch.log
"${SUB[@]}" --iqtree > "$SB/submit.txt" 2>&1 || { cat "$SB/submit.txt"; fail "submission failed"; }
tail -1 "$SB/submit.txt"
RPD=$(ls -d $R/run/redo_*/ | tail -1)
python3 - "$RPD" "$SL/sbatch.log" <<'P' || fail "submitted dependencies"
import csv, sys
pd, log = sys.argv[1], sys.argv[2]
ids = dict(l.split("\t") for l in open(f"{pd}/chain_jobs.tsv").read().split("\n") if l)
jobs = list(csv.DictReader(open(f"{pd}/jobs.tsv"), delimiter="\t"))
calls = [l.split("\x1f")[:-1] for l in open(log).read().split("\n") if l and "--test-only" not in l]
assert len(calls) == len(jobs), (len(calls), len(jobs))
for j, a in zip(jobs, calls):
    assert "--kill-on-invalid-dep=yes" in a, j["key"]
    dep = [x for x in a if x.startswith("--dependency=")]
    if j["deps"] == "-":
        assert not dep, j["key"]; continue
    want = []
    for d in j["deps"].split(","):
        if "[" in d:
            k, t = d[:-1].split("[")
            want.append(f"{ids[k].strip()}_{t}")
        else:
            want.append(ids[d].strip())
    assert dep == ["--dependency=afterok:" + ":".join(want)], (j["key"], dep, want)
    assert f"--partition={j['partition']}" in a
print(f"submission: {len(calls)} sbatch calls, every dependency = the ids of its keys, kill-on-invalid-dep everywhere")
P
bash scripts/csc/submit_redo.sh --cancel > /dev/null; [ "$(wc -w < $SL/scancel.log)" -gt 10 ] || fail "--cancel"
: > $SL/queue.tsv

echo "== 5. array tasks here"
export SLURM_CPUS_PER_TASK=2
for t in "$RPD"/tasks_*.tsv; do
  n=$(wc -l < "$t")
  for i in $(seq 0 $((n - 1))); do
    s=$(awk -F'\t' -v i=$i 'NR == i + 1 {print $1}' "$t")
    sed -i "$((i + 1))s/\ttmpdir\t/\t$([ "$s" = "${SS[1]}" ] && echo scratch || echo tmpdir)\t/" "$t"
    TMPDIR=$SB/tmp/job_$s SLURM_ARRAY_TASK_ID=$i bash -c "mkdir -p \$TMPDIR; bash scripts/csc/run_refine_task.sh $t" \
      > "$SB/task_$s.txt" 2>&1 || { tail -30 "$SB/task_$s.txt"; fail "task $s"; }
    tail -1 "$SB/task_$s.txt"
  done
done
for s in "${SS[@]}"; do
  want=2; [ "$s" = "${SS[5]}" ] && want=0
  [ "$(find $R/samples/$s/bins/refined_bins -name '*.fa' | wc -l)" -eq $want ] || fail "$s: not $want refined bins"
  [ -s $R/function/runs/$s/bins/genes.tsv ] || fail "$s: no bin gene calls"
  [ -z "$(ls -A $SB/tmp/job_$s)" ] || fail "$s: work folder left in TMPDIR"
done
grep -q "mode scratch, work folder $SB/work_root/refine/${SS[1]}" "$SB/task_${SS[1]}.txt" || fail "scratch mode not used"
[ ! -e "$SB/work_root/refine/${SS[1]}" ] || fail "scratch work folder left"
t=$(grep -l "^${SS[1]}"$'\t' "$RPD"/tasks_*.tsv); i=$(( $(grep -n "^${SS[1]}"$'\t' "$t" | cut -d: -f1) - 1 ))
if REDO_FREE_FILES_CMD="echo 10" REDO_GUARD_MAX_WAIT=0 SLURM_ARRAY_TASK_ID=$i TMPDIR=$SB/tmp \
   bash scripts/csc/run_refine_task.sh "$t" > "$SB/guard.txt" 2>&1; then fail "guard let a task start with 10 free files"; fi
grep -q "still only 10 files free" "$SB/guard.txt" || { cat "$SB/guard.txt"; fail "no guard message"; }
echo "tasks: ${#SS[@]} animals refined (2 bins each, the animal without bins 0), bin gene calls made, work folders removed; guard stops at 10 free files"

echo "== 6. check A"
G=$(awk -F'\t' 'NR == 2 {print $2 "\t" $3}' "$RPD/groups.tsv")
"$SPY" -I scripts/csc/redo_check.py group "$RPD" ${G%%$'\t'*} ${G#*$'\t'} || fail "check A on good bins"
s=${G#*$'\t'}; s=${s%%,*}; f=$(ls $R/samples/$s/bins/refined_bins/*.fa | tail -1); cp "$f" "$f.keep"
head -2 $(ls $R/samples/$s/bins/refined_bins/*.fa | head -1) >> "$f"
"$SPY" -I scripts/csc/redo_check.py group "$RPD" ${G%%$'\t'*} ${G#*$'\t'} > "$SB/checkA.txt" 2>&1 && fail "check A missed a shared contig"
grep -q "contigs in more than one refined bin" "$SB/checkA.txt" || fail "check A message"; mv "$f.keep" "$f"
echo "check A: passes, and fails on a contig in two bins"

echo "== 7. check B"
mkgt() {  # stand-in GTDB-Tk outputs of every planned group: summaries + bac120 alignment (3 references + its bins)
  python3 - "$RPD" "$@" <<'P'
import csv, gzip, os, sys
pd, mode = sys.argv[1], sys.argv[2:]
R = "results/public_bats_csc"
for n, g in enumerate(csv.DictReader(open(f"{pd}/groups.tsv"), delimiter="\t")):
    o = f"{R}/gtdbtk_set/{g['set']}/out"; os.makedirs(f"{o}/align", exist_ok=True)
    ids = [f"{s}__{l.split()[0]}" for s in g["samples"].split(",")
           for l in open(f"{R}/samples/{s}/bins/refined_bins.checkm2.tsv").read().split("\n")[1:] if l]
    if "dup" in mode and n == 1:
        ids.append(first)
    first = ids[0]
    with open(f"{o}/gtdbtk.bac120.summary.tsv", "w") as h:
        h.write("user_genome\tclassification\n" + "".join(f"{i}\td__Bacteria\n" for i in ids))
    msa = ids[1:] if ("lost" in mode and n == 0) else ids
    with gzip.open(f"{o}/align/gtdbtk.bac120.msa.fasta.gz", "wt") as h:
        for r in ("RS_GCF_1 d__Bacteria", "RS_GCF_2 d__Bacteria", "GB_GCA_3 d__Bacteria") + tuple(msa):
            h.write(f">{r}\nACGT\n")
P
}
rm -rf $R/gtdbtk_set; mkgt
"$SPY" -I scripts/csc/redo_check.py gtdbtk "$RPD" > "$SB/checkB.txt" || { cat "$SB/checkB.txt"; fail "check B on good groups"; }
grep -q "check B: 5 animals with refined bins, 1 without (${SS[5]})" "$SB/checkB.txt" || { cat "$SB/checkB.txt"; fail "animals with/without bins"; }
for m in lost dup extra; do  # (and below: an animal without bins in the replay that now has bins)
  rm -rf $R/gtdbtk_set; mkgt $m; [ $m = extra ] && mkdir -p $R/gtdbtk_set/ALL_g99/out
  "$SPY" -I scripts/csc/redo_check.py gtdbtk "$RPD" > "$SB/checkB_$m.txt" 2>&1 && fail "check B missed: $m"
  sed -n 's/^CHECK FAILED/  failed as it should (&/p' "$SB/checkB_$m.txt" | cut -c1-150
done
rm -rf $R/gtdbtk_set; mkgt; "$SPY" -I scripts/csc/redo_check.py gtdbtk "$RPD" > /dev/null
python3 - "$SB/replay/replay_bins.tsv" "${SS[0]}" <<'P'
import sys
p, s = sys.argv[1], sys.argv[2]
open(p + ".full", "w").write(open(p).read())
open(p, "w").write("".join(l for l in open(p + ".full") if not l.startswith(s + "\t")))
P
cp "$RPD/replay_expect.tsv" "$SB/expect.keep"; awk -F'\t' -v s="${SS[0]}" 'BEGIN{OFS="\t"} $1 == s {$2 = 0; $3 = 0; $4 = 0} 1' "$SB/expect.keep" > "$RPD/replay_expect.tsv"
"$SPY" -I scripts/csc/redo_check.py gtdbtk "$RPD" > "$SB/checkB_new.txt" 2>&1 && fail "check B missed an animal with new bins"
grep -q "with refined bins that had none in the first run" "$SB/checkB_new.txt" || { cat "$SB/checkB_new.txt"; fail "message"; }
cp "$SB/expect.keep" "$RPD/replay_expect.tsv"; mv "$SB/replay/replay_bins.tsv.full" "$SB/replay/replay_bins.tsv"
"$SPY" -I scripts/csc/redo_check.py gtdbtk "$RPD" > /dev/null
echo "check B: passes, fails on an analysis bin missing from the alignment, a genome in two groups, an unplanned folder, an animal with bins that had none"

echo "== 8. check D"
W=$R/post/ALL/bin_phylogeny; mkdir -p $W/work $R/post/ALL/bin_domain_check; echo x > $R/post/ALL/bin_domain_check/bin_domain_check.tsv
n=$(awk -F'\t' 'NR == 2 {print $3}' "$RPD/checks/expected_join.tsv")
{ echo -e "gtdbtk_out\tsequences_added\tsequences_already_present"
  for g in $(awk -F'\t' 'NR > 1 {print $2}' "$RPD/groups.tsv"); do echo -e "$R/gtdbtk_set/$g/out\t1\t0"; done; } > $W/gtdbtk_sets_joined.tsv
python3 -c "import gzip,sys; h=gzip.open(sys.argv[1],'wt'); [h.write(f'>s{i}\nA\n') for i in range(int(sys.argv[2]))]" $W/work/gtdbtk.bac120.msa.fasta.gz "$n"
"$SPY" -I scripts/csc/redo_check.py join "$RPD" || fail "check D on a join of the expected size"
python3 -c "import gzip,sys; h=gzip.open(sys.argv[1],'wt'); [h.write(f'>s{i}\nA\n') for i in range(int(sys.argv[2]) - 1)]" $W/work/gtdbtk.bac120.msa.fasta.gz "$n"
"$SPY" -I scripts/csc/redo_check.py join "$RPD" > /dev/null 2>&1 && fail "check D missed a short join"
echo "check D: passes at $n sequences, fails at $((n - 1))"
echo "ALL REDO CHECKS PASS (sandbox $SB)"
