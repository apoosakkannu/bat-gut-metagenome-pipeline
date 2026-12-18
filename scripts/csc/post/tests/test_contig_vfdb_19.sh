#!/usr/bin/env bash
# Patch 19 on small built trees, standard library, no CSC file read: relative_14.py contig_vfdb (S14m, VFDB hits
# on all screened contigs per animal, per Mb and the diet tests).
# The Kruskal-Wallis values are checked against a second implementation written here (the gamma-series form of
# resistance_v3_tables.py), not against the tested code.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
P=scripts/csc/post
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
# row FILE COL=VAL [COL=VAL ...] (a value may hold spaces: one argument per COL=VAL)
row() { local f=$1; shift; local IFS='|'; awk -F'\t' -v spec="$*" -v out="$OUT" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; n=split(spec,s,"|"); next}
  {m=1; for(k=1;k<=n;k++){split(s[k],kv,"="); if($h[kv[1]]!=kv[2]) m=0} if(m) print $h[out]}' "$f"; }

# ---- shared animals: six animals, three diets, two studies ----------------------------------------------------------
{ printf 'sample\truns\tstudy\tspecies\tdiet\tgbp\n'
  printf 'A1\tSRR1\tP1\tsp1\tfruit\t6\nA2\tA2\tP1\tsp2\tnectar\t6\nA3\tA3\tP1\tsp3\tinsect\t6\n'
  printf 'A4\tA4\tP2\tsp3\tinsect\t6\nA5\tA5\tP1\tsp4\tblood\t6\nA6\tA6\tP2\tsp4\tblood\t6\n'; } > "$W"/samples.tsv
{ printf 'sample\tstudy\tspecies\tdiet_sheet\tdiet\tset_b_mb\tin_all\tin_set_b_20mb\tin_two_studies\n'
  printf 'A1\tP1\tsp1\tfruit\tplant\t200\tyes\tyes\tyes\nA2\tP1\tsp2\tnectar\tplant\t100\tyes\tyes\tyes\n'
  printf 'A3\tP1\tsp3\tinsect\tinsect\t150\tyes\tyes\tyes\nA4\tP2\tsp3\tinsect\tinsect\t50\tyes\tyes\tno\n'
  printf 'A5\tP1\tsp4\tblood\tblood\t21\tyes\tyes\tyes\nA6\tP2\tsp4\tblood\tblood\t10\tyes\tno\tno\n'; } > "$W"/by_animal.tsv
for x in A1 A2 A3 A4 A5 A6; do mkdir -p "$W"/samples/$x; printf 'run\ttotal_bp\tcontigs\n%s\t100000000\t1\n' $x > "$W"/samples/$x/summary.tsv; done

# ---- 1. S14l: lens diet tests ---------------------------------------------------------------------------------------
# Kept bins: A1 x2, A3, A4, A5; A2 and A6 none (0). vfdb per animal: 30 0 4 6 5 0.

# ---- S14m: VFDB hits on all screened contigs ------------------------------------------------------------------------
# vfdb_genes_bacteria_only per animal: A1 2 + 3 = 5 (; and , both split), A2 0 (a hit only in the all-contigs column),
# A3 1, A4 4, A5 2, A6 0 (no row). SRR9 is not an animal (2 hits, log only). vfdb_genes (check): 6 0+1 1 4 2 0 = 14.
{ printf 'run_accession\tcontig\tbin\tvfdb_genes\tvfdb_genes_bacteria_only\n'
  printf 'SRR1\tk1\tb1\ta;b;x\ta;b\nSRR1\tk2\t\tc,d;e\tc,d;e\nA2\tk3\t\ty\t\nA3\tk4\t\tf\tf\n'
  printf 'A4\tk5\tb1\tg;h;i;j\tg;h;i;j\nA5\tk6\t\tk;l\tk;l\nSRR9\tk7\t\tm;n\tm;n\nA3\tk8\t\t\t\n'; } > "$W"/contigs.tsv
SET='{"min_mb":20,"n_perm":999,"seed":1}'
$PY -I $P/relative_14.py contig_vfdb "$W"/contigs.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$W"/o1 > "$W"/o1.log
T="$W"/o1/vfdb_contigs_by_diet.tsv
$PY -I - "$W"/expected.tsv <<'EOF'
import math, sys
def sf(x, k):
    if x <= 0: return 1.0
    a, x2 = k / 2, x / 2; t = 1.0 / a; s = t
    for n in range(1, 400):
        t *= x2 / (a + n); s += t
        if t < 1e-15: break
    return max(0.0, 1 - math.exp(-x2 + a * math.log(x2) - math.lgamma(a)) * s)
def kw(groups):
    v = sorted((x, g) for g, xs in enumerate(groups) for x in xs); n = len(v); rk = {}; i = 0; tie = 0
    while i < n:
        j = i
        while j + 1 < n and v[j + 1][0] == v[i][0]: j += 1
        for k in range(i, j + 1): rk[k] = (i + j) / 2 + 1
        tie += (j - i + 1) ** 3 - (j - i + 1); i = j + 1
    rs = [0.0] * len(groups)
    for k, (x, g) in enumerate(v): rs[g] += rk[k]
    h = (12 / (n * (n + 1)) * sum(rs[g] ** 2 / len(groups[g]) for g in range(len(groups))) - 3 * (n + 1)) / (1 - tie / (n ** 3 - n))
    return h, sf(h, len(groups) - 1)
vf = {"A1": 5, "A2": 0, "A3": 1, "A4": 4, "A5": 2, "A6": 0}
mb = {"A1": 200, "A2": 100, "A3": 150, "A4": 50, "A5": 21, "A6": 10}
diet = {"A1": "p", "A2": "p", "A3": "i", "A4": "i", "A5": "b", "A6": "b"}
def groups(val, members):
    return [[val[a] for a in members if diet[a] == d] for d in "pib" if any(diet[a] == d for a in members)]
with open(sys.argv[1], "w") as h:
    for name, members in (("all", list(vf)), ("set_b_20mb", ["A1", "A2", "A3", "A4", "A5"]),
                          ("two_studies", ["A1", "A2", "A3", "A5"])):
        for m, val in (("per_animal", vf), ("per_mb", {a: vf[a] / mb[a] for a in vf})):
            H, p = kw(groups(val, members))
            h.write(f"{name}\t{m}\t{H:.4g}\t{p:.4g}\n")
EOF
exp() { awk -F'\t' -v s="$1" -v m="$2" -v c="$3" '$1==s && $2==m {print $c}' "$W"/expected.tsv; }
OUT=total_hits ok "S14m: 12 hits on the animals (SRR9 left out), ; and , both split" '[ "$(row $T row_type=test animal_set=all scale=per_animal)" = 12 ]'
OUT=total_hits_all_contigs ok "S14m: check column vfdb_genes 14 (A1 6, A2 1)" '[ "$(row $T row_type=test animal_set=all scale=per_animal)" = 14 ]'
ok "S14m: the log names the 2 hits on 1 run that is not an animal" 'grep -q "2 hits on 1 runs that are not animals" "$W"/o1.log'
OUT=animals ok "S14m: all 6 animals, 4 with a hit (A2 and A6 count 0)" '[ "$(row $T row_type=test animal_set=all scale=per_animal)" = 6 ] && [ "$(OUT=animals_with_a_hit row $T row_type=test animal_set=all scale=per_animal)" = 4 ]'
OUT=median ok "S14m: plant (fruit + nectar) median per animal 2.5 = (5 + 0) / 2, per Mb 0.0125 = (5/200 + 0) / 2" '[ "$(row $T row_type=diet animal_set=all scale=per_animal diet=plant)" = 2.5 ] && [ "$(row $T row_type=diet animal_set=all scale=per_mb diet=plant)" = 0.0125 ]'
OUT=q1 ok "S14m: insect quartile 1 per animal 1.75 (type 7 of 1 and 4)" '[ "$(row $T row_type=diet animal_set=all scale=per_animal diet=insect)" = 1.75 ]'
OUT=total_hits ok "S14m: diet totals plant 5, insect 5, blood 2" '[ "$(row $T row_type=diet animal_set=all scale=per_mb diet=plant)" = 5 ] && [ "$(row $T row_type=diet animal_set=all scale=per_mb diet=insect)" = 5 ] && [ "$(row $T row_type=diet animal_set=all scale=per_mb diet=blood)" = 2 ]'
for s in all set_b_20mb two_studies; do for m in per_animal per_mb; do
  OUT=H ok "S14m: $s $m H = the second implementation ($(exp $s $m 3))" '[ "$(row $T row_type=test animal_set=$s scale=$m)" = "$(exp $s $m 3)" ]'
  OUT=p_asymptotic ok "S14m: $s $m asymptotic p = the second implementation ($(exp $s $m 4))" '[ "$(row $T row_type=test animal_set=$s scale=$m)" = "$(exp $s $m 4)" ]'
done; done
OUT=df ok "S14m: df 2 with three diets" '[ "$(row $T row_type=test animal_set=all scale=per_mb)" = 2 ]'
OUT=animals ok "S14m: set_b_20mb leaves A6 out (5), two_studies = A1 A2 A3 A5 (4)" '[ "$(row $T row_type=test animal_set=set_b_20mb scale=per_mb)" = 5 ] && [ "$(row $T row_type=test animal_set=two_studies scale=per_mb)" = 4 ]'
ok "S14m: q_bh = BH over the 2 scales of a set; q_bh_all_sets over the 6 test rows" "$PY -I - '$T' <<'EOF'
import csv, sys
def bh(p):
    o = sorted(range(len(p)), key=lambda i: p[i]); q = [0] * len(p); m = 1.0
    for k in range(len(p), 0, -1):
        m = min(m, p[o[k - 1]] * len(p) / k); q[o[k - 1]] = m
    return q
t = [x for x in csv.DictReader(open(sys.argv[1]), delimiter='\t') if x['row_type'] == 'test']
good = len(t) == 6
for s in ('all', 'set_b_20mb', 'two_studies'):
    r = [x for x in t if x['animal_set'] == s]
    good &= all(abs(float(x['q_bh']) - q) <= 1e-3 * q for x, q in zip(r, bh([float(x['p_asymptotic']) for x in r])))
good &= all(abs(float(x['q_bh_all_sets']) - q) <= 1e-3 * q for x, q in zip(t, bh([float(x['p_asymptotic']) for x in t])))
sys.exit(0 if good else 1)
EOF"
ok "S14m: rows = 3 sets x 2 scales x (3 diets + all + test) = 30" '[ $(($(wc -l < $T) - 1)) = 30 ]'
ok "S14m: a missing column stops the step" '! $PY -I $P/relative_14.py contig_vfdb "$W"/samples.tsv "$W"/by_animal.tsv "$W"/samples.tsv "$W"/samples "$SET" "$W"/o2 > /dev/null 2>&1'

[ $fail = 0 ] && echo "all checks passed" || { echo "some checks failed (work dir $W)"; exit 1; }
