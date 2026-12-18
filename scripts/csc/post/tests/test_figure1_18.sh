#!/usr/bin/env bash
# Patch 18 (figure1_18.py) on a built five-bin tree, standard library, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
S=scripts/csc/post/figure1_18.py
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
T=$'\t'
# Selected bins a1..a4 (cluster c1: a1 representative, a2 and a3 tips without species match, a4 not a tip),
# b1 (cluster c2, alone) and d1, d2 (cluster c3: d1 representative and tip, d2 not a tip).
{ echo bin_id; printf '%s\n' a1 a2 a3 a4 b1 d1 d2; } > "$W"/selected.tsv
{ echo "cluster${T}cluster_size${T}bin_id${T}is_representative"
  for b in a1:yes a2:no a3:no a4:no; do echo "c1${T}4${T}${b%:*}${T}${b#*:}"; done
  echo "c2${T}1${T}b1${T}yes"; echo "c3${T}2${T}d1${T}yes"; echo "c3${T}2${T}d2${T}no"; } > "$W"/clusters.tsv
{ echo "bin_id${T}cluster${T}cluster_size"; for b in a1 a2 a3; do echo "$b${T}c1${T}4"; done
  echo "b1${T}c2${T}1"; echo "d1${T}c3${T}2"; } > "$W"/tips.tsv
# Clade gA holds a1..a3 and a reference (old sum 12); gB = b1 (1); gD = d1 (2), a family clade.
{ echo "tip${T}clade_label${T}clade_level${T}n_bins${T}members"
  echo "g__A${T}A${T}genus${T}12${T}a1;a2;a3;GCF_1"; echo "g__B${T}B${T}genus${T}1${T}b1"
  echo "f__D${T}D${T}family${T}2${T}d1"; } > "$W"/clades.tsv
{ echo "number${T}tip${T}label${T}note${T}bin_tips${T}n_bins"; echo "1${T}g__A${T}A x${T}${T}a1;a2${T}8"; } > "$W"/co.tsv
echo '{"circular": {"label_min_bins": 3}}' > "$W"/circ.json
SET='{"label_genera": {"min": 1, "max": 1}, "label_min_bins": null}'
$PY -I $S recount "$W"/clades.tsv "$W"/co.tsv "$W"/tips.tsv "$W"/clusters.tsv "$W"/selected.tsv "$W"/circ.json "$SET" \
  "$W"/o_clades.tsv "$W"/o_co.tsv "$W"/o_circ.json "$W"/o_thr.tsv > "$W"/log 2>&1
col() { awk -F'\t' -v t="$2" -v c="$3" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==t{print $h[c]}' "$1"; }
ok "clade A = a1..a4 (4, was 12)" '[ "$(col "$W"/o_clades.tsv g__A n_bins)" = 4 ]'
ok "clade B = 1" '[ "$(col "$W"/o_clades.tsv g__B n_bins)" = 1 ]'
ok "clade D = d1 + d2" '[ "$(col "$W"/o_clades.tsv f__D n_bins)" = 2 ]'
ok "total = 7 selected bins" 'grep -q "clade n_bins total 7 (cluster-size sum was 15)" "$W"/log'
ok "call-out 1 = a1 (with a4) + a2 = 3" '[ "$(col "$W"/o_co.tsv 1 n_bins)" = 3 ]'
ok "S2c keeps its six columns" '[ "$(head -1 "$W"/o_co.tsv)" = "number${T}tip${T}label${T}note${T}bin_tips${T}n_bins" ]'
ok "N = 2 names one genus clade (A 4, B 1)" '[ "$($PY -c "import json;print(json.load(open(\"$W/o_circ.json\"))[\"circular\"][\"label_min_bins\"])")" = 2 ]'
# A selected bin whose cluster has no tip must stop the step.
printf 'x1\n' >> "$W"/selected.tsv; echo "c9${T}1${T}x1${T}yes" >> "$W"/clusters.tsv
ok "a cluster without a tip stops" '! $PY -I $S recount "$W"/clades.tsv "$W"/co.tsv "$W"/tips.tsv "$W"/clusters.tsv "$W"/selected.tsv "$W"/circ.json "$SET" "$W"/x1 "$W"/x2 "$W"/x3 "$W"/x4 >/dev/null 2>&1'
# Diet merge and the call-out filter.
{ echo "tip${T}tip_kind${T}host_group"; echo "a1${T}bin${T}fruit"; echo "a2${T}bin${T}nectar"; echo "b1${T}bin${T}blood"
  echo "GCF_1${T}reference${T}"; } > "$W"/ann.tsv
D='{"diet_merge": {"fruit": "plant", "nectar": "plant"}, "hosts": [{"host": "plant"}, {"host": "blood"}], "callouts": ["Vibrio cholerae", "Lonsdalea populi"], "circular": {"rim_stagger_deg": 2}}'
$PY -I $S annotation "$W"/ann.tsv "$D" "$W"/o_ann.tsv > /dev/null
ok "fruit and nectar -> plant" '[ "$(cut -f3 "$W"/o_ann.tsv | tr "\n" ,)" = "host_group,plant,plant,blood,," ]'
echo '{"circular": {"callouts": [{"label": "L", "species": "Lonsdalea populi"}, {"label": "E", "species": "Erwinia aphidicola"}, {"label": "V", "species": "Vibrio cholerae"}], "callout_offset": [1], "rim_range_labels": [[1, 2]]}}' > "$W"/c.json
$PY -I $S callouts "$W"/c.json "$D" "$W"/o_c.json
ok "call-outs kept in the asked order, all offset" '$PY -c "import json;c=json.load(open(\"$W/o_c.json\"))[\"circular\"];assert [x[\"label\"] for x in c[\"callouts\"]]==[\"V\",\"L\"] and c[\"callout_offset\"]==[1,2] and c[\"rim_range_labels\"]==[] and c[\"rim_stagger_deg\"]==2"'
ok "a missing call-out stops" '! $PY -I $S callouts "$W"/c.json "{\"callouts\": [\"Nope\"], \"hosts\": []}" "$W"/x.json 2>/dev/null'
exit $fail
