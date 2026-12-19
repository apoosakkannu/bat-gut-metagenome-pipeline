#!/usr/bin/env bash
# Patch 54 (figure1_54.py notes) on a four-row S2c, standard library, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cd "$TOP"
S=scripts/csc/post/figure1_54.py; M=config/csc/post/figure1_54_notes.tsv
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
T=$'\t'
{ echo "number${T}tip${T}label${T}note${T}bin_tips${T}n_bins"
  echo "1${T}g__L${T}Lonsdalea populi${T}plant lens, plant-screen flagged${T}r1__bin.3${T}1"
  echo "2${T}g__E${T}Erwinia aphidicola${T}plant-screen flagged${T}r2__bin.10${T}6"
  echo "4${T}g__V${T}Vibrio cholerae${T}non-toxigenic, no ctx/tcp${T}r2__bin.21${T}1"; } > "$W"/co.tsv
cp "$W"/co.tsv "$W"/before.tsv
$PY -I $S notes $M "$W"/co.tsv > "$W"/log
ok "no old wording left" '! grep -q "plant-screen" "$W"/co.tsv'
ok "call-out 1 keeps its plant lens" 'grep -q "${T}plant lens, close to a plant-pathogen reference genome${T}" "$W"/co.tsv'
ok "Vibrio note unchanged" 'grep -q "${T}non-toxigenic, no ctx/tcp${T}" "$W"/co.tsv'
ok "every other column byte-identical" '[ "$(cut -f1-3,5- "$W"/before.tsv)" = "$(cut -f1-3,5- "$W"/co.tsv)" ]'
ok "a from text in no note stops" '! $PY -I $S notes $M "$W"/co.tsv >/dev/null 2>&1'
grep -q "plant-screen flagged" config/config.yaml && ok "first-MS config still holds the from text" true
exit $fail
