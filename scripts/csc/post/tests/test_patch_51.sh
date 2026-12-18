#!/usr/bin/env bash
# Patch 51 (Anbu, 18 December), no CSC file read: Supplementary Figure S1's caption reads "(C) Analysed bins per sample
# (bacterial bins of high and medium quality)", only with patch 49's analysis_set_columns (the bins patch 50 counts);
# figure, axis label, the rest of the caption and the other check rows unchanged. Runs test_patch_50.sh for the fixture.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }
NEW="(C) Analysed bins per sample (bacterial bins of high and medium quality) on a symmetric log axis"
KEEP_DIR="$W/p50" bash "$HERE/test_patch_50.sh" > "$W/p50.log" 2>&1
ok "patch 50's checks still pass" 'grep -q "^all patch 50 checks passed$" "$W/p50.log"'
C="$W/p50/new/s1.txt"
ok "caption contains the panel C wording" 'grep -qF "$NEW" "$C"'
ok "the wording is there once, and no other '(C)' sentence" '[ "$(grep -oF "(C) " "$C" | wc -l)" = 1 ] && [ "$(grep -oF "$NEW" "$C" | wc -l)" = 1 ]'
ok "check file: the caption row says yes" \
  'grep -qP "^caption contains .\(C\) Analysed bins per sample \(bacterial bins of high and medium quality\) on.\tyes\tyes\tyes$" "$W/p50/new/check.tsv"'
ok "without analysis_set_columns the caption keeps patch 50's text and gets no caption row" \
  '! grep -qF "bacterial bins of high" "$W/p50/old/s1.txt" && grep -qF "(C) Analysed bins per sample on a symmetric log axis" "$W/p50/old/s1.txt" && ! grep -q "^caption contains" "$W/p50/old/check.tsv"'
ok "the figure is patch 50's: bacterial drawing identical (axis label unchanged)" 'cmp -s "$W/p50/new/s1.png" "$W/p50/bact/s1.png"'
[ $fail = 0 ] && echo "all patch 51 checks passed" || { echo "SOME CHECKS FAILED"; tail -30 "$W/p50.log"; exit 1; }
