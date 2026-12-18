#!/usr/bin/env bash
# Test scripts/csc/virulencefinder_hits.py against the real VirulenceFinder 3.2.1 output format (Anbu's run on Roihu,
# 2026-12-04; fixtures and their origin: scripts/csc/tests/virulencefinder_hits/README.md). No tool, no database.
#   bash scripts/csc/tests/test_virulencefinder_hits.sh [python]      (default python3; standard library only)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
F=$here/virulencefinder_hits
P=$here/../virulencefinder_hits.py
PY=${1:-python3}
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
fail() { echo "FAIL: $*"; exit 1; }
row() { awk -F'\t' -v n="$2" 'NR==n+1' "$1"; }
HEAD=$'contig\tstart\tend\tdatabase\tspecies_group\tgene\tidentity_pct\tcoverage_pct\taccession\tprotein_function\tpasses_identity90_coverage80'

# 1. one hit (the real data.json): every field from the JSON
"$PY" -I "$P" "$t/one.tsv" "$F/one_hit/virulence_ecoli" | grep -q '^1 VirulenceFinder hits from 1 ' || fail "one_hit: not 1 hit"
[ "$(head -1 "$t/one.tsv")" = "$HEAD" ] || fail "header changed"
[ "$(row "$t/one.tsv" 1)" = $'AslA:1:CP022686\t1\t1656\tvirulence_ecoli\tEscherichia coli\tAslA\t100.0\t100.0\tCP022686\t\t1' ] \
  || fail "one_hit row: $(row "$t/one.tsv" 1)"

# 2. the JSON row agrees with the same run's results_tab.tsv (gene, identity, contig, position, accession; coverage =
#    query / template length, the table has no coverage column)
"$PY" -I - "$F/one_hit/virulence_ecoli/results_tab.tsv" "$t/one.tsv" <<'PY' || fail "data.json and results_tab.tsv disagree"
import csv, sys
tab = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
hit = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
assert len(tab) == len(hit) == 1, (len(tab), len(hit))
a, b = tab[0], hit[0]
q, l = (float(x) for x in a["Query / Template length"].split("/"))
s, e = a["Position in contig"].split("..")
assert (a["Database"], a["Virulence factor"], a["Contig"], s, e, a["Accession number"]) == \
       (b["database"], b["gene"], b["contig"], b["start"], b["end"], b["accession"]), (a, b)
assert float(a["Identity"]) == float(b["identity_pct"]) and round(100 * q / l, 2) == float(b["coverage_pct"]), (a, b)
PY

# 3. no hit: results empty, missing, or a text instead of hits -> header only, step succeeds
for c in no_hit_empty no_hit_missing no_hit_string; do
  "$PY" -I "$P" "$t/$c.tsv" "$F/$c/virulence_ecoli" | grep -q '^0 VirulenceFinder hits ' || fail "$c: not 0 hits"
  [ "$(cat "$t/$c.tsv")" = "$HEAD" ] || fail "$c: table is not the header alone"
done

# 4. contig name with colons (and words after it, as in MEGAHIT headers): kept whole up to the first space
"$PY" -I "$P" "$t/colon.tsv" "$F/colon_contig/virulence_ecoli" > /dev/null
[ "$(row "$t/colon.tsv" 1 | cut -f1-3)" = $'k141_7:x:2\t1501\t3156' ] || fail "colon_contig: $(row "$t/colon.tsv" 1)"

# 5. one sample = several database runs: hits of one, none of another
"$PY" -I "$P" "$t/two.tsv" "$F/one_hit/virulence_ecoli" "$F/no_hit_empty/virulence_ecoli" | grep -q '^1 VirulenceFinder hits from 2 ' \
  || fail "two runs: not 1 hit from 2"

# 6. a run folder without data.json stops the step (non-zero exit, no table written)
if "$PY" -I "$P" "$t/nojson.tsv" "$F/no_json/virulence_ecoli" 2> "$t/err"; then fail "no_json: exit 0"; fi
grep -q 'no data.json' "$t/err" || fail "no_json: message $(cat "$t/err")"
[ ! -e "$t/nojson.tsv" ] || fail "no_json: table written"

echo "ALL VIRULENCEFINDER_HITS TESTS PASS (6)"
