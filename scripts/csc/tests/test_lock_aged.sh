#!/usr/bin/env bash
# Test scripts/csc/lock_aged.py with a stand-in conda (fake_conda.py) on the rgi case of Roihu, 2026-12-03:
# python 3.13.18, pandas, kiwisolver, libraqm and libzlib too young; older builds for Python 3.14/3.15 (free-threaded)
# exist; rgi 6.0.8 needs samtools 1.22.1, which needs libzlib >= 1.3.2. Needs no internet and no conda.
#   bash scripts/csc/tests/test_lock_aged.sh [python]      (default python3; PyYAML stand-in used if PyYAML is missing)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
PY=${1:-python3}
"$PY" -c "import yaml" 2>/dev/null || export PYTHONPATH=$here/stub_yaml
export FAKE_CONDA_INDEX=$here/rgi_case.json
t=$(mktemp -d); trap 'rm -rf "$t"' EXIT
fail() { echo "FAIL: $*"; exit 1; }

# 1. rgi case: solves, Python stays 3.13 (not free-threaded), only the pin named in the conflict is relaxed
"$PY" "$here/../lock_aged.py" "$here/rgi_case.yaml" --out "$t/lock.txt" --conda "$here/fake_conda.py" | tee "$t/out1"
grep -q '^# python 3.13.17 ' "$t/lock.txt" || fail "python is not 3.13.17"
! grep -Eq 'py31[45]|cp31[45]|cp313t' "$t/lock.txt" || fail "a build for another Python series is in the lock"
grep -q '^# libzlib 1.3.2 h25fd6f3_3 ' "$t/lock.txt" || fail "libzlib did not keep 1.3.2 (older build of the same version)"
grep -q '^# samtools 1.22.1 ' "$t/lock.txt" || fail "samtools 1.22.1 missing"
grep -q 'relaxed libraqm==0.10.3=hb3e0c02_0 -> libraqm==0.10.2' "$t/out1" || fail "libraqm not relaxed to 0.10.2"
grep -q 'kept 4 pin(s): python, pandas, kiwisolver, libzlib' "$t/out1" || fail "other pins were relaxed too"
grep -q "nothing provides harfbuzz that satisfies 'harfbuzz <11'" "$t/out1" || fail "conflict not printed"
awk '/age_days=/{split($NF,a,"="); if (a[2] < 7) bad=1} END{exit bad}' "$t/lock.txt" || fail "package younger than 7 days"

# 2. a conflict that names no pin stops with the conflict instead of relaxing everything
printf 'name: x\nchannels:\n  - conda-forge\ndependencies:\n  - rgi==6.0.8\n  - samtools==1.24\n' > "$t/c.yaml"
if "$PY" "$here/../lock_aged.py" "$t/c.yaml" --out "$t/c.txt" --conda "$here/fake_conda.py" > "$t/out2" 2>&1; then
  fail "case 2 should fail"; fi
grep -q 'names none of the 0 pins' "$t/out2" || { cat "$t/out2"; fail "case 2 wrong message"; }
echo "ALL LOCK_AGED TESTS PASS"
