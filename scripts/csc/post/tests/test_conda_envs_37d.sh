#!/usr/bin/env bash
# Patch 37d: every conda environment named in the post rules points to a file that exists.
# Snakemake resolves a relative conda: path against the folder of the rule file that holds it, so a path that is
# one ../ short only fails when the job starts (CSC job 4101428). Standard library, no CSC file, no network.
#   (a) every conda: directive of scripts/csc/Snakefile_post and scripts/csc/post/rules/*.smk resolves to a file
#   (b) the check is not vacuous: it finds the p37 rules' diamond.yaml and rejects the old, one-level-short path
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=${KEEP_DIR:-$(mktemp -d)}; [ -n "${KEEP_DIR:-}" ] || trap 'rm -rf "$W"' EXIT; mkdir -p "$W"
cd "$TOP"
fail=0; ok() { if eval "$2"; then echo "ok   $1"; else echo "FAIL $1"; fail=1; fi; }

cat > "$W"/conda_paths.py <<'EOF'
"""Print one row per conda: directive: rule file, line, path as written, resolved path, exists yes/no/unparsed."""
import os, re, sys

QUOTED = re.compile(r'^\s*(?:conda:\s*)?(["\'])(.+?)\1\s*(?:#.*)?$')


def directives(path):
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if line.lstrip().startswith("#") or not re.match(r"^\s+conda:", line):
            continue
        rest = line.split("conda:", 1)[1].strip()
        j = i
        if not rest:  # the value is on the next non-blank line
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            rest = lines[j].strip() if j < len(lines) else ""
        m = QUOTED.match(rest)
        yield i + 1, (m.group(2) if m else rest), bool(m)


for f in sys.argv[1:]:
    for line, value, quoted in directives(f):
        if not quoted:
            print(f"{f}\t{line}\t{value}\t-\tunparsed")
            continue
        full = value if os.path.isabs(value) else os.path.normpath(os.path.join(os.path.dirname(f), value))
        print(f"{f}\t{line}\t{value}\t{full}\t{'yes' if os.path.isfile(full) else 'no'}")
EOF

# ---- (a) the shipped post rules -------------------------------------------------------------------------------------
"$PY" "$W"/conda_paths.py scripts/csc/Snakefile_post scripts/csc/post/rules/*.smk > "$W"/shipped.tsv
n=$(wc -l < "$W"/shipped.tsv)
ok "conda: directives found in the post rules ($n)" '[ "$n" -ge 3 ]'
bad=$(awk -F'\t' '$5!="yes"' "$W"/shipped.tsv)
ok "every conda: path of the post rules is an existing file" '[ -z "$bad" ]'
[ -z "$bad" ] || printf '%s\n' "$bad" | sed 's/^/     /'

# ---- (b) not vacuous ------------------------------------------------------------------------------------------------
ok "the three p37 DIAMOND rules resolve to envs/diamond.yaml" \
  '[ "$(awk -F"\t" '\''$1 ~ /p37_plant_pathogen_check.smk$/ && $4=="envs/diamond.yaml" && $5=="yes"'\'' "$W"/shipped.tsv | wc -l)" -eq 3 ]'
mkdir -p "$W"/scripts/csc/post/rules
printf 'rule short:\n    conda:\n        "../../../envs/diamond.yaml"\n    shell: "true"\nrule inline:\n    conda: "../../../../envs/diamond.yaml"\n    shell: "true"\n' \
  > "$W"/scripts/csc/post/rules/x.smk
mkdir -p "$W"/envs; : > "$W"/envs/diamond.yaml
(cd "$W" && "$PY" conda_paths.py scripts/csc/post/rules/x.smk) > "$W"/built.tsv
ok "a path one ../ short is reported missing" '[ "$(awk -F"\t" '\''$2==2{print $5}'\'' "$W"/built.tsv)" = no ]'
ok "an inline conda: value is read and resolved" '[ "$(awk -F"\t" '\''$2==6{print $5}'\'' "$W"/built.tsv)" = yes ]'

[ "$fail" -eq 0 ] && echo "ALL OK" || { echo "SOME CHECKS FAILED"; exit 1; }
