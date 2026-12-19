#!/usr/bin/env bash
# Patch 13: the partition of submit_post.sh. A copy of the repository in a temporary folder; sbatch and csc-projects are
# fakes, so nothing is submitted. Checks: default longrun (POST_PARTITION of route.env), POST_PARTITION=<name> and
# --partition <name> override it, --work-dir is refused, and the patch 11 resources row gives 2 cores, 16 GB, 2 h.
#   bash scripts/csc/tests/test_submit_post_partition.sh
set -euo pipefail
TOP=$(cd "$(dirname "$0")/../../.." && pwd)
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
R=$W/repo; FB=$W/bin; mkdir -p "$R" "$FB"
cp -r "$TOP/scripts" "$TOP/config" "$R/"
touch "$R/config/csc/tests_passed.txt"
printf '#!/bin/sh\necho "$@" >> %s/sbatch.log\necho 4242\n' "$W" > "$FB/sbatch"
printf '#!/bin/sh\nprintf "Project: project_2023029\\nBilling units      Budget        Used      Remain\\nCPU BU:            999999           4      999995\\n"\n' > "$FB/csc-projects"
chmod +x "$FB"/*
sed -i "s|^CSC_PROJECTS_CMD=.*|CSC_PROJECTS_CMD=$FB/csc-projects|" "$R/config/csc/route.env"
export PATH=$FB:$PATH
n=0; fail=0
check() { n=$((n + 1)); if [ "$2" = "$3" ]; then echo "ok $n $1"; else echo "FAIL $n $1: got '$2', expected '$3'"; fail=1; fi; }
last() { tail -1 "$W/sbatch.log" | grep -o -- "$1" | head -1; }
cd "$R"
unset POST_PARTITION
bash scripts/csc/submit_post.sh ALL post_paper_tables_11 --i-approve ALL > /dev/null
check "default partition" "$(last 'partition=[a-z]*')" "partition=longrun"
check "patch 11 resources" "$(last '\-\-cpus-per-task [0-9]* --mem [0-9]*G --time [0-9:]*')" "--cpus-per-task 2 --mem 16G --time 2:00:00"
POST_PARTITION=small bash scripts/csc/submit_post.sh ALL post_paper_tables_11 --i-approve ALL > /dev/null
check "POST_PARTITION=small" "$(last 'partition=[a-z]*')" "partition=small"
bash scripts/csc/submit_post.sh ALL post_paper_tables_11 --i-approve ALL --partition medium > /dev/null
check "--partition medium" "$(last 'partition=[a-z]*')" "partition=medium"
check "three jobs submitted" "$(grep -c . "$W/sbatch.log")" "3"
rc=0; bash scripts/csc/submit_post.sh ALL post_paper_tables_11 --i-approve ALL --work-dir /x > /dev/null 2>&1 || rc=$?
check "--work-dir refused" "$rc" "1"
[ $fail -eq 0 ] && echo "all $n checks passed" || { echo "FAILED"; exit 1; }
