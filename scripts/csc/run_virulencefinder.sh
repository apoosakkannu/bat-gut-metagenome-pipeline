#!/usr/bin/env bash
# One CGE VirulenceFinder run (one database of virulencefinder_db) on one FASTA, at the tool's default cut-offs
# (identity >= 90 %, coverage >= 60 % of the database sequence: -t 0.90 -l 0.60), with extended output (-x).
# usage: run_virulencefinder.sh <fasta> <virulencefinder_db folder> <database prefix, e.g. virulence_ecoli> <out dir>
# VirulenceFinder 3.2.1 is a Python module of the Tykky environment `virulencefinder`; its bin folder has no
# virulencefinder(.py) program. The call is the one Anbu ran on a Roihu login node (2026-12-04):
#   $E/python -m virulencefinder -ifa <fasta> -o <out> -tmp <tmp> -p <db folder> -d <prefix> -t 0.90 -l 0.60 -x -b $E/blastn
# with E=$ENV_ROOT/virulencefinder/bin, started through scripts/csc/bin/hostexec (outside the Snakemake container).
# The result read by scripts/csc/virulencefinder_hits.py is <out dir>/data.json.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=/dev/null
source "$here/../../config/csc/route.env"
FA=$1; DB=$2; P=$3; OUT=$4
E=$ENV_ROOT/virulencefinder/bin
mkdir -p "$OUT/tmp"
cmd=("$E/python" -m virulencefinder -ifa "$FA" -o "$OUT" -tmp "$OUT/tmp" -p "$DB" -d "$P" -t 0.90 -l 0.60 -x -b "$E/blastn")
echo "hostexec ${cmd[*]}"
"$here/bin/hostexec" "${cmd[@]}"
[ -s "$OUT/data.json" ] || { echo "run_virulencefinder.sh: no $OUT/data.json after the run" >&2; exit 1; }
rm -rf "$OUT/tmp"
