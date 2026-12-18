#!/usr/bin/env bash
# Install the tools CSC does not provide as Tykky environments (one squashfs image + wrapper scripts each, a few
# hundred files per environment, well under the projappl file quota). Run once on a Roihu login node.
#   bash scripts/csc/build_software.sh            # all environments of TYKKY_ENVS (config/csc/route.env)
#   bash scripts/csc/build_software.sh kma rgi    # only these
# Environments with an exact lock (envs/csc/<name>.linux-64.pin.txt, copied from the base pipeline where the
# version did not change) install that lock through envs/csc/<name>.yaml (every package with its build). rgi is one of
# these since 2026-12-03: RGI 6.0.3 and ARGs-OAP 3.2.4, the base pipeline's locks as they are (rgi: the 6.0.8 solve
# failed on Roihu; args_oap: Anbu's decision, results comparable with the base pipeline). For the three new
# versions (kma 1.7.1, genomad 1.13.0, metabat2 2.18 build h38e344b_2) the lock was made on Roihu with
# scripts/csc/lock_aged.py (committed 2026-12-03); a tool without a lock is solved here first and installed the same way. The 7-day package-age gate is kept,
# but the solve never ends on a package younger than 7 days: each too-young package is pinned to an older build of the
# same version, else an older version, within the Python series of the first solve, and only pins named in a solver
# conflict are relaxed (details in lock_aged.py; test: scripts/csc/tests/test_lock_aged.sh). The new lock,
# envs/csc/<name>.linux-64.pin.txt, lists every package with its age: send it to pipeline to commit to the branch.
# A tool that fails does not stop the others; a summary of installed and failed tools comes at the end, and the log
# of each tool is in logs/public_bats_csc/build_software/<name>.log. metabat2 is built first (it blocks the tests).
#   bash scripts/csc/build_software.sh metabat2 kma genomad args_oap   (all four have a committed lock now)
#   bash scripts/csc/build_software.sh virulencefinder   (2026-12-04, no lock yet: solved here with the 7-day gate like
#       kma or genomad; send envs/csc/virulencefinder.linux-64.pin.txt to pipeline)
# metaWRAP: CheckM 1.0.12 inside it writes its data path into the package (`checkm data setRoot`); the image is
# read-only, so the path of that file is recorded here and run_sample.sh binds a writable copy over it.
# Modules: `module purge`, then only tykky/0.6.0 (TYKKY_MODULE; installed on Roihu: 0.4.3, 0.5.0, 0.5.2, 0.6.0).
# UNTESTED: Tykky on Roihu could not be tried from the workstation.
source "$(dirname "$0")/common.sh"
set +e -uo pipefail          # common.sh sets -e; here one failing tool must not stop the others
cd "$TOP"
module purge
module load "$TYKKY_MODULE" || { module load "$BIOAPPS" "$TYKKY_MODULE" || die "cannot load $TYKKY_MODULE"; }
mkdir -p "$ENV_ROOT" logs/public_bats_csc/build_software
PY=$ENV_ROOT/snakemake/bin/python

build_one() {  # <name>: lock if needed, then install with Tykky; non-zero exit on any failure
  set -euo pipefail
  local name=$1 yml=envs/csc/$1.yaml lock=envs/csc/$1.linux-64.pin.txt dest=$ENV_ROOT/$1 tmp post
  [ -f "$yml" ] || { echo "no $yml"; return 1; }
  [ -e "$dest/.done" ] && { echo "skip $name (installed)"; return 0; }
  tmp=$(mktemp -d)
  if [ ! -f "$lock" ]; then
    [ -x "$PY" ] || { echo "no $PY: build snakemake first"; return 1; }
    echo "== $name: solving a lock, no package younger than 7 days (scripts/csc/lock_aged.py)"
    "$PY" -I scripts/csc/lock_aged.py "$yml" --out "$tmp/lock.txt" || { echo "$name: no lock, nothing installed"; return 1; }
    cp "$tmp/lock.txt" "$lock"
    echo "   new lock with package ages: $lock (send it to pipeline to commit)"
  fi
  if ! grep -q '^name: csc_' "$yml" || ! grep -q '::' "$yml"; then
    "$PY" -I scripts/csc/lock_to_yaml.py "$lock" "csc_$name" > "$tmp/exact.yaml"; yml=$tmp/exact.yaml
  fi
  echo "== $name -> $dest"
  rm -rf "$dest"
  post=""
  if [ "$name" = metawrap ]; then
    post='python -c "import checkm, os; print(os.path.join(os.path.dirname(checkm.__file__), \"DATA_CONFIG\"))" > $env_root/checkm_data_config_path.txt'
  fi
  if [ -n "$post" ]; then
    conda-containerize new --mamba --prefix "$dest" --post-install <(echo "$post") "$yml"
  else
    conda-containerize new --mamba --prefix "$dest" "$yml"
  fi
  touch "$dest/.done"
  echo "   files: $(find "$dest" | wc -l)"
}

names=(${*:-$TYKKY_ENVS})
order=(); for n in "${names[@]}"; do [ "$n" = metabat2 ] && order+=("$n"); done
for n in "${names[@]}"; do [ "$n" = metabat2 ] || order+=("$n"); done
ok=(); failed=()
for name in "${order[@]}"; do
  log=logs/public_bats_csc/build_software/$name.log
  # not inside if/||: there `set -e` would be switched off for build_one
  ( build_one "$name" ) > >(tee "$log") 2>&1; rc=$?
  sleep 1   # let tee finish writing
  if [ $rc -eq 0 ]; then ok+=("$name"); else failed+=("$name"); fi
done
echo
echo "== summary: ${#ok[@]} installed or already there, ${#failed[@]} failed"
for n in "${ok[@]}"; do echo "   installed  $n"; done
for n in "${failed[@]}"; do echo "   FAILED     $n   (log: logs/public_bats_csc/build_software/$n.log)"; done
new=$(git status --porcelain envs/csc/*.linux-64.pin.txt 2>/dev/null | awk '{print $2}' | tr '\n' ' ')
[ -n "$new" ] && echo "   new lock files to send to Default: $new"
echo "Tykky environments under $ENV_ROOT; scripts/csc/run_*.sh put their bin/ folders on PATH."
[ ${#failed[@]} -eq 0 ]
