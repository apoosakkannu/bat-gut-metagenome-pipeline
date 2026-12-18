#!/usr/bin/env bash
# Broker of scripts/csc/bin/hostexec, started by scripts/csc/bin/snakemake in the job shell (outside every container)
# while Snakemake runs. usage: hostexec_broker.sh <folder>
# Every 0.5 s: each new request <folder>/req.*/ (cmd.sh complete when `go` exists) runs as its own process group in the
# job shell, with stdin /dev/null and stdout/stderr into the request's FIFOs; its exit code goes to rc. A request whose
# caller got TERM/INT/HUP (`kill`) has its process group stopped (TERM, KILL after 30 s). Ends when <folder>/stop
# exists (Snakemake ended); then every tool still running is stopped and `alive` is removed.
set -uo pipefail
d=$1
export PATH="$(cd "$(dirname "$0")" && pwd)/bin:$PATH"   # cmd.sh runs `hostexec <tool>` (outside: the real tool)
touch "$d/alive"
trap 'rm -f "$d/alive"; for f in "$d"/req.*/pid; do [ -e "$f" ] && kill -TERM -- -"$(cat "$f")" 2>/dev/null; done' EXIT
run_one() {  # <request folder>
  local q=$1 p rc
  setsid bash "$q/cmd.sh" < /dev/null > "$q/out" 2> "$q/err" & p=$!
  echo "$p" > "$q/pid"
  wait "$p"; rc=$?
  echo "$rc" > "$q/rc.tmp"; mv "$q/rc.tmp" "$q/rc"
}
stop_one() {  # <request folder>
  local p; p=$(cat "$1/pid" 2>/dev/null) || return 0
  [ -e "$1/stopping" ] && return 0; touch "$1/stopping"
  kill -TERM -- -"$p" 2>/dev/null
  ( sleep 30; kill -KILL -- -"$p" 2>/dev/null ) &
}
while [ ! -e "$d/stop" ]; do
  for g in "$d"/req.*/go; do
    [ -e "$g" ] || continue
    q=${g%/go}; mv "$g" "$q/taken" 2>/dev/null || continue
    run_one "$q" &
  done
  for t in "$d"/req.*/taken; do
    [ -e "$t" ] || continue
    q=${t%/taken}; [ -e "$q/rc" ] && continue
    [ -e "$q/kill" ] && stop_one "$q"
  done
  sleep 0.5
done
