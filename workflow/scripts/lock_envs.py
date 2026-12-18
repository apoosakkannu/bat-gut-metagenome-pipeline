#!/usr/bin/env python3
"""Solve each envs/<name>.yaml and export an explicit lock file next to it.

The lock is written as envs/<name>.linux-64.pin.txt, the file name Snakemake
uses automatically to build that environment from exact package URLs and md5
checksums instead of re-solving. Solving uses `conda create --dry-run` with
an empty package cache, so nothing is installed and no tool is run.

Every package in a lock must be at least --min-age-days old (the package-age
gate). Envs that fail to solve or contain a too-new package get no lock file
and are listed in the summary.

Usage (on a machine with conda):
    python workflow/scripts/lock_envs.py --envs-dir envs --report <tsv> [names...]
"""

import argparse
import datetime as dt
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import yaml

PLATFORM = "linux-64"


def solve(env_file, conda, min_age_days):
    spec = yaml.safe_load(env_file.read_text())
    channels = [c for c in spec["channels"] if c != "nodefaults"]
    deps = spec["dependencies"]
    cmd = [conda, "create", "--dry-run", "--json", "--yes", "--name", f"lock-{env_file.stem}",
           "--override-channels", "--strict-channel-priority"]
    for channel in channels:
        cmd += ["--channel", channel]
    cmd += deps
    with tempfile.TemporaryDirectory() as pkgs:
        env = dict(os.environ, CONDA_PKGS_DIRS=pkgs, CONDA_SUBDIR=PLATFORM)
        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    try:
        data = json.loads(result.stdout)
    except json.JSONDecodeError:
        return None, f"no JSON from conda (exit {result.returncode}): {result.stderr.strip()[-500:]}"
    if not data.get("success"):
        message = data.get("message") or data.get("error") or "solve failed"
        return None, " ".join(str(message).split())[:800]

    fetch = {p["name"]: p for p in data["actions"].get("FETCH", [])}
    link = data["actions"].get("LINK", [])
    now_ms = dt.datetime.now(dt.timezone.utc).timestamp() * 1000
    lines, too_new = [], []
    for pkg in link:
        record = fetch.get(pkg["name"])
        if record is None:
            return None, f"{pkg['name']} missing from FETCH (package cache not empty?)"
        age_days = (now_ms - record.get("timestamp", 0)) / 86_400_000
        if record.get("timestamp") and age_days < min_age_days:
            too_new.append(f"{record['name']}={record['version']} ({age_days:.1f} d)")
        lines.append(f"{record['url']}#{record['md5']}")
    if too_new:
        return None, "package-age gate: " + ", ".join(too_new)
    header = [
        "# Explicit lock exported by workflow/scripts/lock_envs.py",
        f"# source: {env_file.name}",
        f"# solved_utc: {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
        f"# platform: {PLATFORM}",
        "@EXPLICIT",
    ]
    return "\n".join(header + lines) + "\n", f"{len(lines)} packages"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--envs-dir", type=Path, default=Path("envs"))
    parser.add_argument("--conda", default="conda")
    parser.add_argument("--min-age-days", type=float, default=7)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("names", nargs="*")
    args = parser.parse_args()

    files = sorted(args.envs_dir.glob("*.yaml"))
    if args.names:
        files = [f for f in files if f.stem in args.names]
    rows, failed = [], []
    for env_file in files:
        lock, note = solve(env_file, args.conda, args.min_age_days)
        status = "ok" if lock else "FAILED"
        if lock:
            (args.envs_dir / f"{env_file.stem}.{PLATFORM}.pin.txt").write_text(lock)
        else:
            failed.append(env_file.stem)
        rows.append(f"{env_file.stem}\t{status}\t{note}")
        print(rows[-1], flush=True)
    args.report.write_text("env\tstatus\tnote\n" + "\n".join(rows) + "\n")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
