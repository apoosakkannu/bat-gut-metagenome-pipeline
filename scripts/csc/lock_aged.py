"""Solve one envs/csc/<name>.yaml into an explicit lock in which EVERY package is at least --min-age-days old.

Why this way (Anbu 2026-12-03: keep the 7-day rule, but never pick a package younger than 7 days): conda (and the
mamba of Tykky) have no option to ignore packages newer than a date, and filtering the channel index would mean
downloading and rewriting the full conda-forge index. So the solve is repeated: after each `conda create --dry-run`,
every package younger than the cutoff gets a pin, and the environment is solved again. This stops when no package is
too young (lock written) or after --max-rounds (failure, with the reason). Packages named in the YAML itself are never
re-pinned: if one of them is too young, that is reported as a failure.

Rules (Anbu 2026-12-03, after the rgi failure on Roihu):
(a) Pin order for a too-young package: first an older build of the SAME version (newest first), then older versions
    (newest first), and only when every candidate has been tried, `<name><young version>`.
(b) Python series: the first solve fixes the Python minor series (e.g. 3.13) and its kind (normal or free-threaded,
    cp313 vs cp313t). From round 2 on every solve carries `python <series>.*` (and `python_abi <series>.* *_cp<XY>`),
    python / cpython / python-gil / libpython / python_abi are only pinned within that series, and a candidate build
    that is made for another Python (py314, np2py315, cp315t, `python_abi 3.14`, `python >=3.14,<3.15`) is never used.
(c) When a solve fails, only the pins whose package names appear in the solver's conflict message are relaxed (moved
    to their next candidate); the others stay. If the conflict names no pin, or a named pin has no candidate left, it
    stops with the conflict.
(d) The conflict that caused each relaxation is printed.

Output (one file per tool, to commit to the branch): <out> = the explicit lock (@EXPLICIT, one URL#md5 per package,
which conda and scripts/csc/lock_to_yaml.py read), with comment lines: the cutoff, the Python series, the pins and,
before every package, its name, version, build and age in days.
usage: lock_aged.py <envs/csc/name.yaml> --out envs/csc/<name>.linux-64.pin.txt [--conda conda] [--min-age-days 7]
Standard library + PyYAML; run with the Tykky Snakemake Python. Tested with a stand-in conda (scripts/csc/tests/), not
against the live channels (no internet here).
"""
import argparse, datetime as dt, json, os, re, subprocess, sys, tempfile

import yaml

PLATFORM = "linux-64"
DAY_MS = 86_400_000
PY_FAMILY = ("python", "cpython", "python-gil", "libpython", "python_abi")


def run_json(cmd):
    with tempfile.TemporaryDirectory() as pkgs:
        env = dict(os.environ, CONDA_PKGS_DIRS=pkgs, CONDA_SUBDIR=PLATFORM)
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    try:
        return json.loads(r.stdout), r
    except json.JSONDecodeError:
        return None, r


def solve(conda, channels, specs, name):
    """(records, "") on success, (None, conflict text) on failure."""
    cmd = [conda, "create", "--dry-run", "--json", "--yes", "--name", f"lock-{name}", "--override-channels",
           "--strict-channel-priority"]
    for c in channels:
        cmd += ["--channel", c]
    data, r = run_json(cmd + specs)
    if data is None:
        return None, f"no JSON from conda (exit {r.returncode}): {r.stderr.strip()[-2000:]}"
    if not data.get("success"):
        return None, str(data.get("message") or data.get("error") or "solve failed")
    fetch = {p["name"]: p for p in data["actions"].get("FETCH", [])}
    recs = []
    for p in data["actions"].get("LINK", []):
        f = fetch.get(p["name"])
        if f is None:
            return None, f"{p['name']} missing from FETCH (package cache not empty?)"
        recs.append(f)
    return recs, ""


def search(conda, channels, pkg):
    cmd = [conda, "search", "--json", "--override-channels"]
    for c in channels:
        cmd += ["--channel", c]
    data, _ = run_json(cmd + [pkg])
    recs = (data or {}).get(pkg, []) if isinstance(data, dict) else []
    return [x for x in recs if x.get("subdir") in (PLATFORM, "noarch")]


def vkey(v):
    """Rough conda version order: numbers compare as numbers, any letters sort before numbers (1.0a1 < 1.0)."""
    out = []
    for part in re.split(r"[._+-]", str(v)):
        for tok in re.findall(r"\d+|[a-zA-Z]+", part):
            out.append((1, int(tok), "") if tok.isdigit() else (0, 0, tok.lower()))
    return out


def series_of(v):
    m = re.match(r"(\d+)\.(\d+)", str(v))
    return f"{m.group(1)}.{m.group(2)}" if m else None


def py_tag(rec):
    """(series, free_threaded) a build is made for, or None if it does not depend on one Python version."""
    for d in rec.get("depends") or []:
        m = re.match(r"python_abi\s+(\d+\.\d+)(?:\.\*)?\s+\*?_cp\d+(t?)\b", d)
        if m:
            return m.group(1), m.group(2) == "t"
    for d in rec.get("depends") or []:
        m = re.match(r"python\s+>=(\d+\.\d+)(?:\.0)?(?:a0)?,<(\d+\.\d+)", d)
        if m and series_of(m.group(2)) and vkey(m.group(2)) > vkey(m.group(1)):
            a, b = m.group(1).split("."), m.group(2).split(".")
            if a[0] == b[0] and int(b[1]) == int(a[1]) + 1:
                return m.group(1), False
    m = re.search(r"(?:^|[^a-z])(?:np\d+)?(?:py|cp)(\d)(\d{1,2})(t?)(?:[^0-9]|$)", rec.get("build") or "")
    if m:
        return f"{m.group(1)}.{m.group(2)}", m.group(3) == "t"
    return None


def fits_python(rec, py):
    """True if rec can live in the Python series py = (series, free_threaded); py None = not fixed yet."""
    if py is None:
        return True
    series, ft = py
    if rec["name"] in PY_FAMILY:
        if rec["name"] == "python_abi":
            return series_of(rec["version"]) == series and (("t" in rec["build"].split("_cp")[-1]) == ft)
        if series_of(rec["version"]) != series:
            return False
        return bool(re.search(r"cp\d+t\b|_cp\d+t$", rec.get("build") or "")) == ft
    tag = py_tag(rec)
    return tag is None or tag == py


def candidates(conda, channels, young, cutoff_ms, py):
    """Old-enough records for a too-young record, in the order of rule (a)."""
    old = [x for x in search(conda, channels, young["name"])
           if (x.get("timestamp") or 0) <= cutoff_ms and fits_python(x, py)]
    same = sorted((x for x in old if x["version"] == young["version"] and x["build"] != young["build"]),
                  key=lambda x: (x.get("build_number") or 0, x.get("timestamp") or 0), reverse=True)
    lower = sorted((x for x in old if vkey(x["version"]) < vkey(young["version"])),
                   key=lambda x: (vkey(x["version"]), x.get("build_number") or 0, x.get("timestamp") or 0),
                   reverse=True)
    specs = [f"{x['name']}=={x['version']}={x['build']}" for x in same + lower]
    return specs + [f"{young['name']}<{young['version']}"]


def named_in(text, name):
    return re.search(rf"(?<![\w.-]){re.escape(name)}(?![\w-])", text) is not None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("env")
    ap.add_argument("--out", required=True)
    ap.add_argument("--conda", default=os.environ.get("CONDA_CMD", "conda"))
    ap.add_argument("--min-age-days", type=float, default=7)
    ap.add_argument("--max-rounds", type=int, default=25)
    a = ap.parse_args()
    spec = yaml.safe_load(open(a.env))
    channels = [c for c in spec["channels"] if c != "nodefaults"]
    base = [str(d) for d in spec["dependencies"]]
    top = {re.split(r"[=<>!\[ ]", d.split("::")[-1])[0] for d in base}
    now = dt.datetime.now(dt.timezone.utc)
    now_ms = now.timestamp() * 1000
    cutoff_ms = now_ms - a.min_age_days * DAY_MS
    name = os.path.basename(a.env)

    py, guard = None, []          # python series fixed by the first solve; specs added to every later solve
    cands, step, first = {}, {}, {}   # package -> candidate specs, index of the one in use, what the newest solve picked
    notes = []
    for rnd in range(1, a.max_rounds + 1):
        pins = [cands[n][step[n]] for n in cands]
        recs, err = solve(a.conda, channels, base + guard + pins, name)
        if recs is None:
            named = [n for n in cands if named_in(err, n)]
            print(f"round {rnd}: solve failed. Conflict reported by the solver:", flush=True)
            for line in err.strip().splitlines()[:60]:
                print(f"    {line}", flush=True)
            if not named:
                sys.exit(f"FAILED: the conflict names none of the {len(cands)} pins ({', '.join(cands) or 'none'}); "
                         "nothing to relax")
            stuck = [n for n in named if step[n] + 1 >= len(cands[n])]
            if stuck:
                sys.exit(f"FAILED: no candidate left for {', '.join(stuck)} (named in the conflict)")
            for n in named:
                old = cands[n][step[n]]
                step[n] += 1
                notes.append(f"round {rnd}: relaxed {old} -> {cands[n][step[n]]} (named in the conflict)")
                print(f"round {rnd}: relaxed {old} -> {cands[n][step[n]]}", flush=True)
            kept = [n for n in cands if n not in named]
            if kept:
                print(f"round {rnd}: kept {len(kept)} pin(s): {', '.join(kept)}", flush=True)
            continue
        if py is None:
            p = next((r for r in recs if r["name"] == "python"), None)
            if p is not None:
                abi = next((r for r in recs if r["name"] == "python_abi"), None)
                ft = bool(abi and abi["build"].endswith("t")) or bool(re.search(r"cp\d+t\b", p["build"]))
                py = (series_of(p["version"]), ft)
                guard = [f"python {py[0]}.*"]
                if abi is not None:
                    guard.append(f"python_abi {py[0]}.* *_cp{py[0].replace('.', '')}{'t' if ft else ''}")
                print(f"round {rnd}: Python series fixed at {py[0]}{' (free-threaded)' if ft else ''}: "
                      f"{', '.join(guard)}", flush=True)
        young = [r for r in recs if (r.get("timestamp") or 0) > cutoff_ms]
        if not young:
            lines = [
                "# Explicit lock exported by scripts/csc/lock_aged.py (package-age gate: no package younger than "
                f"{a.min_age_days:g} days)",
                f"# source: {name}",
                f"# solved_utc: {now.strftime('%Y-%m-%dT%H:%M:%SZ')}; cutoff: uploaded before "
                f"{dt.datetime.fromtimestamp(cutoff_ms / 1000, dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
                f"# platform: {PLATFORM}; rounds: {rnd}; python series: "
                f"{(py[0] + (' free-threaded' if py[1] else '')) if py else 'none'}",
            ]
            lines += [f"# guard: {g}" for g in guard]
            for n in cands:
                lines.append(f"# pin: {cands[n][step[n]]}  (the newest solve had picked {first[n]}; "
                             f"candidate {step[n] + 1} of {len(cands[n])})")
            lines += [f"# {x}" for x in notes]
            lines.append("@EXPLICIT")
            for r in sorted(recs, key=lambda x: x["name"]):
                age = (now_ms - r["timestamp"]) / DAY_MS if r.get("timestamp") else float("nan")
                lines.append(f"# {r['name']} {r['version']} {r['build']} age_days={age:.1f}")
                lines.append(f"{r['url']}#{r['md5']}")
            open(a.out, "w").write("\n".join(lines) + "\n")
            print(f"OK {len(recs)} packages, {len(cands)} pinned below their newest build, "
                  f"{rnd} round(s) -> {a.out}")
            return
        bad = [r["name"] for r in young if r["name"] in top]
        if bad:
            sys.exit(f"FAILED: package(s) named in {a.env} younger than {a.min_age_days:g} days: {', '.join(bad)}")
        for r in young:
            n = r["name"]
            young_txt = f"{r['version']} {r['build']} ({(now_ms - r['timestamp']) / DAY_MS:.1f} d)"
            if n in cands:   # a pin that still gave a young package (e.g. `<version` let a young older build in)
                if step[n] + 1 >= len(cands[n]):
                    sys.exit(f"FAILED: {n} is still younger than {a.min_age_days:g} days ({young_txt}) after every "
                             "candidate")
                step[n] += 1
            else:
                cands[n], step[n], first[n] = candidates(a.conda, channels, r, cutoff_ms, py), 0, young_txt
            print(f"round {rnd}: {n} {young_txt} -> {cands[n][step[n]]} "
                  f"(candidate {step[n] + 1} of {len(cands[n])})", flush=True)
    sys.exit(f"FAILED: still packages younger than {a.min_age_days:g} days after {a.max_rounds} rounds")


if __name__ == "__main__":
    main()
