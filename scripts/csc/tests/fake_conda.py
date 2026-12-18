#!/usr/bin/env python3
"""Stand-in for `conda` to test scripts/csc/lock_aged.py without the channels (no internet on the workstation).

Answers the two calls lock_aged.py makes, from a small index (FAKE_CONDA_INDEX, JSON: list of records with name,
version, build, build_number, age_days, depends, subdir):
  conda search --json ... <pkg>             -> every record of <pkg>
  conda create --dry-run --json ... <specs> -> a solve: backtracking, newest version first (like conda), every
                                               record's depends must hold; on failure a conflict message in the style
                                               of libmamba that names the packages and specs involved.
Every call is appended to FAKE_CONDA_LOG if set. Match specs: `name`, `name==v`, `name==v=build`, `name<v`,
`name>=a,<b`, `name v.* build*`, `channel::` prefixes.
"""
import fnmatch, json, os, re, sys, time

NOW = time.time() * 1000
D = 86_400_000


def vkey(v):
    out = []
    for part in re.split(r"[._+-]", str(v)):
        for tok in re.findall(r"\d+|[a-zA-Z]+", part):
            out.append((1, int(tok), "") if tok.isdigit() else (0, 0, tok.lower()))
    return out


def parse(spec):
    s = spec.split("::")[-1].strip()
    if " " in s:
        parts = s.split()
        return parts[0], parts[1] if len(parts) > 1 else "", parts[2] if len(parts) > 2 else None
    m = re.match(r"^([A-Za-z0-9_.\-]+)(.*)$", s)
    name, rest = m.group(1), m.group(2)
    if rest.startswith("=="):
        vb = rest[2:].split("=", 1)
        return name, "==" + vb[0], vb[1] if len(vb) > 1 else None
    if rest.startswith("=") and not rest.startswith("=="):
        return name, rest[1:] + ".*", None
    return name, rest, None


def vmatch(v, cons):
    if not cons:
        return True
    for c in cons.split(","):
        m = re.match(r"^(==|>=|<=|!=|<|>)?(.+)$", c.strip())
        op, x = m.group(1), m.group(2)
        if x.endswith(".*") and op in (None, "=="):
            if not (v == x[:-2] or v.startswith(x[:-1])):
                return False
            continue
        x = x.rstrip(".*") if x.endswith(".*") else x
        a, b = vkey(v), vkey(x)
        ok = {None: a == b, "==": a == b, "!=": a != b, ">=": a >= b, "<=": a <= b, "<": a < b, ">": a > b}[op]
        if not ok:
            return False
    return True


def matches(rec, spec):
    name, cons, build = parse(spec)
    return rec["name"] == name and vmatch(rec["version"], cons) and (build is None or fnmatch.fnmatch(rec["build"], build))


def full(r):
    return dict(r, timestamp=int(NOW - r["age_days"] * D), subdir=r.get("subdir", "linux-64"),
                url=f"https://conda.anaconda.org/conda-forge/{r.get('subdir', 'linux-64')}/{r['name']}-{r['version']}-{r['build']}.conda",
                md5="0" * 32, build_number=r.get("build_number", 0), depends=r.get("depends", []))


def solve(index, specs):
    byname = {}
    for r in index:
        byname.setdefault(r["name"], []).append(r)
    for n in byname:
        byname[n].sort(key=lambda r: (vkey(r["version"]), r["build_number"], r["timestamp"]), reverse=True)
    conflicts = []

    def go(todo, chosen, cons):
        # todo: names still to choose; cons: name -> list of (spec, source)
        if not todo:
            return chosen
        n = todo[0]
        if n in chosen:
            return go(todo[1:], chosen, cons)
        tried = False
        for r in byname.get(n, []):
            bad = [(s, src) for s, src in cons.get(n, []) if not matches(r, s)]
            if bad:
                continue
            tried = True
            new_cons = {k: list(v) for k, v in cons.items()}
            ok = True
            for d in r["depends"]:
                dn = parse(d)[0]
                src = f"{r['name']} {r['version']} {r['build']}"
                if dn in chosen and not matches(chosen[dn], d):
                    conflicts.append(f"{src} requires {d}, but {dn} {chosen[dn]['version']} {chosen[dn]['build']} "
                                     f"is already chosen ({'; '.join(s + ' from ' + x for s, x in cons.get(dn, []))})")
                    ok = False
                    break
                new_cons.setdefault(dn, []).append((d, src))
            if not ok:
                continue
            res = go(todo[1:] + [parse(d)[0] for d in r["depends"]], dict(chosen, **{n: r}), new_cons)
            if res is not None:
                return res
        if not tried:
            have = ", ".join(sorted({f"{r['version']} {r['build']}" for r in byname.get(n, [])})) or "none"
            conflicts.append(f"nothing provides {n} that satisfies " +
                             " and ".join(f"'{s}' (from {src})" for s, src in cons.get(n, [])) + f"; available: {have}")
        return None

    roots = {}
    for s in specs:
        roots.setdefault(parse(s)[0], []).append((s, "spec"))
    res = go(list(roots), {}, roots)
    return res, conflicts


def main():
    a = sys.argv[1:]
    index = [full(r) for r in json.load(open(os.environ["FAKE_CONDA_INDEX"]))]
    if os.environ.get("FAKE_CONDA_LOG"):
        open(os.environ["FAKE_CONDA_LOG"], "a").write(" ".join(a) + "\n")
    if a[0] == "search":
        n = a[-1]
        print(json.dumps({n: [r for r in index if r["name"] == n]}))
        return
    i, specs = 1, []
    while i < len(a):
        if a[i] in ("--name", "--channel"):
            i += 2
            continue
        if not a[i].startswith("--"):
            specs.append(a[i])
        i += 1
    res, conflicts = solve(index, specs)
    if res is None:
        uniq = list(dict.fromkeys(conflicts))[-12:]
        print(json.dumps({"success": False, "message": "Could not solve for environment specs\n"
                          "The following packages are incompatible\n" + "\n".join("  - " + c for c in uniq)}))
        sys.exit(1)
    recs = list(res.values())
    print(json.dumps({"success": True, "actions": {"FETCH": recs, "LINK": [{"name": r["name"]} for r in recs]}}))


if __name__ == "__main__":
    main()
