"""Supplementary Table S12: every tool with its version and env lock, every database with its version, dates,
source and md5, each with the rules that use it.

Tools: one row per package an env file declares (minus `helper_packages`) plus the `lock_tools` its declared tool
calls, per env; version, build, channel and package md5 from the env's explicit lock. A rule's env is its conda
directive; a rule reading `conda_envs/<env>.path` also uses that env; a rule without a conda env that runs anything
uses the driver env. Databases: one row per `supplement_s12.databases` entry; version, dates and source from its
config/databases.yaml record unless the entry sets them. md5 is computed from the files the workflow reads, and
checked against any published md5 (`verify`, `verify_md5sum`, `verify_table`, `verify_same`); a mismatch stops the
script. Every listed rule must exist in the workflow.

usage: supplement_s12.py <settings.json> <rules.json> <envs dir> <threads> <out S12.tsv> <out S12.columns.tsv>
"""
import csv
import fnmatch
import hashlib
import json
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import yaml

settings_path, rules_path, envs_dir, threads, out_table, out_cols = sys.argv[1:7]
with open(settings_path) as handle:
    S = json.load(handle)
with open(rules_path) as handle:
    RULES = json.load(handle)
with open(S["databases_file"]) as handle:
    DBY = yaml.safe_load(handle)
DB_DIR = DBY["databases_dir"].rstrip("/")
THREADS = int(threads)
RULE_NAMES = {r["rule"] for r in RULES}


def write(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="raise", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ---- envs and locks ------------------------------------------------------------------------------------------------

def env_name(conda_env):
    return os.path.basename(conda_env)[: -len(".yaml")] if conda_env else None


def declared_packages(path):
    """(name, spec) of the dependencies listed before the first comment that follows a dependency: the packages
    the env exists for. Later entries are transitive pins for the package-age gate."""
    out, in_deps = [], False
    with open(path) as handle:
        for line in handle:
            s = line.strip()
            if line.startswith("dependencies:"):
                in_deps = True
                continue
            if not in_deps:
                continue
            if s.startswith("#"):
                if out:
                    break
                continue
            if s.startswith("- "):
                spec = s[2:].strip()
                out.append((re.split(r"[=<>!~ ]", spec, maxsplit=1)[0], spec))
            elif s and not line.startswith(" "):
                break
    return out


def read_lock(path):
    """name -> {version, build, channel, url, md5} from an explicit conda lock."""
    out = {}
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line.startswith("https://"):
                continue
            url, _, md5 = line.partition("#")
            parts = url.split("/")
            channel, filename = parts[3], parts[-1]
            stem = re.sub(r"\.(conda|tar\.bz2)$", "", filename)
            name, version, build = stem.rsplit("-", 2)
            out[name] = {"version": version, "build": build, "channel": channel, "url": url, "md5": md5}
    return out


ENVS = sorted(f[:-5] for f in os.listdir(envs_dir) if f.endswith(".yaml"))
env_rules = {e: set() for e in ENVS}
path_envs = set()
for r in RULES:
    for f in r["inputs"]:
        m = re.search(r"conda_envs/([\w-]+)\.path$", f)
        if m:
            env_rules[m.group(1)].add(r["rule"])
            path_envs.add(m.group(1))
for r in RULES:
    e = env_name(r["conda_env"])
    if e and "{" in e:
        # conda_env_path: one rule, one env per wildcard value, each read through conda_envs/<env>.path.
        for p in path_envs:
            env_rules[p].add(r["rule"])
    elif e:
        if e not in env_rules:
            sys.exit(f"rule {r['rule']}: env {e} has no file in {envs_dir}")
        env_rules[e].add(r["rule"])
    elif not r["norun"]:
        env_rules[S["driver_env"]].add(r["rule"])

tool_rows = []
for e in ENVS:
    env_file, lock_file = f"envs/{e}.yaml", f"envs/{e}.linux-64.pin.txt"
    lock = read_lock(os.path.join(envs_dir, f"{e}.linux-64.pin.txt"))
    helpers = set(S["helper_packages"].get(e, []))
    pkgs = [(n, spec, "declared in the env file") for n, spec in declared_packages(os.path.join(envs_dir, f"{e}.yaml"))
            if n not in helpers]
    for n in S["lock_tools"].get(e, []):
        main = pkgs[0][0] if pkgs else e
        pkgs.append((n, "", f"dependency of {main} in the lock, called by it"))
    rules = sorted(env_rules[e])
    for n, spec, role in pkgs:
        if n not in lock:
            sys.exit(f"{e}: {n} is not in {lock_file}")
        p = lock[n]
        if e == S["driver_env"]:
            note = "Driver env: every rule without a conda env runs in it."
        elif not rules:
            note = "Env defined and locked; no workflow rule uses it."
        else:
            note = ""
        tool_rows.append({
            "record_type": "tool", "name": n, "version": p["version"], "env_file": env_file, "lock_file": lock_file,
            "env_spec": spec, "package_role": role, "conda_package": f"{n}-{p['version']}-{p['build']}",
            "release_date": "", "retrieved": "", "source": p["url"], "md5": p["md5"],
            "md5_scope": "conda package archive, as pinned in the lock file", "md5_per_file": "", "md5_check": "",
            "recorded_sha256": "", "rules": "; ".join(rules), "n_rules": len(rules), "note": note,
        })

# ---- databases -----------------------------------------------------------------------------------------------------

cache_path = S["md5_cache"]
cache = {}
if os.path.exists(cache_path):
    with open(cache_path) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cache[(row["path"], row["bytes"], row["mtime_ns"])] = row["md5"]


def file_key(path):
    st = os.stat(path)
    return (os.path.realpath(path), str(st.st_size), str(st.st_mtime_ns))


def md5_file(path):
    key = file_key(path)
    if key in cache:
        return cache[key]
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""):
            digest.update(block)
    cache[key] = digest.hexdigest()
    return cache[key]


def lookup(path):
    node = DBY
    for part in path.split("."):
        node = node[part]
    return node


def expand(path):
    return path.replace("{db}", DB_DIR)


def db_files(entry):
    """(relative name, absolute path) of every file hashed for one entry, sorted by name."""
    files = []
    for p in entry["md5_files"]:
        p = expand(p)
        if os.path.isdir(p):
            for root, dirs, names in os.walk(p, followlinks=True):
                dirs.sort()
                for name in names:
                    if name in entry.get("md5_exclude", []):
                        continue
                    if "md5_glob" in entry and not fnmatch.fnmatch(name, entry["md5_glob"]):
                        continue
                    full = os.path.join(root, name)
                    files.append((os.path.relpath(full, p), full))
        elif os.path.isfile(p):
            files.append((os.path.basename(p), p))
        else:
            sys.exit(f"{entry['name']}: {p} does not exist")
    if not files:
        sys.exit(f"{entry['name']}: no files to hash")
    names = [n for n, _ in files]
    if len(set(names)) != len(names):
        sys.exit(f"{entry['name']}: two hashed files share a name")
    return sorted(files)


entries = S["databases"]
all_files = {e["name"]: db_files(e) for e in entries if "md5_files" in e}
jobs = sorted({full for files in all_files.values() for _, full in files} |
              {expand(p) for e in entries for p in e.get("verify_same", [])}, key=lambda f: -os.path.getsize(f))
total = sum(os.path.getsize(f) for f in jobs)
print(f"md5 of {len(jobs)} files, {total / 1e9:.1f} GB, {THREADS} threads", flush=True)
with ThreadPoolExecutor(THREADS) as pool:
    md5 = dict(zip(jobs, pool.map(md5_file, jobs)))
os.makedirs(os.path.dirname(cache_path) or ".", exist_ok=True)
with open(cache_path, "w", newline="") as handle:
    w = csv.writer(handle, delimiter="\t", lineterminator="\n")
    w.writerow(["path", "bytes", "mtime_ns", "md5"])
    for (path, size, mtime), value in sorted(cache.items()):
        w.writerow([path, size, mtime, value])


def check(entry, files):
    """Published-md5 comparisons for one entry; exits on any mismatch."""
    by_name = {os.path.basename(n): md5[f] for n, f in files}
    notes = []
    if "verify" in entry:
        for path, want in entry["verify"].items():
            got = md5[expand(path)] if expand(path) in md5 else md5_file(expand(path))
            if got != want:
                sys.exit(f"{entry['name']}: {path} md5 {got} != {want} ({entry.get('verify_label', '')})")
        notes.append(f"{len(entry['verify'])} of {len(entry['verify'])} files match {entry['verify_label']}")
    if "verify_md5sum" in entry:
        listing = {}
        with open(expand(entry["verify_md5sum"])) as handle:
            for line in handle:
                if line.strip():
                    value, name = line.split(None, 1)
                    listing[name.strip()] = value
        matched = [n for n in by_name if n in listing]
        bad = [n for n in matched if by_name[n] != listing[n]]
        if bad:
            sys.exit(f"{entry['name']}: md5 differs from {entry['verify_md5sum']} for {bad}")
        unlisted = sorted(set(by_name) - set(listing))
        notes.append(f"{len(matched)} of {len(by_name)} files match the published md5 list "
                     f"{os.path.basename(entry['verify_md5sum'])}"
                     + (f" (not listed there: {', '.join(unlisted)})" if unlisted else ""))
    if "verify_table" in entry:
        vt = entry["verify_table"]
        with open(vt["table"]) as handle:
            table = {r[vt["file_column"]]: r[vt["md5_column"]] for r in csv.DictReader(handle, delimiter="\t")
                     if r[vt["file_column"]]}
        if vt.get("match") == "accession":
            # Local copies named <accession>.fna.gz: compare on the assembly accession.
            acc = lambda name: re.match(r"GC[AF]_\d+\.\d+", name).group(0)
            table = {acc(n): v for n, v in table.items()}
            by_name = {acc(n): v for n, v in by_name.items()}
        missing = sorted(set(table) - set(by_name))
        extra = sorted(set(by_name) - set(table))
        bad = [n for n in by_name if n in table and by_name[n] != table[n]]
        if missing or extra or bad:
            sys.exit(f"{entry['name']}: against {vt['table']}: missing {missing}, not in table {extra}, differ {bad}")
        notes.append(f"{len(table)} of {len(table)} files match the NCBI md5 recorded in {vt['table']}")
    if "verify_same" in entry:
        for path in entry["verify_same"]:
            name = os.path.basename(path)
            if md5[expand(path)] != by_name.get(name):
                sys.exit(f"{entry['name']}: {path} differs from the hashed {name}")
        notes.append(f"the copy in {os.path.dirname(entry['verify_same'][0])} is identical")
    return notes


SHA_KEYS = ("fasta_sha256", "protein_fasta_sha256", "card_json_sha256", "table_sha256", "mapping_sha256",
            "source_sha256", "archive_sha256", "checksum", "structure_checksum", "sha256")

db_rows = []
for e in entries:
    unknown = [r for r in e["rules"] if r not in RULE_NAMES]
    if unknown:
        sys.exit(f"{e['name']}: rules not in the workflow: {unknown}")
    rec = lookup(e["record"]) if "record" in e else {}
    version = e.get("version", rec.get("version"))
    if version is None and "accession" in rec:
        version = f"{rec['accession']} ({rec['assembly_name']})"
        mito = rec.get("mitochondrion") or {}
        if mito.get("accession"):
            where = "in the assembly" if mito.get("in_assembly") else "added from nuccore"
            version += f"; mitochondrion {mito['accession']} {where}"
    row = {
        "record_type": "database", "name": e["name"], "version": " ".join(str(version or "").split()),
        "env_file": "", "lock_file": "", "env_spec": "", "package_role": "", "conda_package": "",
        "release_date": str(e.get("release_date", rec.get("release_date", "")) or ""),
        "retrieved": str(e.get("retrieved", rec.get("retrieved", "")) or ""),
        "source": " ".join(str(e.get("source", rec.get("source", "")) or "").split()),
        "rules": "; ".join(e["rules"]), "n_rules": len(e["rules"]),
        "note": " ".join(e.get("note", "").split()),
    }
    sha = [f"{k}={str(rec[k]).split()[0]}" for k in SHA_KEYS if isinstance(rec, dict) and rec.get(k)]
    row["recorded_sha256"] = "; ".join(sha)
    notes = [f"download archive: {rec['source_md5_check']}"] if rec.get("source_md5_check") else []
    if "md5_files" in e:
        files = all_files[e["name"]]
        size = sum(os.path.getsize(f) for _, f in files)
        if len(files) == 1:
            row["md5"] = md5[files[0][1]]
            row["md5_scope"] = f"file {files[0][0]} ({size} bytes)"
            row["md5_per_file"] = ""
        else:
            listing = "".join(f"{md5[f]}  {n}\n" for n, f in files)
            row["md5"] = hashlib.md5(listing.encode()).hexdigest()
            row["md5_scope"] = f"{len(files)} files, {size} bytes: md5 of the sorted `<md5>  <path>` list"
            row["md5_per_file"] = "; ".join(f"{n}={md5[f]}" for n, f in files) if len(files) <= 10 else ""
        roots = ", ".join(expand(p) for p in e["md5_files"])
        row["md5_scope"] += f"; hashed: {roots}"
        notes += check(e, files)
    else:
        row["md5"] = ""
        row["md5_scope"] = "not computed: " + " ".join(e["md5_unavailable"].split())
        row["md5_per_file"] = ""
    row["md5_check"] = "; ".join(notes)
    db_rows.append(row)

FIELDS = ["record_type", "name", "version", "env_file", "lock_file", "env_spec", "package_role", "conda_package",
          "release_date", "retrieved", "source", "md5", "md5_scope", "md5_per_file", "md5_check", "recorded_sha256",
          "rules", "n_rules", "note"]
write(out_table, tool_rows + db_rows, FIELDS)

COLUMNS = [
    ("record_type", "`tool` (a software package) or `database` (reference data a rule reads).", "both"),
    ("name", "Tool: conda package name. Database: database name.", "envs/*.yaml; supplement_s12.databases"),
    ("version", "Tool: version installed by the env lock. Database: release, version or build as recorded (for "
                "genome sets, the assemblies).", "envs/*.linux-64.pin.txt; config/databases.yaml"),
    ("env_file", "Tool: conda env file, relative to the repository root.", "envs/"),
    ("lock_file", "Tool: explicit conda lock of that env (exact package URLs and md5); Snakemake builds the env "
                  "from it.", "envs/"),
    ("env_spec", "Tool: the specification as written in the env file; empty for a lock dependency.",
     "envs/*.yaml"),
    ("package_role", "Tool: `declared in the env file`, or `dependency of <tool> in the lock, called by it` for a "
                     "program the declared tool runs (for example CheckM inside metaWRAP).",
     "envs/*.yaml; supplement_s12.lock_tools"),
    ("conda_package", "Tool: `<name>-<version>-<build>` of the locked package.", "envs/*.linux-64.pin.txt"),
    ("release_date", "Database: release or build date as recorded, with what the date is in brackets where "
                     "known; empty when not recorded.", "config/databases.yaml; supplement_s12.databases"),
    ("retrieved", "Database: date it was downloaded.", "config/databases.yaml; supplement_s12.databases"),
    ("source", "Tool: package URL from the lock. Database: download URL or source.",
     "envs/*.linux-64.pin.txt; config/databases.yaml"),
    ("md5", "Tool: md5 of the conda package archive, from the lock. Database: md5 of the one file hashed, or, "
            "when several files are hashed, md5 of the text listing one `<md5>  <path>` line per file sorted by "
            "path (as `md5sum` prints it; paths relative to the hashed directory, or the file name), so it is "
            "reproduced by `find <dir> -type f | sort` + `md5sum`. Empty when the files are not available.",
     "computed by supplement_s12.py; envs/*.linux-64.pin.txt"),
    ("md5_scope", "What md5 covers: the file, or the number of files and bytes, then the paths hashed.",
     "computed"),
    ("md5_per_file", "Database hashed from 2 to 10 files: `<path>=<md5>` per file.", "computed"),
    ("md5_check", "Comparison with checksums published by the provider (all must match, or the table is not "
                  "written) and download-time checks recorded in config/databases.yaml.",
     "computed; config/databases.yaml"),
    ("recorded_sha256", "sha256 values recorded in config/databases.yaml at download (`key=value`; source_ = the "
                        "downloaded archive, fasta_/table_/mapping_ = the extracted file).", "config/databases.yaml"),
    ("rules", "Workflow rules that use it, `; `-separated. Tool: rules whose conda env holds it (rules without a "
              "conda env use the driver env, envs/snakemake.yaml; a rule reading `conda_envs/<env>.path` uses "
              "that env). Database: rules that read its files or an index the workflow builds from them.",
     "workflow/rules/*.smk as parsed by Snakemake; supplement_s12.databases"),
    ("n_rules", "Number of rules in `rules`.", "computed"),
    ("note", "Anything the row needs to be read correctly.", "supplement_s12.py; supplement_s12.databases"),
]
write(out_cols, [{"column": c, "description": d, "source": s} for c, d, s in COLUMNS],
      ["column", "description", "source"])
print(f"{len(tool_rows)} tool rows, {len(db_rows)} database rows", flush=True)
