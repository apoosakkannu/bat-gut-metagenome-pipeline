"""Check the database files of the CSC route against DB_ROOT (/scratch/<project>/csc_db) and the CSC copies on /dataset.

After the RAE_8 screens job 3723211 (2026-12-06; PHI-base FASTA named 2026-03-01 in the first manuscript's files, 2026-11-23
on CSC). Read only, seconds on a login node, no Slurm job. Four parts, one line per item (OK, MISSING, OTHER NAME =
another file of that kind is there, OTHER VERSION = the CSC record names another version than config/databases.yaml):
  1. paths the rules read: config/config.yaml + config/csc/csc.yaml merged as Snakemake merges them (reads_resistance
     KMA indexes, assembly BLAST / DIAMOND / AMRFinderPlus / RGI / geNomad, virulence sequences and PHI-base,
     VirulenceFinder) and the fixed paths in workflow/scripts/reads_resistance_tables.py and reads_args_oap.sh
  2. every `fasta` / `table` file named in config/databases.yaml, as the screens job copies it (databases_dir = DB_ROOT,
     PHI-base FASTA 2026-11-23: scripts/csc/run_screens.sh)
  3. versions: config/databases.yaml (first manuscript) against config/csc/databases_csc.yaml (CSC); geNomad database
     of config/config.yaml against config/csc/csc.yaml
  4. the CSC copies of route.env: GTDB-Tk R232 (with the skani/ folder of the ANI screen), eggNOG, CheckM2, Kraken2
     PlusPF (and the Bracken kmer_distrib files beside it); PHI-base FASTA protein IDs found in the table
usage: /projappl/<project>/csc_envs/snakemake/bin/python -I scripts/csc/check_databases.py [<DB_ROOT>]
       (default: DB_ROOT of config/csc/route.env; needs PyYAML, which the Tykky Snakemake environment has)
Exit code 1 when anything is MISSING.
"""
import csv
import glob
import os
import re
import sys

import yaml

TOP = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
os.chdir(TOP)


def route_env():
    env, out = {}, {}
    for line in open("config/csc/route.env"):
        m = re.match(r"\s*([A-Z0-9_]+)=([^#\s]*)", line)
        if m:
            v = re.sub(r"\$\{?([A-Z0-9_]+)\}?", lambda x: env.get(x.group(1), os.environ.get(x.group(1), "")), m.group(2))
            env[m.group(1)] = out[m.group(1)] = v.strip("\"'")
    return out


ENV = route_env()
DB = (sys.argv[1] if len(sys.argv) > 1 else ENV["DB_ROOT"]).rstrip("/")
PHI_CSC = "phi-base_v4-19_2026-11-23.fas"   # = scripts/csc/run_screens.sh PHI and config/csc/csc.yaml
counts = {"OK": 0, "MISSING": 0, "OTHER NAME": 0, "OTHER VERSION": 0}


def say(status, what, detail=""):
    counts[status] += 1
    print(f"{status:<13} {what}{'  ' + detail if detail else ''}")


def merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            merge(a[k], v)
        else:
            a[k] = v
    return a


def rel(p):
    return p if p.startswith("/") else f"{DB}/{p}"


def kin(path):
    """Files of the same kind beside a missing one (same folder, same extension or same name start)."""
    d = os.path.dirname(path)
    if not os.path.isdir(d):
        up = os.path.dirname(d)
        return f"(folder {d} missing; {up} has: {', '.join(sorted(os.listdir(up))[:8])})" if os.path.isdir(up) else ""
    base = os.path.basename(path)
    stem, ext = re.split(r"[_.\-]", base)[0], os.path.splitext(base)[1]
    near = sorted(f for f in os.listdir(d) if f != base and (f.startswith(stem) or (ext and f.endswith(ext))))
    return ", ".join(near[:6])


def check(what, path, kind="file"):
    p = rel(path)
    if kind == "prefix":
        ok = bool(glob.glob(p + ".*")) or os.path.exists(p)
    elif kind == "dir":
        ok = os.path.isdir(p) and bool(os.listdir(p))
    else:
        ok = os.path.isfile(p) and os.path.getsize(p) > 0
    if ok:
        say("OK", what, p)
        return
    near = kin(p)
    say("OTHER NAME" if near and not near.startswith("(") else "MISSING", what, f"{p} not found" + (f"; there: {near}" if near else ""))


cfg = merge(yaml.safe_load(open("config/config.yaml")), yaml.safe_load(open("config/csc/csc.yaml")))
print(f"== 1. paths the rules read (DB_ROOT {DB})")
for k, v in cfg["reads_resistance"]["kma_databases"].items():
    check(f"KMA index {k}", v, "prefix")
for k, v in cfg["assembly"]["blast_databases"].items():
    check(f"BLAST db {k}", v, "prefix")
for k, v in cfg["assembly"]["diamond_databases"].items():
    check(f"DIAMOND db {k}", v)
check("AMRFinderPlus db", cfg["assembly"]["amrfinderplus_db"], "dir")
check("RGI local db", cfg["assembly"]["rgi_local_db"], "dir")
check("geNomad db", cfg["assembly"]["genomad_db"], "dir")
for k, v in cfg["virulence"]["sequence_databases"].items():
    check(f"virulence {k}", v)
check("PHI-base FASTA", cfg["virulence"]["phibase"]["fasta"])
check("PHI-base table", cfg["virulence"]["phibase"]["table"])
check("VirulenceFinder db", "virulencefinder_db", "dir")
check("BacMet DIAMOND (reads)", "bacmet/diamond/bacmet2_exp.dmnd")
fixed = set(re.findall(r'f"\{A\}/([^"{}]+)"', open("workflow/scripts/reads_resistance_tables.py").read()))
fixed |= set(re.findall(r"\$DB/([A-Za-z0-9_./-]+)", open("workflow/scripts/reads_args_oap.sh").read()))
for f in sorted(fixed):
    if "deeparg" in f:   # optional in reads_resistance_tables.py (read only if present)
        continue
    check(f"fixed path {f}", f)

print("== 2. files named in config/databases.yaml (the screens job's copy)")
dbs = yaml.safe_load(open("config/databases.yaml"))
FOLDER = {"sarg": "sarg_argsoap", "abricate_ncbi": "abricate/ncbi", "abricate_argannot": "abricate/argannot",
          "vfdb": "abricate/vfdb", "victors": "abricate/victors", "ecoli_vf": "abricate/ecoli_vf"}
for group in ("resistance", "erwiniaceae_references"):
    for name, e in (dbs.get(group) or {}).items():
        for field in ("fasta", "table"):
            if not isinstance(e, dict) or not e.get(field):
                continue
            f = str(e[field]).split()[0].strip(",;").replace("phi-base_v4-19_2026-03-01.fas", PHI_CSC)
            if name == "deeparg":
                say("OK", f"databases.yaml {name}.{field}", "not used on CSC (DeepARG is not in the route)")
                continue
            folder = FOLDER.get(name, name)
            tries = [f, f"{folder}/{f}", f"{folder}/{f.removeprefix('db/')}", f"{folder.split('/')[0]}/{f.removeprefix('db/')}"]
            hit = next((t for t in tries if os.path.isfile(rel(t))), None)
            if hit is None and os.path.isdir(rel(folder)):   # the file may sit one or two folders deeper
                hit = next((os.path.relpath(os.path.join(r, os.path.basename(f)), DB) for r, _, fs in os.walk(rel(folder))
                            if os.path.basename(f) in fs and r.count(os.sep) - rel(folder).count(os.sep) <= 2), None)
            check(f"databases.yaml {name}.{field}", hit or (f if "/" in f else f"{folder}/{f}"))

print("== 3. versions: first manuscript (config/databases.yaml) / CSC (config/csc/databases_csc.yaml)")
csc = yaml.safe_load(open("config/csc/databases_csc.yaml"))
rec = {**csc.get("downloads", {}), **csc.get("csc_copies", {})}
PAIRS = {"resfinder": "resfinder", "card": "card", "amrfinderplus": "amrfinderplus", "megares": "megares",
         "sarg": "sarg_argsoap", "bacmet": "bacmet", "resfinderfg": "resfinderfg", "abricate_ncbi": "abricate",
         "abricate_argannot": "abricate", "vfdb": "abricate", "victors": "abricate", "ecoli_vf": "abricate",
         "phibase": "phibase"}
for group in ("resistance", "erwiniaceae_references", "functional"):
    for name, e in (dbs.get(group) or {}).items():
        if name not in PAIRS and not (group == "functional" and name in rec):
            continue
        r = rec.get(PAIRS.get(name, name), {})
        a, b = str(e.get("version", "")), str(r.get("version", ""))
        if not b:
            say("MISSING", f"version {name}", f"no CSC record (first manuscript: {a})")
        elif a and a.split(" (")[0].strip() in b:
            say("OK", f"version {name}", f"{a} / {b[:90]}")
        else:
            say("OTHER VERSION", f"version {name}", f"first manuscript {a} / CSC {b[:110]}")
first_cfg = yaml.safe_load(open("config/config.yaml"))["assembly"]["genomad_db"]
say("OTHER VERSION" if os.path.basename(os.path.dirname(cfg["assembly"]["genomad_db"])) != "genomad_db" else "OK",
    "geNomad database", f"first manuscript {first_cfg} (v1.7, geNomad 1.8.1) / CSC {cfg['assembly']['genomad_db']} "
    f"({rec.get('genomad_db_v1.9', {}).get('version', '?')}; docs/csc/genomad_1.8.1_db_v1.7.patch = the fallback)")

print("== 4. CSC copies (route.env) and PHI-base pairing")
g = ENV.get("CSC_GTDBTK_DATA_PATH", "")
check("GTDB-Tk R232", g, "dir")
for sub in ("skani", "markers", "masks", "msa", "metadata", "mrca_red", "pplacer", "radii", "split", "taxonomy"):
    check(f"GTDB-Tk R232 {sub}/", f"{g}/{sub}", "dir")
check("eggNOG data", ENV.get("CSC_EGGNOG_DATA_DIR", ""), "dir")
check("CheckM2 database", ENV.get("CSC_CHECKM2DB", ""))
k2 = ENV.get("KRAKEN2_DB", "")
for f in ("hash.k2d", "opts.k2d", "taxo.k2d"):
    check(f"Kraken2 PlusPF {f}", f"{k2}/{f}")
km = sorted(glob.glob(f"{k2}/database*mers.kmer_distrib"))
say("OK" if km else "MISSING", "Bracken kmer_distrib beside Kraken2 PlusPF", ", ".join(os.path.basename(x) for x in km)
    or f"no {k2}/database*mers.kmer_distrib (post p5 Bracken needs one for its read length)")
fas, tab = rel(cfg["virulence"]["phibase"]["fasta"]), rel(cfg["virulence"]["phibase"]["table"])
if os.path.isfile(fas) and os.path.isfile(tab):
    # strip(): headers can have a space before #PHI (2026-11-23 FASTA: 0 % paired without it; 2026-03-01: 284); DIAMOND's sseqid
    # ends at that space anyway, so the pipeline's joins (split("#")[0]) are not affected, only this count was.
    ids = [l[1:].split("#")[0].strip() for l in open(fas) if l.startswith(">")]
    csv.field_size_limit(10 ** 8)
    rows = csv.reader(open(tab, encoding="utf-8-sig", errors="replace"))
    i = next(rows).index("ProteinID")
    t = {p.strip() for r in rows if len(r) > i for p in r[i].replace(";", ",").split(",") if p.strip()}
    n = sum(x in t for x in ids)
    u = set(ids)
    print(f"INFO          PHI-base: {n} of {len(ids)} FASTA proteins ({100 * n / max(len(ids), 1):.1f}%; {len(u & t)} of {len(u)} "
          f"distinct IDs) have a ProteinID row in {os.path.basename(tab)}, which has {len(t - u)} IDs not in the FASTA "
          "(first manuscript, FASTA 2026-03-01 + table 2026-03-25: 10,023 of 10,023; 10,011 distinct, table 945 more); "
          "FASTA proteins without a row get no host type in phibase_protein_meta.tsv")
print("summary: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
sys.exit(1 if counts["MISSING"] else 0)
