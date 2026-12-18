"""Plan of the parallel redo after the refinement fix (patch R2, 12 Dec 2026; docs/csc/redo_parallel.md).

Called by scripts/csc/submit_redo.sh; writes the plan files and prints the --dry report. Submits nothing.

usage: python -I redo_plan.py <settings.json> <plan dir>
settings.json (written by submit_redo.sh): top, results, backup, replay_bins, samples (sheet order), groups,
  partitions {name: {max_submit, max_jobs, queued, cores_cap}}, split ("" = automatic, or "small=120,medium=117,
  longrun=24"), tmpdir_max_gb, work_factor, guesses {function_h, tables_h, p1_h, p2a_h, p2b_h}, iqtree (bool),
  gtdbtk {fixed_min, min_per_bin}, env_root, min_free_files, free_files (number or null)

Plan files in <plan dir>:
  tasks_<array>.tsv     one line per array task (index = line number - 1): sample, mode (tmpdir|scratch), expected s
  groups.tsv            GTDB-Tk group, samples, expected bins (all tiers), expected start/end (h from the start)
  replay_expect.tsv     per sample: analysis bins expected lo (unchanged) and hi (unchanged + changed), all-tier kept bins
  samples.tsv           per sample: array, task index, mode, work estimate GiB, expected s, group
  jobs.tsv              one row per job in submission order: key, name, partition, cores, mem_gb, hours, array, deps,
                        wrap, expected_bu (deps: comma-separated keys or key[index] array tasks, afterok; "-" = none)
  report.txt            the --dry report (also printed)
"""
import csv
import json
import math
import os
import sys
from collections import defaultdict

cfg = json.load(open(sys.argv[1]))
PD = sys.argv[2]
os.makedirs(PD, exist_ok=True)
TOP, R = cfg["top"], cfg["results"]
RES = os.path.join(TOP, R)
BENCH = "benchmarks/public_bats_csc/samples"
PY = f"{cfg['env_root']}/snakemake/bin/python -I"
out = []


def say(s=""):
    out.append(s)


def wtsv(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def rate_bu(cores, mem_gb):
    return max(0.75 * cores, 0.375 * mem_gb)


def hhmm(h):
    return f"{int(h)}:{int(round((h - int(h)) * 60)):02d}"


# ---- replay expectations (replay_refinement.py output) ----
exp = defaultdict(lambda: {"lo": 0, "hi": 0, "kept": 0})
with open(cfg["replay_bins"]) as h:
    for r in csv.DictReader(h, delimiter="\t"):
        e = exp[r["sample"]]
        kept = r["status"] in ("unchanged", "changed")
        e["kept"] += kept
        if r["checkm2_tier_now"] in ("high", "medium"):
            e["lo"] += r["status"] == "unchanged"
            e["hi"] += kept
samples = cfg["samples"]
missing = [s for s in samples if s not in exp]


# ---- per sample: expected seconds (first run's metaWRAP + CheckM2), work folder estimate ----
def bench_s(s):
    t, n = 0.0, 0
    for step in ("metawrap", "checkm2"):
        for p in (f"{cfg['backup']}/{BENCH}/{s}.{step}.tsv", f"{TOP}/{BENCH}/{s}.{step}.tsv"):
            if os.path.exists(p) and os.path.getsize(p) > 0:
                rows = open(p).read().splitlines()
                if len(rows) > 1:
                    t += float(rows[1].split("\t")[0])
                    n += 1
                    break
    return t if n else None


def binner_bytes(s):
    d, b = f"{RES}/samples/{s}/bins", 0
    for sub, ext in (("metabat2", ".fa"), ("maxbin2", ".fasta"), ("concoct/bins", ".fa")):
        p = f"{d}/{sub}"
        if os.path.isdir(p):
            b += sum(e.stat().st_size for e in os.scandir(p) if e.name.endswith(ext) and e.is_file())
    return b


EXTRA_S = 900  # plant tables + bin gene calls after CheckM2
DEFAULT_S = 3 * 3600
info = {}
for s in samples:
    b = bench_s(s)
    w = binner_bytes(s) * cfg["work_factor"] / 2 ** 30
    info[s] = {"bench": b, "exp_s": (b if b is not None else DEFAULT_S) + EXTRA_S, "work_gib": w,
               "mode": "tmpdir" if w <= cfg["tmpdir_max_gb"] else "scratch",
               "kept": exp[s]["kept"] if s in exp else 0}


def limit_h(s):  # whole hours: 2 x expected + 1, at least 3, as a class (arrays share one --time)
    h = math.ceil(2 * info[s]["exp_s"] / 3600 + 1)
    for c in (3, 6, 12, 24, 48, 72):
        if h <= c:
            return c
    return 72


# ---- partitions: longest animals first; longrun takes one wave, the rest is spread over small and medium ----
P = cfg["partitions"]
order = sorted(samples, key=lambda s: -info[s]["exp_s"])
n_chain_small = cfg["groups"] + 9  # G jobs + TR, C, T, F, P0, P1, P2a, P2b, P2c in small
share = {}
if cfg["split"]:
    for part in cfg["split"].split(","):
        k, v = part.split("=")
        share[k] = int(v)
    if sum(share.values()) != len(samples):
        sys.exit(f"--split adds up to {sum(share.values())}, not the {len(samples)} animals")
else:
    lr = "longrun" in P and P["longrun"]["cores_cap"] // 8 or 0
    share["longrun"] = min(lr, len(samples), P.get("longrun", {}).get("max_submit", 0) - P.get("longrun", {}).get("queued", 0))
    rest = len(samples) - share["longrun"]
    room_small = P["small"]["max_submit"] - P["small"]["queued"] - n_chain_small - 5
    room_med = (P["medium"]["max_submit"] - P["medium"]["queued"] - 5) if "medium" in P else 0
    # in proportion to the running-job limits, within the submit room
    want_small = round(rest * P["small"]["max_jobs"] / (P["small"]["max_jobs"] + (P["medium"]["max_jobs"] if "medium" in P else 0)))
    share["small"] = max(0, min(room_small, want_small, rest))
    share["medium"] = rest - share["small"]
    if share["medium"] > room_med:
        share["small"] += share["medium"] - room_med
        share["medium"] = room_med
assign = {}
lr_n = share.get("longrun", 0)
for s in order[:lr_n]:
    assign[s] = "longrun"
rest = order[lr_n:]
cap = {k: share.get(k, 0) for k in ("small", "medium")}
used = {"small": 0, "medium": 0}
for s in rest:  # alternate by remaining room so both partitions get long and short animals
    k = max(("small", "medium"), key=lambda p: (cap[p] - used[p]) / max(cap[p], 1) if cap[p] > used[p] else -1)
    assign[s] = k
    used[k] += 1

# arrays: (partition, time class); throttle = running-job limit (longrun: core cap / 8; small keeps room for GTDB-Tk)
throttle = {"small": max(1, P["small"]["max_jobs"] - cfg["groups"]), "medium": P.get("medium", {}).get("max_jobs", 0),
            "longrun": P.get("longrun", {}).get("cores_cap", 0) // 8}
arrays = defaultdict(list)
for s in order:
    arrays[(assign[s], limit_h(s))].append(s)
akeys = sorted(arrays, key=lambda k: (["longrun", "small", "medium"].index(k[0]), -k[1]))
task_of = {}
for k in akeys:
    name = f"R_{k[0]}_t{k[1]}"
    rows = []
    for i, s in enumerate(arrays[k]):
        task_of[s] = (name, i)
        rows.append([s, info[s]["mode"], int(info[s]["exp_s"])])
    with open(f"{PD}/tasks_{name}.tsv", "w") as h:  # no header: line i+1 = task i
        for r in rows:
            h.write("\t".join(map(str, r)) + "\n")

# ---- expected finish: list scheduling per partition (throttle slots), longest first, queue wait ignored ----
fin = {}
for part in ("longrun", "small", "medium"):
    ss = [s for s in order if assign.get(s) == part]
    slots = [0.0] * max(1, throttle[part] if ss else 1)
    for s in ss:
        i = min(range(len(slots)), key=lambda j: slots[j])
        fin[s] = slots[i] + info[s]["exp_s"] / 3600
        slots[i] = fin[s]

# ---- GTDB-Tk groups: animals in order of expected finish, ~equal bins (all tiers, replay) ----
G = cfg["groups"]
by_fin = sorted(samples, key=lambda s: (fin[s], s))
total_bins = sum(max(info[s]["kept"], 0) for s in samples)
target = total_bins / G
groups, cur, cum = [], [], 0
for s in by_fin:  # cut when the running total passes the next multiple of the target (the last group takes the rest)
    cur.append(s)
    cum += info[s]["kept"]
    if len(groups) < G - 1 and cum >= target * (len(groups) + 1):
        groups.append(cur)
        cur = []
if cur:
    groups.append(cur)
gt = cfg["gtdbtk"]
grows, gend = [], {}
for i, g in enumerate(groups, 1):
    key = f"G{i:02d}"
    nb = sum(info[s]["kept"] for s in g)
    start = max(fin[s] for s in g)
    dur = (gt["fixed_min"] + gt["min_per_bin"] * nb) / 60
    gend[key] = start + dur
    grows.append([key, f"ALL_g{i:02d}", ",".join(g), nb, f"{start:.2f}", f"{start + dur:.2f}",
                  max(2, math.ceil(1.5 * dur + 1))])
wtsv(f"{PD}/groups.tsv", ["key", "set", "samples", "expected_bins", "expected_start_h", "expected_end_h", "limit_h"], grows)
gkey_of = {s: r[0] for r in grows for s in r[2].split(",")}
wtsv(f"{PD}/replay_expect.tsv", ["sample", "analysis_lo", "analysis_hi", "kept_all_tiers"],
     [[s, exp[s]["lo"], exp[s]["hi"], exp[s]["kept"]] for s in samples])
wtsv(f"{PD}/samples.tsv", ["sample", "array", "task", "partition", "mode", "work_est_gib", "first_run_s", "expected_s",
                           "expected_end_h", "group"],
     [[s, task_of[s][0], task_of[s][1], assign[s], info[s]["mode"], f"{info[s]['work_gib']:.1f}",
       "" if info[s]["bench"] is None else int(info[s]["bench"]), int(info[s]["exp_s"]), f"{fin[s]:.2f}", gkey_of[s]]
      for s in samples])

# ---- jobs ----
CS = f"{TOP}/scripts/csc"
jobs = []


def job(key, name, part, cores, mem, hours, deps, wrap, array="", exp_h=None, ntasks=1):
    jobs.append({"key": key, "name": name, "partition": part, "cores": cores, "mem_gb": mem, "hours": hours,
                 "array": array or "-", "deps": ",".join(deps) or "-", "wrap": wrap, "ntasks": ntasks,
                 "expected_bu": round(rate_bu(cores, mem) * (exp_h if exp_h is not None else hours) * ntasks, 1)})


for k in akeys:
    name = f"R_{k[0]}_t{k[1]}"
    ss = arrays[k]
    job(name, f"pbcsc_redo_refine_{k[0]}_t{k[1]}", k[0], 8, 48, k[1], [],
        f"bash {CS}/run_refine_task.sh {PD}/tasks_{name}.tsv", array=f"0-{len(ss) - 1}%{min(throttle[k[0]], len(ss))}",
        exp_h=sum(info[s]["exp_s"] for s in ss) / 3600 / len(ss), ntasks=len(ss))
# read-level tables (tables/ALL/stage3b_reads): no bin input, so they start at once instead of inside T
job("TR", "pbcsc_redo_readtables_ALL", "small", 1, 32, 4, [], f"cd {TOP} && bash scripts/csc/read_tables.sh ALL",
    exp_h=1)
for r in grows:
    deps = [f"{task_of[s][0]}[{task_of[s][1]}]" for s in r[2].split(",")]
    job(r[0], f"pbcsc_redo_gtdbtk_{r[1]}", "small", 8, 120, r[6], deps,
        f"bash {CS}/run_redo_group.sh {PD} {r[1]} {r[2]}", exp_h=float(r[5]) - float(r[4]))
gk = [r[0] for r in grows]
allS = ",".join(samples)
job("C", "pbcsc_redo_check_gtdbtk", "small", 1, 8, 1, gk, f"cd {TOP} && {PY} scripts/csc/redo_check.py gtdbtk {PD}",
    exp_h=0.25)
job("T", "pbcsc_redo_tables_ALL", "small", 1, 32, 2, ["C"],
    f"cd {TOP} && {PY} scripts/csc/combine_tables.py ALL && {PY} scripts/csc/contig_tables.py ALL && "
    f"{PY} scripts/csc/plant_screens.py combine ALL", exp_h=cfg["guesses"]["tables_h"])
job("F", "pbcsc_redo_function_set_ALL", "small", 32, 96, 6, ["C"],
    f"FUNCTION_SET_EGGNOG_THREADS=32 bash {CS}/run_function.sh --set ALL {allS}", exp_h=cfg["guesses"]["function_h"])
job("P0", "pbcsc_redo_post_10h", "small", 1, 4, 1, ["T"], f"bash {CS}/run_post_targets.sh ALL post_plant_diet_10h",
    exp_h=0.25)
P1_TARGETS = ("post_resistance post_plant_refs post_plant post_virulence post_bin_phylogeny post_paper_tables "
              "post_virulence_merged post_pathotype post_pathogen_extension post_bin_tree_prune "
              "post_bin_tree_pruned_figures")
job("P1", "pbcsc_redo_post_P1", "small", 32, 192, 36, ["T", "F", "TR"], f"bash {CS}/run_post_targets.sh ALL {P1_TARGETS}",
    exp_h=cfg["guesses"]["p1_h"])
chk = f"cd {TOP} && {PY} scripts/csc/redo_check.py join {PD} && "
job("P2a", "pbcsc_redo_post_P2a", "small", 8, 64, 12, ["P1"],
    chk + f"bash {CS}/run_post_targets.sh ALL post_excluded_bins_10f post_contigs_only_paper_10g",
    exp_h=cfg["guesses"]["p2a_h"])
job("P2b", "pbcsc_redo_post_P2b", "small", 8, 24, 8, ["P1"],
    chk + f"bash {CS}/run_post_targets.sh ALL post_plant_trees_10i", exp_h=cfg["guesses"]["p2b_h"])
if cfg["iqtree"]:
    job("P2c", "pbcsc_redo_post_P2c_iqtree", "small", 2, 16, 72, ["P2a", "P2b"],
        f"bash {CS}/run_post_targets.sh ALL post_bin_phylogeny_iqtree", exp_h=72)
cols = ["key", "name", "partition", "cores", "mem_gb", "hours", "array", "ntasks", "deps", "expected_bu", "wrap"]
wtsv(f"{PD}/jobs.tsv", cols, [[j[c] for c in cols] for j in jobs])

# ---- report ----
say(f"PLAN of the redo: {len(samples)} animals, {len(jobs)} sbatch calls, {sum(j['ntasks'] for j in jobs)} Slurm jobs "
    f"(array tasks counted one by one)")
if missing:
    say(f"WARNING: {len(missing)} animal(s) not in replay_bins.tsv (expected 0 bins): {' '.join(missing[:10])}")
nb = sum(1 for s in samples if info[s]["bench"] is None)
if nb:
    say(f"WARNING: {nb} animal(s) without a first-run benchmark: {DEFAULT_S // 3600} h assumed")
say("")
say("Per partition: submitted now + this chain <= MaxSubmit (MaxJobs = running at once)")
for part in P:
    n = sum(j["ntasks"] for j in jobs if j["partition"] == part)
    tot = P[part]["queued"] + n
    flag = "OK" if tot <= P[part]["max_submit"] else "OVER THE LIMIT"
    say(f"  {part:8s} {P[part]['queued']:4d} now + {n:4d} = {tot:4d} of {P[part]['max_submit']}  {flag}"
        f"  (MaxJobs {P[part]['max_jobs']}{', cores ' + str(P[part]['cores_cap']) if P[part].get('cores_cap') else ''})")
say("")
modes = defaultdict(int)
for s in samples:
    modes[info[s]["mode"]] += 1
say(f"Refinement work folder: $TMPDIR {modes['tmpdir']} animals (estimate <= {cfg['tmpdir_max_gb']} GiB), "
    f"scratch {modes['scratch']} (larger; waits while fewer than {cfg['min_free_files']} files are free)")
big = sorted(samples, key=lambda s: -info[s]["work_gib"])[:5]
say("  largest estimates (GiB = binner FASTA bytes x " + str(cfg["work_factor"]) + "): " +
    ", ".join(f"{s} {info[s]['work_gib']:.1f}" for s in big))
if modes["scratch"]:
    ff = cfg.get("free_files")
    say(f"  free files now: {ff if ff is not None else 'UNKNOWN (free_files.sh failed)'}; worst case "
        f"{modes['scratch']} x 6,000 = {modes['scratch'] * 6000:,} temporary files")
say("")
say("Jobs (key  partition  cores/mem/limit  array  name):")
for j in jobs:
    arr = f"array {j['array']}" if j["array"] != "-" else ""
    say(f"  {j['key']:14s} {j['partition']:8s} {j['cores']:>2d}c/{j['mem_gb']:>3d}G/{j['hours']:>2d}h  {arr:16s} {j['name']}")
say("")
say("Edges (afterok; --kill-on-invalid-dep=yes):")
for j in jobs:
    if j["deps"] == "-":
        continue
    d = j["deps"].split(",")
    if "[" in d[0]:
        byarr = defaultdict(list)
        for x in d:
            a, i = x[:-1].split("[")
            byarr[a].append(i)
        txt = "; ".join(f"{a}[{','.join(v)}]" for a, v in byarr.items())
    else:
        txt = ", ".join(d)
    say(f"  {j['key']:14s} <- {txt}")
say("")
say("GTDB-Tk groups (expected bins = kept bins of all tiers in the replay; time = "
    f"{gt['fixed_min']} min + {gt['min_per_bin']} min/bin on 8 cores):")
for r in grows:
    say(f"  {r[0]} {r[1]}: {len(r[2].split(','))} animals, {r[3]} bins, start ~{hhmm(float(r[4]))} end ~{hhmm(float(r[5]))} "
        f"(limit {r[6]} h)")
say("")
g = cfg["guesses"]
t_c = max(gend.values()) + 0.25
t_t, t_f = t_c + g["tables_h"], t_c + g["function_h"]
t_p1 = max(t_t, t_f) + g["p1_h"]
say("Timeline in hours from the first start, queue waits not included (GUESS = no CSC time measured yet):")
say(f"  refinement: last animal ends ~{hhmm(max(fin.values()))} (first-run metaWRAP + CheckM2 + {EXTRA_S // 60} min per animal)")
say(f"  GTDB-Tk: last group ends ~{hhmm(max(gend.values()))}")
say("  read tables TR: from the start, ~1 h (GUESS), before P1")
say(f"  check C ~{hhmm(t_c)}; tables ~{hhmm(t_t)} (GUESS {g['tables_h']} h); function set ~{hhmm(t_f)} "
    f"(GUESS {g['function_h']} h); 10h ~{hhmm(t_t + 0.25)}")
say(f"  P1 ~{hhmm(t_p1)} (GUESS {g['p1_h']} h); P2a ~{hhmm(t_p1 + g['p2a_h'])} (GUESS {g['p2a_h']} h); "
    f"P2b ~{hhmm(t_p1 + g['p2b_h'])} (GUESS {g['p2b_h']} h)" + ("; then P2c IQ-TREE (up to 72 h)" if cfg["iqtree"] else ""))
say(f"Expected CPU BU (small-partition rate): {sum(j['expected_bu'] for j in jobs):,.0f}")
open(f"{PD}/report.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
json.dump({"expected_bu": round(sum(j["expected_bu"] for j in jobs), 1),
           "over": [p for p in P if P[p]["queued"] + sum(j["ntasks"] for j in jobs if j["partition"] == p) > P[p]["max_submit"]],
           "scratch_animals": modes["scratch"]}, open(f"{PD}/summary.json", "w"))
