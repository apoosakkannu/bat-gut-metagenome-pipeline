"""CPU billing units (BU) of the CSC route, per sample and in total, from config/csc/samples.tsv and config/csc/route.env.
usage: python3 -I scripts/csc/cost_table.py > docs/csc/cost_per_sample.tsv     (summary on stderr)
Rules (the same as scripts/csc/common.sh and the submit scripts):
  billing per hour = max(0.75 x cores, 0.375 x GiB memory) + 0.02 x GiB of --bb local disk
  sample job: expected hours = 1.5 x (workstation hours + 0.1 h/Gbp host removal + K2_LOAD_HOURS); workstation hours =
    measured for the 23 of the first run, else 0.73 + 0.622 h/Gbp; time limit = job_hours of the sheet;
    guard = expected BU x BUDGET_FACTOR (what the budget check asks to be left before it submits)
  main screens job (screens patch): 8 cores, 128 GiB, 3 h + K2_LOAD_HOURS + PLANT_HOURS (plant marker screens, 0.1 h)
  + VIRULENCEFINDER_HOURS (0.25 h, 2026-12-04)
  expected, 6 h limit (the screens job; the function set job limit is 12 h, not used here)
  short-contig screens (supporting information, 200-499 bp): 8 cores, 48 GB, 1.5 h expected; OPTIONAL since 2026-12-04
    (every screen on contigs >= 500 bp), listed but not in total_expected_bu
  function job (scripts/csc/submit_function.sh): FUNCTION_CORES / FUNCTION_MEM (16 cores, 64 GiB), FUNCTION_SAMPLE_HOURS
    expected per sample, 2 h limit; one set job (FUNCTION_SET_HOURS) in the fixed costs
  before = the same with 48 GB sample and screens jobs and no Kraken2 load (Standard-16 inside the 48 GB jobs).
Standard library only.
"""
import csv, os, re, sys

TOP = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
env = {}
for line in open(os.path.join(TOP, "config/csc/route.env")):
    m = re.match(r"([A-Z0-9_]+)=([^\s#]+)", line)
    if m:
        env[m.group(1)] = m.group(2)
CORES = int(env["SAMPLE_CORES"]); MEM = float(env["SAMPLE_MEM"].rstrip("G")); K2 = float(env["K2_LOAD_HOURS"])
FACTOR = float(env["BUDGET_FACTOR"]); OLD_MEM = 48.0
FN_CORES = int(env["FUNCTION_CORES"]); FN_MEM = float(env["FUNCTION_MEM"].rstrip("G"))
FN_H = float(env["FUNCTION_SAMPLE_HOURS"]); FN_SET_H = float(env["FUNCTION_SET_HOURS"])
TM = float(env["TABLES_MEM"].rstrip("G"))
VF_H = float(env["VIRULENCEFINDER_HOURS"])  # CGE VirulenceFinder in the screens job (2026-12-04)  # tables job memory (read tables with copies per cell, 2026-12-04)
# Plant marker screens in the main screens job (scripts/csc/rules/plant_screens.smk): stand-in samples 1.1 / 1.6 / 5.3 min
# (RAE_8 / RAE_6 / F_2914, 0.17-1.03 M proteins) with every step one after the other at 4 threads on the workstation;
# 0.1 h covers the longest one.
PLANT_HOURS = 0.1


def rate(cores, mem, disk=0.0):
    return max(0.75 * cores, 0.375 * mem) + 0.02 * disk


rows = list(csv.DictReader(open(os.path.join(TOP, "config/csc/samples.tsv")), delimiter="\t"))
cols = ["sample", "batch", "gbp", "ws_hours", "ws_hours_source", "cores", "mem_gib", "local_disk_gb", "job_hours_limit",
        "expected_hours", "bu_per_hour", "sample_expected_bu", "sample_guard_bu", "sample_bu_at_limit",
        "screens_mem_gib", "screens_expected_hours", "screens_expected_bu", "short_screens_expected_bu",
        "function_expected_hours", "function_expected_bu",
        "total_expected_bu", "before_sample_expected_bu", "before_screens_expected_bu", "before_total_expected_bu"]
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(cols)
tot = {c: 0.0 for c in cols[9:]}
for r in rows:
    g = float(r["gbp"]); d = float(r["local_disk_gb"])
    ws = float(r["ws_hours"]) if r["ws_hours_source"].startswith("measured") else 0.73 + 0.622 * g
    h = 1.5 * (ws + 0.1 * g + K2); rt = rate(CORES, MEM, d); e = h * rt
    sc_h = 3 + K2 + PLANT_HOURS + VF_H; sc = sc_h * rate(8, 128); short = 1.5 * rate(8, 48)
    bh = 1.5 * (ws + 0.1 * g); be = bh * rate(CORES, OLD_MEM, d); bsc = 3 * rate(8, OLD_MEM)
    fn = FN_H * rate(FN_CORES, FN_MEM)
    vals = [h, rt, e, e * FACTOR, int(r["job_hours"]) * rt, 128, sc_h, sc, short, FN_H, fn, e + sc + fn, be, bsc,
            be + bsc + short]
    for c, v in zip(cols[9:], vals):
        tot[c] += v
    w.writerow([r["sample"], r["batch"], f"{g:.2f}", f"{ws:.2f}", r["ws_hours_source"], CORES, f"{MEM:g}", int(d),
                r["job_hours"]] + [f"{v:.1f}" if isinstance(v, float) else v for v in vals])
n = len(rows)
fixed = {"GTDB-Tk once over all bins (README: ~390)": 390.0,
         f"host index builds ({len(set(r['host_index'] for r in rows))} x 1.2 h x 12 BU/h)": len(set(r["host_index"] for r in rows)) * 1.2 * rate(16, 32),
         f"tables ({len(set(r['batch'] for r in rows))} batches + ALL, 1 core {TM:g} GB, ~1 h each)": (len(set(r["batch"] for r in rows)) + 1) * rate(1, TM),
         "Kraken2 PlusPF check job (at most 2 h x 1.5 BU/h)": 2 * rate(2, 4),
         f"function set job over all bins ({FN_SET_H:g} h x {rate(FN_CORES, FN_MEM):g} BU/h)": FN_SET_H * rate(FN_CORES, FN_MEM)}
sys.stderr.write(f"{n} samples\n")
for k in ("expected_hours", "sample_expected_bu", "sample_guard_bu", "sample_bu_at_limit", "screens_expected_bu",
          "short_screens_expected_bu", "function_expected_bu", "total_expected_bu", "before_sample_expected_bu", "before_screens_expected_bu",
          "before_total_expected_bu"):
    sys.stderr.write(f"  sum {k}: {tot[k]:,.1f}\n")
fx = sum(fixed.values())
for k, v in fixed.items():
    sys.stderr.write(f"  {k}: {v:,.1f}\n")
fn_set = FN_SET_H * rate(FN_CORES, FN_MEM)  # the "before" column has no function step
new = tot["total_expected_bu"] + fx; old = tot["before_total_expected_bu"] + fx - fn_set
sys.stderr.write(f"TOTAL expected now: {new:,.0f} CPU BU; x {FACTOR} guard: {new * FACTOR:,.0f}\n")
sys.stderr.write(f"TOTAL expected before (48 GB, Standard-16): {old:,.0f} CPU BU; x {FACTOR}: {old * FACTOR:,.0f}\n")
