"""Views of the finished CSC results in the layout the first manuscript's set-level scripts read
(results/public_bats_csc/post/<set>/ plays the part of the first manuscript's results/ folder). Nothing is
recomputed here: tables are split by host group, folders are linked, GTDB-Tk tables of two job sets are concatenated.

  context <post.json> <out dir>
      sheet.tsv (run_accession, sample_id, group, host, batch, diet, species, csc_batch, study: the first manuscript's
      sample-sheet columns, host group = post.group_column of the CSC sheet), context.json (groups in post.group_order,
      their labels, the set's samples) and samples_left_out.tsv (set samples whose screens are not finished).
  split <out dir> <kind: reads|contigs> <set table dir>
      the set's table(s) split by host group into <out dir>/stage3b_reads_<group>/ (hits_card_internal.tsv,
      samples.tsv) or <out dir>/stage3c_assembly_<group>/ (hits_card_internal.tsv + a `runs` link to the per-run
      Stage 3c folder), the first manuscript's per-host-set layout. Rows of `control` samples go into every group's
      table, as the two blanks did in the first manuscript (the CSC sheet has none).
  bins <out dir> <analysis runs dir> <gtdbtk out dirs, comma-separated>
      <out dir>/stage3m_binning/analysis/runs/<s> links for the set's samples only (the scripts glob runs/*), and
      <out dir>/funcgen/gtdbtk/out/: GTDB-Tk's summary and marker tables of every listed out folder (ALL and
      ALL_deep_last are two GTDB-Tk job sets) concatenated under one header.
Standard library only.
"""
import csv
import gzip
import json
import os
import sys

csv.field_size_limit(10**9)


def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return r.fieldnames, list(r)


def write(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def link(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.islink(dst) or os.path.exists(dst):
        os.remove(dst)
    os.symlink(os.path.abspath(src), dst)


def context(post_json, out):
    p = json.load(open(post_json))
    _, sheet = rd(p["sheet"])
    by = {r["sample"]: r for r in sheet}
    rows, left = [], []
    for s in p["samples"]:
        r = by[s]
        miss = [k for k, path in p["required"].items() if not os.path.exists(path.format(s=s))]
        if miss:
            left.append({"sample": s, "missing": ";".join(miss)})
            continue
        g = r[p["group_column"]].strip()
        if not g:
            sys.exit(f"{s}: empty {p['group_column']} in {p['sheet']}")
        rows.append({"run_accession": s, "sample_id": r.get("sample_id") or s, "group": "control" if g == "control" else r["batch"],
                     "host": g, "batch": g, "diet": r.get("diet", ""), "species": r.get("species", ""),
                     "csc_batch": r.get("batch", ""), "study": r.get("study", "")})
    if not rows:
        sys.exit("no sample of the set has finished screens")
    present = {r["host"] for r in rows if r["group"] != "control"}
    order = [g for g in p["group_order"] if g in present] + sorted(present - set(p["group_order"]))
    write(f"{out}/sheet.tsv", list(rows[0]), rows)
    write(f"{out}/samples_left_out.tsv", ["sample", "missing"], left)
    ctx = {"set": p["set"], "groups": order, "labels": {g: g.replace("_", " ").capitalize() for g in order},
           "samples": [r["run_accession"] for r in rows],
           "bin_function_table": f"{os.path.abspath(out)}/bin_function_table/bin_function_table.tsv",
           "level_comparison_genes": f"{os.path.abspath(out)}/level_comparison/genes.tsv"}
    json.dump(ctx, open(f"{out}/context.json", "w"), indent=1)
    print(f"{p['set']}: {len(rows)} samples in {len(order)} host groups {order}; {len(left)} left out")


def split(out, kind, src):
    _, sheet = rd(f"{out}/sheet.tsv")
    ctx = json.load(open(f"{out}/context.json"))
    host = {r["run_accession"]: ("control" if r["group"] == "control" else r["host"]) for r in sheet}
    names = ["hits_card_internal.tsv"] + (["samples.tsv"] if kind == "reads" else [])
    stem = "stage3b_reads" if kind == "reads" else "stage3c_assembly"
    for name in names:
        cols, rows = rd(f"{src}/{name}")
        for g in ctx["groups"]:
            keep = [r for r in rows if host.get(r["run_accession"]) in (g, "control")]
            write(f"{out}/{stem}_{g}/{name}", cols, keep)
        extra = sorted({r["run_accession"] for r in rows} - set(host))
        print(f"{name}: {len(rows)} rows split into {len(ctx['groups'])} groups; rows of {len(extra)} runs outside "
              f"the set's finished samples left out {extra[:5]}")
    if kind == "contigs":
        for g in ctx["groups"]:
            link(json.load(open(f"{out}/post.json"))["stage3c_runs"], f"{out}/{stem}_{g}/runs")


def bins(out, analysis_runs, gtdb_outs):
    ctx = json.load(open(f"{out}/context.json"))
    bin_samples = json.load(open(f"{out}/post.json"))["bin_samples"]
    for s in bin_samples:
        link(f"{analysis_runs}/{s}", f"{out}/stage3m_binning/analysis/runs/{s}")
    dirs = [d for d in gtdb_outs.split(",") if d and os.path.isdir(d)]
    if not dirs:
        sys.exit(f"no GTDB-Tk out folder among {gtdb_outs}")
    dst = f"{out}/funcgen/gtdbtk/out"
    for rel in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv", "identify/gtdbtk.bac120.markers_summary.tsv",
                "identify/gtdbtk.ar53.markers_summary.tsv"):
        cols, rows = None, []
        for d in dirs:
            if os.path.exists(f"{d}/{rel}"):
                c, r = rd(f"{d}/{rel}")
                cols = cols or c
                if c != cols:
                    sys.exit(f"{d}/{rel}: columns differ from the first GTDB-Tk set's")
                rows += r
        if cols is not None:
            write(f"{dst}/{rel}", cols, rows)
            print(f"{rel}: {len(rows)} rows from {len(dirs)} GTDB-Tk set(s)")
    print(f"{len(bin_samples)} samples linked into stage3m_binning/analysis/runs ({ctx['set']})")


if __name__ == "__main__":
    mode, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("", [])
    if mode == "context" and len(args) == 2:
        context(*args)
    elif mode == "split" and len(args) == 3:
        split(*args)
    elif mode == "bins" and len(args) == 3:
        bins(*args)
    else:
        sys.exit(__doc__)
