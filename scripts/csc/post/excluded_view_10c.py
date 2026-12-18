"""Patch 10c: the two inputs patch 10b's view does not filter and patch 10c's reruns need
(docs/csc/post/p10c_excluded_groups.md).

  fns <function set dir> <excluded dir> <samples sheet> <out dir>
       <out dir> plays the function job's set folder for funcgen_tables.py: every entry a symlink, except
       eggnog/eggnog.annotations.tsv, rewritten without the genes of the left-out bins (query `<run>__<bin>__<gene>`).
       funcgen_tables.py stops on an annotation of a bin that is neither in its bin table nor gene-called in one of
       its runs, which is what a left-out bin of a run with no kept bin is. <out dir>/fns_filtered.tsv: rows, left out.
  vf <view stage3f> <excluded dir> <samples sheet> <out dir>
       <out dir>/runs/<run>   symlinks to patch 10b's view of the screens (excluded_bins/view/stage3f), except
                              virulencefinder/hits.tsv of the runs with a left-out contig, rewritten without the hits
                              on those contigs (by its `contig` column); every other entry of the run is a symlink.
       <out dir>/vf_filtered.tsv   one row per rewritten table: rows, rows left out.
  compare <pairs tsv> <out tsv>
       every (table, unfiltered, filtered) row of <pairs tsv>: rows, rows only in either version (whole-line
       comparison) and whether the files are identical, as patch 10b's view_changes.tsv.

Standard library only. Patch 10b's view is read, never written.
"""
import csv
import os
import shutil
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from excluded_bins import load_left  # noqa: E402
from excluded_view import Names, link, write  # noqa: E402

csv.field_size_limit(1 << 30)


def fns(fns_dir, excluded_dir, sheet, out):
    animals = Names(sheet)
    left_bins, _contigs, _taxa = load_left(excluded_dir, animals)
    if os.path.lexists(out):
        shutil.rmtree(out) if not os.path.islink(out) else os.remove(out)
    os.makedirs(f"{out}/eggnog")
    for entry in sorted(os.listdir(fns_dir)):
        if entry != "eggnog":
            link(f"{fns_dir}/{entry}", f"{out}/{entry}")
    src = f"{fns_dir}/eggnog"
    for entry in sorted(os.listdir(src)):
        if entry != "eggnog.annotations.tsv":
            link(f"{src}/{entry}", f"{out}/eggnog/{entry}")
    n_in = n_out = 0
    dst = f"{out}/eggnog/eggnog.annotations.tsv"
    with open(f"{src}/eggnog.annotations.tsv", newline="") as h, open(dst + ".part", "w", newline="") as o:
        for line in h:
            if line.startswith("#"):
                o.write(line)
                continue
            n_in += 1
            run, b, _rest = line.split("\t", 1)[0].split("__", 2)
            s = animals.sample(run)
            if s is not None and (s, b) in left_bins:
                n_out += 1
            else:
                o.write(line)
    os.replace(dst + ".part", dst)
    write(f"{out}/fns_filtered.tsv", ["table", "rows", "left_out"],
          [{"table": "eggnog/eggnog.annotations.tsv", "rows": n_in, "left_out": n_out}])
    print(f"function view {out}: {n_out} of {n_in} eggNOG rows left out")


def vf(vs3f, excluded_dir, sheet, out):
    animals = Names(sheet)
    _bins, left_contigs, _taxa = load_left(excluded_dir, animals)
    if os.path.lexists(out):
        shutil.rmtree(out) if not os.path.islink(out) else os.remove(out)
    os.makedirs(f"{out}/runs")
    for entry in sorted(os.listdir(vs3f)):
        if entry != "runs":
            link(f"{vs3f}/{entry}", f"{out}/{entry}")
    touched = {s for s, _c in left_contigs}
    log = []
    for run in sorted(os.listdir(f"{vs3f}/runs")):
        src, dst = f"{vs3f}/runs/{run}", f"{out}/runs/{run}"
        s = animals.sample(run)
        hits = f"{src}/virulencefinder/hits.tsv"
        if s not in touched or not os.path.exists(hits):
            link(src, dst)
            continue
        os.makedirs(f"{dst}/virulencefinder")
        for entry in sorted(os.listdir(src)):
            if entry != "virulencefinder":
                link(f"{src}/{entry}", f"{dst}/{entry}")
        for entry in sorted(os.listdir(f"{src}/virulencefinder")):
            if entry != "hits.tsv":
                link(f"{src}/virulencefinder/{entry}", f"{dst}/virulencefinder/{entry}")
        n_in = n_out = 0
        with open(hits, newline="") as h, open(f"{dst}/virulencefinder/hits.tsv.part", "w", newline="") as o:
            header = None
            for line in h:
                f = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = f
                    if "contig" not in header:
                        sys.exit(f"{hits}: no contig column")
                    i = header.index("contig")
                    o.write(line)
                    continue
                n_in += 1
                if (s, f[i]) in left_contigs:
                    n_out += 1
                else:
                    o.write(line)
        os.replace(f"{dst}/virulencefinder/hits.tsv.part", f"{dst}/virulencefinder/hits.tsv")
        log.append({"table": f"stage3f/runs/{run}/virulencefinder/hits.tsv", "rows": n_in, "left_out": n_out})
    write(f"{out}/vf_filtered.tsv", ["table", "rows", "left_out"], log)
    print(f"VirulenceFinder view {out}: {len(log)} runs with a left-out contig, "
          f"{sum(r['left_out'] for r in log)} hits left out")


def compare(pairs, out):
    with open(pairs) as h:
        rows = [line.rstrip("\n").split("\t") for line in h if line.strip()]
    with open(out + ".part", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["table", "rows_unfiltered", "rows_filtered", "rows_only_unfiltered", "rows_only_filtered",
                    "identical"])
        for t, a, b in rows:
            la = open(a).read().splitlines() if os.path.exists(a) else []
            lb = open(b).read().splitlines()
            sa, sb = set(la[1:]), set(lb[1:])
            w.writerow([t, max(len(la) - 1, 0), len(lb) - 1, len(sa - sb), len(sb - sa), "yes" if la == lb else "no"])
    os.replace(out + ".part", out)


if __name__ == "__main__":
    cmd, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("", [])
    fn, n = {"fns": (fns, 4), "vf": (vf, 4), "compare": (compare, 2)}.get(cmd, (None, -1))
    if fn is None or len(args) != n:
        sys.exit(__doc__)
    fn(*args)
