"""Publish `_508` rebuilds from the overlay export beside the 509/517-bin originals (docs/bin_set_508/rebuild).

usage: bin_set_508_publish.py <group> <overlay repo> <target repo> <changes tsv> <summary tsv> <path> [<path> ...]

For every repo-relative <path> rebuilt in the overlay: when it is byte-identical to the original in the target repo
it is recorded as `unchanged` and not copied; otherwise it is copied to `<stem>_508<suffix>` beside the original
(never over an existing file) and, for tables, every changed cell goes to <changes tsv> through
bin_set_508_compare.py. One summary line per path goes to <summary tsv>.
"""
import filecmp
import os
import shutil
import subprocess
import sys

group, overlay, target, changes, summary = sys.argv[1:6]
paths = sys.argv[6:]
here = os.path.dirname(os.path.abspath(__file__))
TABLE = (".tsv", ".tsv.gz", ".csv")


def name_508(p):
    for ext in (".tsv.gz", ".columns.tsv", ".tsv", ".png", ".pdf", ".txt", ".nwk", ".md", ".csv", ".svg"):
        if p.endswith(ext):
            return p[: -len(ext)] + "_508" + ext
    root, ext = os.path.splitext(p)
    return root + "_508" + ext


new = not os.path.exists(summary)
with open(summary, "a") as sfh:
    if new:
        sfh.write("group\tfile\tfile_508\tstatus\tdetail\n")
    for p in paths:
        src, orig, dst = os.path.join(overlay, p), os.path.join(target, p), os.path.join(target, name_508(p))
        if not os.path.exists(src):
            sfh.write(f"{group}\t{p}\t\tnot_built\tno output in the overlay\n")
            continue
        if os.path.exists(orig) and filecmp.cmp(src, orig, shallow=False):
            sfh.write(f"{group}\t{p}\t\tunchanged\tbyte-identical to the original\n")
            continue
        if os.path.exists(dst):
            sys.exit(f"{dst} exists; refusing to overwrite")
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(src, dst)
        detail = ""
        if p.endswith(TABLE) and os.path.exists(orig):
            detail = subprocess.run(
                [sys.executable, "-I", os.path.join(here, "bin_set_508_compare.py"), p, orig, src, changes],
                check=True, capture_output=True, text=True).stdout.strip().split("\t", 1)[1]
        elif not os.path.exists(orig):
            detail = "new file (no original)"
        else:
            detail = "binary/text differs"
        sfh.write(f"{group}\t{p}\t{name_508(p)}\tchanged\t{detail}\n")
        print(f"{p} -> {name_508(p)}: {detail}")
