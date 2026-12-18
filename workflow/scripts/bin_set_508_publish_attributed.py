"""Publish `_508` rebuilds with every change attributed to its cause (docs/bin_set_508/rebuild).

usage: bin_set_508_publish_attributed.py <group> <baseline repo> <overlay repo> <target repo> <changes tsv>
                                          <summary tsv> <path>[=<key>,<key>...] ...

Three versions of each repo-relative <path>: the committed original (target repo), a baseline rebuild with the same
code on the unchanged 509/517-bin overlay (baseline repo), and the 508-bin rebuild (overlay repo). Each changed cell
or row of original -> 508 gets a cause:

- bin_set: the baseline equals the original, so the change comes from the bin set alone;
- inputs_newer_than_table: the 508 value equals the baseline value, so the change is already there when the same
  code reruns on the 509/517 bins (the committed table predates one of its inputs), not from the bin set;
- both: the baseline differs from the original and the 508 value differs from the baseline.

A changed path is copied to `<stem>_508<suffix>` beside the original, never over an existing file; a path whose
rebuild is byte-identical to the original is reported `unchanged`. Keys default to `bin_id`, else `run_accession` +
`bin`, else the first column (made unique by occurrence number). Column names of the original and the baseline are
compared after relabelling 509 and 517 to 508 (the rebuild relabels its bin-set columns, e.g. bins_509 -> bins_508).
"""
import csv
import filecmp
import gzip
import os
import re
import shutil
import sys

csv.field_size_limit(sys.maxsize)
group, base, overlay, target, changes, summary = sys.argv[1:7]
specs = sys.argv[7:]


def name_508(p):
    for ext in (".tsv.gz", ".columns.tsv", ".tsv", ".png", ".pdf", ".txt", ".nwk", ".md", ".csv", ".svg", ".json"):
        if p.endswith(ext):
            return p[: -len(ext)] + "_508" + ext
    root, ext = os.path.splitext(p)
    return root + "_508" + ext


def relabel(c):
    return re.sub(r"(?<![\d.])(509|517)(?!\d)", "508", c)


def read(path, keys, relabel_header=False):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], rows[1:]
    if relabel_header:
        header = [relabel(c) for c in header]
    if keys:
        idx = [header.index(k) for k in keys]
    elif "bin_id" in header:
        idx = [header.index("bin_id")]
    elif "run_accession" in header and "bin" in header:
        idx = [header.index("run_accession"), header.index("bin")]
    else:
        idx = [0]
    out, seen = {}, {}
    for row in body:
        row = row + [""] * (len(header) - len(row))
        k = " | ".join(row[i] for i in idx)
        seen[k] = seen.get(k, 0) + 1
        out[k if seen[k] == 1 else f"{k} #{seen[k]}"] = dict(zip(header, row))
    return header, out


def num(v):
    try:
        return float(v.rstrip("%"))
    except (ValueError, AttributeError):
        return None


def cause(o, b, n):
    if b == o:
        return "bin_set"
    if n == b:
        return "inputs_newer_than_table"
    return "both"


new_c, new_s = not os.path.exists(changes), not os.path.exists(summary)
cfh, sfh = open(changes, "a", newline=""), open(summary, "a")
cw = csv.writer(cfh, delimiter="\t", lineterminator="\n")
if new_c:
    cw.writerow(["item", "row", "column", "before", "after", "difference", "cause"])
if new_s:
    sfh.write("group\tfile\tfile_508\tstatus\trows_before\trows_after\trows_removed\trows_added\tcells_changed\t"
              "changes_bin_set\tchanges_inputs_newer_than_table\tchanges_both\tbaseline_identical_to_original\n")
for spec in specs:
    p, _, k = spec.partition("=")
    keys = [x for x in k.split(",") if x]
    orig, bpath, src = (os.path.join(x, p) for x in (target, base, overlay))
    dst = os.path.join(target, name_508(p))
    if not os.path.exists(src):
        sfh.write(f"{group}\t{p}\t\tnot_built" + "\t" * 9 + "\n")
        continue
    if os.path.exists(orig) and filecmp.cmp(src, orig, shallow=False):
        sfh.write(f"{group}\t{p}\t\tunchanged" + "\t" * 8 + "\t" +
                  ("yes" if os.path.exists(bpath) and filecmp.cmp(bpath, orig, shallow=False) else "no") + "\n")
        continue
    if os.path.exists(dst):
        sys.exit(f"{dst} exists; refusing to overwrite")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copyfile(src, dst)
    base_same = os.path.exists(bpath) and filecmp.cmp(bpath, orig, shallow=False)
    if not p.endswith((".tsv", ".tsv.gz")) or not os.path.exists(orig):
        sfh.write(f"{group}\t{p}\t{name_508(p)}\tchanged" + "\t" * 8 + "\t" + ("yes" if base_same else "no") + "\n")
        print(f"{p} -> {name_508(p)} (not a table or no original)")
        continue
    ho, ro = read(orig, keys, True)
    hb, rb = read(bpath, keys, True) if os.path.exists(bpath) else (ho, ro)
    hn, rn = read(src, keys)
    counts = {"bin_set": 0, "inputs_newer_than_table": 0, "both": 0}
    n_cells = n_rm = n_add = 0
    for c in ho:
        if c not in hn:
            g = cause(True, c in hb, False)
            counts[g] += 1
            cw.writerow([p, "", c, "column", "removed", "", g])
    for c in hn:
        if c not in ho:
            g = cause(False, c in hb, True)
            counts[g] += 1
            cw.writerow([p, "", c, "", "column added", "", g])
    for key in ro:
        if key not in rn:
            g = cause(True, key in rb, False)
            counts[g] += 1
            n_rm += 1
            cw.writerow([p, key, "(row)", "present", "removed", "", g])
    for key in rn:
        if key not in ro:
            g = cause(False, key in rb, True)
            counts[g] += 1
            n_add += 1
            cw.writerow([p, key, "(row)", "absent", "added", "", g])
    for key in ro:
        if key not in rn:
            continue
        for c in ho:
            if c not in hn:
                continue
            o, n = ro[key][c], rn[key][c]
            if o == n:
                continue
            b = rb.get(key, {}).get(c)
            g = cause(o, b, n)
            counts[g] += 1
            n_cells += 1
            x, y = num(o), num(n)
            cw.writerow([p, key, c, o, n, "" if x is None or y is None else f"{y - x:+.6g}", g])
    sfh.write(f"{group}\t{p}\t{name_508(p)}\tchanged\t{len(ro)}\t{len(rn)}\t{n_rm}\t{n_add}\t{n_cells}\t"
              f"{counts['bin_set']}\t{counts['inputs_newer_than_table']}\t{counts['both']}\t"
              f"{'yes' if base_same else 'no'}\n")
    print(f"{p} -> {name_508(p)}: rows {len(ro)} -> {len(rn)}, cells {n_cells}, causes {counts}")
cfh.close()
sfh.close()
