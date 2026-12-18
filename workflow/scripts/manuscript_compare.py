"""Compare the files a real run of the light rules wrote with the existing files, one row per file.

The run happens in a private copy of the repository; `existing` is the committed file (tracked paths) or the file
in the shared results/ folder (untracked paths). For tables (.tsv/.txt/.tsv.gz/.yaml) the comparison is by content:
rows only in one file, rows in both whose cells differ, columns only in one file, and the first differing cells;
`cosmetic` marks tables whose rows match after a reorder or that differ only in whitespace or in float formatting
(values equal to 6 significant digits). Figures (.png/.pdf) and other binaries are compared byte for byte (a PDF
embeds its creation time, so a byte difference there is expected even for the same drawing).

usage: manuscript_compare.py <outputs list> <run repo> <committed repo> <shared results dir> <out.tsv>
"""
import csv
import gzip
import hashlib
import os
import sys

csv.field_size_limit(10**9)
TABLE_EXT = (".tsv", ".tsv.gz", ".txt", ".yaml", ".md", ".json")


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return fh.read().splitlines()


def norm(cell):
    try:
        return f"{float(cell.replace(',', '')):.6g}"
    except ValueError:
        return cell.strip()


def compare_table(a, b):
    la, lb = lines(a), lines(b)
    if la == lb:
        return "identical", ""
    ha, hb = la[0].split("\t"), lb[0].split("\t")
    cols_only_new = [c for c in ha if c not in hb]
    cols_only_old = [c for c in hb if c not in ha]
    if sorted(la[1:]) == sorted(lb[1:]) and ha == hb:
        return "cosmetic", "same rows in a different order"
    ra = [r.split("\t") for r in la[1:]]
    rb = [r.split("\t") for r in lb[1:]]
    if ha == hb and len(ra) == len(rb) and all([norm(x) for x in p] == [norm(y) for y in q] for p, q in zip(ra, rb)):
        return "cosmetic", "number formatting only (equal to 6 significant digits)"
    key = 0
    ka = {r[key]: r for r in ra if r}
    kb = {r[key]: r for r in rb if r}
    unique_keys = len(ka) == len(ra) and len(kb) == len(rb)
    detail = [f"rows new {len(ra)}, existing {len(rb)}"]
    if cols_only_new:
        detail.append("columns only in the new file: " + ",".join(cols_only_new[:8]))
    if cols_only_old:
        detail.append("columns only in the existing file: " + ",".join(cols_only_old[:8]))
    shared = [c for c in ha if c in hb]
    changed_cells, examples = 0, []
    if unique_keys:
        only_new = [k for k in ka if k not in kb]
        only_old = [k for k in kb if k not in ka]
        if only_new:
            detail.append(f"{len(only_new)} rows only new (e.g. {only_new[0]})")
        if only_old:
            detail.append(f"{len(only_old)} rows only existing (e.g. {only_old[0]})")
        for k in ka:
            if k not in kb:
                continue
            for c in shared:
                x = ka[k][ha.index(c)] if ha.index(c) < len(ka[k]) else ""
                y = kb[k][hb.index(c)] if hb.index(c) < len(kb[k]) else ""
                if norm(x) != norm(y):
                    changed_cells += 1
                    if len(examples) < 4:
                        examples.append(f"{k}/{c}: {y} -> {x}")
        detail.append(f"{changed_cells} changed cells")
        if examples:
            detail.append("e.g. " + "; ".join(examples))
    else:
        sa, sb = set(la[1:]), set(lb[1:])
        detail.append(f"{len(sa - sb)} lines only new, {len(sb - sa)} lines only existing")
    return "differs", " | ".join(detail)


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    listing, run_repo, committed, shared_results, out_path = sys.argv[1:]
    rows = []
    for p in [l.strip() for l in open(listing) if l.strip()]:
        new = os.path.join(run_repo, p)
        if p.startswith("results/"):
            old = os.path.join(shared_results, p[len("results/"):])
            origin = "shared results/"
        else:
            old = os.path.join(committed, p)
            origin = "committed (HEAD)"
        row = {"path": p, "existing_from": origin}
        if os.path.isdir(new):
            continue
        if not os.path.exists(new):
            row.update(result="not produced", detail="the rule failed or did not run (see the run log)")
        elif not os.path.exists(old):
            row.update(result="new", detail="no existing file")
        elif sha(new) == sha(old):
            row.update(result="identical", detail="")
        elif p.endswith(TABLE_EXT):
            res, det = compare_table(new, old)
            row.update(result=res, detail=det)
        else:
            row.update(result="differs (bytes)", detail=f"{os.path.getsize(old)} -> {os.path.getsize(new)} bytes")
        rows.append(row)
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["path", "result", "detail", "existing_from"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print(dict(Counter(r["result"] for r in rows)))


if __name__ == "__main__":
    main()
