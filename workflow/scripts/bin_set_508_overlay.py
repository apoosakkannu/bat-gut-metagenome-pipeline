"""Build the 508-bin overlay of the binning analysis set for the `_508` rebuild (docs/bin_set_508/rebuild).

usage: bin_set_508_overlay.py <S4_bins_508.tsv> <overlay results dir> <report tsv>

The overlay is a private copy of `results/` made of per-file symlinks (`cp -as`). This script replaces, inside the
overlay only, the files that define which bins form the analysis set, so that every rule run there sees the 508
bacterial analysis bins (S4_bins_508: analysis_set = yes and bacterial = yes) and nothing else:

- stage3m_binning/analysis/all/bins.tsv and runs/<run>/bins.tsv: rows of the other bins removed;
- stage3m_binning/analysis/runs/<run>/refined_bins/<bin>.fa: symlinks of the other bins removed (their contigs
  count as unbinned, as for any bin outside the analysis set);
- funcgen/funcgen_bins.tsv: rows of the other bins removed (bin_roles requires the same bins as bin_omes).

Nothing is re-binned or re-searched; the files the overlay links to are never written.
"""
import csv
import os
import sys

s4_path, overlay, report = sys.argv[1:4]
BINA = os.path.join(overlay, "stage3m_binning", "analysis")


def rows(path):
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        return r.fieldnames, list(r)


def rewrite(path, keep_row):
    """Replace the symlink (or file) at `path` by a real file holding the kept rows; return rows removed."""
    fields, data = rows(path)
    kept = [r for r in data if keep_row(r)]
    os.remove(path)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)
    return len(data) - len(kept), len(kept)


_, s4 = rows(s4_path)
keep = {r["bin_id"] for r in s4 if r["analysis_set"] == "yes" and r["bacterial"] == "yes"}
if len(keep) != 508:
    sys.exit(f"expected 508 bins, S4_bins_508 gives {len(keep)}")

out = []
n_rm, n_kept = rewrite(f"{BINA}/all/bins.tsv", lambda r: f"{r['run_accession']}__{r['bin']}" in keep)
out.append(("analysis/all/bins.tsv", n_rm, n_kept))
if n_kept != 508:
    sys.exit(f"analysis/all/bins.tsv keeps {n_kept} bins, not 508")
for run in sorted(os.listdir(f"{BINA}/runs")):
    t = f"{BINA}/runs/{run}/bins.tsv"
    if os.path.exists(t):
        n_rm, n_kept = rewrite(t, lambda r: f"{r['run_accession']}__{r['bin']}" in keep)
        if n_rm:
            out.append((f"analysis/runs/{run}/bins.tsv", n_rm, n_kept))
    d = f"{BINA}/runs/{run}/refined_bins"
    if os.path.isdir(d):
        for fa in sorted(os.listdir(d)):
            if fa.endswith(".fa") and f"{run}__{fa[:-3]}" not in keep:
                p = os.path.join(d, fa)
                if not os.path.islink(p):
                    sys.exit(f"{p} is not an overlay symlink; refusing to remove it")
                os.remove(p)
                out.append((f"analysis/runs/{run}/refined_bins/{fa}", 1, 0))
n_rm, n_kept = rewrite(os.path.join(overlay, "funcgen", "funcgen_bins.tsv"), lambda r: r["bin_id"] in keep)
out.append(("funcgen/funcgen_bins.tsv", n_rm, n_kept))
if n_kept != 508:
    sys.exit(f"funcgen_bins.tsv keeps {n_kept} bins, not 508")

with open(report, "w") as fh:
    fh.write("overlay_file\trows_or_files_removed\trows_kept\n")
    for p, a, b in out:
        fh.write(f"{p}\t{a}\t{b}\n")
print(f"overlay: {len(out)} files changed")
