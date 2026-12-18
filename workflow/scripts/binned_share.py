"""Share of the assembled bases in analysis-set bins, per sample and per host group (rule `binned_share`).

Usage: binned_share.py SETTINGS_JSON S1 BINS_TSV ASM_DIR BINA_RUNS_DIR OUT_SAMPLES OUT_GROUPS [S4_BINS]

Per run: all MEGAHIT contigs (assembled bases) and the contigs >= `min_contig` (the binning input length), against
the contigs of the run's analysis-set bins (refined_bins/*.fa). Fails if a bin contig is missing from the assembly,
is shorter than `min_contig`, sits in two bins, or if a bin's bases differ from `size_bp` of the bin table.
Host-group rows pool the bases of their samples; the per-sample shares are summarised as median and range.
With S4_BINS (a version of supplement/S4_bins.tsv), only the bins with `analysis_set` yes and `bacterial` yes count
in the numerator and in `analysis_bins` (every bin FASTA is still checked against the bin table).
"""

import csv
import glob
import json
import os
import statistics
import sys


def fasta_lengths(path):
    lengths, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        lengths[name] = n
    return lengths


def pct(a, b):
    return f"{100 * a / b:.2f}" if b else "NA"


def main(settings, s1_path, bins_path, asm_dir, bina_runs, out_samples, out_groups, s4_path=None):
    cfg = json.loads(settings)
    min_len = cfg["min_contig"]
    runs = set(cfg["runs"])
    with open(s1_path) as fh:
        s1 = [r for r in csv.DictReader(fh, delimiter="\t") if r["run_accession"] in runs]
    if len(s1) != len(runs):
        sys.exit(f"S1 has {len(s1)} of the {len(runs)} binned runs")
    size_bp = {}
    with open(bins_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            size_bp[(r["run_accession"], r["bin"])] = int(r["size_bp"])
    keep = None
    if s4_path:
        with open(s4_path) as fh:
            keep = {r["bin_id"] for r in csv.DictReader(fh, delimiter="\t")
                    if r["analysis_set"] == "yes" and r["bacterial"] == "yes"}

    rows = []
    for s in s1:
        run = s["run_accession"]
        asm = fasta_lengths(f"{asm_dir}/{run}/megahit/asm/{run}.contigs.fa")
        long_ = [v for v in asm.values() if v >= min_len]
        seen, binned_bp, nbins, nfiles, ncontigs = set(), 0, 0, 0, 0
        for fa in sorted(glob.glob(f"{bina_runs}/{run}/refined_bins/*.fa")):
            b = os.path.basename(fa)[:-3]
            bl = fasta_lengths(fa)
            for c, n in bl.items():
                if asm.get(c) != n:
                    sys.exit(f"{run} {b} {c}: not in the assembly at length {n}")
                if n < min_len:
                    sys.exit(f"{run} {b} {c}: {n} bp < {min_len}")
                if c in seen:
                    sys.exit(f"{run} {c}: in two bins")
                seen.add(c)
            if sum(bl.values()) != size_bp.get((run, b)):
                sys.exit(f"{run} {b}: {sum(bl.values())} bp vs size_bp {size_bp.get((run, b))}")
            nfiles += 1
            if keep is not None and f"{run}__{b}" not in keep:
                continue
            binned_bp += sum(bl.values())
            ncontigs += len(bl)
            nbins += 1
        expected = sum(1 for k in size_bp if k[0] == run)
        if nfiles != expected:
            sys.exit(f"{run}: {nfiles} bin FASTAs vs {expected} rows in the bin table")
        rows.append(
            {
                "run_accession": run,
                "sample_id": s["sample_id"],
                "host": s["host"],
                "analysis_bins": nbins,
                "assembled_bp": sum(asm.values()),
                "contigs": len(asm),
                f"assembled_bp_ge_{min_len}": sum(long_),
                f"contigs_ge_{min_len}": len(long_),
                "binned_bp": binned_bp,
                "binned_contigs": ncontigs,
                "binned_share_of_assembled_pct": pct(binned_bp, sum(asm.values())),
                f"binned_share_of_ge_{min_len}_pct": pct(binned_bp, sum(long_)),
            }
        )
    order = {h: i for i, h in enumerate(cfg["host_order"])}
    rows.sort(key=lambda r: (order.get(r["host"], len(order)), r["run_accession"]))
    with open(out_samples, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    long_bp, a_col, l_col = f"assembled_bp_ge_{min_len}", "binned_share_of_assembled_pct", f"binned_share_of_ge_{min_len}_pct"
    groups = [(h, [r for r in rows if r["host"] == h]) for h in cfg["host_order"]]
    groups.append(("All animals", rows))
    out = []
    for h, g in groups:
        if not g:
            continue
        rec = {
            "host_group": h,
            "samples": len(g),
            "samples_with_bins": sum(1 for r in g if r["analysis_bins"]),
            "analysis_bins": sum(r["analysis_bins"] for r in g),
            "assembled_bp": sum(r["assembled_bp"] for r in g),
            long_bp: sum(r[long_bp] for r in g),
            "binned_bp": sum(r["binned_bp"] for r in g),
        }
        rec["pooled_share_of_assembled_pct"] = pct(rec["binned_bp"], rec["assembled_bp"])
        rec[f"pooled_share_of_ge_{min_len}_pct"] = pct(rec["binned_bp"], rec[long_bp])
        for col, tag in ((a_col, "assembled"), (l_col, f"ge_{min_len}")):
            v = [float(r[col]) for r in g if r[col] != "NA"]
            rec[f"median_sample_share_of_{tag}_pct"] = f"{statistics.median(v):.2f}"
            rec[f"range_sample_share_of_{tag}_pct"] = f"{min(v):.2f}-{max(v):.2f}"
        out.append(rec)
    with open(out_groups, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(r)


if __name__ == "__main__":
    main(*sys.argv[1:])
