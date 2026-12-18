"""Contig coverage per cell for the `_final` layouts of S6a and S8a.

Audit follow-up job 6. `docs/audit_followup/job1_final_tables.md` (d2e294f) lists "contig coverage per cell in
S6a/S8a (needs per-contig depth; not recomputed)" as not rebuilt: the old `S6a_gene_calls_by_sample.tsv` carried
`contig_coverage_per_cell_bacteria_only` and the old `S8a_acquired_three_levels.tsv` carried
`coverage_per_cell_contigs`, and neither has a counterpart in the `_final` files.

Nothing is re-searched, re-assembled or re-binned. The contig lists are taken verbatim from the committed `_final`
tables and from `docs/resistome_b_clean_density/animal_genes.tsv` (02a2e88), so the contig set is already the final
one (set B, >= 1.5 kb, B_clean_density, 508 bins). The only new input is the per-contig depth.

Depth rule, the published one (`level_comparison.py`, `supplement_s6.py`): the coverage per cell of a gene call is
the sum of the **samtools `meandepth`** (Stage 3c `map/coverage.tsv.gz`, column `meandepth`) of every contig
carrying the call, divided by the sample's cell equivalents. Contigs with a **negative** depth are left out: the
negative values are the jgi_summarize `totalAvgDepth` of Stage 3m `depth.txt` (about -1e9 for 195 contigs across
the 60 runs), and the negative-depth audit (00eda8e, `docs/negative_depth_audit/`) found none of them in an S6a
contig list and no published value changed by them. This script counts the exclusions per row so the claim is
visible rather than assumed, and it stops if any samtools `meandepth` is negative.

Two gene units, as in `S8a_acquired_three_levels_final.tsv`:
- `headline` - the contig list of `S6a_gene_calls_by_sample_final.tsv` (the headline unit);
- `v5` - `contigs_B_clean_density` of `docs/resistome_b_clean_density/animal_genes.tsv`, primary tier.

Outputs (new files only; the script refuses to overwrite):
  supplement/S6a_contig_coverage_per_cell_final.tsv - one row per S6a_final row that has a contig
  supplement/S8a_contig_coverage_per_cell_final.tsv - one row per S8a_final row that has a contig call
  docs/audit_followup/contig_coverage_negative_depth.tsv - the negative-depth contigs and whether any row used one

The public bat run (`results/public_bats`) is neither read nor written.

usage: audit_followup_contig_coverage.py <repo root> <results dir> <assembly dir>
"""
import csv
import glob
import gzip
import os
import sys
from collections import defaultdict

csv.field_size_limit(10**9)

PRIMARY_TIER = "primary"


def rd(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_new_tsv(path, cols, rows):
    if os.path.exists(path):
        sys.exit(f"refusing to overwrite {path}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main():
    if len(sys.argv) != 4:
        sys.exit("usage: audit_followup_contig_coverage.py <repo root> <results dir> <assembly dir>")
    root, res, asm = (a.rstrip("/") for a in sys.argv[1:4])
    if "public_bats" in res or "public_bats" in asm:
        sys.exit("refusing to read the public bat run")
    sup, docs = f"{root}/supplement", f"{root}/docs"

    s6a = list(rd(f"{sup}/S6a_gene_calls_by_sample_final.tsv"))
    s8a = list(rd(f"{sup}/S8a_acquired_three_levels_final.tsv"))
    runs = sorted({r["run_accession"] for r in s6a})

    # ---------- per-contig depth -------------------------------------------------------------------
    # samtools meandepth: the value the published coverage-per-cell columns used.
    depth = {}
    for run in runs:
        for r in rd(f"{asm}/{run}/map/coverage.tsv.gz"):
            d = float(r["meandepth"])
            if d < 0:
                sys.exit(f"negative samtools meandepth: {run} {r['#rname']} {d}")
            depth[(run, r["#rname"])] = d
    # the negative depths are jgi_summarize's totalAvgDepth (Stage 3m depth.txt)
    # read every Stage 3m depth file, not only the runs that have an S6a row, so the audit table is complete
    negative = {}
    jgi_runs = sorted(os.path.basename(os.path.dirname(p))
                      for p in glob.glob(f"{res}/stage3m_binning/runs/*/depth.txt"))
    no_jgi = [r for r in runs if r not in set(jgi_runs)]
    for run in jgi_runs:
        path = f"{res}/stage3m_binning/runs/{run}/depth.txt"
        for r in rd(path):
            d = float(r["totalAvgDepth"])
            if d < 0:
                negative[(run, r["contigName"])] = d
    print(f"{len(depth)} samtools depths, {len(negative)} contigs with a negative jgi depth "
          f"in {len({r for r, _c in negative})} of {len(jgi_runs)} binned runs; "
          f"no jgi depth file for {no_jgi}")

    used_negative = defaultdict(list)   # (run, contig) -> ["S6a <gene>", ...]

    def coverage(run, contigs, cells, tag):
        """Depth sum / cells over the contigs, leaving out any with a negative depth."""
        total, used, dropped = 0.0, 0, 0
        for c in contigs:
            if (run, c) in negative:
                used_negative[(run, c)].append(tag)
                dropped += 1
                continue
            if (run, c) not in depth:
                sys.exit(f"{run} {c} has no Stage 3c coverage row ({tag})")
            total += depth[(run, c)]
            used += 1
        return total, used, dropped, (total / cells if cells else None)

    # ---------- S6a ---------------------------------------------------------------------------------
    # the old 500 bp / bacteria-only S6a, for the regression check: where the final rules left the contig list
    # unchanged, the rebuilt coverage per cell must reproduce the published value exactly.
    old6 = {(r["run_accession"], r["category"], r["gene"]): r
            for r in rd(f"{sup}/S6a_gene_calls_by_sample.tsv")}
    s6_rows, problems, changed_set = [], [], 0
    for r in s6a:
        contigs = [c for c in r["contig_list"].split(";") if c]
        if not contigs:
            continue
        cells = float(r["cells"]) if r["cells"] else 0.0
        run = r["run_accession"]
        total, used, dropped, cpc = coverage(run, contigs, cells, f"S6a {r['category']} {r['gene']}")
        s6_rows.append({
            "host_group": r["host_group"], "run_accession": run, "sample_id": r["sample_id"],
            "cells": r["cells"], "category": r["category"], "gene": r["gene"],
            "n_contigs": r["n_contigs"],
            "n_contigs_with_depth": used,
            "n_contigs_negative_depth_excluded": dropped,
            "contig_depth_sum": f"{total:.6g}",
            "contig_coverage_per_cell": f"{cpc:.6g}" if cpc is not None else "",
            "contig_set_same_as_old_S6a": "", "contig_coverage_per_cell_old_S6a": "",
        })
        o = old6.get((run, r["category"], r["gene"]))
        old_list = [c for c in o["contig_list_bacteria_only"].split(";") if c] if o else []
        same = bool(o) and set(old_list) == set(contigs)
        s6_rows[-1]["contig_set_same_as_old_S6a"] = "yes" if same else "no"
        s6_rows[-1]["contig_coverage_per_cell_old_S6a"] = \
            o["contig_coverage_per_cell_bacteria_only"] if o else ""
        if same:
            want = float(o["contig_coverage_per_cell_bacteria_only"])
            if abs(cpc - want) > 1e-5 * max(1.0, abs(want)):
                problems.append(f"S6a {run} {r['category']} {r['gene']}: {cpc:.6g} vs published {want:.6g}")
        else:
            changed_set += 1
    if problems:
        sys.exit("regression check failed:\n  " + "\n  ".join(problems))
    print(f"regression check passed: {len(s6_rows) - changed_set} of {len(s6_rows)} S6a rows keep the old "
          f"contig set and reproduce the published coverage per cell; {changed_set} have a different "
          f"contig set under the final rules")

    # ---------- S8a: the headline unit from S6a_final, the v5 unit from animal_genes -----------------
    head = {(r["run_accession"], r["gene"]): r for r in s6a if r["category"] == "acquired"}
    v5 = {}
    for r in rd(f"{docs}/resistome_b_clean_density/animal_genes.tsv"):
        if r["length_tier"] == PRIMARY_TIER and r["in_acquired_set_B_clean_density"] == "1":
            v5[(r["run_accession"], r["gene_unit"])] = [c for c in r["contigs_B_clean_density"].split(";") if c]
    cells_of = {r["run_accession"]: float(r["cells"]) for r in s6a if r["cells"]}

    s8_rows = []
    for r in s8a:
        run, gene = r["run_accession"], r["gene"]
        hc = [c for c in head.get((run, gene), {}).get("contig_list", "").split(";") if c]
        vc = v5.get((run, gene), [])
        if not hc and not vc:
            continue
        cells = cells_of.get(run, 0.0)
        ht, hu, hd, hcpc = coverage(run, hc, cells, f"S8a headline {gene}") if hc else (0.0, 0, 0, None)
        vt, vu, vd, vcpc = coverage(run, vc, cells, f"S8a v5 {gene}") if vc else (0.0, 0, 0, None)
        s8_rows.append({
            "host_group": r["host_group"], "run_accession": run, "sample_id": r["sample_id"],
            "cells": f"{cells:.6g}" if cells else "", "gene": gene,
            "contig_headline": r["contig_headline"], "contig_v5": r["contig_v5"],
            "n_contigs_headline": len(hc),
            "n_contigs_headline_negative_depth_excluded": hd,
            "coverage_per_cell_contigs_headline": f"{hcpc:.6g}" if hcpc is not None else "",
            "n_contigs_v5": len(vc),
            "n_contigs_v5_negative_depth_excluded": vd,
            "coverage_per_cell_contigs_v5": f"{vcpc:.6g}" if vcpc is not None else "",
        })

    # ---------- the negative-depth contigs, and whether any row used one ----------------------------
    neg_rows = []
    for (run, contig), d in sorted(negative.items()):
        neg_rows.append({
            "run_accession": run, "contig": contig,
            "jgi_total_avg_depth": f"{d:.6g}",
            "samtools_meandepth": f"{depth[(run, contig)]:.6g}" if (run, contig) in depth else "",
            "in_a_final_S6a_or_S8a_contig_list": "yes" if (run, contig) in used_negative else "no",
            "rows_that_listed_it": ";".join(used_negative.get((run, contig), ())),
        })
    n_used = sum(1 for r in neg_rows if r["in_a_final_S6a_or_S8a_contig_list"] == "yes")
    print(f"negative-depth contigs in a final S6a/S8a contig list: {n_used} of {len(neg_rows)}")

    write_new_tsv(f"{sup}/S6a_contig_coverage_per_cell_final.tsv", list(s6_rows[0].keys()), s6_rows)
    write_new_tsv(f"{sup}/S8a_contig_coverage_per_cell_final.tsv", list(s8_rows[0].keys()), s8_rows)
    write_new_tsv(f"{docs}/audit_followup/contig_coverage_negative_depth.tsv",
                  list(neg_rows[0].keys()), neg_rows)
    return n_used


if __name__ == "__main__":
    main()
