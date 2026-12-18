"""Patch 10e: the second paper's resistance tables, S1, Table 1 and Figure 1 from contigs and bins alone, without any
read-level input (docs/csc/post/p10e_contigs_only.md).

  view   <post set dir O> <stage3f dir> <excluded dir> <sheet> <group column> <runs file> <view dir>
         Patch 10b's filtered view (excluded_view.py view: the left-out bins and contigs removed), written to
         <view dir>, then made read-free:
           O/stage3b_reads*, read_supported_*, stage3d_reads_profile   removed (they were symlinks into the set)
           O/stage3b_reads_<group>/samples.tsv   made from the sheet: run_accession, sample_id, group, cells = nan,
                                                 for the runs of <runs file> (the set's analysed samples) that are not
                                                 `left_out` = yes; control rows in every group, as view.py split does
           O/stage3b_reads_<group>/hits_card_internal.tsv   header only (no read hit)
           O/animals.tsv          the analysed animals (run_accession, sample_id, host_group; blanks as `blank`):
                                  the animal list of the 10e copies and firstms.py's {n_animals}
           O/context.json         as patch 10b's, with level_comparison_genes -> O/animals.tsv
           stage3f/runs/<run>/    without kma_* and phibase_reads (the read screens of the virulence step)
           O/stage2_cells_none/   an empty folder: S1 is made with no cells file
         The view is checked afterwards: no path under it resolves into a Stage 3b, Stage 2 cells, read-supported or
         read-profile folder, or to a KMA / PHI-base read file.
  s1     <view O> <context.json> <tables samples.tsv> <out S1.tsv>
         paper_inputs.py s1 on the view with no cells folder and no read profile, then without the columns
         cell_equivalents and kraken2_bacterial_share (also in S1.columns.tsv).
  strip  <in dir> <out dir> <table> [<table> ...]
         level_comparison tables without their read-level columns (READ_LEVEL below), and rows of
         bacteria_only_changes.tsv about such columns. Stops on a column it does not know (KEEP / READ_LEVEL), so a
         changed table is never published half-classified. genes.tsv rows: every row must have a contig call
         (contigs_uncut = 1 in either layer), otherwise it stops.
  calls_header <workflow/scripts/acquired_v3_calls.py> <out tsv>
         A header-only selected-calls table (the script's own `cols` list), for a set in which none of the fixed
         units has an acquired call (acquired_v3_calls.py stops then; patch 10b copies the set's file instead, which
         a read-free target must not read).
  zero   <context.json> <animals.tsv> <level_comparison genes.tsv> <table4_v2.tsv> <acquired_v5_by_animal.tsv> <out tsv>
         The animals with no call (no gene row in genes.tsv): their host group, and whether they are counted in
         Table 4 v2's animals_n and listed in acquired v5's by-animal table (the denominator check of the patch).

Standard library only (and paper_inputs.py, excluded_view.py of this folder).
"""
import csv
import json
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from excluded_view import link, rd, view as excluded_view, write  # noqa: E402

csv.field_size_limit(1 << 30)

READ_DIR_PREFIXES = ("stage3b_reads", "read_supported_", "stage3d_reads_profile")
READ_SCREEN_ENTRIES = ("kma_", "phibase_reads")
# Header of the empty read hit tables. Only a header is needed (the scripts read rows by name, and there are none).
HITS_HEADER = ["run_accession", "database", "template", "gene_key", "gene", "reads", "aligned_identity",
               "gene_coverage", "template_length", "copies_per_cell", "strict_v1"]

# ---- level comparison columns (names without the _bacteria_only suffix of the merged tables) -------------------------
KEEP = {
    "genes.tsv": {"host_group", "run_accession", "sample_id", "gene_set", "gene", "contigs_uncut", "contigs", "bins",
                  "bins_hq", "n_contigs", "contig_list", "bin_list"},
    "by_sample.tsv": {"host_group", "run_accession", "sample_id", "gene_set", "genes_contigs_uncut", "genes_contigs",
                      "genes_bins", "genes_bins_hq", "in_bins", "in_hq_bins", "bins_as_pct_of_contigs"},
    "by_host_group.tsv": {"host_group", "samples", "gene_set", "samples_with_genes_contigs", "genes_contigs_uncut",
                          "genes_contigs", "genes_bins", "genes_bins_hq", "in_bins", "in_hq_bins",
                          "bins_as_pct_of_contigs"},
    "summary.tsv": {"host_group", "samples", "gene_set", "genes_contigs_uncut", "genes_contigs", "genes_bins",
                    "bins_as_pct_of_contigs"},
}
# Read hits, cells (copies per cell, contig depth per cell) or a read-versus-contig comparison. In a read-free run the
# comparison columns are not wrong but meaningless (`contigs_only` = every contig gene), so they go too.
READ_LEVEL = {
    "reads_unfiltered", "reads", "read_count_unfiltered", "read_count", "read_max_reference_coverage",
    "read_copies_per_cell", "read_copies_per_cell_unfiltered", "contig_coverage_per_cell", "cells",
    "genes_reads_unfiltered", "genes_reads", "samples_with_genes_reads", "reads_only", "contigs_only", "both",
    "unfiltered_reads_only", "contigs_only_in_unfiltered_reads", "contigs_as_pct_of_reads",
    "reads_genes_in_contigs_pct", "reads_only_pairs", "reads_only_cpc_median", "reads_only_cpc_max",
    "reads_only_cpc_sum", "both_read_cpc_median", "both_pairs", "spearman_read_cpc_vs_contig_cpc",
    "reads_only_top_cpc"}
SUFFIX = "_bacteria_only"


def base(col):
    return col[: -len(SUFFIX)] if col.endswith(SUFFIX) else col


def header(path):
    with open(path, newline="") as h:
        return h.readline().rstrip("\r\n").split("\t")


# ---- view ------------------------------------------------------------------------------------------------------------
def sheet_rows(sheet, group_column, runs_file):
    runs = [x.strip() for x in open(runs_file) if x.strip()]
    by = {r["sample"]: r for r in rd(sheet)}
    missing = [s for s in runs if s not in by]
    if missing:
        sys.exit(f"runs not in {sheet}: {missing[:5]}")
    out, dropped = [], []
    for s in runs:
        r = by[s]
        if r.get("left_out", "no").strip().lower() == "yes":
            dropped.append(s)
            continue
        g = r[group_column].strip()
        if not g:
            sys.exit(f"{s}: empty {group_column} in {sheet}")
        out.append({"run_accession": s, "sample_id": r.get("sample_id") or s, "group_value": g})
    return out, dropped


def view(O, s3f, xb, sheet, group_column, runs_file, vdir):
    excluded_view(O, s3f, xb, sheet, vdir)
    VO, VF = f"{vdir}/O", f"{vdir}/stage3f"
    ctx = json.load(open(f"{VO}/context.json"))
    removed = []
    for name in sorted(os.listdir(VO)):
        if name.startswith(READ_DIR_PREFIXES):
            p = f"{VO}/{name}"
            if not os.path.islink(p):
                sys.exit(f"{p} is not a symlink of the view; not removing it")
            os.remove(p)
            removed.append(name)
    rows, dropped = sheet_rows(sheet, group_column, runs_file)
    animals = [{"run_accession": r["run_accession"], "sample_id": r["sample_id"],
                "host_group": "blank" if r["group_value"] == "control" else r["group_value"]} for r in rows]
    unknown = sorted({a["host_group"] for a in animals} - set(ctx["groups"]) - {"blank"})
    if unknown:
        sys.exit(f"host groups of the sheet not in the set's context: {unknown}")
    for g in ctx["groups"]:
        d = f"{VO}/stage3b_reads_{g}"
        os.makedirs(d)
        write(f"{d}/samples.tsv", ["run_accession", "sample_id", "group", "cells"],
              [{"run_accession": a["run_accession"], "sample_id": a["sample_id"],
                "group": "control" if a["host_group"] == "blank" else "sample", "cells": "nan"}
               for a in animals if a["host_group"] in (g, "blank")])
        write(f"{d}/hits_card_internal.tsv", HITS_HEADER, [])
    write(f"{VO}/animals.tsv", ["run_accession", "sample_id", "host_group"], animals)
    os.makedirs(f"{VO}/stage2_cells_none")
    ctx["level_comparison_genes"] = os.path.abspath(f"{VO}/animals.tsv")
    json.dump(ctx, open(f"{VO}/context.json", "w"), indent=1)
    # stage3f: every run folder becomes a real folder of symlinks without the read screens
    n_read = 0
    for run in sorted(os.listdir(f"{VF}/runs")):
        p = f"{VF}/runs/{run}"
        if os.path.islink(p):
            src = os.path.realpath(p)
            os.remove(p)
            os.makedirs(p)
            for entry in sorted(os.listdir(src)):
                if entry.startswith(READ_SCREEN_ENTRIES):
                    n_read += 1
                else:
                    link(f"{src}/{entry}", f"{p}/{entry}")
        else:
            for entry in sorted(os.listdir(p)):
                if entry.startswith(READ_SCREEN_ENTRIES):
                    (os.remove if os.path.islink(f"{p}/{entry}") else shutil.rmtree)(f"{p}/{entry}")
                    n_read += 1
    bad = check(vdir)
    if bad:
        sys.exit(f"the view still reaches read-level files: {bad[:5]}")
    per = {g: sum(1 for a in animals if a["host_group"] == g) for g in ctx["groups"]}
    write(f"{vdir}/readfree.tsv", ["item", "value"],
          [{"item": "removed from the view", "value": ";".join(removed)},
           {"item": "stage3f read-screen folders left out", "value": n_read},
           {"item": "animals (sheet, analysed)", "value": sum(per.values())},
           {"item": "blanks", "value": sum(1 for a in animals if a["host_group"] == "blank")},
           {"item": "left_out = yes in the sheet, not counted", "value": ";".join(dropped)},
           *({"item": f"animals {g}", "value": n} for g, n in per.items())])
    print(f"read-free view {vdir}: removed {removed}; {n_read} stage3f read-screen folders left out; "
          f"{sum(per.values())} animals {per}")


def check(vdir):
    """Paths under the view that resolve into a read-level folder of the set or the screens."""
    bad = []
    for root, dirs, files in os.walk(vdir, followlinks=False):
        for n in dirs + files:
            p = os.path.join(root, n)
            if not os.path.islink(p):
                continue
            t = os.path.realpath(p)
            parts = t.split(os.sep)
            if any(x.startswith(READ_DIR_PREFIXES + READ_SCREEN_ENTRIES) or x == "stage2_cells" for x in parts):
                bad.append(f"{p} -> {t}")
    return bad


# ---- s1 --------------------------------------------------------------------------------------------------------------
S1_READ_LEVEL = ("cell_equivalents", "kraken2_bacterial_share")


def s1(vo, ctx, samples_tsv, out):
    from paper_inputs import s1 as paper_s1
    if os.path.exists(f"{vo}/stage3d_reads_profile"):
        sys.exit(f"{vo}/stage3d_reads_profile exists: not a read-free view")
    tmp = out + ".full.tsv"
    paper_s1(vo, ctx, samples_tsv, f"{vo}/stage2_cells_none", tmp)
    rows = rd(tmp)
    cols = [c for c in header(tmp) if c not in S1_READ_LEVEL]
    if any(r["cell_equivalents"] for r in rows) or any(r["kraken2_bacterial_share"] != "NA" for r in rows):
        sys.exit("S1 got cell equivalents or a Kraken2 read share in a read-free view")
    write(out, cols, rows)
    dic = [r for r in rd(tmp[:-4] + ".columns.tsv") if r["column"] not in S1_READ_LEVEL]
    write(out[:-4] + ".columns.tsv", ["column", "description", "source"], dic)
    os.remove(tmp)
    os.remove(tmp[:-4] + ".columns.tsv")
    print(f"S1 (patch 10e): {len(rows)} samples, {len(cols)} columns, without {', '.join(S1_READ_LEVEL)}")


# ---- strip -----------------------------------------------------------------------------------------------------------
def strip(indir, outdir, *tables):
    os.makedirs(outdir, exist_ok=True)
    dropped_cols = {}
    for t in tables:
        if t == "bacteria_only_changes.tsv":
            continue
        cols = header(f"{indir}/{t}")
        unknown = [c for c in cols if base(c) not in KEEP[t] and base(c) not in READ_LEVEL]
        if unknown:
            sys.exit(f"{t}: columns neither kept nor read-level: {unknown}; classify them in readfree_view.py")
        keep = [c for c in cols if base(c) in KEEP[t]]
        dropped_cols[t] = [c for c in cols if c not in keep]
        rows = rd(f"{indir}/{t}")
        if t == "genes.tsv":
            no_contig = [r for r in rows if r.get("contigs_uncut") != "1" and r.get(f"contigs_uncut{SUFFIX}") != "1"]
            if no_contig:
                sys.exit(f"genes.tsv: {len(no_contig)} rows without a contig call (first: {no_contig[0]['run_accession']} "
                         f"{no_contig[0]['gene']}); the run was not read-free")
        write(f"{outdir}/{t}", keep, rows)
        print(f"{t}: {len(rows)} rows, {len(keep)} of {len(cols)} columns kept")
    if "bacteria_only_changes.tsv" in tables:
        t = "bacteria_only_changes.tsv"
        rows = rd(f"{indir}/{t}")
        keep = [r for r in rows if base(r["column"]) not in READ_LEVEL]
        write(f"{outdir}/{t}", header(f"{indir}/{t}"), keep)
        print(f"{t}: {len(keep)} of {len(rows)} rows kept (rows about read-level columns dropped)")
    with open(f"{outdir}/columns_dropped.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["table", "columns_dropped", "names"])
        for t, cs in dropped_cols.items():
            w.writerow([t, len(cs), ";".join(cs)])


# ---- calls_header ------------------------------------------------------------------------------------------------------
def calls_header(script, out):
    import ast
    for node in ast.parse(open(script).read()).body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "cols" for t in node.targets):
            write(out, ast.literal_eval(node.value), [])
            print(f"no unit with a call: header-only {out}")
            return
    sys.exit(f"no `cols = [...]` in {script}")


# ---- zero ------------------------------------------------------------------------------------------------------------
def zero(ctx_path, animals_tsv, genes_tsv, t4v2, v5_by_animal, out):
    label = json.load(open(ctx_path))["labels"]
    animals = [a for a in rd(animals_tsv) if a["host_group"] != "blank"]
    called = {r["run_accession"] for r in rd(genes_tsv)}
    t4 = {r["host_group"]: r for r in rd(t4v2)}
    v5 = {r["run_accession"] for r in rd(v5_by_animal)}
    rows = []
    n_by = {}
    for a in animals:
        n_by[a["host_group"]] = n_by.get(a["host_group"], 0) + 1
    for a in animals:
        if a["run_accession"] in called:
            continue
        n_t4 = t4.get(label[a["host_group"]], {}).get("animals_n", "")
        rows.append({"run_accession": a["run_accession"], "sample_id": a["sample_id"], "host_group": a["host_group"],
                     "animals_in_group_sheet": n_by[a["host_group"]], "table4_v2_animals_n": n_t4,
                     "counted_in_table4_v2_n": "yes" if str(n_t4) == str(n_by[a["host_group"]]) else "NO",
                     "row_in_acquired_v5_by_animal": "yes" if a["run_accession"] in v5 else "NO"})
    write(out, ["run_accession", "sample_id", "host_group", "animals_in_group_sheet", "table4_v2_animals_n",
                "counted_in_table4_v2_n", "row_in_acquired_v5_by_animal"], rows)
    total = t4.get("All animals", {}).get("animals_n", "")
    bad = [r for r in rows if "NO" in (r["counted_in_table4_v2_n"], r["row_in_acquired_v5_by_animal"])]
    print(f"{len(rows)} of {len(animals)} animals have no gene call; Table 4 v2 All animals n = {total}; "
          f"{len(bad)} not counted")
    if bad or str(total) != str(len(animals)):
        sys.exit("an animal without a call fell out of a denominator")


if __name__ == "__main__":
    cmd, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("", [])
    fn, n = {"view": (view, 7), "s1": (s1, 4), "zero": (zero, 6), "calls_header": (calls_header, 2)}.get(cmd, (None, -1))
    if cmd == "strip" and len(args) >= 3:
        strip(*args)
    elif fn is None or len(args) != n:
        sys.exit(__doc__)
    else:
        fn(*args)
