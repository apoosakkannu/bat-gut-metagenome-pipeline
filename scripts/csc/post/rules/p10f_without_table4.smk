"""Patch 10f: patch 10c's tables without the steps that need the first manuscript's Table 4 v2 script, patch 10e's
tables, and Additional file 14 (docs/csc/post/p10f_without_table4.md).

The first manuscript's make_table4_v2.py stops unless the level comparison lists exactly 60 animals (a fixed check
that firstms.py does not replace), so on a CSC set patch 1's post_table4_v2 and patch 10b's post_xv_table4_v2 stop.
Patch 10c's target needs both: patch 1's Table 4 v2 feeds patch 1's acquired_genes_v3 -> acquired_v3_calls, whose
table patch 10 filters (patch 10's coverage table and patch 10b's numbered folder wait for every filtered table);
patch 10b's feeds its acquired v3 / v5 / v3-calls reruns and its view_changes.tsv. Patch 10c's target run with
--keep-going would still leave those tables unbuilt (and the profile sets keep-going: false). The paper's Table 4 v2
and acquired-gene chain come from patch 10e (excluded_bins/contigs_only/), which uses its own copy of the script.

  post_excluded_bins_coverage_10f   patch 10's coverage table, the table4-dependent filtered table listed as skipped
                                    (excluded_bins/filtered/coverage_10f.tsv)
  post_xv_changes_10f               patch 10b's view_changes.tsv without Table 4 v2 and the acquired v3 / v5 tables
                                    (excluded_bins/view_changes_10f.tsv)
  post_excluded_bins_paper_10f      patch 10b's numbered folder, plus config/csc/post/paper_numbering_patch10f.tsv
                                    (Additional file 14: patch 8's bin virulence and pathotype tables as patch 10
                                    reruns them without the left-out bins, and config/csc/left_out_runs.tsv), in
                                    excluded_bins/paper_10f/
  post_excluded_bins_10f            target: patch 10c's target without those steps, and patch 10e's target

Same contract as patches 7 to 10e: new files only; every other rule is the existing one, unchanged. Like the other
p10*.smk files this one sorts before p1_*.smk, so it names patch 1's rules only as strings.
"""
XF = f"{XB}/paper_10f"
NUMBERING_P10F = "config/csc/post/paper_numbering_patch10f.tsv"
# Patch 1's rules at or below post_table4_v2 (acquired_genes_v3.py reads table4_v2.tsv); a filtered table made by one
# of them is left out here.
XF_T4_RULES = {"post_table4_v2", "post_acquired_genes_v3", "post_acquired_v3_calls", "post_acquired_genes_v5"}
# Patch 10b's reruns at or below post_xv_table4_v2, as XV_COMPARE names them.
XF_T4_COMPARE = ({"acquired_tables/table4_v2.tsv", "acquired_tables/acquired_v3_selected_calls.tsv"}
                 | {f"acquired_tables/acquired_{v}_{n}.tsv" for v in ("v3", "v5")
                    for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")})
XF_COMPARE = [t for t in XV_COMPARE if t not in XF_T4_COMPARE]


def xf_kept(row):
    return xb_present(row) and row["produced_by"] not in XF_T4_RULES


def xf_filtered(wildcards=None):
    return [f"{XBF}/{r['table']}" for r in XB_ROWS if xf_kept(r)]


def xf_numbered_10f():
    """(numbering row, source path) of paper_numbering_patch10f.tsv: `source` under excluded_bins/, or, when it
    starts with config/, relative to the repository top."""
    with open(NUMBERING_P10F, newline="") as h:
        rows = list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))
    return [(r, r["source"] if r["source"].startswith("config/") else f"{XB}/{r['source']}") for r in rows]


localrules: post_excluded_bins_coverage_10f, post_xv_changes_10f, post_excluded_bins_paper_10f, post_excluded_bins_10f


rule post_excluded_bins_coverage_10f:
    """Patch 10's coverage table; the tables of the steps below patch 1's Table 4 v2 are listed as skipped."""
    input:
        xf_filtered,
    output:
        f"{XBF}/coverage_10f.tsv",
    run:
        with open(output[0], "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["table", "kind", "produced_by", "state", "rows", "left_out", "kept"])
            for r in XB_ROWS:
                n = ["", "", ""]
                log_tsv = f"{XBF}/{r['table']}.filter.tsv"
                if xf_kept(r) and os.path.exists(log_tsv):
                    n = open(log_tsv).read().splitlines()[1].split("\t")[2:5]
                if not xb_present(r):
                    state = "skipped: source not in this workflow"
                elif not xf_kept(r):
                    state = "skipped in patch 10f: needs patch 1's Table 4 v2 (acquired chain: excluded_bins/contigs_only/)"
                else:
                    state = "filtered"
                w.writerow([r["table"], r["kind"], r["produced_by"], state, *n])


rule post_xv_changes_10f:
    """Patch 10b's post_xv_changes without Table 4 v2 and the acquired v3 / v5 tables (same comparison)."""
    input:
        rerun=[f"{V}/{t}" for t in XF_COMPARE],
        papers=[rules.post_xv_s1.output[0], rules.post_xv_table1.output.table, rules.post_xv_s11a.output[0]],
    output:
        f"{XB}/view_changes_10f.tsv",
    run:
        pairs = [(t, f"{O}/{t}", f"{V}/{t}") for t in XF_COMPARE] + [
            (f"paper/work/{os.path.basename(p)}", f"{O}/paper/work/{os.path.basename(p)}", p) for p in input.papers]
        with open(output[0], "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["table", "rows_unfiltered", "rows_filtered", "rows_only_unfiltered", "rows_only_filtered",
                        "identical"])
            for t, a, b in pairs:
                la = open(a).read().splitlines() if os.path.exists(a) else []
                lb = open(b).read().splitlines()
                sa, sb = set(la[1:]), set(lb[1:])
                w.writerow([t, max(len(la) - 1, 0), len(lb) - 1, len(sa - sb), len(sb - sa),
                            "yes" if la == lb else "no"])


rule post_excluded_bins_paper_10f:
    """Patch 10b's numbered folder (same tables, same sources) in excluded_bins/paper_10f/, without waiting for the
    table4-dependent filtered table (no numbered table is one), plus the rows of paper_numbering_patch10f.tsv."""
    input:
        filtered=xf_filtered,
        p10_new=[rules.post_excluded_bins_list.output.bins, rules.post_excluded_bins_list.output.before_after,
                 rules.post_excluded_bins_list.output.taxa, rules.post_excluded_bins_list.output.duplicates,
                 rules.post_excluded_bins_list.output.unbinned],
        reruns=[rules.post_xv_table3.output[0], rules.post_xv_function_summary.output[0],
                rules.post_xv_function_genera.output[0], rules.post_xv_s5.output.s5a],
        table1=rules.post_xv_table1.output.table,
        s1=rules.post_xv_s1.output[0],
        s11a=rules.post_xv_s11a.output[0],
        pathotype=rules.post_excluded_bins_pathotype.output,
        numbering=NUMBERING_P10F,
        p10f_sources=lambda wc: [src for _, src in xf_numbered_10f()],
    output:
        captions=f"{XF}/captions.tsv",
    run:
        import shutil
        os.makedirs(XF, exist_ok=True)
        override = {"table1_display.tsv": input.table1, "S1_samples.tsv": input.s1,
                    "S11a_public_bat_samples.tsv": input.s11a,
                    **{n: f"{VW}/{n}" for n in ("table3_bin_taxonomy.tsv", "function_summary.tsv", "function_genera.tsv",
                                                "S5a_bin_function.tsv", "S5b_function_catalogue.tsv",
                                                "S5c_ko_matrix.tsv.gz", "S5d_cazy_matrix.tsv")}}
        filtered = set(input.filtered)
        rows = []
        for r, src, version in xb_numbered():
            if r["source"] in override:
                src, version = override[r["source"]], "rerun on the filtered view (patch 10b)"
            elif src.startswith(f"{XBF}/") and src not in filtered:
                raise ValueError(f"numbered table {r['number']} is a filtered table patch 10f does not build: {src}")
            rows.append((r, src, version))
        rows += [(r, src, "new in patch 10f") for r, src in xf_numbered_10f()]
        seen = set()
        caps = []
        for r, src, version in rows:
            ext = ".tsv.gz" if src.endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}{ext}", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}{ext}"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in the numbering files")
            seen.add(name)
            shutil.copyfile(src, f"{XF}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src, "version": version})
        for ext in ("png", "pdf"):
            shutil.copyfile(f"{VW}/fig1_sequencing_load_bins.{ext}", f"{XF}/Figure_1.{ext}")
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)


rule post_excluded_bins_10f:
    """Patch 10f target: patch 10c's target without the steps below Table 4 v2, and patch 10e's target."""
    input:
        rules.post_excluded_bins_list.output,
        rules.post_excluded_bins_coverage_10f.output,
        rules.post_xv_changes_10f.output,
        expand(f"{V}/virulence_families/{{name}}.tsv",
               name=["virulence_families", "virulence_families_by_host_group", "virulence_families_bin_flags"]),
        rules.post_xv_card_acquired.output,
        rules.post_xv_card_acquired_v2.output,
        rules.post_xv_intrinsic_genes_card.output,
        rules.post_excluded_bins_pathogen_bins.output,
        rules.post_excluded_bins_pathotype.output,
        rules.post_excluded_bins_paper_10f.output,
        rules.post_excluded_bins_10c_groups.input,
        rules.post_contigs_only_10e.output,
