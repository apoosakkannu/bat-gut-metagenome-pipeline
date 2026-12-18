"""Audit follow-up, job 1: the final-rule versions of the supplement and main tables, as new `_final` files.

Final rules = contig set B (Kraken2 bacterial + unclassified), primary tier only (contigs >= 1.5 kb), blank-cleaned
version B_clean_density of contig rules v5 (634b9b6: contigs graded strong_by_density dropped and every contig of a
bin the bin rule drops), and the 508 bacterial analysis bins. Nothing is re-searched: every value is either taken
from the committed final-rule rebuild (02a2e88 resistome, e38d766 virulence, 06ec7e0 function, 5a6f81c 508 bins)
or recomputed here by filtering a committed old-scope table to the final contig and bin sets.

No existing file is written. Outputs: `supplement/*_final.tsv`, `docs/audit_followup/final_rule_sources.tsv`,
`docs/audit_followup/manifest_final_proposal.yaml`.

usage: audit_followup_final_tables.py @SETTINGS.json REPO_ROOT
"""
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules, PRIMARY_TIER  # noqa: E402
from contig_domain_common import contig_domains  # noqa: E402
from resistome_curation_common import Curation  # noqa: E402

csv.field_size_limit(10**9)
CLEAN = "B_clean_density"
SFX = "_" + CLEAN
DROPPED_BIN = "SRR31861027__bin.2"
HOST_ORDER = ["Mallard", "Nathusius' bat", "Blackbird", "Wood pigeon", "All animals"]
# Kraken2 domain columns of the read-supported layer, from results/read_supported_taxonomy/genes.tsv
READ_TAXONOMY = ["supporting_reads", "reads_bacterial", "reads_unclassified", "reads_no_domain", "reads_eukaryotic",
                 "reads_archaeal", "reads_viral"]
BATCH_LABEL = {"mallard": "Mallard", "nathusius_bat": "Nathusius' bat", "blackbird": "Blackbird",
               "wood_pigeon": "Wood pigeon", "blank": "blank"}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    if os.path.exists(path):
        sys.exit(f"refusing to overwrite {path}")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def copy_file(src, dst):
    if os.path.exists(dst):
        sys.exit(f"refusing to overwrite {dst}")
    with open(src, "rb") as a, open(dst, "wb") as b:
        b.write(a.read())
    print(f"copied {src} -> {dst}")


def clean_columns(rows, drop_prefix_cols=()):
    """Keep identifier columns and the B_clean_density value columns (suffix stripped); drop the `_B` twins."""
    if not rows:
        return [], []
    cols = list(rows[0].keys())
    clean = {c for c in cols if c.endswith(SFX)}
    twins = {c[: -len(SFX)] + "_B" for c in clean}
    out_cols, mapping = [], {}
    for c in cols:
        if c in twins or c in drop_prefix_cols:
            continue
        name = c[: -len(SFX)] if c in clean else c
        out_cols.append(name)
        mapping[name] = c
    out = [{n: r[c] for n, c in mapping.items()} for r in rows]
    return out_cols, out


def main():
    if len(sys.argv) != 3 or not sys.argv[1].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(sys.argv[1][1:]))
    root = sys.argv[2].rstrip("/")
    res = S["results"].rstrip("/")
    sup, docs = f"{root}/supplement", f"{root}/docs"
    out_docs = f"{docs}/audit_followup"
    os.makedirs(out_docs, exist_ok=True)

    cr = ContigRules.from_block(S["contig_rules"])
    if CLEAN not in cr.bin_rule_versions():
        sys.exit("contig_rules block does not apply the bin rule to B_clean_density (v5 expected)")
    bins509 = cr.analysis_bin_ids()
    bins508 = {b for b in bins509 if cr.keep_bin(CLEAN, b)}
    if len(bins508) != 508 or DROPPED_BIN in bins508:
        sys.exit(f"expected 508 kept bacterial bins without {DROPPED_BIN}, got {len(bins508)}")
    any_bin_of = {}
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/runs/*/refined_bins/*.fa")):
        run = fa.split("/")[-3]
        bid = f"{run}__{os.path.basename(fa)[:-3]}"
        for line in open(fa):
            if line.startswith(">"):
                any_bin_of[(run, line[1:].split()[0])] = bid

    # ------------------------------------------------------------------ contig lookups (lazy, per run)
    dom_cache = {}

    def contig_info(run, contig):
        if run not in dom_cache:
            dom_cache[run] = {c: (v[0], v[4]) for c, v in contig_domains(S["assembly_dir"], run).items()}
        return dom_cache[run].get(contig)

    def final_keep(run, contig, is_blank=False):
        """(kept, reason) in the final contig set: set B, primary tier, B_clean_density with the bin rule."""
        info = contig_info(run, contig)
        if info is None:
            return False, "no assembly record"
        dom, bp = info
        if not cr.in_set_b(dom):
            return False, f"not set B ({dom})"
        if cr.length_tier(bp) != PRIMARY_TIER:
            return False, f"below 1.5 kb ({bp} bp)"
        if is_blank:
            return True, ""          # extraction blanks are never blank-cleaned
        if not cr.keep_contig_in_version(CLEAN, run, contig, dom, bp, any_bin_of.get((run, contig), ""),
                                         PRIMARY_TIER):
            if any_bin_of.get((run, contig)) == DROPPED_BIN:
                return False, f"in {DROPPED_BIN} (bin rule)"
            return False, "strong_by_density blank-similar contig"
        return True, ""

    sources = []   # rows of final_rule_sources.tsv

    def src(item, final_file, final_from, final_commit, old_file, old_commit, how, note=""):
        sources.append({"manuscript_item": item, "final_file_written": final_file,
                        "final_rule_source": final_from, "final_rule_source_commit": final_commit,
                        "old_scope_file": old_file, "old_scope_commit": old_commit, "how_final_was_made": how,
                        "note": note})

    # ================================================================== S5e / S5f (06ec7e0)
    fb = f"{docs}/function_b_clean_density"
    cols, rows = clean_columns(rd(f"{fb}/s5e_marker_counts_by_animal.tsv"))
    for r in rows:
        r["contig_version"] = CLEAN
    write_tsv(f"{sup}/S5e_contig_marker_counts_final.tsv", cols + ["contig_version"], rows)
    cols, rows = clean_columns(rd(f"{fb}/s5e_marker_counts_by_host_group.tsv"))
    write_tsv(f"{sup}/S5e_contig_marker_counts_by_host_group_final.tsv", cols, rows)
    src("S5e", "supplement/S5e_contig_marker_counts_final.tsv; supplement/S5e_contig_marker_counts_by_host_group_final.tsv",
        "docs/function_b_clean_density/s5e_marker_counts_by_animal.tsv; s5e_marker_counts_by_host_group.tsv", "06ec7e0",
        "none in supplement/ (old-scope source: results/contig_function_counts/counts_by_sample.tsv, set B and "
        "Kraken2-Bacteria columns, no blank cleaning; untracked)", "",
        "B_clean_density columns kept, suffix dropped; the _B twins left out",
        "S5e does not exist in supplement/; this file should become S5e (60 animals x 13 marker families)")
    cols, rows = clean_columns(rd(f"{fb}/totals_by_animal.tsv"))
    write_tsv(f"{sup}/S5f_contig_totals_final.tsv", cols, rows)
    src("S5f", "supplement/S5f_contig_totals_final.tsv", "docs/function_b_clean_density/totals_by_animal.tsv",
        "06ec7e0", "none in supplement/ (old-scope source: results/contig_function_counts/totals_by_sample.tsv; "
        "untracked)", "", "B_clean_density columns kept, suffix dropped",
        "S5f does not exist in supplement/; this file should become S5f (per-animal denominators: kept contigs, Mb, "
        "annotated genes, depth sum, binned contigs)")

    # ================================================================== S6a (recomputed by filtering the 508 file)
    s6a = rd(f"{sup}/S6a_gene_calls_by_sample_508.tsv")
    out = []
    lost = defaultdict(int)
    for r in s6a:
        run, blank = r["run_accession"], r["host_group"] == "blank"
        kept, why = [], []
        for c in [x for x in r["contig_list_bacteria_only"].split(";") if x]:
            ok, reason = final_keep(run, c, blank)
            (kept if ok else why).append(c if ok else f"{c} ({reason})")
        bins = sorted({any_bin_of[(run, c)] for c in kept if any_bin_of.get((run, c)) in bins508})
        o = {k: r[k] for k in ["host_group", "run_accession", "sample_id", "cells", "adequate", "category", "gene",
                                "native_on_mobile_element", "classes", "reads_unfiltered", "reads",
                                "read_count_unfiltered", "read_count", "read_max_reference_coverage",
                                "read_copies_per_cell"]}
        o.update({"contigs": int(bool(kept)), "n_contigs": len(kept), "contig_list": ";".join(kept),
                  "bins_508": int(bool(bins)), "n_bins_508": len(bins),
                  "bin_list_508": ";".join(b.split("__")[1] for b in bins),
                  "contigs_old_scope": r["contigs_bacteria_only"],
                  "contigs_dropped_by_final_rules": ";".join(why)})
        if r["contigs_bacteria_only"] == "1" and not kept:
            lost[(r["host_group"], r["category"])] += 1
        if o["reads_unfiltered"] == "0" and not kept:
            continue          # a row with no evidence left at any level
        out.append(o)
    s6a_cols = list(out[0].keys())
    write_tsv(f"{sup}/S6a_gene_calls_by_sample_final.tsv", s6a_cols, out)
    s6a_final = out
    src("S6 (S6a)", "supplement/S6a_gene_calls_by_sample_final.tsv",
        "recomputed here from supplement/S6a_gene_calls_by_sample_508.tsv", "this commit",
        "supplement/S6a_gene_calls_by_sample.tsv (500 bp, 517/509 bins); supplement/S6a_gene_calls_by_sample_508.tsv "
        "(500 bp, 508 bins)", "2723ceb",
        "each bacteria-only contig of a call kept only if set B, >= 1.5 kb and kept by B_clean_density (with the bin "
        "rule); bins = the 508 bins of the kept contigs; rows with no read call and no kept contig removed",
        "contig coverage per cell is not recomputed (needs per-contig depth); reads columns unchanged (read level has "
        "no contig rule). Blanks: length and set B only, never blank-cleaned")

    # ================================================================== S6b (read-supported layer; contig_call refreshed)
    contig_final = {(r["run_accession"], r["gene"]) for r in s6a_final if r["category"] == "acquired" and r["contigs"]}
    s6b = rd(f"{sup}/S6b_read_supported_acquired.tsv")
    # Kraken2 domains of each call's supporting reads (rule read_supported_taxonomy_tables), one row per S6b row
    taxo = {(r["run_accession"], r["gene"]): r for r in rd(f"{res}/read_supported_taxonomy/genes.tsv")}
    if len(taxo) != len(s6b) or {(r["run_accession"], r["gene"]) for r in s6b} != set(taxo):
        sys.exit("results/read_supported_taxonomy/genes.tsv does not match S6b row for row")
    s6b_cols = list(s6b[0].keys())
    at = s6b_cols.index("reads_megares") + 1
    s6b_cols[at:at] = READ_TAXONOMY
    for r in s6b:
        r["contig_call_old_scope"] = r["contig_call"]
        r["contig_call"] = int((r["run_accession"], r["gene"]) in contig_final)
        r.update({c: taxo[(r["run_accession"], r["gene"])][c] for c in READ_TAXONOMY})
    s6b_cols += [c for c in s6b[0] if c not in s6b_cols]
    write_tsv(f"{sup}/S6b_read_supported_acquired_final.tsv", s6b_cols, s6b)
    src("S6 (S6b)", "supplement/S6b_read_supported_acquired_final.tsv",
        "recomputed here from supplement/S6b_read_supported_acquired.tsv + S6a final", "this commit",
        "supplement/S6b_read_supported_acquired.tsv", "",
        "read level unchanged; contig_call re-read from the final-rule S6a (old value kept as contig_call_old_scope); "
        "Kraken2 domains of the supporting reads joined from results/read_supported_taxonomy/genes.tsv")

    # ================================================================== S6c (intrinsic CARD genes on binned contigs)
    cur = Curation(S["curation"])
    alias = {a["card_model_name"]: a for a in rd(S["aliases"])}
    bins_tab = {(r["run_accession"], r["bin"]): r for r in rd(f"{res}/stage3m_binning/analysis/all/bins.tsv")}
    fg = {(r["run_accession"], r["bin"]): r for r in rd(f"{res}/funcgen/funcgen_bins.tsv")}
    agg = defaultdict(lambda: {"hits": 0, "samples": set(), "bins": set(), "classes": set(), "genera": set()})
    meta = {}
    for p in sorted(glob.glob(f"{res}/stage3c_assembly*/hits_card_internal.tsv")):
        for r in rd(p):
            if not (r["tool"].startswith("rgi") and r["main"] == "1"):
                continue
            run, contig = r["run_accession"], r["contig"]
            bid = any_bin_of.get((run, contig))
            if bid not in bins508:
                continue
            if not final_keep(run, contig)[0]:
                continue
            row = cur.resfinder_row(r["gene_key"], r["gene"])
            if row is not None:
                cat, gk, grp, how = row["category"], r["gene_key"], row["megares_group"], "curation"
            elif r["gene"] in alias:
                a = alias[r["gene"]]
                cat, gk, grp, how = a["category"], a["gene_key"], a["megares_group"], "card_alias"
            else:
                continue
            if cat not in ("intrinsic", "species_intrinsic"):
                continue
            b = bid.split("__")[1]
            k = (bins_tab[(run, b)]["batch"], cat, r["gene"])
            a = agg[k]
            a["hits"] += 1
            a["samples"].add(r["sample_id"])
            a["bins"].add(f"{r['sample_id']}:{b}")
            a["classes"].update(x for x in r["class"].split(";") if x)
            a["genera"].add((fg.get((run, b), {}).get("gtdb_genus") or "") or "unclassified")
            meta[k] = (gk, grp, how)
    s6c_cols = ["host_group", "category", "card_model_name", "gene_key", "megares_group", "class", "samples", "hits",
                "bins", "bin_list", "gtdb_genera", "gtdb_genus_list", "mapped_by"]
    order = {"mallard": 0, "blackbird": 1, "nathusius_bat": 2, "wood_pigeon": 3}
    s6c = []
    for (hg, cat, gene), a in agg.items():
        gk, grp, how = meta[(hg, cat, gene)]
        s6c.append({"host_group": hg, "category": cat, "card_model_name": gene, "gene_key": gk, "megares_group": grp,
                    "class": ";".join(sorted(a["classes"])), "samples": len(a["samples"]), "hits": a["hits"],
                    "bins": len(a["bins"]), "bin_list": ";".join(sorted(a["bins"])), "gtdb_genera": len(a["genera"]),
                    "gtdb_genus_list": ";".join(sorted(a["genera"])), "mapped_by": how})
    s6c.sort(key=lambda r: (order.get(r["host_group"], 9), r["category"], r["card_model_name"].lower()))
    write_tsv(f"{sup}/S6c_intrinsic_genes_card_final.tsv", s6c_cols, s6c)
    src("S6 (S6c)", "supplement/S6c_intrinsic_genes_card_final.tsv",
        "recomputed here with the logic of workflow/scripts/intrinsic_genes_card.py", "this commit",
        "supplement/S6c_intrinsic_genes_card.tsv (517 analysis bins, bacteria-only contigs, no blank cleaning)", "",
        "RGI main hits on contigs of the 508 bins that B_clean_density keeps (bin contigs are all >= 1.5 kb: "
        "binning.min_contig 1500)")

    # ================================================================== S6e (bat panel; flag the final contig set)
    s6e = rd(f"{sup}/S6e_bat_panel_origin.tsv")
    for r in s6e:
        if r["contig"]:
            ok, why = final_keep(r["run_accession"], r["contig"])
            r["contig_in_final_set"] = "yes" if ok else "no"
            r["contig_final_note"] = why
        else:
            r["contig_in_final_set"], r["contig_final_note"] = "", "read-only call, no contig"
    write_tsv(f"{sup}/S6e_bat_panel_origin_final.tsv", list(s6e[0].keys()), s6e)
    src("S6 (S6e)", "supplement/S6e_bat_panel_origin_final.tsv", "supplement/S6e_bat_panel_origin.tsv + flag column",
        "this commit", "supplement/S6e_bat_panel_origin.tsv", "",
        "unchanged rows; contig_in_final_set says whether the call's contig is in the final contig set")
    src("S6 (S6d, S6f, S6g, S6h)", "none (no contig scope)", "supplement/S6d_card_aliases.tsv, S6f_database_comparison.tsv, "
        "S6g_megares_curation_508.tsv, S6h_thresholds.tsv", "", "", "",
        "not rebuilt: S6d and S6g are curation tables, S6h the threshold list; S6f is a hand-made comparison with no "
        "script (commit 2f75c09) and stays on its own older scope",
        "S6h does not list the final contig rules (1.5 kb floor, density grade 1.0 blank read/kb, bin rule)")

    # ================================================================== S7 (e38d766)
    vb = f"{docs}/virulence_b_clean_density"
    for name, f, label in (("S7a", "lens_by_animal.tsv", "S7a_lens_by_sample_final.tsv"),
                           ("S7b", "lens_bin_flags.tsv", "S7b_lens_by_bin_final.tsv"),
                           ("S7c", "lens_by_host_group.tsv", "S7c_lens_by_host_group_final.tsv")):
        rows = [r for r in rd(f"{vb}/{f}") if r.get("length_tier") == PRIMARY_TIER]
        if name == "S7b":
            rows = [r for r in rows if r["bin_id"] in bins508]
        cols, rows = clean_columns(rows)
        if name == "S7c":
            # distinct families of the host group (the S7b rule), from families_by_host_group.tsv of the same rebuild
            fam = {(r["host_group"], r["length_tier"]): r["families" + SFX]
                   for r in rd(f"{vb}/families_by_host_group.tsv")}
            cols.insert(cols.index("note"), "families")
            for r in rows:
                r["families"] = fam[(r["host_group"], r["length_tier"])]
        write_tsv(f"{sup}/{label}", cols, rows)
        src(f"S7 ({name})", f"supplement/{label}", f"docs/virulence_b_clean_density/{f}", "e38d766",
            {"S7a": "supplement/S7a_lens_by_sample.tsv", "S7b": "supplement/S7b_lens_by_bin.tsv; S7b_lens_by_bin_508.tsv",
             "S7c": "supplement/S7c_lens_by_host_group.tsv"}[name], "",
            "primary tier rows, B_clean_density columns" + ("; 508 bins" if name == "S7b" else ""),
            "column set differs from the old S7 (the rebuild carries the lens counts, not every database twin)")
    s7d = rd(f"{sup}/S7d_host_disease_bins.tsv")
    s7d_out = []
    for r in s7d:
        ids = [b for b in r["bin_ids"].split(";") if b]
        keep = [b for b in ids if b.replace("_bin.", "__bin.") != DROPPED_BIN]
        if ids and not keep:
            continue
        if len(keep) != len(ids):
            r = dict(r, bin_ids=";".join(keep), bins_n=str(len(keep)))
        s7d_out.append(r)
    write_tsv(f"{sup}/S7d_host_disease_bins_final.tsv", list(s7d[0].keys()), s7d_out)
    src("S7 (S7d)", "supplement/S7d_host_disease_bins_final.tsv", "supplement/S7d_host_disease_bins.tsv minus the "
        "dropped bin", "this commit", "supplement/S7d_host_disease_bins.tsv", "",
        f"rows backed only by {DROPPED_BIN} removed ({len(s7d) - len(s7d_out)} row)")
    for name, f in (("S7f", "S7f_plant_taxa_contigs.tsv"), ("S7g", "S7g_pananatis_contigs.tsv")):
        rows = rd(f"{sup}/{f}")
        out = []
        for r in rows:
            ok, _ = final_keep(r["run_accession"], r["contig"])
            if ok:
                out.append(r)
        label = f.replace(".tsv", "_final.tsv")
        write_tsv(f"{sup}/{label}", list(rows[0].keys()), out)
        src(f"S7 ({name})", f"supplement/{label}", f"supplement/{f} filtered", "this commit", f"supplement/{f}", "",
            f"contigs kept only if set B, >= 1.5 kb and kept by B_clean_density ({len(out)} of {len(rows)})")
    src("S7 (S7e, S7j)", "none (already on 508)", "supplement/S7e_plant_taxa_bin_screen_508.tsv; "
        "supplement/S7j_host_disease_all_508.tsv", "", "supplement/S7e_plant_taxa_bin_screen.tsv; "
        "supplement/S7j_host_disease_all.tsv", "", "bin tables; the _508 files are the final versions")
    src("S7 (S7h, S7i)", "none (read level)", "supplement/S7h_pananatis_13_1_mapping.tsv; "
        "supplement/S7i_pananatis_13_1_clusters.tsv", "", "", "", "read mapping to P. ananatis PA13: no contig rule")

    # ================================================================== S8 (three levels, both gene units)
    v5 = defaultdict(dict)
    for r in rd(f"{docs}/resistome_b_clean_density/animal_genes.tsv"):
        if r["length_tier"] == PRIMARY_TIER and r["in_acquired_set" + SFX] == "1":
            bins = [b for b in r["bins_509" + SFX].split(";") if b]
            v5[(r["run_accession"], r["gene_unit"])] = {"rule": r["rule" + SFX], "bins": bins,
                                                        "dbs": r["supporting_databases" + SFX]}
    s8a_old = {(r["run_accession"], r["gene"]): r for r in rd(f"{sup}/S8a_acquired_three_levels.tsv")}
    s6b_by = {(r["run_accession"], r["gene"]): r for r in s6b}
    acq = {(r["run_accession"], r["gene"]): r for r in s6a_final if r["category"] == "acquired"}
    animals = {}
    for r in s6a:
        if r["host_group"] != "blank":
            animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
    keys = set(v5) | {k for k, r in acq.items() if r["contigs"] or r["reads"] == "1"} | \
        {k for k, r in s6b_by.items() if r["read_supported"] == "1"}
    keys = {k for k in keys if k[0] in animals}
    hg_rank = {"mallard": 0, "nathusius_bat": 1, "blackbird": 2, "wood_pigeon": 3}
    s8a = []
    for run, gene in sorted(keys, key=lambda k: (hg_rank[animals[k[0]][0]], animals[k[0]][1], k[1])):
        hg, sid = animals[run]
        a, b, v = acq.get((run, gene), {}), s6b_by.get((run, gene), {}), v5.get((run, gene))
        s8a.append({"host_group": hg, "run_accession": run, "sample_id": sid, "gene": gene,
                    "read_supported": b.get("read_supported", "0") or "0",
                    "read_supported_databases": b.get("databases", ""),
                    "reads_filtered_any_database": a.get("reads", "0") or "0",
                    "contig_headline": a.get("contigs", 0) or 0, "bin_headline": a.get("bins_508", 0) or 0,
                    "contig_v5": int(v is not None), "bin_v5": int(bool(v and v["bins"])),
                    "v5_rule": v["rule"] if v else "", "v5_databases": v["dbs"] if v else "",
                    "copies_per_cell_reads": b.get("copies_per_cell", ""),
                    "in_old_S8a": "yes" if (run, gene) in s8a_old else "no"})
    s8a_cols = list(s8a[0].keys())
    write_tsv(f"{sup}/S8a_acquired_three_levels_final.tsv", s8a_cols, s8a)
    n_by_hg = defaultdict(set)
    for run, (hg, _) in animals.items():
        n_by_hg[hg].add(run)
    grp = defaultdict(lambda: defaultdict(set))
    for r in s8a:
        for lvl in ("read_supported", "reads_filtered_any_database", "contig_headline", "bin_headline", "contig_v5",
                    "bin_v5"):
            if str(r[lvl]) == "1":
                grp[(r["host_group"], r["gene"])][lvl].add(r["run_accession"])
    s8b = []
    for (hg, gene), d in sorted(grp.items(), key=lambda x: (hg_rank[x[0][0]], x[0][1])):
        row = {"host_group": hg, "gene": gene, "samples": len(n_by_hg[hg])}
        for lvl in ("read_supported", "reads_filtered_any_database", "contig_headline", "bin_headline", "contig_v5",
                    "bin_v5"):
            row[f"samples_{lvl}"] = len(d.get(lvl, ()))
        s8b.append(row)
    write_tsv(f"{sup}/S8b_acquired_by_host_group_final.tsv", list(s8b[0].keys()), s8b)
    src("S8", "supplement/S8a_acquired_three_levels_final.tsv; supplement/S8b_acquired_by_host_group_final.tsv",
        "recomputed here from S6a final, S6b and docs/resistome_b_clean_density/animal_genes.tsv", "this commit "
        "(+ 02a2e88)", "supplement/S8a_acquired_three_levels.tsv; S8b_acquired_by_host_group.tsv (500 bp, "
        "bacteria-only, 517 bins, headline unit only)", "",
        "one row per sample and gene with the read-supported layer, the filtered read call, and the contig and bin "
        "call in BOTH gene units (curated headline and acquired v5), primary tier, B_clean_density, 508 bins",
        "contig coverage per cell not recomputed")

    # ================================================================== S10c / S10d
    rows = [r for r in rd(f"{fb}/s10c_set_b.tsv") if r["version"] == CLEAN]
    write_tsv(f"{sup}/S10c_contig_marker_comparisons_final.tsv", list(rows[0].keys()), rows)
    src("S10c", "supplement/S10c_contig_marker_comparisons_final.tsv", "docs/function_b_clean_density/s10c_set_b.tsv",
        "06ec7e0", "supplement/S10c_contig_marker_comparisons.tsv; S10c_contig_marker_comparisons_508.tsv "
        "(Kraken2-Bacteria contigs only, no blank cleaning)", "4825a34 (_508)",
        "rows of version B_clean_density (78 rows, Holm within the version)",
        "set B moves butyrate from ns (bacteria-only) to * (Holm 0.0441)")
    rows = [r for r in rd(f"{docs}/resistome_b_clean_density/S10d_b_clean_density.tsv")
            if r["version"] == CLEAN and r["length_tier"] == PRIMARY_TIER]
    write_tsv(f"{sup}/S10d_acquired_comparisons_final.tsv", list(rows[0].keys()), rows)
    src("S10d", "supplement/S10d_acquired_comparisons_final.tsv",
        "docs/resistome_b_clean_density/S10d_b_clean_density.tsv (also supplement/S10d_b_clean_density.tsv)",
        "02a2e88", "supplement/S10d_acquired_v5_comparisons.tsv (500 bp: 6 of 18 bats, OR 4.50, Holm 0.1146); "
        "the `published_*` columns of supplement/S10d_contig_rules.tsv", "e2714fd",
        "rows of version B_clean_density, primary tier (6 rows, Holm within those 6)",
        "5 of 18 bats, OR 5.85 (1.22-27.99), p 0.0325, Holm 0.0651; identical to the B primary rows of "
        "S10d_contig_rules.tsv")

    # ================================================================== Table 4 and Table 10 (02a2e88)
    t4 = {r["host_group"]: r for r in rd(f"{docs}/resistome_b_clean_density/table4_b_clean_density.tsv")
          if r["length_tier"] == PRIMARY_TIER}
    lc = {}
    for r in rd(f"{docs}/resistome_b_clean_density/level_comparison_b_clean_density.tsv"):
        if r["length_tier"] == PRIMARY_TIER:
            lc[(r["host_group"], r["gene_set"])] = r

    def c(r, k):
        return r[k + SFX]

    t4_rows = []
    for hg in HOST_ORDER:
        r = t4[hg]
        t4_rows.append({
            "host_group": hg, "animals_n": r["animals_n"],
            "carriers_acquired_v5": c(r, "acquired_v5_carriers"),
            "carriers_acquired_headline": c(r, "animals_with_acquired_gene_curated_contig"),
            "acquired_genes_read_supported": r["acquired_genes_read_supported"],
            "acquired_v5_genes_contig": c(r, "acquired_v5_genes_contig"),
            "acquired_v5_genes_bin_508": c(r, "acquired_v5_genes_bin_509"),
            "acquired_headline_genes_contig": c(r, "acquired_genes_contig"),
            "acquired_headline_genes_bin_508": c(r, "acquired_genes_bin_509"),
            "intrinsic_genes_contig": c(r, "intrinsic_genes_contig"),
            "intrinsic_genes_bin_508": c(r, "intrinsic_genes_bin_509"),
            "species_intrinsic_genes_contig": c(r, "species_intrinsic_genes_contig"),
            "species_intrinsic_genes_bin_508": c(r, "species_intrinsic_genes_bin_509"),
            "biocide_metal_genes_contig": c(r, "biocide_metal_genes_contig"),
            "biocide_metal_genes_bin_508": c(r, "biocide_metal_genes_bin_509"),
        })
    write_tsv(f"{sup}/Table4_resistance_genes_final.tsv", list(t4_rows[0].keys()), t4_rows)
    src("Table 4", "supplement/Table4_resistance_genes_final.tsv",
        "docs/resistome_b_clean_density/table4_b_clean_density.tsv (primary tier, B_clean_density columns)", "02a2e88",
        "results/manuscript/table4_resistance_genes_508.tsv; results/manuscript/table4_v2_508.tsv (500 bp scope, "
        "headline unit, carriers by reads or contigs)", "dc6674d",
        "primary-tier B_clean_density columns; both acquired gene units side by side",
        "bin columns are labelled 509 in the source but B_clean_density drops bin.2, which carries no resistance call, "
        "so they are the 508-bin values")

    def pct(a, b):
        a, b = int(a), int(b)
        return f"{100 * a / b:.0f}" if b else "not applicable"

    t10 = []
    for hg in HOST_ORDER:
        r = t4[hg]
        la, li, lb = lc[(hg, "acquired")], lc[(hg, "intrinsic")], lc[(hg, "biocide_metal")]
        t10.append({
            "host_group": hg,
            "acquired_reads_read_supported": r["acquired_genes_read_supported"],
            "acquired_reads_filtered_any_database": la["reads"],
            "acquired_v5_contigs": c(r, "acquired_v5_genes_contig"), "acquired_v5_bins_508": c(r, "acquired_v5_genes_bin_509"),
            "acquired_v5_contig_genes_in_bins_pct": pct(c(r, "acquired_v5_genes_bin_509"), c(r, "acquired_v5_genes_contig")),
            "acquired_headline_contigs": la["contigs" + SFX], "acquired_headline_bins_508": la["bins_509" + SFX],
            "intrinsic_contigs": li["contigs" + SFX], "intrinsic_bins_508": li["bins_509" + SFX],
            "intrinsic_in_bins_pct": pct(li["bins_509" + SFX], li["contigs" + SFX]),
            "species_intrinsic_contigs": c(r, "species_intrinsic_genes_contig"),
            "species_intrinsic_bins_508": c(r, "species_intrinsic_genes_bin_509"),
            "biocide_metal_contigs": lb["contigs" + SFX], "biocide_metal_bins_508": lb["bins_509" + SFX],
            "biocide_metal_in_bins_pct": pct(lb["bins_509" + SFX], lb["contigs" + SFX]),
        })
    write_tsv(f"{sup}/Table10_three_levels_final.tsv", list(t10[0].keys()), t10)
    src("Table 10", "supplement/Table10_three_levels_final.tsv",
        "docs/resistome_b_clean_density/level_comparison_b_clean_density.tsv + table4_b_clean_density.tsv", "02a2e88",
        "none in any manifest; old-scope source results/level_comparison/by_host_group.tsv and "
        "docs/level_comparison/README.md (500 bp)", "",
        "primary tier, B_clean_density; reads given in both read definitions and contigs/bins in both gene units, "
        "so every Table 10 cell has its source column (see job 2)")

    # ================================================================== Table 6 (e38d766)
    t6 = [r for r in rd(f"{vb}/table6_b_clean_density.tsv") if r["version"] == CLEAN and r["length_tier"] == PRIMARY_TIER]
    flags = defaultdict(set)
    for r in rd(f"{vb}/lens_bin_flags.tsv"):
        if r["length_tier"] == PRIMARY_TIER and r["bin_id"] in bins508:
            f = set(r["lens_flag" + SFX].split(";")) - {""}
            if f & {"human", "animal"}:
                flags[r["host_group"]].add(r["bin_id"])
                flags["All animals"].add(r["bin_id"])
    # The VFDB cells come from the final-rule VFDB row (audit_followup_table6_vfdb step).
    vfdb = {r["host_group"]: r for r in rd(f"{sup}/Table6_vfdb_row_final.tsv")}

    def two_lens_pct(a, b):
        a, b = int(a), int(b)
        return f"{100 * a / (a + b):.1f}" if a + b else "not applicable"

    t6_rows = []
    for r in t6:
        o = {k: r[k] for k in r if k not in ("version", "version_label", "published_table6_v4_note", "note")}
        # human / (human + animal) and animal / (human + animal): the plant lens left out of the denominator,
        # placed after plant_share_commensal_pct
        cols = list(o.keys())
        at = cols.index("plant_share_commensal_pct") + 1
        two = {}
        for d in ("commensal", "strict"):
            h, a = o[f"human_hits_{d}"], o[f"animal_hits_{d}"]
            two[f"human_share_of_human_animal_{d}_pct"] = two_lens_pct(h, a)
            two[f"animal_share_of_human_animal_{d}_pct"] = two_lens_pct(a, h)
        o = {k: o[k] for k in cols[:at]} | two | {k: o[k] for k in cols[at:]}
        o["bins_508"] = o.pop("bins_509")
        o["distinct_genes_bin_508"] = o.pop("distinct_genes_bin_509")
        o["bins_flagged_human_or_animal"] = len(flags[r["host_group"]])
        v = vfdb[r["host_group"]]
        if v["animals_n"] != o["animals_n"]:
            sys.exit(f"Table6_vfdb_row_final.tsv animals_n differs for {r['host_group']}")
        o["vfdb_hits"] = v["vfdb_hits_final"]
        o["vfdb_genes"] = v["vfdb_genes_final"]
        t6_rows.append(o)
    write_tsv(f"{sup}/Table6_virulence_lens_final.tsv", list(t6_rows[0].keys()), t6_rows)
    src("Table 6", "supplement/Table6_virulence_lens_final.tsv",
        "docs/virulence_b_clean_density/table6_b_clean_density.tsv + lens_bin_flags.tsv", "e38d766",
        "results/manuscript/table6_host_lens_508.tsv; table6_v2_508/v3_508/v4_508.tsv (500 bp, bacteria-only)",
        "dad564b", "B_clean_density primary rows; bins_flagged_human_or_animal = union of the two lens flags (job 3)",
        "vfdb_hits / vfdb_genes = vfdb_hits_final / vfdb_genes_final of supplement/Table6_vfdb_row_final.tsv "
        "(887ab65); the four *_share_of_human_animal_*_pct columns = human or animal hits over human + animal hits")

    # ================================================================== bin-only tables: Table 9, 6b-6d, S14, S13
    copy_file(f"{root}/results/manuscript/function_summary_by_host_group_508.tsv",
              f"{sup}/Table9_function_groups_final.tsv")
    src("Table 9", "supplement/Table9_function_groups_final.tsv",
        "results/manuscript/function_summary_by_host_group_508.tsv (byte copy)", "5a6f81c",
        "results/manuscript/function_summary_by_host_group.tsv (509 bins)", "",
        "bin table: the contig rules act only through the bin set, so the 508 file is final")
    for t, f, commit in (("Table 6b", "escherichia_check/escherichia_check.tsv", "9f9bb9a"),
                         ("Table 6c", "campylobacter_check/ani_summary.tsv", "13e1c61"),
                         ("Table 6d", "vibrio_check/ani_summary.tsv", "16e8541")):
        dst = {"Table 6b": "Table6b_escherichia_bins_final.tsv", "Table 6c": "Table6c_campylobacter_bins_final.tsv",
               "Table 6d": "Table6d_vibrio_bin_final.tsv"}[t]
        if DROPPED_BIN in open(f"{res}/{f}").read():
            sys.exit(f"{f} carries {DROPPED_BIN}")
        copy_file(f"{res}/{f}", f"{sup}/{dst}")
        src(t, f"supplement/{dst}", f"results/{f} (byte copy; rule code commit)", commit,
            "none in any manifest (the printed table is a hand summary of this file and of S13)", "",
            "bin genome check; the dropped bin is not among its bins, so the existing result is final",
            "S13 (supplement/S13_genome_checks_0c79984.xlsx) holds the full check tables")
    copy_file(f"{sup}/S14_pathogen_species_bins_508.tsv", f"{sup}/S14_pathogen_species_bins_final.tsv")
    src("S14", "supplement/S14_pathogen_species_bins_final.tsv", "supplement/S14_pathogen_species_bins_508.tsv "
        "(byte copy)", "5a6f81c", "supplement/S14_pathogen_species_bins_draft.tsv", "",
        "the _508 file is final (54 rows, unchanged by the bin rule)")
    src("S13", "none (unchanged)", "supplement/S13_genome_checks_0c79984.xlsx; supplement/S13_trees_0c79984/", "0c79984",
        "", "", f"bin genome checks; {DROPPED_BIN} is in none of them, so the committed workbook is final")

    # ================================================================== checks against the committed rebuild
    # S6a final, summed per host group, must give the B_clean_density primary columns of table4_b_clean_density
    # (02a2e88) for all four categories at contig and bin level; S8a final must give its v5 gene counts.
    batch_of = {v: k for k, v in BATCH_LABEL.items()}
    tcol = {"acquired": ("acquired_genes_contig", "acquired_genes_bin_509"),
            "intrinsic": ("intrinsic_genes_contig", "intrinsic_genes_bin_509"),
            "species_intrinsic": ("species_intrinsic_genes_contig", "species_intrinsic_genes_bin_509"),
            "biocide_metal": ("biocide_metal_genes_contig", "biocide_metal_genes_bin_509")}
    bad = []
    for hg in HOST_ORDER[:4]:
        b = batch_of[hg]
        for cat, (cc, bc) in tcol.items():
            nc = len({r["gene"] for r in s6a_final if r["host_group"] == b and r["category"] == cat and r["contigs"]})
            nb = len({r["gene"] for r in s6a_final if r["host_group"] == b and r["category"] == cat and r["bins_508"]})
            if (str(nc), str(nb)) != (t4[hg][cc + SFX], t4[hg][bc + SFX]):
                bad.append((hg, cat, nc, nb, t4[hg][cc + SFX], t4[hg][bc + SFX]))
        nc = len({r["gene"] for r in s8a if r["host_group"] == b and r["contig_v5"]})
        nb = len({r["gene"] for r in s8a if r["host_group"] == b and r["bin_v5"]})
        if (str(nc), str(nb)) != (t4[hg]["acquired_v5_genes_contig" + SFX], t4[hg]["acquired_v5_genes_bin_509" + SFX]):
            bad.append((hg, "acquired_v5", nc, nb))
    if bad:
        sys.exit(f"final-rule recomputation disagrees with table4_b_clean_density (02a2e88): {bad}")
    print("check passed: S6a final and S8a final reproduce table4_b_clean_density (02a2e88), primary B_clean_density")

    # ================================================================== source table and manifest proposal
    write_tsv(f"{out_docs}/final_rule_sources.tsv", list(sources[0].keys()), sources)
    print("lost acquired/other calls by host group and category:", dict(lost))


if __name__ == "__main__":
    main()
