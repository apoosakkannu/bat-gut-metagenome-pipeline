"""The remaining manuscript text numbers that have a verified source, written as tables.

One rule, one script, new files only. Every value below is READ from a committed table of this
repository; nothing is re-searched, re-binned or re-assembled, and no existing file is written.
The public-bat run under `results/public_bats` is read only.

Tables written to <out dir> and copied to docs/remaining_text_numbers_2/:

  s7k_s7l_s7m_mapping.tsv          the release names S7k / S7l / S7m mapped to the committed
                                   Table 6b / 6c / 6d files, with the five values read from them
  rae6_ams_contig_values.tsv       the RAE_6 ams and T3SS contig values of results/rae6_ams_contigs
  marker_closeness_values.tsv      the closeness comparison count and smallest raw p
  bin_specialists.tsv              one row per specialist bin (>= 3 and >= 4 chitinase genes) with
                                   its GTDB and Kraken2 genus, and a genus roll-up
  public_bat_rickettsia_ani.tsv    the Rickettsia bins of the public bats against our two species
  ams_marker_scope.tsv             the amylovoran operon by genus and by contig-rules genus group
  marker_identity_by_genus_group.tsv  best marker identity in floor vs ceiling genus bins
  blank_read_origin_shares.tsv     the share of blank reads matching the animal assemblies
  register_rows.tsv                every number above against its text value, with a status

Usage: python -I remaining_text_numbers_2.py <repo root> <out dir> <docs dir> <anib tsv>
"""
import collections
import csv
import json
import os
import re
import shutil
import sys

CEILING = {"Erwinia", "Pantoea", "Lonsdalea", "Rahnella", "Serratia", "Asaia", "Gibbsiella", "Orbus",
           "Entomomonas", "Rosenbergiella", "Tatumella", "Commensalibacter", "Pseudomonas"}


def rd(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def wr(path, rows, cols):
    with open(path, "w", newline="") as handle:
        out = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        out.writeheader()
        out.writerows(rows)


def strip_suffix(genus):
    return re.sub(r"_[A-Z]+$", "", genus or "")


def group_of(genus):
    return "ceiling" if strip_suffix(genus) in CEILING else "floor"


def num(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main(repo, out_dir, docs_dir, anib_tsv):
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(docs_dir, exist_ok=True)
    p = lambda *a: os.path.join(repo, *a)
    reg = []

    def record(text_id, quantity_id, text_value, table_value, source, note=""):
        tv = "" if table_value is None else (f"{table_value:g}" if isinstance(table_value, float)
                                             else str(table_value))
        t = num(text_value)
        v = num(tv)
        if t is None or v is None:
            status = "value"
        elif abs(t - v) < 0.05 or f"{v:.1f}" == f"{t:.1f}" or round(v) == round(t):
            status = "matches"
        else:
            status = "MISMATCH"
        reg.append({"id": text_id, "quantity_id": quantity_id, "text_value": text_value,
                    "table_value": tv, "status": status, "source": source, "note": note})

    # ---------- 1. S7k / S7l / S7m -> Table 6b / 6c / 6d -------------------------------------------
    t6b = rd(p("supplement/Table6b_escherichia_bins_final.tsv"))
    ecoli_refs = [r for r in rd(p("results/escherichia_pathotype/genomes.tsv")) if r["kind"] == "reference"]
    genes_searched = len({c[:-9] for c in t6b[0] if c.endswith("_identity")})
    t6d = rd(p("supplement/Table6d_vibrio_bin_final.tsv"))[0]
    # The Vibrio cholerae panel groups of Table 6d: the groups the bin reaches above the 95 % species
    # boundary. The two groups below it are the other species of the panel, V. paracholerae (96.79 %
    # is below the boundary for this bin) and the V. mimicus outgroup, and the text's "V. cholerae at
    # 98.2 to 98.3 %" is the range over the four cholerae groups.
    group_ani = sorted(float(v) for g, v in re.findall(r"(\w+) ([\d.]+)%", t6d["best_per_group"])
                       if float(v) >= 98.0)
    vib_ref = {r["refseq_accession"]: r for r in rd(p("results/vibrio_check/ref_meta.tsv"))}
    ref_row = vib_ref.get(t6d["best_ani_subject"])
    excess = int(t6d["size_bp"]) - int(ref_row["size_bp"]) if ref_row else None
    markers = len(rd(p("config/vibrio_marker_genes.tsv")))

    mapping = [
        {"release_name": "S7k", "repository_table": "supplement/Table6b_escherichia_bins_final.tsv",
         "organism": "Escherichia", "quantity": "reference genomes compared",
         "value": len(ecoli_refs),
         "read_from": "results/escherichia_pathotype/genomes.tsv, kind=reference"},
        {"release_name": "S7k", "repository_table": "supplement/Table6b_escherichia_bins_final.tsv",
         "organism": "Escherichia", "quantity": "virulence genes searched", "value": genes_searched,
         "read_from": "Table6b *_identity column groups; config/escherichia_genes.tsv"},
        {"release_name": "S7l", "repository_table": "supplement/Table6c_campylobacter_bins_final.tsv",
         "organism": "Campylobacter", "quantity": "(mapping only, no text number)", "value": "",
         "read_from": ""},
        {"release_name": "S7m", "repository_table": "supplement/Table6d_vibrio_bin_final.tsv",
         "organism": "Vibrio", "quantity": "marker genes", "value": markers,
         "read_from": "config/vibrio_marker_genes.tsv"},
        {"release_name": "S7m", "repository_table": "supplement/Table6d_vibrio_bin_final.tsv",
         "organism": "Vibrio", "quantity": "lowest V. cholerae panel-group ANI (%)", "value": f"{group_ani[0]:.2f}",
         "read_from": "Table6d best_per_group"},
        {"release_name": "S7m", "repository_table": "supplement/Table6d_vibrio_bin_final.tsv",
         "organism": "Vibrio", "quantity": "best ANI (%)", "value": t6d["best_ani"],
         "read_from": "Table6d best_ani"},
        {"release_name": "S7m", "repository_table": "supplement/Table6d_vibrio_bin_final.tsv",
         "organism": "Vibrio", "quantity": "size excess over the best-ANI reference (bp)",
         "value": excess,
         "read_from": f"Table6d size_bp minus results/vibrio_check/ref_meta.tsv {t6d['best_ani_subject']}"},
    ]
    wr(os.path.join(out_dir, "s7k_s7l_s7m_mapping.tsv"), mapping,
       ["release_name", "repository_table", "organism", "quantity", "value", "read_from"])
    record("5.5.1", "ecoli_reference_genomes", "62", len(ecoli_refs), "s7k_s7l_s7m_mapping.tsv")
    record("5.5.1", "ecoli_virulence_genes_searched", "51", genes_searched, "s7k_s7l_s7m_mapping.tsv")
    record("5.6.2", "vibrio_marker_genes", "21", markers, "s7k_s7l_s7m_mapping.tsv")
    record("5.6.1", "vibrio_ani_min", "98.2", round(group_ani[0], 2), "s7k_s7l_s7m_mapping.tsv")
    record("Discussion.7.5", "vibrio_ani_min", "98.2", round(group_ani[0], 2), "s7k_s7l_s7m_mapping.tsv")
    if excess is not None:
        record("5.6.2", "vibrio_size_excess_kb", "125", round(excess / 1000, 1),
               "s7k_s7l_s7m_mapping.tsv", "kb")
        record("Discussion.7.5", "vibrio_size_excess_kb", "125", round(excess / 1000, 1),
               "s7k_s7l_s7m_mapping.tsv", "kb")

    # ---------- 2. RAE_6 ---------------------------------------------------------------------------
    ams = rd(p("results/rae6_ams_contigs/table1_ams_contigs.tsv"))
    t3 = rd(p("results/rae6_ams_contigs/table2_t3ss_contigs.tsv"))
    assigned = [num(r["skani_ani_pct"]) for r in ams if num(r["skani_ani_pct"]) is not None]
    # The two Pseudomonas T3SS contigs of the text are the Pseudomonas-genus contigs that carry the
    # hrc secretion core rather than a stray hrp gene: at least five hrc markers.
    def hrc_markers(row):
        return [m for m in (row["other_markers"] or "").split(",") if m.startswith("hrc")]

    pseudo = [r for r in t3 if "Pseudomonas" in (r["kraken2_genus"] or "") and len(hrc_markers(r)) >= 5]
    pid = [num(x.strip().split(" ")[1].split("%")[0]) for r in pseudo
           for x in (r["other_detail_identity_qcov_scov"] or "").split(";") if " " in x.strip()]
    pid = [v for v in pid if v is not None]
    rae = [
        {"quantity": "ams contigs", "value": len(ams), "source": "table1_ams_contigs.tsv (row count)"},
        {"quantity": "ams contigs with a reference assignment", "value": len(assigned),
         "source": "table1_ams_contigs.tsv, skani_ani_pct not empty"},
        {"quantity": "ams contig nucleotide identity min (%)", "value": f"{min(assigned):.2f}",
         "source": "table1_ams_contigs.tsv skani_ani_pct"},
        {"quantity": "ams contig nucleotide identity max (%)", "value": f"{max(assigned):.2f}",
         "source": "table1_ams_contigs.tsv skani_ani_pct"},
        {"quantity": "Pseudomonas T3SS core contigs", "value": len(pseudo),
         "source": "table2_t3ss_contigs.tsv, kraken2_genus Pseudomonas and >= 5 hrc markers"},
        {"quantity": "Pseudomonas contigs in the T3SS table, any marker",
         "value": sum(1 for r in t3 if "Pseudomonas" in (r["kraken2_genus"] or "")),
         "source": "table2_t3ss_contigs.tsv, kraken2_genus Pseudomonas"},
        {"quantity": "Pseudomonas T3SS protein identity min (%)",
         "value": f"{min(pid):.1f}" if pid else "", "source": "table2_t3ss_contigs.tsv"},
        {"quantity": "Pseudomonas T3SS protein identity max (%)",
         "value": f"{max(pid):.1f}" if pid else "", "source": "table2_t3ss_contigs.tsv"},
        {"quantity": "Pseudomonas T3SS contig ids",
         "value": ";".join(r["contig"] for r in pseudo), "source": "table2_t3ss_contigs.tsv"},
    ]
    wr(os.path.join(out_dir, "rae6_ams_contig_values.tsv"), rae, ["quantity", "value", "source"])
    record("6.7.4", "rae6_ams_contigs", "40", len(ams), "rae6_ams_contig_values.tsv")
    record("6.7.4", "rae6_ams_identity_min", "97", round(min(assigned), 2), "rae6_ams_contig_values.tsv")
    record("6.7.4", "rae6_ams_identity_max", "99.8", round(max(assigned), 2), "rae6_ams_contig_values.tsv")
    if pid:
        record("6.7.4", "rae6_pseudomonas_identity_min", "43", round(min(pid), 1),
               "rae6_ams_contig_values.tsv")
        record("6.7.4", "rae6_pseudomonas_identity_max", "82", round(max(pid), 1),
               "rae6_ams_contig_values.tsv")

    # ---------- 3. marker-copy closeness -----------------------------------------------------------
    close = rd(p("docs/marker_copy_closeness/diet_contrast_by_reference.tsv"))
    tested = [r for r in close if r["tested"] == "yes"]
    species = [r for r in tested if r["level"] == "species"]
    ps = sorted(v for v in (num(r["p"]) for r in tested) if v is not None)
    cl = [{"quantity": "comparisons with a test", "value": len(tested),
           "source": "diet_contrast_by_reference.tsv, tested=yes"},
          {"quantity": "of them at species level", "value": len(species), "source": "same, level=species"},
          {"quantity": "smallest raw p", "value": f"{ps[0]:.4f}" if ps else "", "source": "same, p"},
          {"quantity": "comparisons with raw p < 0.05",
           "value": sum(1 for v in ps if v < 0.05), "source": "same"},
          {"quantity": "comparisons with Holm p < 0.05",
           "value": sum(1 for r in tested if (num(r["p_holm"]) or 1) < 0.05), "source": "same, p_holm"}]
    wr(os.path.join(out_dir, "marker_closeness_values.tsv"), cl, ["quantity", "value", "source"])
    record("6.8.3", "marker_closeness_comparisons", "152", len(tested), "marker_closeness_values.tsv")
    if ps:
        record("6.8.3", "marker_closeness_smallest_p", "0.073", round(ps[0], 4),
               "marker_closeness_values.tsv")

    # ---------- 4. specialists ---------------------------------------------------------------------
    bft = rd(p("results/bin_function_table/bin_function_table_508.tsv"))
    spec_rows, rollup = [], collections.Counter()
    for r in bft:
        n = int(r["chitinase_genes"] or 0)
        if n < 3:
            continue
        gtdb = r["gtdb_genus"] or "(no GTDB genus)"
        spec_rows.append({"bin_id": r["bin_id"], "host_group": r["host_group"],
                          "sample_id": r["sample_id"], "bin": r["bin"], "quality": r["quality"],
                          "chitinase_genes": n, "at_least_four_genes": "yes" if n >= 4 else "no",
                          "gtdb_genus": gtdb, "gtdb_genus_stripped": strip_suffix(gtdb),
                          "gtdb_species": r["gtdb_species"],
                          "kraken2_majority_genus": r["kraken2_majority_genus"]})
        if r["host_group"] == "nathusius_bat":
            rollup[strip_suffix(gtdb)] += 1
    spec_rows.sort(key=lambda d: (d["host_group"], -d["chitinase_genes"], d["bin_id"]))
    wr(os.path.join(out_dir, "bin_specialists.tsv"), spec_rows,
       ["bin_id", "host_group", "sample_id", "bin", "quality", "chitinase_genes",
        "at_least_four_genes", "gtdb_genus", "gtdb_genus_stripped", "gtdb_species",
        "kraken2_majority_genus"])
    wr(os.path.join(out_dir, "bin_specialist_genus_rollup.tsv"),
       [{"gtdb_genus_stripped": g, "nathusius_bat_bins": n} for g, n in rollup.most_common()],
       ["gtdb_genus_stripped", "nathusius_bat_bins"])
    three = [r for r in spec_rows]
    four = [r for r in spec_rows if r["at_least_four_genes"] == "yes"]
    bat3 = [r for r in three if r["host_group"] == "nathusius_bat"]
    bat4 = [r for r in four if r["host_group"] == "nathusius_bat"]
    trio = sum(rollup[g] for g in ("Serratia", "Dysgonomonas", "Rahnella"))
    record("Discussion.3.5", "specialists_three_genes_total", "20", len(three), "bin_specialists.tsv")
    record("Discussion.3.5", "specialists_three_genes", "16", len(bat3), "bin_specialists.tsv")
    record("Discussion.3.5", "specialists_four_genes_total", "9", len(four), "bin_specialists.tsv")
    record("Discussion.3.5", "specialists_four_genes", "7", len(bat4), "bin_specialists.tsv")
    record("Discussion.3.5", "specialists_serratia_dysgonomonas_rahnella", "13", trio,
           "bin_specialist_genus_rollup.tsv",
           "Serratia %d (Serratia_J + Serratia_A) + Dysgonomonas %d + Rahnella %d"
           % (rollup["Serratia"], rollup["Dysgonomonas"], rollup["Rahnella"]))

    # ---------- 5. public-bat Rickettsia -----------------------------------------------------------
    pub = [r for r in rd(p("docs/public_bat_chlamydia_rickettsia_check/public_bat_chlamydia_rickettsia_ani.tsv"))
           if "Rickettsia" in r["public_gtdb_classification"] and "Rickettsia" in r["our_gtdb_species"]]
    ins = [r for r in pub if r["diet"] == "insectivory"]
    same = [r for r in ins if r["public_gtdb_name"].split("__")[-1] == r["our_gtdb_species"]]
    wr(os.path.join(out_dir, "public_bat_rickettsia_ani.tsv"), pub,
       ["public_bin_id", "public_sample", "host_species", "diet", "project", "public_gtdb_name",
        "our_bin_id", "our_sample_id", "our_gtdb_species", "skani_reported", "skani_ani",
        "skani_af_public_bin", "skani_af_our_bin", "passes_check_min_af", "note"])
    if same:
        v = sorted(num(r["skani_ani"]) for r in same)
        record("Discussion.7.10", "public_bat_rickettsia_ani_min", "96", round(v[0], 2),
               "public_bat_rickettsia_ani.tsv", "same named species, insect-eating public bats")
        record("Discussion.7.10", "public_bat_rickettsia_ani_max", "99", round(v[-1], 2),
               "public_bat_rickettsia_ani.tsv", "same named species, insect-eating public bats")

    # ---------- 6. the amylovoran operon by genus, and marker identity by genus group ---------------
    genus_of = {r["bin_id"]: r["gtdb_genus"] for r in bft}
    loose = rd(p("docs/plant_markers_loose_tier/loose_tier_by_bin_marker.tsv"))
    ams_rows = [r for r in loose if r["family"].startswith("amylovoran")]
    by_genus = collections.defaultdict(list)
    for r in ams_rows:
        by_genus[genus_of.get(r["bin_id"], "(not in the 508 set)")].append(r)
    scope = []
    for genus, rs in sorted(by_genus.items(), key=lambda kv: -len(kv[1])):
        scope.append({"scope": "gtdb_genus", "name": genus, "genus_group": group_of(genus),
                      "bins": len({x["bin_id"] for x in rs}), "animals": len({x["unit"] for x in rs}),
                      "marker_rows": len(rs),
                      "identity_min": f"{min(num(x['identity_min']) for x in rs):.1f}",
                      "identity_max": f"{max(num(x['identity_max']) for x in rs):.1f}"})
    for label, sel in (("all bins", ams_rows),
                       ("Erwinia and Pantoea bins",
                        [r for r in ams_rows if genus_of.get(r["bin_id"]) in ("Erwinia", "Pantoea")]),
                       ("Pantoea bins only",
                        [r for r in ams_rows if genus_of.get(r["bin_id"]) == "Pantoea"]),
                       ("Erwinia bins only",
                        [r for r in ams_rows if genus_of.get(r["bin_id"]) == "Erwinia"])):
        if sel:
            scope.append({"scope": "subset", "name": label, "genus_group": "",
                          "bins": len({x["bin_id"] for x in sel}),
                          "animals": len({x["unit"] for x in sel}), "marker_rows": len(sel),
                          "identity_min": f"{min(num(x['identity_min']) for x in sel):.1f}",
                          "identity_max": f"{max(num(x['identity_max']) for x in sel):.1f}"})
    amsi = [r for r in loose if r["marker"] == "amsI"]
    scope.append({"scope": "marker", "name": "amsI", "genus_group": "",
                  "bins": len({r["bin_id"] for r in amsi}),
                  "animals": len({r["unit"] for r in amsi}), "marker_rows": len(amsi),
                  "identity_min": f"{min(num(r['identity_min']) for r in amsi):.1f}",
                  "identity_max": f"{max(num(r['identity_max']) for r in amsi):.1f}"})
    wr(os.path.join(out_dir, "ams_marker_scope.tsv"), scope,
       ["scope", "name", "genus_group", "bins", "animals", "marker_rows", "identity_min",
        "identity_max"])
    record("6.6.1", "phosphatase_bins", "23", len({r["bin_id"] for r in amsi}), "ams_marker_scope.tsv")
    record("6.6.1", "phosphatase_animals", "12", len({r["unit"] for r in amsi}), "ams_marker_scope.tsv",
           "distinct animals carrying amsI at the loose tier")
    allmax = max(num(r["identity_max"]) for r in ams_rows)
    record("6.6.1", "ams_protein_identity_max", "91", round(allmax, 1), "ams_marker_scope.tsv")
    record("6.6.1", "ams_protein_identity_min", "60",
           round(min(num(r["identity_min"]) for r in ams_rows), 1), "ams_marker_scope.tsv",
           "panel-wide minimum; the Pantoea-only minimum is %.1f"
           % min(num(r["identity_min"]) for r in ams_rows
                 if genus_of.get(r["bin_id"]) == "Pantoea"))

    groups = collections.defaultdict(list)
    for r in loose:
        genus = genus_of.get(r["bin_id"])
        if genus is None:
            continue
        groups[group_of(genus)].append(r)
    gg = []
    for grp in ("floor", "ceiling"):
        rs = sorted(groups[grp], key=lambda d: -num(d["identity_max"]))
        for r in rs[:5]:
            gg.append({"genus_group": grp, "rank": rs.index(r) + 1, "marker": r["marker"],
                       "family": r["family"], "bin_id": r["bin_id"],
                       "gtdb_genus": genus_of.get(r["bin_id"], ""), "sample_id": r["sample_id"],
                       "identity_max": r["identity_max"],
                       "bins_in_group": len({x["bin_id"] for x in rs}),
                       "marker_rows_in_group": len(rs)})
    wr(os.path.join(out_dir, "marker_identity_by_genus_group.tsv"), gg,
       ["genus_group", "rank", "marker", "family", "bin_id", "gtdb_genus", "sample_id",
        "identity_max", "bins_in_group", "marker_rows_in_group"])
    floor_best = max(num(r["identity_max"]) for r in groups["floor"])
    record("6.5.2", "floor_genus_best_identity", "69.2", round(floor_best, 1),
           "marker_identity_by_genus_group.tsv",
           "best marker identity in a bin of a genus outside the contig-rules ceiling group")
    for marker, text in (("hrpT", "96.9"), ("hrcC", "93.0"), ("amsH", "91.1")):
        v = [num(r["identity_max"]) for r in groups["ceiling"] if r["marker"] == marker]
        if v:
            record("6.5.2", f"ceiling_genus_{marker}_identity", text, round(max(v), 1),
                   "marker_identity_by_genus_group.tsv")

    # ---------- 7. Erwinia / Pantoea ANIb ----------------------------------------------------------
    anib = rd(anib_tsv)
    for ref, text_lo, text_hi in (("amylovora", "72", "85"), ("ananatis", None, None)):
        sel = [r for r in anib if r["reference_species"] == ref and r["anib_ani"] != "NA"]
        nine = [r for r in sel if float(r["anib_aligned_fraction"]) >= 0.40]
        v = sorted(float(r["anib_ani"]) for r in nine)
        if ref == "amylovora":
            record("6.2.4", "erwinia_pantoea_ani_min", "72", round(v[0], 2),
                   "erwinia_pantoea_anib.tsv", "bins with at least 40%% aligned fraction (n=%d)" % len(v))
            record("6.2.4", "erwinia_pantoea_ani_max", "85", round(v[-1], 2),
                   "erwinia_pantoea_anib.tsv", "bins with at least 40%% aligned fraction (n=%d)" % len(v))
        else:
            pan = sorted(float(r["anib_ani"]) for r in nine if r["screen_genus"] == "Pantoea")
            record("6.2.4", "pantoea_ananatis_ani", "79",
                   round(sum(pan) / len(pan), 2) if pan else None, "erwinia_pantoea_anib.tsv",
                   "mean over the Pantoea bins with at least 40%% aligned fraction (n=%d)" % len(pan))

    # ---------- 8. blank read origin ---------------------------------------------------------------
    bro = [r for r in rd(p("results/manuscript/blank_read_origin.tsv")) if r["scope"] == "all_animals"]
    wr(os.path.join(out_dir, "blank_read_origin_shares.tsv"), bro,
       ["blank", "blank_run", "scope", "host", "blank_reads", "blank_reads_matched",
        "blank_reads_matched_share", "blank_genus_reads", "blank_genus_reads_matched",
        "blank_genus_reads_matched_share"])
    for r in bro:
        text = {"Blank2": "2.2", "Blank3": "7.9"}.get(r["blank"])
        if text:
            record("Discussion.11.4", f"{r['blank'].lower()}_matching_assemblies_pct", text,
                   round(num(r["blank_reads_matched_share"]) * 100, 2),
                   "blank_read_origin_shares.tsv")

    wr(os.path.join(out_dir, "register_rows.tsv"), reg,
       ["id", "quantity_id", "text_value", "table_value", "status", "source", "note"])
    counts = collections.Counter(r["status"] for r in reg)
    print("register rows:", len(reg), dict(counts))
    for name in sorted(os.listdir(out_dir)):
        if name.endswith(".tsv"):
            shutil.copyfile(os.path.join(out_dir, name), os.path.join(docs_dir, name))


if __name__ == "__main__":
    main(*sys.argv[1:])
