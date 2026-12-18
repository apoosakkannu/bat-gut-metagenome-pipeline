"""Column dictionaries for the `_final` layouts of S6, S7 and S8.

Audit follow-up job 7. `docs/audit_followup/job1_final_tables.md` (d2e294f) lists "column dictionaries for the new
S7a-c, S8 and S6a shapes" as not rebuilt: `supplement/S6_columns.tsv`, `S7_columns.tsv` and `S8_columns.tsv`
describe the old layouts, and the `_final` tables changed shape (the lens tables became long on
`length_tier` / `contig_set`, S8 gained the headline / v5 twin units, S6a gained the 508-bin and old-scope
columns).

This writes one dictionary per supplement table group, in the repository's own four-column shape
(`table`, `column`, `description`, `source`), with a fifth column `description_origin` saying where each
description came from:

- `inherited: <file>` - the column name exists in an existing dictionary (`S6_columns.tsv`, `S6_columns_508.tsv`,
  `S7_columns.tsv`, `S7_columns_508.tsv`, `S7j_columns.tsv`, `S8_columns.tsv`, `S8_columns_508.tsv`) and its
  description is copied verbatim; the meaning of those columns did not change, only the contig set behind them;
- `generated: <rule>` - a member of a regular column family (the host-lens hit grid), written from the family rule;
- `new` - written here for a column that has no counterpart in any existing dictionary.

The `source` of each row is the `_final` file's own provenance from `docs/audit_followup/final_rule_sources.tsv`,
narrowed to the originating column where one exists.

The S6 dictionaries also carry the rows of the S6 parts that renumbering section 9 (7be51e0) added to the release
(S6b identity_details, S6d plain_gene_evidence, S6f carriers and calls), with the S6b read_taxonomy_summary part and
the animal-only and blank columns of S6d plain_gene_evidence added on 29 Nov: 81 rows kept in
`docs/audit_followup/S6_columns_section9.tsv`, appended after the generated rows of `S6_columns_final.tsv` and, in
the four-column shape, after the 508-bin rebuild dictionary in `S6_columns_508.tsv`. The same file carries the 11 rows
of the S6a levels part that renumbering section 12 added (30 Nov). That 508 dictionary is
therefore written here from its rebuild output, `docs/audit_followup/S6_columns_508_rebuild.tsv` (2723ceb), which
is also what the S6 descriptions are inherited from under the name `S6_columns_508.tsv`.

The S7 dictionary likewise carries the rows of the S7 parts that renumbering section 12 added (S7c family_pairs,
30 Nov), kept in `docs/audit_followup/S7_columns_section12.tsv` and appended after the generated rows of
`S7_columns_final.tsv`.

Read-only over the supplement tables. No table is recomputed and no existing file is overwritten.

Outputs (new files only):
  supplement/S6_columns_final.tsv, supplement/S7_columns_final.tsv, supplement/S8_columns_final.tsv,
  supplement/S6_columns_508.tsv

usage: audit_followup_final_columns.py <repo root>
"""
import csv
import os
import sys

csv.field_size_limit(10**9)

INHERIT = ["S6_columns.tsv", "S6_columns_508.tsv", "S7_columns.tsv", "S7_columns_508.tsv", "S7j_columns.tsv",
           "S8_columns.tsv", "S8_columns_508.tsv"]
# a _final table with no old dictionary of its own borrows the table it was built from
FALLBACK_BASE = {"S6a_contig_coverage_per_cell": ["S6a_gene_calls_by_sample"],
                 "S8a_contig_coverage_per_cell": ["S8a_acquired_three_levels", "S6a_gene_calls_by_sample"]}
GROUPS = {"S6": "S6_columns_final.tsv", "S7": "S7_columns_final.tsv", "S8": "S8_columns_final.tsv"}
# a dictionary this step writes is inherited from the file it is built from
INHERIT_PATH = {"S6_columns_508.tsv": "docs/audit_followup/S6_columns_508_rebuild.tsv"}
# rows appended after the generated ones: group -> tracked rows, and the 508 dictionary written from its rebuild
EXTRA_ROWS = {"S6": "docs/audit_followup/S6_columns_section9.tsv", "S7": "docs/audit_followup/S7_columns_section12.tsv"}
S6_508 = ("docs/audit_followup/S6_columns_508_rebuild.tsv", "S6_columns_508.tsv")

FINAL_RULES = ("set B (Kraken2 bacterial + unclassified), contigs >= 1.5 kb, blank-cleaned B_clean_density of "
               "contig rules v5 (634b9b6), 508 bacterial analysis bins")

# ---------- the host-lens hit grid of S7a and S7c -------------------------------------------------------
LENSES = {"human": "human", "animal": "animal", "plant": "plant",
          "shared": "shared between hosts", "generic": "generic (no single host)"}
FILTERS = {"": "every hit",
           "diagnostic_": "hits kept by the `all` diagnostic filter (gut-relative homologs removed)",
           "commensal_diagnostic_": "hits kept by the `commensal` diagnostic filter"}
SCOPES = {"": "all source contigs", "bacterial_": "bacterial-source contigs only"}


def lens_grid():
    """The regular part of the lens tables: one description per <scope><lens>_<filter>hits column."""
    out = {}
    for sc, sct in SCOPES.items():
        for fl, flt in FILTERS.items():
            out[f"{sc}phibase_{fl}hits"] = (
                f"PHI-base blastp hits on the contigs of this row ({sct}): {flt}. The call rule is the published "
                f"one, >= 80 % identity over >= 60 aa.", "lens grid")
            for lens, lt in LENSES.items():
                out[f"{sc}{lens}_{fl}hits"] = (
                    f"PHI-base hits whose reference entry is labelled {lt} ({sct}): {flt}. The label describes the "
                    f"reference entry, not the sample.", "lens grid")
    return out


GRID = lens_grid()

# ---------- columns with no counterpart in any existing dictionary ---------------------------------------
NEW = {
    # shape of the long lens tables
    "length_tier": "Contig length tier of the row: `primary` (>= 1,500 bp), `short` (500-1,499 bp, partial genes, "
                   "no blank evidence) or `all_tiers` (the two pooled, the published 500 bp scope). The final "
                   "tables carry the `primary` tier only; the tiers are never pooled into each other.",
    "length_tier_label": "The length tier spelled out, for figure and table captions.",
    "contig_set": "The contig set behind the row. `set B` is Kraken2 `bacteria` + `unclassified`; the final tables "
                  "are its blank-cleaned `B_clean_density` version (contig rules v5, 634b9b6).",
    "blank_evidence": "`yes` if the blank-similarity evidence covers this length tier. The blank-similar contig "
                      "table starts at 1.5 kb, so the short tier is not blank-cleaned.",
    "note": "Free-text caveat for the row; empty when there is none.",
    "animals_n": "Animals in the host group behind the row (60 in total: 13 mallards, 18 Nathusius' bats, "
                 "21 blackbirds, 8 wood pigeons). The two extraction blanks are never in an animal row.",
    "human_lens_genes": "Distinct PHI-base gene names behind the human-lens diagnostic hits of this row.",
    "animal_lens_genes": "Distinct PHI-base gene names behind the animal-lens diagnostic hits of this row.",
    "plant_lens_genes": "Distinct PHI-base gene names behind the plant-lens diagnostic hits of this row.",
    "human_lens_genes_lost": "PHI-base human-lens gene names that set B has and the blank-cleaned final set does "
                             "not; empty when the cleaning loses none.",
    "animal_lens_genes_lost": "PHI-base animal-lens gene names that set B has and the blank-cleaned final set does "
                              "not; empty when the cleaning loses none.",
    "plant_lens_genes_lost": "PHI-base plant-lens gene names that set B has and the blank-cleaned final set does "
                             "not; empty when the cleaning loses none.",
    "contigs_with_a_hit": "Contigs of the final set carrying at least one virulence hit of any route.",
    "bins_with_a_hit": "Bacterial analysis bins (of the 508) holding at least one contig with a hit.",
    "kept_contigs": "Contigs the final rules keep for this row - the denominator recomputed on the same contig "
                    "set as the counts beside it. Never divide one contig set's count by another's.",
    "kept_mb": "Megabases the final rules keep for this row, the same denominator in bases.",
    "published_bacterial_human_commensal_diagnostic_hits_B_all_tiers":
        "The published (500 bp, unfiltered set B) value of `bacterial_human_commensal_diagnostic_hits`, kept beside "
        "the final one so the change is visible in the table itself.",
    "published_bacterial_animal_commensal_diagnostic_hits_B_all_tiers":
        "The published (500 bp, unfiltered set B) value of `bacterial_animal_commensal_diagnostic_hits`, kept "
        "beside the final one so the change is visible in the table itself.",
    # S7b
    "gtdb_genus": "GTDB-Tk genus of the bin; empty when the bin is not classified to genus.",
    "genus_group": "Genus grouping used in the manuscript's bin tables (`Escherichia`, `Campylobacter`, "
                   "`Streptococcus`, `Vibrio`, or `other`).",
    "bin_kept": "`yes` if the final rules keep the bin. All 508 rows are `yes`; the one bin the v5 bin rule drops "
                "(`SRR31861027__bin.2`) is not in this table.",
    "lens_flag": "Host lenses this bin is flagged for on the lens route (>= 3 diagnostic hits of the lens under "
                 "that lens's filter and a fitting Kraken2 majority genus); `;`-separated, empty when none.",
    "families": "Virulence families called on the bin's contigs under the published strict families rule (VFDB "
                "alone at >= 80 % identity over >= 80 % of the reference, or agreement of >= 2 of phibase / "
                "victors / ecoli_vf).",
    "flags_lost": "Lens flags the bin has under unfiltered set B and loses under the final rules; empty when none.",
    # S6a and its twins
    "n_bins_508": "Bacterial analysis bins (of the 508) carrying the gene on a contig of the final set.",
    "contigs_old_scope": "1 if the gene had a contig call under the old scope (500 bp, bacteria-only contigs), "
                         "0 otherwise - the before value of the `contigs` column beside it.",
    "contigs_dropped_by_final_rules": "Contigs that carried the call under the old scope and the final rules drop, "
                                      "each with the reason in brackets; empty when none was dropped.",
    "contig_call_old_scope": "The `contig_call` value under the old scope (500 bp, bacteria-only contigs).",
    "contig_in_final_set": "`yes` if the panel gene's contig is in the final contig set, `no` if the final rules "
                           "drop it, empty for a read-only call with no contig.",
    "contig_final_note": "Why the contig is or is not in the final set (for example `below 1.5 kb (1043 bp)`), or "
                         "`read-only call, no contig`.",
    # contig coverage per cell (this follow-up)
    "n_contigs_with_depth": "Contigs of the call that entered the depth sum.",
    "n_contigs_negative_depth_excluded": "Contigs of the call left out because their jgi_summarize "
                                         "`totalAvgDepth` (Stage 3m `depth.txt`) is negative. 0 in every row: the "
                                         "negative-depth audit (00eda8e) found none of the 195 negative contigs in "
                                         "an S6a or S8a contig list.",
    "contig_depth_sum": "Sum of the samtools `meandepth` of the contigs carrying the call; the numerator of "
                        "`contig_coverage_per_cell`.",
    "contig_coverage_per_cell": "`contig_depth_sum` divided by the sample's cell equivalents - the contig-level "
                                "abundance of the gene, rebuilt on the final contig set.",
    "contig_set_same_as_old_S6a": "`yes` if the final rules left this call's contig list unchanged from the old "
                                  "500 bp bacteria-only S6a, so the two coverage values are directly comparable.",
    "contig_coverage_per_cell_old_S6a": "The published `contig_coverage_per_cell_bacteria_only` of the old S6a for "
                                        "the same call; empty when the call has no old row.",
    "n_contigs_headline": "Contigs carrying the headline gene unit's call (the S6a contig list).",
    "n_contigs_headline_negative_depth_excluded": "Headline-unit contigs left out for a negative jgi depth; 0 in "
                                                  "every row.",
    "coverage_per_cell_contigs_headline": "Contig coverage per cell of the headline gene unit: the samtools "
                                          "`meandepth` sum of its contigs divided by the sample's cells.",
    "n_contigs_v5": "Contigs carrying the v5 acquired gene unit's call "
                    "(`contigs_B_clean_density` of the resistome v5 table).",
    "n_contigs_v5_negative_depth_excluded": "v5-unit contigs left out for a negative jgi depth; 0 in every row.",
    "coverage_per_cell_contigs_v5": "Contig coverage per cell of the v5 acquired gene unit, on the same rule as "
                                    "the headline column beside it.",
    # S6b: Kraken2 domains of the supporting reads (results/read_supported_taxonomy/genes.tsv)
    "supporting_reads": "Distinct reads behind the call: the union of the ResFinder and MEGARes reads, so at least the "
                        "larger of `reads_resfinder` and `reads_megares`. The next six columns split it by Kraken2 "
                        "domain and add up to it.",
    "reads_bacterial": "Supporting reads Kraken2 classifies as Bacteria.",
    "reads_unclassified": "Supporting reads Kraken2 leaves unclassified.",
    "reads_no_domain": "Supporting reads Kraken2 classifies only at root or cellular organisms, so with no domain.",
    "reads_eukaryotic": "Supporting reads Kraken2 classifies as Eukaryota.",
    "reads_archaeal": "Supporting reads Kraken2 classifies as Archaea.",
    "reads_viral": "Supporting reads Kraken2 classifies as Viruses.",
    # S8 twin units
    "reads_filtered_any_database": "1 if the gene has a filtered read-level call in any resistance database "
                                   "(the S6a `reads` column), 0 otherwise.",
    "contig_headline": "1 if the headline gene unit has a contig call on the final contig set, 0 otherwise.",
    "bin_headline": "1 if the headline gene unit has a call in one of the 508 bacterial analysis bins.",
    "contig_v5": "1 if the acquired-gene unit of the v5 resistome rules has a contig call on the final set.",
    "bin_v5": "1 if that v5 unit has a call in one of the 508 bins.",
    "v5_rule": "Which v5 acquired-set rule admitted the gene unit; empty when the unit has no v5 call.",
    "v5_databases": "Resistance databases supporting the v5 call, `;`-separated.",
    "in_old_S8a": "`yes` if the (run, gene) row exists in the old 500 bp S8a, `no` if the final rules added it.",
    "samples_reads_filtered_any_database": "Samples in the host group with a filtered read-level call of the gene.",
    "samples_contig_headline": "Samples in the host group with a headline-unit contig call.",
    "samples_bin_headline": "Samples in the host group with a headline-unit bin call.",
    "samples_contig_v5": "Samples in the host group with a v5-unit contig call.",
    "samples_bin_v5": "Samples in the host group with a v5-unit bin call.",
}


# ---------- a column whose meaning differs from the same column name in another _final table -------------
def table_new(root):
    """(final table, column) -> (description, source), checked before every other route."""
    pairs = {r["quantity"]: int(r["value"])
             for r in rd(f"{root}/docs/text_number_followups/virulence_family_pair_counts.tsv")}
    s7c = [r for r in rd(f"{root}/supplement/S7c_lens_by_host_group_final.tsv") if r["length_tier"] == "primary"]
    groups = [int(r["families"]) for r in s7c if r["host_group"] != "All animals"]
    all_animals = int(next(r["families"] for r in s7c if r["host_group"] == "All animals"))
    bin_sum = sum(int(r["families"]) for r in rd(f"{root}/supplement/S7b_lens_by_bin_final.tsv"))
    return {("S7c_lens_by_host_group_final.tsv", "families"): (
        "Virulence families called on the contigs of the host group's animals under the published strict families "
        "rule (VFDB alone at >= 80 % identity over >= 80 % of the reference, or agreement of >= 2 of phibase / "
        "victors / ecoli_vf), the definition of the S7b `families` column, counted on the final contig set of the "
        "row's length tier. The rule decides contig x family pairs: in the published family call (set B, contigs "
        f">= 500 bp, the run behind the 610 families of all animals) {pairs['candidate_pairs']:,} candidate pairs "
        f"had at least one accepted hit and the rule kept {pairs['kept_pairs']:,} of them. S7c `families` counts each "
        "virulence family once per host group across all contigs of that group's animals, including contigs not "
        "placed in a bin, whereas S7b counts families per bin, so summing S7b over bins counts a family again in every "
        f"bin that carries it ({bin_sum:,}) and leaves out families found only on contigs outside bins; that is why the "
        f"S7c All animals value ({all_animals:,}) is smaller. The host-group rows add up to more than the All animals "
        f"value ({' + '.join(f'{n:,}' for n in groups)} = {sum(groups):,} at the primary tier) because a family "
        "shared by two host groups is counted once there.",
        "docs/virulence_b_clean_density/families_by_host_group.tsv @ e38d766 (families_B_clean_density); pair "
        "counts docs/text_number_followups/virulence_family_pair_counts.tsv; S7b sum and S7c sums from "
        "S7b_lens_by_bin_final.tsv and S7c_lens_by_host_group_final.tsv")}


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_rows(path, cols):
    """Tab-separated rows as written, without csv quoting (descriptions may hold a double quote)."""
    with open(path, newline="") as fh:
        lines = fh.read().split("\n")
    if lines[0].split("\t") != cols or lines[-1] != "":
        sys.exit(f"{path}: expected header {cols} and a final newline")
    rows = [ln.split("\t") for ln in lines[1:-1]]
    bad = [i + 2 for i, r in enumerate(rows) if len(r) != len(cols) or not all(r[:2])]
    if bad:
        sys.exit(f"{path}: malformed lines {bad[:10]}")
    return rows


def write_new_tsv(path, cols, rows, tail=()):
    """`rows` through csv; `tail` (read_rows rows) appended verbatim after them."""
    if os.path.exists(path):
        sys.exit(f"refusing to overwrite {path}")
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)
        fh.write("".join("\t".join(r) + "\n" for r in tail))
    print(f"wrote {path} ({len(rows)} rows" + (f" + {len(tail)} appended)" if tail else ")"))


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: audit_followup_final_columns.py <repo root>")
    root = sys.argv[1].rstrip("/")
    sup = f"{root}/supplement"

    # (table base, column) first, so a column name that two different supplement tables both use does not
    # borrow the wrong table's description; the plain column name is the fallback.
    by_table, by_name = {}, {}
    for d in INHERIT:
        for r in rd(f"{root}/{INHERIT_PATH[d]}" if d in INHERIT_PATH else f"{sup}/{d}"):
            base = r["table"].replace("_508", "").replace(".tsv", "")
            by_table.setdefault((base, r["column"]), (r["description"], r["source"], d))
            by_name.setdefault(r["column"], (r["description"], r["source"], d))

    def inherit(final_name, column):
        """Description for one column of one _final table: same table first, then any table."""
        base = final_name.replace("_final.tsv", "")
        for b in [base] + FALLBACK_BASE.get(base, []):
            hit = by_table.get((b, column))
            if hit:
                return hit + ("" if b == base else f" (from {b})",)
        hit = by_name.get(column)
        return hit + (" (same column name, another table)",) if hit else None

    # provenance of each _final file, from the audit follow-up source table
    prov = {}
    for r in rd(f"{root}/docs/audit_followup/final_rule_sources.tsv"):
        for f in r["final_file_written"].split(";"):
            f = f.strip()
            if f.startswith("supplement/"):
                prov[os.path.basename(f)] = (f"{r['final_rule_source']} @ {r['final_rule_source_commit']}"
                                             if r["final_rule_source_commit"] else r["final_rule_source"])
    # the two tables this follow-up adds
    prov["S6a_contig_coverage_per_cell_final.tsv"] = (
        "supplement/S6a_gene_calls_by_sample_final.tsv contig lists + Stage 3c map/coverage.tsv.gz meandepth")
    prov["S8a_contig_coverage_per_cell_final.tsv"] = (
        "supplement/S8a_acquired_three_levels_final.tsv + S6a_gene_calls_by_sample_final.tsv and "
        "docs/resistome_b_clean_density/animal_genes.tsv contig lists + Stage 3c map/coverage.tsv.gz meandepth")

    per_table = table_new(root)
    finals = sorted(f for f in os.listdir(sup)
                    if f.endswith("_final.tsv") and f[:2] in GROUPS)
    out = {g: [] for g in GROUPS}
    missing = []
    for f in finals:
        group = f[:2]
        with open(f"{sup}/{f}", newline="") as fh:
            cols = next(csv.reader(fh, delimiter="\t"))
        source = prov.get(f, "")
        for c in cols:
            hit = inherit(f, c)
            # a description written here wins over one borrowed from an unrelated table of the same name
            if (f, c) in per_table:
                (desc, src), origin = per_table[(f, c)], "new"
            elif hit and not (c in NEW and hit[3].endswith("another table)")):
                desc, src, d, qual = hit
                origin = f"inherited: {d}{qual}"
                src = f"{source} ({src})" if source and src else (source or src)
            elif c in NEW:
                desc, origin, src = NEW[c], "new", source
            elif c in GRID:
                desc, rule = GRID[c]
                origin, src = f"generated: {rule}", source
            else:
                missing.append(f"{f} {c}")
                continue
            out[group].append({"table": f, "column": c, "description": desc, "source": src,
                               "description_origin": origin})
    if missing:
        sys.exit(f"{len(missing)} columns with no description: " + ", ".join(missing[:20]))

    cols = ["table", "column", "description", "source", "description_origin"]
    extra = {g: read_rows(f"{root}/{p}", cols) for g, p in EXTRA_ROWS.items()}
    for g, rows in extra.items():
        have = {(r["table"], r["column"]) for r in out[g]}
        dup = [f"{t} {c}" for t, c, *_ in rows if (t, c) in have]
        if dup:
            sys.exit(f"{EXTRA_ROWS[g]} repeats generated rows: " + ", ".join(dup[:20]))
    for g, name in GROUPS.items():
        rows = out[g]
        if not rows:
            continue
        head = {}
        for r in rows:
            head.setdefault(r["table"], 0)
            head[r["table"]] += 1
        write_new_tsv(f"{sup}/{name}", cols, rows, extra.get(g, []))
        print("   " + "; ".join(f"{t} {n}" for t, n in sorted(head.items())))
    # the 508 dictionary: the rebuild output byte for byte, then the same appended rows without description_origin
    src_508, name_508 = S6_508
    with open(f"{root}/{src_508}", newline="") as fh:
        text = fh.read()
    if not text.endswith("\n") or not text.startswith("\t".join(cols[:4]) + "\n"):
        sys.exit(f"{src_508}: unexpected header or last line")
    path_508 = f"{sup}/{name_508}"
    if os.path.exists(path_508):
        sys.exit(f"refusing to overwrite {path_508}")
    with open(path_508, "w", newline="") as fh:
        fh.write(text + "".join("\t".join(r[:4]) + "\n" for r in extra["S6"]))
    print(f"wrote {path_508} ({text.count(chr(10)) - 1} rebuild rows + {len(extra['S6'])} appended)")
    tot = sum(len(v) for v in out.values())
    origins = {}
    for v in out.values():
        for r in v:
            origins[r["description_origin"].split(":")[0]] = origins.get(
                r["description_origin"].split(":")[0], 0) + 1
    print(f"{tot} column rows over {len(finals)} tables; by origin {origins}")
    print(f"final rules: {FINAL_RULES}")


if __name__ == "__main__":
    main()
