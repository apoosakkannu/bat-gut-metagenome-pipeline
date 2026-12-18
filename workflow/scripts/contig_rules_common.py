"""Shared contig rules for every analysis of our 60 animals, one place.

This module is the single implementation of the definitions in the `contig_rules` block of
config/config.yaml (prose and the per-rule migration table: docs/contig_rules/README.md). It is a
helper, not a rule: importing it changes nothing, and no existing analysis calls it yet. A rule
adopts it by replacing its own ad-hoc contig filter with `ContigRules` and writing one table per
version.

The eleven definitions, in the order of the config block:

 1. contig set B = Kraken2 `bacteria` + `unclassified`. Eukaryotic, archaeal and viral contigs are
    always dropped. B is the only contig set for final analyses. The repository's existing
    `bacteria_only` columns ALREADY mean set B (contig_domain_common.EXCLUDED_DOMAINS drops only
    euk/arch/vir); new outputs must call it set B.
 2. length floor: `primary` >= 1500 bp is the main result of every analysis; `short` 500-1499 bp is
    a separate tier, reported in the same layout, marked partial genes, never in the main result.
    strain_sharing keeps its own 5 kb floor, stated in `strain_sharing_floor.scope`.
 3. blank-similar contigs: sequence similarity to the extraction blanks only, never genus, exactly
    as the blank-similar contig table of 7b6bcd5 computed it (rule_reads, rule_assembly, rule_kmers,
    each reported separately; any rule fires -> flagged), graded strong (two or more rules, or at
    least 6 blank reads) or weak. That table covers >= 1.5 kb only, so the short tier is not
    blank-cleaned. v4 adds a length-normalised grade beside it: blank reads per kb of contig, and
    strong_by_density at >= `density_grade.min_blank_reads_per_kb` (1.0) or two or more rules;
    strong/weak stays as an information column.
 4. versions: every quantity is written in three columns, `B` (unfiltered), `B_clean_strong` (B
    without the strong-graded contigs; the first B-clean) and `B_clean_all` (B without every flagged
    contig), with per-megabase denominators recomputed on the same contig set. Weak flags stay as an
    information column. v4 adds a fourth column, `B_clean_density` (B without the contigs graded
    strong_by_density); v5 applies the bin rule to it too (`density_grade.apply_bin_rule`). No
    version is the main one yet (`main_version: null`).
 5. bins: all 538 bins carry their assignment, the 509-bin analysis set is a flag, and a bin is
    dropped from every clean version (B_clean_density when `apply_bin_rule`) only if it has >= 500 blank reads per megabase, an asm5
    alignment to a blank contig (357d2b0) AND >= 10 % of its bases on flagged contigs. A kept bin
    still loses its flagged contigs through the contig filter. The earlier rule (> 50 % of bases on
    any flagged contig), rules A and B, reads/Mb, the flagged share, the flagged bases each clean
    version removes, the covered share and the ribosomal enrichment are information columns.
 6. flagged contigs carrying an acquired resistance gene are listed for review, never excluded
    until the author confirms (`acquired_review.confirmed_exclusions`).
 7. the public bat samples use set B, unfiltered, read-only.
 8. gene panels: primary 80 % identity / 80 % both covers, sensitivity tiers at 60 and 40.
 9. floor and ceiling genus groups, as a table (`genus_group_table`).
10. the animal is the unit, Mann-Whitney with Holm over the same rows, three load subsets.
11. the sample-level blank-like flag by genus stays, with the sequence-based share of blank-similar
    bases beside it.

Nothing here reads or writes anything under results/public_bats.

Self-test: `python workflow/scripts/contig_rules_common.py --self-test` checks the pure logic
(tiers, the three versions, Holm, genus groups, the bin rule) without touching any result file.
"""
import argparse
import csv
import gzip
import json
import sys

SET_B_DOMAINS = ("bacteria", "unclassified")
EXCLUDED_DOMAINS = ("eukaryota", "archaea", "viruses")
PRIMARY_TIER = "primary"
SHORT_TIER = "short"
VERSION_B = "B"
VERSION_B_CLEAN_STRONG = "B_clean_strong"
VERSION_B_CLEAN_ALL = "B_clean_all"
VERSION_B_CLEAN_DENSITY = "B_clean_density"
VERSIONS = (VERSION_B, VERSION_B_CLEAN_STRONG, VERSION_B_CLEAN_ALL, VERSION_B_CLEAN_DENSITY)
STRONG_BY_DENSITY = "strong_by_density"
FLAGGED_BELOW_DENSITY = "flagged_below_density"


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def strip_gtdb_suffix(genus):
    """`Serratia_A` -> `Serratia`; GTDB splits some genera with an alphabet suffix."""
    if not genus:
        return ""
    head, sep, tail = genus.rpartition("_")
    if sep and head and tail.isalpha() and tail.isupper() and len(tail) <= 2:
        return head
    return genus


def holm(pvalues):
    """Holm-Bonferroni adjusted p-values, in the order the p-values were given.

    Over the rows of ONE table: the caller passes every comparison row of the table it is about to
    write, never a subset, so the correction cannot be made weaker by splitting a table.
    """
    pairs = sorted((p, i) for i, p in enumerate(pvalues))
    n, out, running = len(pairs), [None] * len(pairs), 0.0
    for rank, (p, idx) in enumerate(pairs):
        running = max(running, min(1.0, (n - rank) * p))
        out[idx] = running
    return out


class ContigRules:
    """The `contig_rules` config block, with the lookups a rule needs.

    Construct with the parsed config (`ContigRules(config)`), or with the block itself
    (`ContigRules.from_block(config["contig_rules"])`). Every file the block names is opened lazily,
    so a rule that only needs the tier logic opens nothing.
    """

    def __init__(self, config):
        self.cfg = dict(config["contig_rules"] if "contig_rules" in config else config)
        self._check()
        self._blank = None
        self._bin_share = None
        self._bin_info = None
        self._domains = None

    @classmethod
    def from_block(cls, block):
        return cls({"contig_rules": block})

    def _check(self):
        cs = self.cfg["contig_set"]
        if tuple(cs["domains"]) != SET_B_DOMAINS:
            raise ValueError(f"contig_rules: set B must be {SET_B_DOMAINS}, got {tuple(cs['domains'])}")
        if tuple(cs["excluded_domains"]) != EXCLUDED_DOMAINS:
            raise ValueError("contig_rules: euk/arch/vir must always be dropped")
        ids = [v["version_id"] for v in self.cfg["versions"]]
        if tuple(ids) != VERSIONS:
            raise ValueError(f"contig_rules: versions must be {list(VERSIONS)}, got {ids}")
        drops = {v["version_id"]: (set(v["drop_grades"]), set(v.get("drop_density_grades", [])))
                 for v in self.cfg["versions"]}
        if drops != {VERSION_B: (set(), set()), VERSION_B_CLEAN_STRONG: ({"strong"}, set()),
                     VERSION_B_CLEAN_ALL: ({"strong", "weak"}, set()),
                     VERSION_B_CLEAN_DENSITY: (set(), {STRONG_BY_DENSITY})}:
            raise ValueError(f"contig_rules: B drops nothing, B_clean_strong strong flags, "
                             f"B_clean_all every flag, B_clean_density strong_by_density; got {drops}")
        if VERSION_B_CLEAN_DENSITY in self.cfg["bins"]["drop_rule"]["applies_to_versions"]:
            raise ValueError("contig_rules: switch the bin rule for B_clean_density with "
                             "blank_similar.density_grade.apply_bin_rule, not applies_to_versions")
        if self.cfg["version_layout"] != "columns":
            raise ValueError("contig_rules: the versions are written as columns")
        if not self.cfg["recompute_denominators"]:
            raise ValueError("contig_rules: per-Mb denominators are always recomputed per version")
        b = self.cfg["bins"]
        if b["drop_rule"]["flagged_bp_share_column"] != b["info_rules"]["earlier_rule"]["bp_share_column"]:
            raise ValueError("contig_rules: the bin rule and the earlier rule share one flagged-base share")
        if self.cfg["blank_similar"]["short_tier_blank_cleaned"]:
            raise ValueError("contig_rules: the blank table has no evidence below 1.5 kb")

    # --- (1) set B -------------------------------------------------------------------------------
    @staticmethod
    def in_set_b(domain):
        """True for a contig set B keeps. Identical to contig_domain_common.keeps()."""
        return domain in SET_B_DOMAINS

    def domain_of(self, run, contig):
        """Kraken2 domain label of one contig, from contig_domain_labels.tsv.gz."""
        if self._domains is None:
            self._domains = {}
            with _open(self.cfg["contig_set"]["labels"]) as handle:
                next(handle)
                for line in handle:
                    r, c, dom = line.rstrip("\n").split("\t")
                    self._domains[(r, c)] = dom
        return self._domains.get((run, contig), "unclassified")

    def set_label(self):
        return self.cfg["contig_set"]["label"]

    # --- (2) length tiers ------------------------------------------------------------------------
    def length_tier(self, contig_bp):
        """`primary` (>= 1.5 kb), `short` (500-1,499 bp) or None (below the assembly floor)."""
        for tier_id in (PRIMARY_TIER, SHORT_TIER):
            t = self.cfg["length_tiers"][tier_id]
            if contig_bp >= t["min_bp"] and (t["max_bp"] is None or contig_bp <= t["max_bp"]):
                return tier_id
        return None

    def is_partial_gene_tier(self, tier_id):
        return bool(self.cfg["length_tiers"][tier_id]["partial_genes"])

    def tier_label(self, tier_id):
        return self.cfg["length_tiers"][tier_id]["label"]

    def strain_sharing_min_bp(self):
        return self.cfg["strain_sharing_floor"]["min_bp"]

    def strain_sharing_scope(self):
        return " ".join(self.cfg["strain_sharing_floor"]["scope"].split())

    # --- (3) blank-similar contigs ---------------------------------------------------------------
    def blank_flags(self, runs=None):
        """(run, contig) -> dict(flagged, grade, rules, blank_read_total, contig_bp, bin).

        Read straight from the 7b6bcd5 contig table; no rule is recomputed here. Only contigs the
        table actually flags are kept, so the map stays small; an absent contig is unflagged.
        """
        if self._blank is None:
            wanted = set(runs) if runs else None
            flags, rule_names = {}, self.cfg["blank_similar"]["rules"]
            flag_col = self.cfg["blank_similar"]["flag_column"]
            grade_col = self.cfg["blank_similar"]["grade_column"]
            with _open(self.cfg["blank_similar"]["table"]) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    if wanted is not None and row["run_accession"] not in wanted:
                        continue
                    if row[flag_col] != "yes":
                        continue
                    flags[(row["run_accession"], row["contig"])] = {
                        "flagged": True,
                        "grade": row[grade_col],
                        "rules": [r for r in rule_names if row.get(r) == "yes"],
                        "blank_read_total": int(row["blank_read_total"] or 0),
                        "contig_bp": int(row["contig_bp"]),
                        "bin": row["bin"],
                        "n_rules": int(row["n_rules"]),
                    }
            self._blank = flags
        return self._blank

    def is_blank_similar(self, run, contig):
        return (run, contig) in self.blank_flags()

    def blank_grade(self, run, contig):
        """`strong`, `weak`, or `none` for an unflagged contig."""
        hit = self.blank_flags().get((run, contig))
        return hit["grade"] if hit else "none"

    # --- (3b) the length-normalised grade (v4) ------------------------------------------------------
    @staticmethod
    def reads_per_kb(blank_read_total, contig_bp):
        """Blank reads per kb of contig: the rule_reads count over the contig length."""
        return 1000.0 * blank_read_total / contig_bp if contig_bp else 0.0

    def density_threshold(self):
        return float(self.cfg["blank_similar"]["density_grade"]["min_blank_reads_per_kb"])

    def density_report_thresholds(self):
        return [float(t) for t in self.cfg["blank_similar"]["density_grade"]["report_thresholds_per_kb"]]

    def density_grade_of(self, flagged, blank_read_total, contig_bp, n_rules, per_kb=None):
        """`strong_by_density` (>= per_kb blank reads per kb, or >= min_rules rules),
        `flagged_below_density` for any other flag, `none` for an unflagged contig.

        `per_kb` defaults to the config threshold; pass a report threshold for the side columns.
        """
        if not flagged:
            return "none"
        d = self.cfg["blank_similar"]["density_grade"]
        t = self.density_threshold() if per_kb is None else float(per_kb)
        if n_rules >= d["min_rules"] or self.reads_per_kb(blank_read_total, contig_bp) >= t:
            return STRONG_BY_DENSITY
        return FLAGGED_BELOW_DENSITY

    def blank_reads_per_kb(self, run, contig):
        """0.0 for an unflagged contig: every blank read of the table flags its contig."""
        hit = self.blank_flags().get((run, contig))
        return self.reads_per_kb(hit["blank_read_total"], hit["contig_bp"]) if hit else 0.0

    def density_grade(self, run, contig, per_kb=None):
        hit = self.blank_flags().get((run, contig))
        if not hit:
            return "none"
        return self.density_grade_of(True, hit["blank_read_total"], hit["contig_bp"],
                                     hit["n_rules"], per_kb)

    def density_threshold_column(self, per_kb):
        """`strong_by_density_1.0_per_kb`: the yes/no side column of one report threshold."""
        return f"{STRONG_BY_DENSITY}_{float(per_kb):.1f}_per_kb"

    def _dropped_by_version(self, version_id, run, contig):
        v = self._version(version_id)
        if self.blank_grade(run, contig) in set(v["drop_grades"]):
            return True
        dens = set(v.get("drop_density_grades", []))
        return bool(dens) and self.density_grade(run, contig) in dens

    def blank_evidence_available(self, tier_id):
        """False for the short tier: the blank table starts at 1.5 kb."""
        return tier_id == self.cfg["blank_similar"]["covers_length_tier"]

    def short_tier_note(self):
        return self.cfg["blank_similar"]["short_tier_label"]

    # --- (4) versions ----------------------------------------------------------------------------
    def versions(self):
        return [v["version_id"] for v in self.cfg["versions"]]

    def version_label(self, version_id):
        return self._version(version_id)["label"]

    def first_clean_version(self):
        return self.cfg["first_clean_version"]

    def _version(self, version_id):
        for v in self.cfg["versions"]:
            if v["version_id"] == version_id:
                return v
        raise ValueError(f"contig_rules: unknown version {version_id!r}")

    def version_columns(self, quantity):
        """`n_genes` -> [`n_genes_B`, `n_genes_B_clean_strong`, `n_genes_B_clean_all`,
        `n_genes_B_clean_density`], in order."""
        pattern = self.cfg["version_column_pattern"]
        return [pattern.format(quantity=quantity, version_id=v) for v in self.versions()]

    def weak_info_column(self, quantity=None):
        """The weak-flag information column: `blank_grade` on contig rows, or for a summary
        quantity `<quantity>_on_weak_flagged` (the part B-clean-strong keeps and B-clean-all drops).
        """
        info = self.cfg["weak_flag_info"]
        if quantity is None:
            return info["contig_column"]
        return info["summary_column_pattern"].format(quantity=quantity)

    def main_version(self):
        """None until the author picks one. A rule must not assume a default."""
        return self.cfg["main_version"]

    def keep_contig(self, version_id, run, contig, domain, contig_bp, tier_id=PRIMARY_TIER):
        """The one predicate every migrated rule calls, per contig, per version.

        B keeps every set B contig of the tier, B_clean_strong drops the strong-graded flags,
        B_clean_all drops every flag and B_clean_density drops the strong_by_density flags. On the
        short tier there is no blank evidence, so every clean version keeps the same contigs as B and
        the output must carry `short_tier_note()` so no reader takes it for a cleaned number.
        """
        v = self._version(version_id)
        cleans = bool(v["drop_grades"] or v.get("drop_density_grades"))
        if not self.in_set_b(domain):
            return False
        if self.length_tier(contig_bp) != tier_id:
            return False
        if not cleans or not self.blank_evidence_available(tier_id):
            return True
        return not self._dropped_by_version(version_id, run, contig)

    def denominator_mb(self, version_id, contigs, tier_id=PRIMARY_TIER):
        """Megabases of the contigs a version keeps, from `(run, contig, domain, bp)` rows.

        Always call this for the per-megabase denominator of a version: reusing one version's
        denominator for the other is the mistake this helper exists to prevent.
        """
        kept = sum(bp for run, contig, domain, bp in contigs
                   if self.keep_contig(version_id, run, contig, domain, bp, tier_id))
        return kept / 1e6

    # --- (5) bins --------------------------------------------------------------------------------
    def bin_blank_bp_share(self, bin_id):
        """Share of a bin's set B bases on flagged contigs (0.0 when the bin has no flag).

        Denominator is the bin's bases in the blank table (set B, >= 1.5 kb), not its full length.
        Condition 3 of the bin rule, and the earlier-rule information column.
        """
        if self._bin_share is None:
            share_col = self.cfg["bins"]["drop_rule"]["flagged_bp_share_column"]
            shares = {}
            with _open(self.cfg["blank_similar"]["table"]) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    b = row["bin"]
                    if b and b != "NA" and row.get(share_col) not in (None, "", "NA"):
                        shares[b] = float(row[share_col])
            self._bin_share = shares
        return self._bin_share.get(bin_id, 0.0)

    def _load_bin_info(self):
        """Per-bin evidence of 357d2b0: reads/Mb, asm5, rules A and B, covered share, ribosomes."""
        bins = self.cfg["bins"]
        rule = bins["drop_rule"]
        info = {}
        with _open(rule["reads_per_mb_table"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                info[row["bin"]] = {
                    "blank_reads_per_mb": float(row[rule["reads_per_mb_column"]]),
                    "strong_bp_share": float(row[bins["info_rules"]["rule_A"]["column"]]),
                    "dropped_rule_B": "NA", "asm5_aligned_columns": None,
                    "blank_covered_share_of_bin": "NA", "ribosomal_fold_enrichment": "NA",
                    "ribosomal_fisher_p": "NA"}
        with _open(bins["info_rules"]["rule_B"]["table"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                info[row["bin"]]["dropped_rule_B"] = row[bins["info_rules"]["rule_B"]["column"]]
        m = bins["per_bin_measures"]
        with _open(m["table"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                info[row["bin"]].update({
                    "blank_covered_share_of_bin": row[m["covered_share_column"]],
                    "ribosomal_fold_enrichment": row[m["ribosomal_fold_column"]],
                    "ribosomal_fisher_p": row[m["ribosomal_p_column"]]})
        with _open(rule["asm5_table"]) as handle:
            asm5 = [r for r in csv.DictReader(handle, delimiter="\t")
                    if r["preset"] == rule["asm5_preset"]]
        asm5 += [{k: str(v) for k, v in r.items()} for r in rule["asm5_measured_for_this_rule"]]
        for r in asm5:
            entry = info[r["bin"]]
            entry["asm5_aligned_columns"] = (entry["asm5_aligned_columns"] or 0) + int(r["aligned_columns"])
        self._bin_info = info
        expected = sorted(rule["expected_dropped"])
        got = sorted(b for b in info if self.bin_dropped_by_rule(b))
        if got != expected:
            raise ValueError(f"contig_rules: bin rule drops {got}, config expects {expected}")
        return info

    def bin_info(self, bin_id):
        if self._bin_info is None:
            self._load_bin_info()
        if bin_id not in self._bin_info:
            raise ValueError(f"contig_rules: no blank evidence row for bin {bin_id!r}")
        return self._bin_info[bin_id]

    def bin_dropped_by_rule(self, bin_id):
        """True when the bin has >= 500 blank reads/Mb, an asm5 alignment to a blank contig AND
        >= 10 % of its bases on flagged contigs.

        Raises when a bin clears the reads/Mb and flagged-share floors but was never aligned at asm5:
        that leg is never assumed.
        """
        rule = self.cfg["bins"]["drop_rule"]
        entry = self.bin_info(bin_id)
        if entry["blank_reads_per_mb"] < rule["min_blank_reads_per_mb"]:
            return False
        if self.bin_blank_bp_share(bin_id) < rule["min_flagged_bp_share"]:
            return False
        if entry["asm5_aligned_columns"] is None:
            raise ValueError(f"contig_rules: {bin_id} has >= {rule['min_blank_reads_per_mb']} blank "
                             f"reads/Mb but no asm5 measurement")
        return entry["asm5_aligned_columns"] > 0

    def bin_rule_versions(self):
        """The versions the bin rule applies to: `bins.drop_rule.applies_to_versions`, plus
        B_clean_density when `blank_similar.density_grade.apply_bin_rule` is true (v5)."""
        out = list(self.cfg["bins"]["drop_rule"]["applies_to_versions"])
        if self.cfg["blank_similar"]["density_grade"]["apply_bin_rule"]:
            out.append(VERSION_B_CLEAN_DENSITY)
        return out

    def keep_bin(self, version_id, bin_id):
        """B keeps every bin; each version of `bin_rule_versions()` drops a bin the bin rule drops."""
        self._version(version_id)
        if version_id not in self.bin_rule_versions():
            return True
        return not self.bin_dropped_by_rule(bin_id)

    def keep_contig_in_version(self, version_id, run, contig, domain, contig_bp, bin_id,
                               tier_id=PRIMARY_TIER):
        """Contig filter AND bin rule: the contig is in the version's final contig set.

        `bin_id` is the contig's bin (`""` or `NA` when unbinned; an unbinned contig only meets the
        contig filter).
        """
        if not self.keep_contig(version_id, run, contig, domain, contig_bp, tier_id):
            return False
        if bin_id in (None, "", "NA"):
            return True
        return self.keep_bin(version_id, bin_id)

    def flagged_bp_removed(self, version_id, bin_id):
        """Bases of the bin's flagged contigs that a version's contig filter removes."""
        return sum(f["contig_bp"] for (run, contig), f in self.blank_flags().items()
                   if f["bin"] == bin_id and self._dropped_by_version(version_id, run, contig))

    def bin_rule_row(self, bin_id):
        """The per-bin columns: one keep flag per version, then the information columns."""
        e = self.bin_info(bin_id)
        rules = self.cfg["bins"]["info_rules"]
        row = {f"kept_{v}": "yes" if self.keep_bin(v, bin_id) else "no" for v in self.versions()}
        row.update({
            "blank_reads_per_mb": e["blank_reads_per_mb"],
            "flagged_bp_share": self.bin_blank_bp_share(bin_id),
            "flagged_bp_removed_B_clean_strong": self.flagged_bp_removed(VERSION_B_CLEAN_STRONG, bin_id),
            "flagged_bp_removed_B_clean_all": self.flagged_bp_removed(VERSION_B_CLEAN_ALL, bin_id),
            "flagged_bp_removed_B_clean_density": self.flagged_bp_removed(VERSION_B_CLEAN_DENSITY,
                                                                          bin_id),
            "blank_covered_share_of_bin": e["blank_covered_share_of_bin"],
            "ribosomal_fold_enrichment": e["ribosomal_fold_enrichment"],
            "ribosomal_fisher_p": e["ribosomal_fisher_p"],
            "dropped_earlier_rule": "yes" if self.bin_blank_bp_share(bin_id)
            > rules["earlier_rule"]["bp_share_above"] else "no",
            "dropped_rule_A": "yes" if e["strong_bp_share"] > rules["rule_A"]["bp_share_above"] else "no",
            "dropped_rule_B": e["dropped_rule_B"],
        })
        return row

    def analysis_bin_ids(self):
        """The 509 analysis bins, as a set. Membership is a FLAG column, never a pre-filter."""
        path = self.cfg["bins"]["analysis_bins"]
        with _open(path) as handle:
            ids = {row["bin_id"] for row in csv.DictReader(handle, delimiter="\t")}
        expected = self.cfg["bins"]["expected_analysis_bins"]
        if len(ids) != expected:
            raise ValueError(f"contig_rules: {len(ids)} analysis bins in {path}, expected {expected}")
        return ids

    def all_bin_ids(self):
        """All 538 refined bins, as `<run>__<bin>` ids. Every bin row carries its assignment.

        `results/stage3m_binning/all/bins.tsv` has no `bin_id` column: its key is
        (`run_accession`, `bin`), and `bin` alone repeats across animals (`bin.1` 60 times). The id
        is composed so it matches the `bin` column of the blank table and of bin_function_table.
        """
        path = self.cfg["bins"]["all_bins"]
        with _open(path) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames or []
            if "bin_id" in fields:
                ids = {row["bin_id"] for row in reader}
            else:
                ids = {f"{row['run_accession']}__{row['bin']}" for row in reader}
        expected = self.cfg["bins"]["expected_all_bins"]
        if len(ids) != expected:
            raise ValueError(f"contig_rules: {len(ids)} bins in {path}, expected {expected}")
        return ids

    # --- (6) acquired-resistance review -----------------------------------------------------------
    def acquired_review_contigs(self):
        """Flagged contigs carrying an acquired gene: a REVIEW list, not an exclusion list."""
        with _open(self.cfg["acquired_review"]["table"]) as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def acquired_exclusion_confirmed(self, run, contig):
        if self.cfg["acquired_review"]["exclude_without_confirmation"]:
            raise ValueError("contig_rules: acquired contigs are never excluded without confirmation")
        return f"{run}:{contig}" in set(self.cfg["acquired_review"]["confirmed_exclusions"])

    # --- (7) public bats ---------------------------------------------------------------------------
    def public_bat_policy(self):
        """Set B, unfiltered, read-only. A rule must never write under `results_dir`."""
        p = self.cfg["public_bats"]
        if p["apply_blank_filter"] or p["write_allowed"] or not p["read_only"]:
            raise ValueError("contig_rules: public bats are set B, unfiltered, read-only")
        return dict(p)

    def assert_not_public_write(self, path):
        root = self.cfg["public_bats"]["results_dir"].rstrip("/")
        if str(path).rstrip("/") == root or str(path).startswith(root + "/"):
            raise ValueError(f"contig_rules: refusing to write inside the public bat results: {path}")
        return str(path)

    # --- (8) gene panel tiers ----------------------------------------------------------------------
    def panel_tiers(self):
        return [dict(t) for t in self.cfg["panel_tiers"]]

    def panel_tier_of(self, identity, query_cover, subject_cover):
        """The strictest tier a hit passes, or None. Tiers are applied on one hit file."""
        for t in self.cfg["panel_tiers"]:
            if (identity >= t["min_identity"] and query_cover >= t["min_query_cover"]
                    and subject_cover >= t["min_subject_cover"]):
                return t["tier_id"]
        return None

    # --- (9) genus groups ---------------------------------------------------------------------------
    def genus_group(self, genus):
        """`ceiling` for a plant/insect surface genus, `floor` for every other genus."""
        gg = self.cfg["genus_groups"]
        name = strip_gtdb_suffix(genus) if gg["strip_gtdb_suffix"] else genus
        return "ceiling" if name in set(gg["ceiling"]["genera"]) else "floor"

    def genus_group_table(self):
        """The two groups as rows, for the output table definition (9)."""
        gg = self.cfg["genus_groups"]
        return [
            {"genus_group": "ceiling", "label": gg["ceiling"]["label"],
             "genera": ";".join(gg["ceiling"]["genera"]), "is_complement": "no"},
            {"genus_group": "floor", "label": gg["floor"]["label"],
             "genera": "", "is_complement": "yes"},
        ]

    # --- (10) the comparison -------------------------------------------------------------------------
    def load_subsets(self):
        return [dict(s) for s in self.cfg["comparison"]["load_subsets"]]

    def animals_in_subset(self, animals, subset_id):
        """`animals` is `(animal_id, cell_equivalents)`; returns the ids the subset keeps."""
        sub = next(s for s in self.cfg["comparison"]["load_subsets"] if s["subset_id"] == subset_id)
        floor = sub["min_cell_equivalents"]
        return [a for a, load in animals if floor is None or float(load) >= floor]

    @staticmethod
    def holm(pvalues):
        return holm(pvalues)

    def comparison_spec(self):
        c = self.cfg["comparison"]
        return {"unit": c["unit"], "test": c["test"], "correction": c["correction"],
                "correct_over": c["correct_over"], "effect_size": c["effect_size"]}

    # --- (11) the sample-level blank-like flag -------------------------------------------------------
    def sample_blank_like(self):
        """flagged animal -> (genus-based blank_like flag, sequence-based blank-similar share).

        The blank_audit_part2 table holds ONE ROW PER FLAGGED ANIMAL and has no yes/no column, so
        membership in it is the flag; an animal absent from it is not blank-like.

        The two live side by side: the genus flag is unchanged, and the sequence share is reported
        beside it. Neither is a contig rule.
        """
        s = self.cfg["sample_blank_like"]
        if not s["flag_is_membership"]:
            raise ValueError("contig_rules: the blank-like table is a list of flagged animals")
        out = {}
        with _open(s["table"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                out[row[s["flag_column"]]] = {"blank_like": "yes",
                                              s["sequence_share_column"]: None}
        with _open(s["sequence_share_source"]) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row.get("contig_set", "").startswith("B") and row["run_accession"] in out:
                    pct = row.get("flagged_mb_pct")
                    if pct not in (None, "", "NA"):
                        out[row["run_accession"]][s["sequence_share_column"]] = float(pct) / 100.0
        flagged = sum(1 for v in out.values() if v["blank_like"] == "yes")
        if flagged != s["expected_flagged_animals"]:
            raise ValueError(f"contig_rules: {flagged} blank-like animals, "
                             f"expected {s['expected_flagged_animals']}")
        return out

    # --- output helpers -------------------------------------------------------------------------------
    def version_rows(self, tier_id=PRIMARY_TIER):
        """One description per version column an analysis must write, with the labels it needs."""
        rows = []
        for v in self.cfg["versions"]:
            rows.append({
                "version_id": v["version_id"],
                "label": v["label"],
                "contig_set": self.cfg["contig_set"]["label"],
                "length_tier": tier_id,
                "partial_genes": "yes" if self.is_partial_gene_tier(tier_id) else "no",
                "drops_grades": ";".join(v["drop_grades"] + v.get("drop_density_grades", [])),
                "blank_cleaned": "yes" if ((v["drop_grades"] or v.get("drop_density_grades"))
                                           and self.blank_evidence_available(tier_id)) else "no",
                "note": "" if self.blank_evidence_available(tier_id) else self.short_tier_note(),
            })
        return rows


# --- self-test -----------------------------------------------------------------------------------
_TEST_BLOCK = {
    "contig_set": {"id": "B", "label": "set B", "domains": list(SET_B_DOMAINS),
                   "excluded_domains": list(EXCLUDED_DOMAINS), "labels": "unused",
                   "legacy_column_aliases": ["bacteria_only"], "strict_bacterial_suffix": "_bacteria"},
    "length_tiers": {"primary": {"min_bp": 1500, "max_bp": None, "partial_genes": False,
                                 "label": "primary"},
                     "short": {"min_bp": 500, "max_bp": 1499, "partial_genes": True,
                               "label": "short"}},
    "floor_change_required": ["acquired_genes_v5"],
    "strain_sharing_floor": {"min_bp": 5000, "scope": "strain sharing only"},
    "blank_similar": {"table": "unused", "source_commit": "7b6bcd5",
                      "rules": ["rule_reads", "rule_assembly", "rule_kmers"],
                      "flag_column": "blank_similar", "grade_column": "grade",
                      "grades": ["strong", "weak", "none"], "strong_min_rules": 2,
                      "strong_min_blank_reads": 6, "covers_length_tier": "primary",
                      "short_tier_blank_cleaned": False, "short_tier_label": "not blank-cleaned",
                      "density_grade": {"reads_per_kb_column": "blank_reads_per_kb",
                                        "grade_column": "density_grade",
                                        "grades": ["strong_by_density", "flagged_below_density", "none"],
                                        "strong_grade": "strong_by_density",
                                        "min_blank_reads_per_kb": 1.0, "min_rules": 2,
                                        "report_thresholds_per_kb": [0.5, 1.0, 2.0], "table": "unused",
                                        "apply_bin_rule": True}},
    "versions": [{"version_id": "B", "label": "B", "drop_grades": [], "description": "all"},
                 {"version_id": "B_clean_strong", "label": "B-clean-strong",
                  "drop_grades": ["strong"], "description": "no strong flags"},
                 {"version_id": "B_clean_all", "label": "B-clean-all",
                  "drop_grades": ["strong", "weak"], "description": "no flags"},
                 {"version_id": "B_clean_density", "label": "B-clean-density", "drop_grades": [],
                  "drop_density_grades": ["strong_by_density"], "description": "no dense flags"}],
    "version_layout": "columns", "version_column_pattern": "{quantity}_{version_id}",
    "first_clean_version": "B_clean_strong",
    "weak_flag_info": {"contig_column": "blank_grade",
                       "summary_column_pattern": "{quantity}_on_weak_flagged"},
    "recompute_denominators": True, "main_version": None,
    "bins": {"all_bins": "unused", "analysis_bins": "unused", "expected_all_bins": 538,
             "expected_analysis_bins": 509, "analysis_set_column": "in_analysis_bin",
             "drop_rule": {"min_blank_reads_per_mb": 500, "requires_asm5_alignment": True,
                           "min_flagged_bp_share": 0.10, "flagged_bp_share_column": "share_b",
                           "applies_to_versions": ["B_clean_strong", "B_clean_all"],
                           "reads_per_mb_table": "unused", "reads_per_mb_column": "blank_reads_per_Mb",
                           "asm5_table": "unused", "asm5_preset": "asm5",
                           "asm5_measured_for_this_rule": [], "expected_dropped": []},
             "info_rules": {"earlier_rule": {"description": "x", "bp_share_column": "share_b",
                                             "bp_share_above": 0.50},
                            "rule_A": {"description": "x", "table": "unused",
                                       "column": "strong_bp_share_B", "bp_share_above": 0.50},
                            "rule_B": {"description": "x", "table": "unused",
                                       "column": "dropped_rule_B"}},
             "per_bin_measures": {"table": "unused", "covered_share_column": "c",
                                  "ribosomal_fold_column": "f", "ribosomal_p_column": "p"},
             "info_columns": ["blank_reads_per_mb"]},
    "acquired_review": {"table": "unused", "exclude_without_confirmation": False,
                        "confirmed_exclusions": []},
    "public_bats": {"contig_set": "B", "apply_blank_filter": False, "read_only": True,
                    "results_dir": "results/public_bats", "write_allowed": False},
    "panel_tiers": [{"tier_id": "primary", "min_identity": 80.0, "min_query_cover": 80.0,
                     "min_subject_cover": 80.0, "sensitivity_tier": False},
                    {"tier_id": "sens60", "min_identity": 60.0, "min_query_cover": 80.0,
                     "min_subject_cover": 80.0, "sensitivity_tier": True},
                    {"tier_id": "sens40", "min_identity": 40.0, "min_query_cover": 80.0,
                     "min_subject_cover": 80.0, "sensitivity_tier": True}],
    "genus_groups": {"ceiling": {"label": "plant and insect surface genera",
                                 "genera": ["Erwinia", "Pantoea", "Serratia", "Pseudomonas"]},
                     "floor": {"label": "all other genera", "genera": [], "is_complement": True},
                     "strip_gtdb_suffix": True},
    "comparison": {"unit": "animal", "test": "mann_whitney_u", "correction": "holm",
                   "correct_over": "all_rows_of_the_table", "effect_size": "cliffs_delta",
                   "samples": "unused", "load_column": "cell_equivalents",
                   "load_subsets": [{"subset_id": "all", "min_cell_equivalents": None,
                                     "label": "all animals"},
                                    {"subset_id": "load80", "min_cell_equivalents": 80,
                                     "label": ">= 80"},
                                    {"subset_id": "load350", "min_cell_equivalents": 350,
                                     "label": ">= 350"}]},
    "sample_blank_like": {"table": "unused", "flag_column": "blank_like",
                          "flag_is_membership": True, "expected_flagged_animals": 10,
                          "sequence_share_column": "blank_similar_bp_share",
                          "sequence_share_source": "unused"},
}


def _self_test():
    cr = ContigRules.from_block(_TEST_BLOCK)
    cr._blank = {("R1", "c_flagged"): {"flagged": True, "grade": "weak", "rules": ["rule_reads"],
                                       "blank_read_total": 3, "contig_bp": 2000, "bin": "R1__bin.1",
                                       "n_rules": 1},
                 ("R1", "c_strong"): {"flagged": True, "grade": "strong", "rules": ["rule_reads"],
                                      "blank_read_total": 6, "contig_bp": 1000, "bin": "R1__bin.1",
                                      "n_rules": 1},
                 # v4 density fixtures: strong by read count on a long contig (0.3 per kb), weak at
                 # exactly 0.5 per kb, and strong by two rules at 0.02 per kb.
                 ("R1", "c_long"): {"flagged": True, "grade": "strong", "rules": ["rule_reads"],
                                    "blank_read_total": 6, "contig_bp": 20000, "bin": "R1__bin.9",
                                    "n_rules": 1},
                 ("R1", "c_half"): {"flagged": True, "grade": "weak", "rules": ["rule_reads"],
                                    "blank_read_total": 1, "contig_bp": 2000, "bin": "R1__bin.9",
                                    "n_rules": 1},
                 ("R1", "c_two"): {"flagged": True, "grade": "strong",
                                   "rules": ["rule_reads", "rule_kmers"], "blank_read_total": 1,
                                   "contig_bp": 50000, "bin": "R1__bin.9", "n_rules": 2}}
    checks = []

    # (1) set B keeps bacterial and unclassified, drops the other three.
    checks.append((all(cr.in_set_b(d) for d in SET_B_DOMAINS)
                   and not any(cr.in_set_b(d) for d in EXCLUDED_DOMAINS), "set B membership"))
    # (2) tiers, including the boundaries.
    tiers = [cr.length_tier(bp) for bp in (499, 500, 1499, 1500, 10_000)]
    checks.append((tiers == [None, "short", "short", "primary", "primary"], "length tiers"))
    checks.append((cr.is_partial_gene_tier("short") and not cr.is_partial_gene_tier("primary"),
                   "short tier is partial genes"))
    checks.append((cr.strain_sharing_min_bp() == 5000, "strain sharing floor"))
    # (3)+(4) the three versions: B keeps every flag, B_clean_strong drops strong flags only,
    # B_clean_all drops weak and strong alike.
    keep = {v: (cr.keep_contig(v, "R1", "c_strong", "bacteria", 2000),
                cr.keep_contig(v, "R1", "c_flagged", "bacteria", 2000)) for v in cr.versions()}
    checks.append((cr.versions() == ["B", "B_clean_strong", "B_clean_all", "B_clean_density"],
                   "four versions, in order"))
    checks.append((keep["B"] == (True, True), "B keeps strong and weak flags"))
    checks.append((keep["B_clean_strong"] == (False, True), "B-clean-strong drops strong, keeps weak"))
    checks.append((keep["B_clean_all"] == (False, False), "B-clean-all drops strong and weak"))
    checks.append((cr.blank_grade("R1", "c_flagged") == "weak"
                   and cr.blank_grade("R1", "c_plain") == "none", "weak grade stays visible"))
    checks.append((all(cr.keep_contig(v, "R1", "c_plain", "unclassified", 2000) for v in cr.versions()),
                   "clean versions keep an unflagged unclassified contig"))
    checks.append((not cr.keep_contig("B", "R1", "c_euk", "eukaryota", 2000), "euk never kept"))
    # the short tier is not blank-cleaned: all versions keep the same contigs there.
    checks.append((all(cr.keep_contig(v, "R1", "c_strong", "bacteria", 800, "short")
                       for v in cr.versions())
                   and not cr.blank_evidence_available("short"), "short tier not blank-cleaned"))
    # a primary-tier call must not pick up a short contig.
    checks.append((not cr.keep_contig("B", "R1", "c_short", "bacteria", 800), "tier is exclusive"))
    # denominators are recomputed per version.
    contigs = [("R1", "c_flagged", "bacteria", 2_000_000), ("R1", "c_strong", "bacteria", 1_500_000),
               ("R1", "c_plain", "unclassified", 3_000_000)]
    checks.append(([round(cr.denominator_mb(v, contigs), 9) for v in cr.versions()]
                   == [6.5, 5.0, 3.0, 3.0], "per-version denominators"))
    checks.append((cr.main_version() is None and cr.first_clean_version() == "B_clean_strong",
                   "no main version yet; B-clean-strong is the first B-clean"))
    checks.append((cr.version_columns("n_genes")
                   == ["n_genes_B", "n_genes_B_clean_strong", "n_genes_B_clean_all",
                       "n_genes_B_clean_density"]
                   and cr.weak_info_column("n_genes") == "n_genes_on_weak_flagged"
                   and cr.weak_info_column() == "blank_grade", "four columns + weak information"))
    # (3b) the density grade: reads per kb, the threshold, the two-rule leg, the report thresholds.
    checks.append((abs(cr.blank_reads_per_kb("R1", "c_long") - 0.3) < 1e-12
                   and cr.blank_reads_per_kb("R1", "c_plain") == 0.0, "blank reads per kb"))
    checks.append(([cr.density_grade("R1", c) for c in ("c_flagged", "c_strong", "c_long", "c_half",
                                                         "c_two", "c_plain")]
                   == ["strong_by_density", "strong_by_density", "flagged_below_density",
                       "flagged_below_density", "strong_by_density", "none"],
                   "density grade at 1.0 per kb, or two rules"))
    checks.append(([cr.density_grade("R1", "c_half", t) for t in cr.density_report_thresholds()]
                   == ["strong_by_density", "flagged_below_density", "flagged_below_density"]
                   and [cr.density_grade("R1", "c_flagged", t) for t in (0.5, 1.0, 2.0)]
                   == ["strong_by_density", "strong_by_density", "flagged_below_density"]
                   and [cr.density_grade("R1", "c_two", t) for t in (0.5, 1.0, 2.0)]
                   == ["strong_by_density"] * 3, "report thresholds; the two-rule leg holds at all"))
    checks.append((cr.density_threshold_column(1) == "strong_by_density_1.0_per_kb",
                   "threshold column name"))
    dens = [cr.keep_contig("B_clean_density", "R1", c, "bacteria", 2000)
            for c in ("c_long", "c_half", "c_two", "c_flagged")]
    checks.append((dens == [True, True, False, False]
                   and cr.blank_grade("R1", "c_long") == "strong", "B-clean-density keeps a long "
                   "read-count-strong contig, drops a two-rule one; strong/weak stays as information"))
    try:
        cr.keep_contig("B_clean", "R1", "c_plain", "bacteria", 2000)
        checks.append((False, "unknown version refused"))
    except ValueError:
        checks.append((True, "unknown version refused"))
    # (5) bins: dropped from both clean versions only at >= 500 reads/Mb AND an asm5 alignment AND
    # >= 10 % of the bases on flagged contigs.
    def bin_entry(per_mb, asm5, strong=0.0):
        return {"blank_reads_per_mb": per_mb, "asm5_aligned_columns": asm5, "strong_bp_share": strong,
                "dropped_rule_B": "no", "blank_covered_share_of_bin": "NA",
                "ribosomal_fold_enrichment": "NA", "ribosomal_fisher_p": "NA"}
    cr._bin_info = {"R1__bin.1": bin_entry(1900.0, 8516),   # dense and aligned: dropped
                    "R1__bin.2": bin_entry(500.0, 1),       # at the floor and aligned: dropped
                    "R1__bin.3": bin_entry(499.9, 8516),    # aligned but below the floor: kept
                    "R1__bin.4": bin_entry(9.4, None, 0.13),  # earlier rule only: kept
                    "R1__bin.5": bin_entry(800.0, 0),       # dense, no asm5 alignment: kept
                    "R1__bin.6": bin_entry(600.0, None),    # dense, never aligned: refused
                    "R1__bin.7": bin_entry(581.0, 2159),    # dense, aligned, 0.1 % flagged: kept
                    "R1__bin.8": bin_entry(600.0, None)}    # dense, never aligned, 2 % flagged: kept
    cr._bin_share = {"R1__bin.1": 0.87, "R1__bin.2": 0.10, "R1__bin.3": 0.90, "R1__bin.4": 0.81,
                     "R1__bin.5": 0.50, "R1__bin.6": 0.50, "R1__bin.7": 0.001, "R1__bin.8": 0.02}
    cr._blank[("R1", "c_lone")] = {"flagged": True, "grade": "strong", "rules": ["rule_reads"],
                                   "blank_read_total": 1139, "contig_bp": 1896, "bin": "R1__bin.7",
                                   "n_rules": 1}
    kept = {b: [cr.keep_bin(v, b) for v in cr.versions()] for b in
            ("R1__bin.1", "R1__bin.2", "R1__bin.3", "R1__bin.4", "R1__bin.5", "R1__bin.7",
             "R1__bin.8")}
    checks.append((kept["R1__bin.1"] == [True, False, False, False]
                   and kept["R1__bin.2"] == [True, False, False, False],
                   "bin rule drops from every clean version, B-clean-density included"))
    # the switch: apply_bin_rule false gives back the v4 contig-filter-only B-clean-density.
    cr.cfg["blank_similar"]["density_grade"]["apply_bin_rule"] = False
    checks.append(([cr.keep_bin(v, "R1__bin.1") for v in cr.versions()] == [True, False, False, True]
                   and cr.bin_rule_versions() == ["B_clean_strong", "B_clean_all"],
                   "apply_bin_rule false: B-clean-density keeps every bin"))
    cr.cfg["blank_similar"]["density_grade"]["apply_bin_rule"] = True
    # final contig set = contig filter AND bin rule; an unflagged contig of a dropped bin goes too.
    checks.append(([cr.keep_contig_in_version(v, "R1", "c_plain", "bacteria", 2000, "R1__bin.1")
                    for v in cr.versions()] == [True, False, False, False]
                   and cr.keep_contig_in_version("B_clean_density", "R1", "c_plain", "bacteria", 2000, "NA")
                   and not cr.keep_contig_in_version("B_clean_density", "R1", "c_two", "bacteria", 2000,
                                                     "R1__bin.3"),
                   "contig filter and bin rule combined"))
    checks.append((kept["R1__bin.3"] == [True] * 4 and kept["R1__bin.5"] == [True] * 4,
                   "bin rule needs both reads/Mb and asm5"))
    checks.append((kept["R1__bin.7"] == [True] * 4 and kept["R1__bin.8"] == [True] * 4,
                   "bin rule needs >= 10 % flagged bases"))
    row7 = cr.bin_rule_row("R1__bin.7")
    checks.append((row7["flagged_bp_share"] == 0.001
                   and row7["flagged_bp_removed_B_clean_strong"] == 1896
                   and row7["flagged_bp_removed_B_clean_all"] == 1896
                   and row7["flagged_bp_removed_B_clean_density"] == 1896
                   and not cr.keep_contig("B_clean_strong", "R1", "c_lone", "bacteria", 1896),
                   "kept bin loses its flagged contig"))
    row1 = cr.bin_rule_row("R1__bin.1")
    checks.append((row1["flagged_bp_removed_B_clean_strong"] == 1000
                   and row1["flagged_bp_removed_B_clean_all"] == 3000
                   and row1["flagged_bp_removed_B_clean_density"] == 3000,
                   "flagged bases removed per version"))
    cr._bin_info["R1__bin.9"] = bin_entry(10.0, None)
    cr._bin_share["R1__bin.9"] = 1.0
    row9 = cr.bin_rule_row("R1__bin.9")
    checks.append((row9["flagged_bp_removed_B_clean_strong"] == 70000
                   and row9["flagged_bp_removed_B_clean_all"] == 72000
                   and row9["flagged_bp_removed_B_clean_density"] == 50000,
                   "density version removes by density, not by read count"))
    row = cr.bin_rule_row("R1__bin.4")
    checks.append((kept["R1__bin.4"] == [True] * 4 and row["dropped_earlier_rule"] == "yes"
                   and row["dropped_rule_A"] == "no", "earlier rule is information only"))
    try:
        cr.keep_bin("B_clean_all", "R1__bin.6")
        checks.append((False, "missing asm5 refused"))
    except ValueError:
        checks.append((True, "missing asm5 refused"))
    # (6) nothing is excluded without confirmation.
    checks.append((not cr.acquired_exclusion_confirmed("R1", "c_flagged"), "acquired review only"))
    # (7) public bats are read-only.
    try:
        cr.assert_not_public_write("results/public_bats/x.tsv")
        checks.append((False, "public bat write refused"))
    except ValueError:
        checks.append((True, "public bat write refused"))
    checks.append((cr.public_bat_policy()["apply_blank_filter"] is False, "public bats unfiltered"))
    # (8) panel tiers.
    checks.append(([cr.panel_tier_of(*h) for h in ((85, 85, 85), (70, 85, 85), (50, 85, 85),
                                                   (50, 50, 50))]
                   == ["primary", "sens60", "sens40", None], "panel tiers"))
    # (9) genus groups, including the GTDB suffix.
    checks.append(([cr.genus_group(g) for g in ("Erwinia", "Serratia_A", "Escherichia", "")]
                   == ["ceiling", "ceiling", "floor", "floor"], "genus groups"))
    checks.append((len(cr.genus_group_table()) == 2, "genus group table"))
    # (10) load subsets and Holm.
    animals = [("a", 10), ("b", 100), ("c", 400)]
    checks.append(([len(cr.animals_in_subset(animals, s)) for s in ("all", "load80", "load350")]
                   == [3, 2, 1], "load subsets"))
    adj = holm([0.01, 0.04, 0.03])
    checks.append((abs(adj[0] - 0.03) < 1e-12 and abs(adj[1] - 0.06) < 1e-12
                   and abs(adj[2] - 0.06) < 1e-12 and adj[1] >= adj[2], "Holm, monotone"))
    checks.append((holm([0.9, 0.9]) == [1.0, 1.0], "Holm caps at 1"))
    # version rows carry the short-tier warning and nothing else does.
    rows = cr.version_rows("short")
    checks.append((len(rows) == 4 and all(r["note"] for r in rows)
                   and all(r["blank_cleaned"] == "no" for r in rows), "short tier rows are labelled"))
    checks.append(([r["blank_cleaned"] for r in cr.version_rows("primary")] == ["no", "yes", "yes", "yes"]
                   and all(r["note"] == "" for r in cr.version_rows("primary")), "primary rows are clean"))

    bad = [name for ok, name in checks if not ok]
    for ok, name in checks:
        print(f"{'ok  ' if ok else 'FAIL'} {name}")
    print(f"{len(checks) - len(bad)}/{len(checks)} passed")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--self-test", action="store_true", help="check the pure logic, read no results")
    ap.add_argument("--print-genus-groups", action="store_true",
                    help="print the floor/ceiling genus group table from a config block")
    ap.add_argument("--settings", help="JSON of the contig_rules block (for --print-genus-groups)")
    args = ap.parse_args()
    if args.self_test:
        return _self_test()
    if args.print_genus_groups:
        cr = ContigRules.from_block(json.loads(open(args.settings).read()))
        w = csv.DictWriter(sys.stdout, delimiter="\t",
                           fieldnames=["genus_group", "label", "genera", "is_complement"])
        w.writeheader()
        w.writerows(cr.genus_group_table())
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    sys.exit(main())
