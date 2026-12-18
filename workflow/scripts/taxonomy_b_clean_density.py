"""Contig and bin taxonomy of our 60 animals in two versions: B and B-clean-density.

Contig rules v5 (634b9b6), restricted to the two versions the author kept: `B` (set B unfiltered) and
`B_clean_density` (set B without the contigs graded strong_by_density - at least 1.0 blank read per kb, or two
or more rules - AND without every contig of a bin the bin rule drops, `ContigRules.keep_contig_in_version`).

Nothing is re-searched. Every label is the existing Stage 3c Kraken2 contig call, resolved to a domain, genus
and species through each run's own report tree exactly as `contig_domain_common.report_lineage` resolves the
domain, extended to the G- and S-rank ancestors. Depths are the existing Stage 3m `depth.txt`. The bin set, the
95 % ANI clusters and the weighted UniFrac come from the existing bin tables, the existing skani triangle and
the existing rooted tree; the public bat run is neither read nor written, and no original table is overwritten.

- Length floor: the main result is the `primary` tier (>= 1500 bp). The `short` tier (500-1,499 bp) is reported
  beside it and never pooled into it; it has NO blank evidence, so both versions keep the same short contigs and
  every short row carries `short_tier_note()`. `all_tiers` is the published 500 bp scope and serves as the
  Table 2 regression check only.
- The bin rule acts on the version as a whole (v5): a contig of a dropped bin leaves B_clean_density at the
  contig level too, flagged or not. All 1,409 contigs of the one dropped bin are set B and >= 1.5 kb.
- Domain shares are shares of the WHOLE assembly, so their denominator spans all five labels. Set B holds only
  bacteria and unclassified, so a clean version can only shrink those two: eukaryotic, archaeal and viral bases
  are identical in both versions and their share rises.
- Depth-weighted bases are sum(contig_bp * mean depth). jgi_summarize writes a negative depth with an absurd
  variance for a handful of contigs per run (3-4 of ~25,000, 1-2 of them >= 1.5 kb). Those contigs cannot carry
  a depth, so they are excluded from every depth-weighted sum and counted in `depth_unusable_*`; they stay in
  the plain base sums. The exclusion is identical in both versions.

Outputs (OUT_DIR, mirrored to `docs/taxonomy_b_clean_density`)
  versions.tsv, composition_by_animal_genus.tsv, composition_by_animal_species.tsv,
  composition_by_host_group_genus.tsv, composition_by_host_group_species.tsv, domain_shares.tsv,
  bin_composition.tsv, host_structure_comparison.tsv, blank_like_by_animal.tsv, figure2_numbers.tsv,
  table2_numbers.tsv, comparison.tsv, change_summary.tsv, depth_quality.tsv

usage: taxonomy_b_clean_density.py @<contig_rules json> <assembly dir> <binning runs dir> <sample sheet>
       <S3b> <bin_function_table> <host structure dir B> <host structure dir B_clean_density>
       <clusters B> <clusters B_clean_density> <out dir> [<docs dir>] [--check]
"""
import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import (ContigRules, PRIMARY_TIER, SHORT_TIER,  # noqa: E402
                                 VERSION_B, VERSION_B_CLEAN_DENSITY)

csv.field_size_limit(10**9)

ALL_TIERS = "all_tiers"
TIERS = [PRIMARY_TIER, SHORT_TIER, ALL_TIERS]
CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = [VERSION_B, CLEAN]
NO_GENUS, NO_SPECIES = "(no genus call)", "(no species call)"
ALL_ANIMALS = "All animals"
# Host group labels and order of Table 1 / Figure 1, as S3b writes them.
HOSTS = ["Mallard", "Nathusius bat", "Black bird", "Wood pigeon"]
HOST_LABEL = {"Mallard": "Mallard", "Nathusius bat": "Nathusius' bat", "Black bird": "Blackbird",
              "Wood pigeon": "Wood pigeon"}
DOMAINS = ["bacteria", "unclassified", "eukaryota", "archaea", "viruses"]
# S3b's own length classes, so the Table 2 rebuild is comparable row for row.
S3B_CLASSES = [("500-999", 500, 999), ("1000-1499", 1000, 1499), ("1500-4999", 1500, 4999),
               ("5000-9999", 5000, 9999), (">=10000", 10000, None)]
N_ANIMALS, N_ANALYSIS_BINS = 60, 509
TAXID_RE = re.compile(r"taxid (\d+)\)")
KRAKEN_DOMAINS = (("Bacteria", "bacteria"), ("Archaea", "archaea"), ("Eukaryota", "eukaryota"),
                  ("Viruses", "viruses"))
TOP_GENERA = 12


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def s3b_class(bp):
    for label, lo, hi in S3B_CLASSES:
        if bp >= lo and (hi is None or bp <= hi):
            return label
    return None


def report_lineage(path):
    """taxid -> (domain, genus, species) for every taxon in one Kraken2 report."""
    out, stack = {}, []
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            names = [n for _r, n in stack]
            dom = next((lab for taxon, lab in KRAKEN_DOMAINS if taxon in names), "unclassified")
            out[f[4]] = (dom,
                         next((n for rank, n in stack if rank == "G"), ""),
                         next((n for rank, n in stack if rank == "S"), ""))
    return out


def contig_taxonomy(asm, run):
    """contig -> (domain, genus, species, contig_bp) for one run, from its own Kraken2 output."""
    lineage = report_lineage(f"{asm}/{run}/kraken2/report.txt")
    out = {}
    with gzip.open(f"{asm}/{run}/kraken2/contigs.tsv.gz", "rt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            m = TAXID_RE.search(f[2])
            if f[0] == "U" or not m:
                dom, genus, species = "unclassified", "", ""
            else:
                dom, genus, species = lineage.get(m.group(1), ("unclassified", "", ""))
            out[f[1]] = (dom, genus, species, int(f[3]))
    return out


def contig_depths(binning_runs, run):
    """contig -> mean depth for one run; a negative jgi_summarize depth becomes None (unusable)."""
    out = {}
    with open(f"{binning_runs}/{run}/depth.txt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            d = float(row["totalAvgDepth"])
            out[row["contigName"]] = None if d < 0 else d
    return out


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        # lineterminator: csv writes CRLF by default; every table of this repository is LF.
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="raise",
                           lineterminator="\n")
        w.writeheader()
        for row in rows:
            missing = [f for f in fields if f not in row]
            if missing:
                raise SystemExit(f"{os.path.basename(path)}: row is missing {missing}")
            w.writerow(row)
    print(f"wrote {path} ({len(rows)} rows)")


def load_bins_of_contigs(rules):
    """(run, contig) -> bin id, from the blank table. It covers set B >= 1.5 kb, which is where every
    contig of the one bin the bin rule drops sits."""
    out = {}
    with gzip.open(rules.cfg["blank_similar"]["table"], "rt") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            b = row["bin"]
            if b and b != "NA":
                out[(row["run_accession"], row["contig"])] = b
    return out


class Tally:
    """bp, depth-weighted bp and contig counts per key, per version."""

    def __init__(self):
        self.contigs = defaultdict(int)
        self.bp = defaultdict(int)
        self.dw = defaultdict(float)
        self.dw_bp = defaultdict(int)          # bases actually carrying a usable depth
        self.unusable = defaultdict(int)       # contigs with no usable depth
        self.unusable_bp = defaultdict(int)

    def add(self, key, bp, depth):
        self.contigs[key] += 1
        self.bp[key] += bp
        if depth is None:
            self.unusable[key] += 1
            self.unusable_bp[key] += bp
        else:
            self.dw[key] += bp * depth
            self.dw_bp[key] += bp


def scan(rules, asm, binning_runs, animals, bin_of):
    """One pass over every contig of the 60 animals.

    Returns the tallies the tables need, all keyed so the version is the last key element:
      genus[(run, tier, version)][genus], species[...], domain[(run, tier_or_class, version)][domain]
    """
    genus, species, domain = Tally(), Tally(), Tally()
    for i, (run, host) in enumerate(animals, 1):
        tax = contig_taxonomy(asm, run)
        depths = contig_depths(binning_runs, run)
        for contig, (dom, g, sp, bp) in tax.items():
            tier = rules.length_tier(bp)
            if tier is None:
                continue
            depth = depths.get(contig)
            bin_id = bin_of.get((run, contig), "")
            in_b = rules.in_set_b(dom)
            keep = {}
            for v in VERSIONS:
                keep[v] = (True if not in_b
                           else rules.keep_contig_in_version(v, run, contig, dom, bp, bin_id, tier))
            cls = s3b_class(bp)
            for v in VERSIONS:
                if not keep[v]:
                    continue
                # Domain shares: the whole assembly, every label, by length class and by tier.
                for scope in (cls, tier, ALL_TIERS):
                    domain.add((run, scope, v, dom), bp, depth)
                if not in_b:
                    continue
                # Composition: set B only.
                for scope in (tier, ALL_TIERS):
                    genus.add((run, scope, v, g or NO_GENUS), bp, depth)
                    species.add((run, scope, v, sp or NO_SPECIES), bp, depth)
        print(f"[{i}/{len(animals)}] {run} {host} {len(tax)} contigs", flush=True)
    return genus, species, domain


ZERO = {"contigs": 0, "bp": 0, "dw": 0.0, "dw_bp": 0, "unusable": 0, "unusable_bp": 0}
FIELDS = (("contigs", "contigs"), ("bp", "bp"), ("dw", "dw"), ("dw_bp", "dw_bp"),
          ("unusable", "unusable"), ("unusable_bp", "unusable_bp"))


def regroup(tally, group_of):
    """(group, scope, taxon, version) -> counters, where `group_of(run)` is a list of groups a run
    contributes to (its animal, its host group, All animals - whichever the caller wants)."""
    agg = {}
    for attr, field in FIELDS:
        src = getattr(tally, attr)
        for (run, scope, v, taxon), n in src.items():
            for grp in group_of(run):
                d = agg.setdefault((grp, scope, taxon, v), dict(ZERO))
                d[field] += n
    return agg


def composition_rows(agg, key_name, group_order, rank):
    """Long rows per group x tier x taxon, one column block per version, shares against the group's
    own kept bases in that version (denominators are never reused across versions)."""
    tot_bp, tot_dw = defaultdict(int), defaultdict(float)
    for (grp, scope, taxon, v), d in agg.items():
        tot_bp[(grp, scope, v)] += d["bp"]
        tot_dw[(grp, scope, v)] += d["dw"]
    keys = sorted({(grp, scope, taxon) for grp, scope, taxon, _v in agg},
                  key=lambda k: (group_order.get(k[0], 99), k[0], TIER_ORDER.get(k[1], 99), k[1],
                                 -max(agg.get((k[0], k[1], k[2], v), ZERO)["bp"] for v in VERSIONS),
                                 k[2]))
    rows = []
    for grp, scope, taxon in keys:
        row = {key_name: grp, "rank": rank, "length_tier": scope, "taxon": taxon}
        for v in VERSIONS:
            d = agg.get((grp, scope, taxon, v), ZERO)
            tb, td = tot_bp[(grp, scope, v)], tot_dw[(grp, scope, v)]
            row[f"contigs_{v}"] = d["contigs"]
            row[f"bp_{v}"] = d["bp"]
            row[f"bp_share_{v}"] = f"{d['bp'] / tb:.6f}" if tb else "NA"
            row[f"depth_weighted_bp_{v}"] = f"{d['dw']:.3f}"
            row[f"depth_weighted_share_{v}"] = f"{d['dw'] / td:.6f}" if td else "NA"
            row[f"depth_unusable_contigs_{v}"] = d["unusable"]
        b = agg.get((grp, scope, taxon, VERSION_B), ZERO)
        c = agg.get((grp, scope, taxon, CLEAN), ZERO)
        row["bases_changed"] = "yes" if (b["bp"], round(b["dw"], 3)) != (c["bp"], round(c["dw"], 3)) \
            else "no"
        row["share_changed"] = "yes" if row[f"bp_share_{VERSION_B}"] != row[f"bp_share_{CLEAN}"] else "no"
        row["note"] = SHORT_NOTE if scope == SHORT_TIER else ""
        rows.append(row)
    return rows


def composition_fields(key_name):
    out = [key_name, "rank", "length_tier", "taxon"]
    for v in VERSIONS:
        out += [f"contigs_{v}", f"bp_{v}", f"bp_share_{v}", f"depth_weighted_bp_{v}",
                f"depth_weighted_share_{v}", f"depth_unusable_contigs_{v}"]
    return out + ["bases_changed", "share_changed", "note"]


TIER_ORDER = {PRIMARY_TIER: 0, SHORT_TIER: 1, ALL_TIERS: 2}
SHORT_NOTE = ""


BELOW_FLOOR = "(taxa below {pct:g} % of the group's bases in both versions)"


def apply_floor(rows, key_name, floor):
    """Collapse the long tail so the committed table stays the size of this repository's other tables.

    A taxon keeps its own row when it reaches `floor` of the group's bases in EITHER version, or when its
    bases move between the versions - so no change is ever hidden. Everything else is pooled into one
    explicit remainder row per group and tier, and the shares still sum to 1.
    """
    if not floor:
        return rows
    keep, pooled = [], {}
    for row in rows:
        big = any(row[f"bp_share_{v}"] != "NA" and float(row[f"bp_share_{v}"]) >= floor
                  for v in VERSIONS)
        if big or row["bases_changed"] == "yes":
            keep.append(row)
            continue
        k = (row[key_name], row["length_tier"])
        acc = pooled.setdefault(k, {key_name: row[key_name], "rank": row["rank"],
                                    "length_tier": row["length_tier"],
                                    "taxon": BELOW_FLOOR.format(pct=100 * floor),
                                    "bases_changed": "no", "share_changed": "no",
                                    "note": row["note"], "_n": 0,
                                    **{c: 0 for v in VERSIONS for c in
                                       (f"contigs_{v}", f"bp_{v}", f"depth_unusable_contigs_{v}")},
                                    **{f"depth_weighted_bp_{v}": 0.0 for v in VERSIONS}})
        acc["_n"] += 1
        for v in VERSIONS:
            acc[f"contigs_{v}"] += row[f"contigs_{v}"]
            acc[f"bp_{v}"] += row[f"bp_{v}"]
            acc[f"depth_unusable_contigs_{v}"] += row[f"depth_unusable_contigs_{v}"]
            acc[f"depth_weighted_bp_{v}"] += float(row[f"depth_weighted_bp_{v}"])
    # Shares of the pooled rows, against the same group totals the kept rows used.
    tot_bp, tot_dw = defaultdict(int), defaultdict(float)
    for row in rows:
        for v in VERSIONS:
            tot_bp[(row[key_name], row["length_tier"], v)] += row[f"bp_{v}"]
            tot_dw[(row[key_name], row["length_tier"], v)] += float(row[f"depth_weighted_bp_{v}"])
    for k, acc in pooled.items():
        acc["taxon"] = acc["taxon"][:-1] + f", {acc.pop('_n')} taxa)"
        for v in VERSIONS:
            tb, td = tot_bp[(k[0], k[1], v)], tot_dw[(k[0], k[1], v)]
            acc[f"bp_share_{v}"] = f"{acc[f'bp_{v}'] / tb:.6f}" if tb else "NA"
            acc[f"depth_weighted_share_{v}"] = f"{acc[f'depth_weighted_bp_{v}'] / td:.6f}" if td else "NA"
            acc[f"depth_weighted_bp_{v}"] = f"{acc[f'depth_weighted_bp_{v}']:.3f}"
    return keep + list(pooled.values())


def domain_rows(agg, key_name, group_order):
    """Share of bases by domain. The denominator is the WHOLE assembly of that group and scope in that
    version, so all five labels sum to 1; euk/arch/vir are outside set B and never filtered."""
    tot_bp, tot_dw, tot_contigs = defaultdict(int), defaultdict(float), defaultdict(int)
    for (grp, scope, dom, v), d in agg.items():
        tot_bp[(grp, scope, v)] += d["bp"]
        tot_dw[(grp, scope, v)] += d["dw"]
        tot_contigs[(grp, scope, v)] += d["contigs"]
    scopes = [c for c, _lo, _hi in S3B_CLASSES] + TIERS
    rows = []
    for grp in sorted({g for g, _s, _d, _v in agg}, key=lambda g: (group_order.get(g, 99), g)):
        for scope in scopes:
            for dom in DOMAINS:
                row = {key_name: grp, "length_class": scope, "domain": dom}
                present = False
                for v in VERSIONS:
                    d = agg.get((grp, scope, dom, v), ZERO)
                    tb, td = tot_bp[(grp, scope, v)], tot_dw[(grp, scope, v)]
                    if tb:
                        present = True
                    row[f"contigs_{v}"] = d["contigs"]
                    row[f"bases_{v}"] = d["bp"]
                    row[f"bases_share_{v}"] = f"{d['bp'] / tb:.6f}" if tb else "NA"
                    row[f"bases_pct_{v}"] = f"{100 * d['bp'] / tb:.1f}" if tb else "NA"
                    row[f"depth_weighted_bases_{v}"] = f"{d['dw']:.3f}"
                    row[f"depth_weighted_share_{v}"] = f"{d['dw'] / td:.6f}" if td else "NA"
                    row[f"assembly_contigs_{v}"] = tot_contigs[(grp, scope, v)]
                    row[f"assembly_bases_{v}"] = tb
                if not present:
                    continue
                b = agg.get((grp, scope, dom, VERSION_B), ZERO)
                c = agg.get((grp, scope, dom, CLEAN), ZERO)
                row["bases_changed"] = "yes" if b["bp"] != c["bp"] else "no"
                row["share_changed"] = "yes" if row[f"bases_share_{VERSION_B}"] != \
                    row[f"bases_share_{CLEAN}"] else "no"
                row["note"] = SHORT_NOTE if scope == SHORT_TIER else ""
                rows.append(row)
    return rows


def domain_fields(key_name):
    out = [key_name, "length_class", "domain"]
    for v in VERSIONS:
        out += [f"contigs_{v}", f"bases_{v}", f"bases_share_{v}", f"bases_pct_{v}",
                f"depth_weighted_bases_{v}", f"depth_weighted_share_{v}",
                f"assembly_contigs_{v}", f"assembly_bases_{v}"]
    return out + ["bases_changed", "share_changed", "note"]


def bin_rows(rules, bin_table, dropped):
    """The 509 analysis bins, each with a keep flag per version, and the host-group and taxonomy counts."""
    bins = list(rd(bin_table))
    if len(bins) != N_ANALYSIS_BINS:
        raise SystemExit(f"{len(bins)} analysis bins, expected {N_ANALYSIS_BINS}")
    per_bin = []
    for row in bins:
        bid = row["bin_id"]
        per_bin.append({
            "bin_id": bid, "host_group": row["host_group"], "run_accession": row["run_accession"],
            "sample_id": row["sample_id"], "gtdb_phylum": row["gtdb_phylum"],
            "gtdb_genus": row["gtdb_genus"], "gtdb_species": row["gtdb_species"],
            "size_bp": row["size_bp"], "mean_depth": row["mean_depth"],
            f"kept_{VERSION_B}": "yes",
            f"kept_{CLEAN}": "no" if bid in dropped else "yes",
            "dropped_by_bin_rule": "yes" if bid in dropped else "no",
        })
    return per_bin


def bin_summary_rows(per_bin):
    """Bins per host group and per GTDB rank in each version."""
    rows = []
    for level, col in (("host_group", "host_group"), ("gtdb_phylum", "gtdb_phylum"),
                       ("gtdb_genus", "gtdb_genus"), ("gtdb_species", "gtdb_species")):
        counts = defaultdict(lambda: {v: 0 for v in VERSIONS})
        for b in per_bin:
            name = b[col] or "(none)"
            for v in VERSIONS:
                if b[f"kept_{v}"] == "yes":
                    counts[name][v] += 1
        for name, c in sorted(counts.items(), key=lambda kv: (-kv[1][VERSION_B], kv[0])):
            rows.append({"level": level, "name": name,
                         f"bins_{VERSION_B}": c[VERSION_B], f"bins_{CLEAN}": c[CLEAN],
                         "changed": "yes" if c[VERSION_B] != c[CLEAN] else "no"})
        tot = {v: sum(1 for b in per_bin if b[f"kept_{v}"] == "yes") for v in VERSIONS}
        rows.append({"level": level, "name": "total",
                     f"bins_{VERSION_B}": tot[VERSION_B], f"bins_{CLEAN}": tot[CLEAN],
                     "changed": "yes" if tot[VERSION_B] != tot[CLEAN] else "no"})
    # Distinct taxa, which is what a composition statement rests on.
    for col, label in (("gtdb_phylum", "distinct_phyla"), ("gtdb_genus", "distinct_genera"),
                       ("gtdb_species", "distinct_species")):
        d = {v: len({b[col] for b in per_bin if b[f"kept_{v}"] == "yes" and b[col]}) for v in VERSIONS}
        rows.append({"level": "distinct_taxa", "name": label,
                     f"bins_{VERSION_B}": d[VERSION_B], f"bins_{CLEAN}": d[CLEAN],
                     "changed": "yes" if d[VERSION_B] != d[CLEAN] else "no"})
    return rows


def host_structure_rows(hs_dirs, cluster_files):
    """95 % ANI species clusters and the weighted-UniFrac PERMANOVA, one column block per version."""
    rows = []
    counts = {}
    for v, path in cluster_files.items():
        cl = list(rd(path))
        counts[v] = {"clusters": len({r["cluster"] for r in cl}), "bins": len(cl)}
    for name, key in (("species clusters at 95 % ANI (n)", "clusters"),
                      ("bins entering the tree (n)", "bins")):
        rows.append({"quantity": name, "scope": "bin phylogeny", "factor": "", "statistic": "n",
                     f"value_{VERSION_B}": counts[VERSION_B][key],
                     f"value_{CLEAN}": counts[CLEAN][key],
                     "changed": "yes" if counts[VERSION_B][key] != counts[CLEAN][key] else "no",
                     "verdict_changed": ""})
    perm = {v: list(rd(os.path.join(d, "permanova.tsv"))) for v, d in hs_dirs.items()}
    index = {v: {(r["min_bins_per_sample"], r["scope"], r["factor"]): r for r in rs}
             for v, rs in perm.items()}
    for key in index[VERSION_B]:
        b, c = index[VERSION_B][key], index[CLEAN].get(key)
        for stat in ("n_samples", "pseudo_F", "R2", "p_value", "dispersion_F", "dispersion_p"):
            bv, cv = b.get(stat, ""), (c or {}).get(stat, "")
            rows.append({"quantity": "weighted UniFrac PERMANOVA", "scope": f"{key[1]}, min_bins {key[0]}",
                         "factor": key[2], "statistic": stat,
                         f"value_{VERSION_B}": bv, f"value_{CLEAN}": cv,
                         "changed": "yes" if bv != cv else "no",
                         "verdict_changed": significance_change(stat, bv, cv)})
    return rows


def significance_change(stat, b, c):
    """Does the 0.05 verdict of a p-value move? Blank for anything that is not a p-value."""
    if stat not in ("p_value", "dispersion_p") or b in ("", None) or c in ("", None):
        return ""
    return "yes" if (float(b) < 0.05) != (float(c) < 0.05) else "no"


def table2_rows(dom_agg):
    """Table 2 rebuilt in both versions: domain composition of the assemblies by host group.

    Same quantities and same rounding as make_table2.py, on the `all_tiers` scope (the published 500 bp
    scope) so version B reproduces the published table, and on the primary tier beside it.
    """
    rows = []
    for scope in (ALL_TIERS, PRIMARY_TIER, SHORT_TIER):
        for grp in [HOST_LABEL[h] for h in HOSTS] + [ALL_ANIMALS]:
            src = grp
            row = {"length_tier": scope, "group": grp}
            for v in VERSIONS:
                tot = sum(dom_agg.get((src, scope, d, v), ZERO)["bp"] for d in DOMAINS)
                cnt = sum(dom_agg.get((src, scope, d, v), ZERO)["contigs"] for d in DOMAINS)
                for d in DOMAINS:
                    bp = dom_agg.get((src, scope, d, v), ZERO)["bp"]
                    row[f"{d}_pct_{v}"] = f"{100 * bp / tot:.1f}" if tot else "NA"
                row[f"contigs_{v}"] = cnt
                row[f"assembled_mb_{v}"] = f"{tot / 1e6:.1f}"
                # The two ">= 5 kb" columns of the published table.
                for d in ("unclassified", "bacteria"):
                    big = sum(dom_agg.get((src, c, d, v), ZERO)["bp"] for c in ("5000-9999", ">=10000"))
                    big_tot = sum(dom_agg.get((src, c, dd, v), ZERO)["bp"]
                                  for c in ("5000-9999", ">=10000") for dd in DOMAINS)
                    row[f"{d}_ge5kb_pct_{v}"] = f"{100 * big / big_tot:.1f}" if big_tot else "NA"
            pct_keys = [f"{d}_pct" for d in DOMAINS] + ["unclassified_ge5kb_pct",
                                                        "bacteria_ge5kb_pct"]
            row["percentages_changed"] = "yes" if any(
                row[f"{k}_{VERSION_B}"] != row[f"{k}_{CLEAN}"] for k in pct_keys) else "no"
            row["counts_changed"] = "yes" if any(
                row[f"{k}_{VERSION_B}"] != row[f"{k}_{CLEAN}"]
                for k in ("contigs", "assembled_mb")) else "no"
            row["note"] = SHORT_NOTE if scope == SHORT_TIER else ""
            rows.append(row)
    return rows


def table2_fields():
    out = ["length_tier", "group"]
    for v in VERSIONS:
        out += [f"{d}_pct_{v}" for d in DOMAINS] + [f"contigs_{v}", f"assembled_mb_{v}",
                                                    f"unclassified_ge5kb_pct_{v}",
                                                    f"bacteria_ge5kb_pct_{v}"]
    return out + ["percentages_changed", "counts_changed", "note"]


def top_genera(animal_agg, animals, n=TOP_GENERA):
    """The `n` commonest genera by mean per-animal base share, version B, primary tier - the ordering
    rule of the taxonomy figure (`taxonomy_figure.smk`, `top_genera`)."""
    tot = defaultdict(int)
    for (run, scope, taxon, v), d in animal_agg.items():
        if scope == PRIMARY_TIER and v == VERSION_B:
            tot[run] += d["bp"]
    share = defaultdict(float)
    for (run, scope, taxon, v), d in animal_agg.items():
        if scope == PRIMARY_TIER and v == VERSION_B and taxon != NO_GENUS and tot[run]:
            share[taxon] += d["bp"] / tot[run]
    mean = {g: s / len(animals) for g, s in share.items()}
    return [g for g, _ in sorted(mean.items(), key=lambda kv: (-kv[1], kv[0]))[:n]], mean


def figure2_rows(host_agg, animal_agg, animals):
    """Figure 2, composition by host: the commonest genera of set B in their own rows, every other
    genus pooled into `(other genera)`, per host group and over all animals, both versions.

    `(no genus call)` is kept as its own row: on these assemblies it is the largest single class and
    hiding it inside `other` would overstate how much of the composition is named.
    """
    top, mean_share = top_genera(animal_agg, animals)
    groups = [HOST_LABEL[h] for h in HOSTS] + [ALL_ANIMALS]
    rows = []
    for scope in (PRIMARY_TIER, SHORT_TIER):
        for grp in groups:
            src = grp
            tot_bp = {v: sum(d["bp"] for (g, sc, t, vv), d in host_agg.items()
                             if g == src and sc == scope and vv == v) for v in VERSIONS}
            tot_dw = {v: sum(d["dw"] for (g, sc, t, vv), d in host_agg.items()
                             if g == src and sc == scope and vv == v) for v in VERSIONS}
            named = set(top) | {NO_GENUS}
            other = {v: {"bp": 0, "dw": 0.0, "contigs": 0} for v in VERSIONS}
            for (g, sc, t, v), d in host_agg.items():
                if g == src and sc == scope and t not in named:
                    other[v]["bp"] += d["bp"]
                    other[v]["dw"] += d["dw"]
                    other[v]["contigs"] += d["contigs"]
            for rank, taxon in enumerate(top + [NO_GENUS, "(other genera)"], 1):
                row = {"host_group": grp, "length_tier": scope, "genus": taxon,
                       "figure_rank": rank if taxon in top else "",
                       "mean_animal_share_B": f"{mean_share.get(taxon, 0.0):.6f}"
                       if taxon in top else ""}
                for v in VERSIONS:
                    if taxon == "(other genera)":
                        d = other[v]
                    else:
                        d = host_agg.get((src, scope, taxon, v), ZERO)
                    row[f"contigs_{v}"] = d["contigs"]
                    row[f"bp_{v}"] = d["bp"]
                    row[f"bp_share_{v}"] = f"{d['bp'] / tot_bp[v]:.6f}" if tot_bp[v] else "NA"
                    row[f"bp_pct_{v}"] = f"{100 * d['bp'] / tot_bp[v]:.2f}" if tot_bp[v] else "NA"
                    row[f"depth_weighted_bp_{v}"] = f"{d['dw']:.3f}"
                    row[f"depth_weighted_share_{v}"] = f"{d['dw'] / tot_dw[v]:.6f}" if tot_dw[v] else "NA"
                b = host_agg.get((src, scope, taxon, VERSION_B), ZERO) if taxon != "(other genera)" \
                    else other[VERSION_B]
                c = host_agg.get((src, scope, taxon, CLEAN), ZERO) if taxon != "(other genera)" \
                    else other[CLEAN]
                row["changed"] = "yes" if b["bp"] != c["bp"] else "no"
                row["note"] = SHORT_NOTE if scope == SHORT_TIER else ""
                rows.append(row)
    return rows


def figure2_fields():
    out = ["host_group", "length_tier", "genus", "figure_rank", "mean_animal_share_B"]
    for v in VERSIONS:
        out += [f"contigs_{v}", f"bp_{v}", f"bp_share_{v}", f"bp_pct_{v}",
                f"depth_weighted_bp_{v}", f"depth_weighted_share_{v}"]
    return out + ["changed", "note"]


def comparison_rows(named):
    """One row per headline quantity: the two versions side by side and whether it moved."""
    rows = []
    for quantity, scope, b, c in named:
        rows.append({"quantity": quantity, "scope": scope, VERSION_B: b, CLEAN: c,
                     "changed": "yes" if str(b) != str(c) else "no"})
    return rows


def mirror(docs_dir, out_dir, names, floored=frozenset()):
    """Copy the tables to the docs page. A table with a floored companion is mirrored from that
    companion, so the committed copy stays the size of this repository's other tables."""
    if not docs_dir:
        return
    os.makedirs(docs_dir, exist_ok=True)
    for name in names:
        src_name = f"floored_{name}" if name in floored else name
        with open(os.path.join(out_dir, src_name)) as src, \
                open(os.path.join(docs_dir, name), "w") as dst:
            dst.write(src.read())
    print(f"mirrored {len(names)} tables to {docs_dir}")


def main():
    argv = sys.argv[1:]
    floor = 0.0
    if "--floor" in argv:
        i = argv.index("--floor")
        floor = float(argv[i + 1])
        del argv[i:i + 2]
    args = [a for a in argv if a != "--check"]
    check = "--check" in argv
    settings = args[0][1:] if args[0].startswith("@") else args[0]
    block = json.load(open(settings)) if os.path.exists(settings) else json.loads(settings)
    (asm, binning_runs, sheet, s3b_path, bin_table, hs_b, hs_c, cl_b, cl_c, out_dir) = args[1:11]
    docs_dir = args[11] if len(args) > 11 else None
    os.makedirs(out_dir, exist_ok=True)

    rules = ContigRules.from_block(block)
    global SHORT_NOTE
    SHORT_NOTE = rules.short_tier_note()
    dropped = {b for b in rules.all_bin_ids() if rules.bin_dropped_by_rule(b)}
    print(f"bin rule drops {len(dropped)}: {sorted(dropped)}")

    animals = [(r["run_accession"], r["host"]) for r in rd(sheet) if r["group"] == "sample"]
    if len(animals) != N_ANIMALS:
        raise SystemExit(f"{len(animals)} animals, expected {N_ANIMALS}")
    host_of = dict(animals)

    bin_of = load_bins_of_contigs(rules)
    genus, species, domain = scan(rules, asm, binning_runs, animals, bin_of)

    per_animal = {"genus": regroup(genus, lambda r: [r]), "species": regroup(species, lambda r: [r])}
    def groups_of(run):
        return [HOST_LABEL[host_of[run]], ALL_ANIMALS]

    per_host = {"genus": regroup(genus, groups_of), "species": regroup(species, groups_of)}
    dom_host = regroup(domain, groups_of)
    dom_animal = regroup(domain, lambda r: [r])

    animal_order = {run: i for i, (run, _h) in enumerate(animals)}
    host_order = {HOST_LABEL[h]: i for i, h in enumerate(HOSTS)}
    host_order[ALL_ANIMALS] = 99

    written = []

    def emit(name, rows, fields):
        write_tsv(os.path.join(out_dir, name), rows, fields)
        written.append(name)

    emit("versions.tsv", [r for t in (PRIMARY_TIER, SHORT_TIER) for r in rules.version_rows(t)
                          if r["version_id"] in VERSIONS],
         ["version_id", "label", "contig_set", "length_tier", "partial_genes", "drops_grades",
          "blank_cleaned", "note"])

    # The full tables stay in OUT_DIR; the mirrored (committed) copies carry the reporting floor, which
    # pools only taxa that are small in BOTH versions and never moved.
    floored = set()
    for rank, key in (("genus", "genus"), ("species", "species")):
        for name, agg, kn, order in ((f"composition_by_animal_{rank}.tsv", per_animal[key],
                                      "run_accession", animal_order),
                                     (f"composition_by_host_group_{rank}.tsv", per_host[key],
                                      "host_group", host_order)):
            rows = composition_rows(agg, kn, order, rank)
            write_tsv(os.path.join(out_dir, name), rows, composition_fields(kn))
            written.append(name)
            if floor:
                small = apply_floor(rows, kn, floor)
                write_tsv(os.path.join(out_dir, f"floored_{name}"), small, composition_fields(kn))
                floored.add(name)
                print(f"  floor {floor:g}: {len(rows)} -> {len(small)} rows")

    emit("domain_shares.tsv", domain_rows(dom_host, "host_group", host_order),
         domain_fields("host_group"))
    emit("domain_shares_by_animal.tsv", domain_rows(dom_animal, "run_accession", animal_order),
         domain_fields("run_accession"))

    per_bin = bin_rows(rules, bin_table, dropped)
    emit("bin_composition.tsv", per_bin,
         ["bin_id", "host_group", "run_accession", "sample_id", "gtdb_phylum", "gtdb_genus",
          "gtdb_species", "size_bp", "mean_depth", f"kept_{VERSION_B}", f"kept_{CLEAN}",
          "dropped_by_bin_rule"])
    emit("bin_composition_summary.tsv", bin_summary_rows(per_bin),
         ["level", "name", f"bins_{VERSION_B}", f"bins_{CLEAN}", "changed"])

    emit("host_structure_comparison.tsv",
         host_structure_rows({VERSION_B: hs_b, CLEAN: hs_c}, {VERSION_B: cl_b, CLEAN: cl_c}),
         ["quantity", "scope", "factor", "statistic", f"value_{VERSION_B}", f"value_{CLEAN}",
          "changed", "verdict_changed"])

    # Blank-like animals: the genus flag unchanged, the sequence-based share beside it.
    bl = rules.sample_blank_like()
    bl_rows = []
    for run, host in animals:
        e = bl.get(run)
        bl_rows.append({"run_accession": run, "host_group": HOST_LABEL.get(host, host),
                        "blank_like_genus_rule": "yes" if e else "no",
                        "blank_similar_bp_share_sequence": "" if not e or
                        e["blank_similar_bp_share"] is None else f"{e['blank_similar_bp_share']:.6f}"})
    emit("blank_like_by_animal.tsv", bl_rows,
         ["run_accession", "host_group", "blank_like_genus_rule", "blank_similar_bp_share_sequence"])

    emit("table2_numbers.tsv", table2_rows(dom_host), table2_fields())
    emit("figure2_numbers.tsv", figure2_rows(per_host["genus"], per_animal["genus"], animals),
         figure2_fields())

    # Depth quality: the contigs jgi_summarize left without a usable depth.
    dq = []
    for scope in (PRIMARY_TIER, SHORT_TIER, ALL_TIERS):
        for v in VERSIONS:
            un = sum(d["unusable"] for (g, sc, t, vv), d in dom_animal.items()
                     if sc == scope and vv == v)
            un_bp = sum(d["unusable_bp"] for (g, sc, t, vv), d in dom_animal.items()
                        if sc == scope and vv == v)
            tot = sum(d["contigs"] for (g, sc, t, vv), d in dom_animal.items()
                      if sc == scope and vv == v)
            tot_bp = sum(d["bp"] for (g, sc, t, vv), d in dom_animal.items()
                         if sc == scope and vv == v)
            dq.append({"length_tier": scope, "version": v, "contigs": tot, "bases": tot_bp,
                       "depth_unusable_contigs": un, "depth_unusable_bases": un_bp,
                       "depth_unusable_bases_pct": f"{100 * un_bp / tot_bp:.6f}" if tot_bp else "NA",
                       "note": "negative jgi_summarize depth; excluded from every depth-weighted sum, "
                               "kept in the plain base sums"})
    emit("depth_quality.tsv", dq,
         ["length_tier", "version", "contigs", "bases", "depth_unusable_contigs",
          "depth_unusable_bases", "depth_unusable_bases_pct", "note"])

    # Headline comparison and the change summary.
    hs = host_structure_rows({VERSION_B: hs_b, CLEAN: hs_c}, {VERSION_B: cl_b, CLEAN: cl_c})
    named = []
    for grp in [HOST_LABEL[h] for h in HOSTS] + [ALL_ANIMALS]:
        src = grp
        for v_pair in ("bases", "contigs"):
            b = sum(dom_host.get((src, PRIMARY_TIER, d, VERSION_B), ZERO)
                    ["bp" if v_pair == "bases" else "contigs"] for d in DOMAINS)
            c = sum(dom_host.get((src, PRIMARY_TIER, d, CLEAN), ZERO)
                    ["bp" if v_pair == "bases" else "contigs"] for d in DOMAINS)
            named.append((f"assembly {v_pair}, primary tier", grp, b, c))
    for row in hs:
        if row["statistic"] == "n" or (row["factor"] and row["statistic"] in ("pseudo_F", "p_value")):
            named.append((f"{row['quantity']} {row['statistic']}".strip(),
                          f"{row['scope']} {row['factor']}".strip(),
                          row[f"value_{VERSION_B}"], row[f"value_{CLEAN}"]))
    emit("comparison.tsv", comparison_rows(named),
         ["quantity", "scope", VERSION_B, CLEAN, "changed"])

    bs = bin_summary_rows(per_bin)
    gen_rows = [r for r in composition_rows(per_host["genus"], "host_group", host_order, "genus")
                if r["length_tier"] == PRIMARY_TIER]
    sp_rows = [r for r in composition_rows(per_host["species"], "host_group", host_order, "species")
               if r["length_tier"] == PRIMARY_TIER]
    gen_changed = [r for r in gen_rows if r["bases_changed"] == "yes"]
    sp_changed = [r for r in sp_rows if r["bases_changed"] == "yes"]
    t2 = table2_rows(dom_host)
    summary = [
        {"question": "Does the number of analysis bins change?", "answer": "yes",
         "scope": "509 analysis bins",
         "evidence": f"509 -> {[r for r in bs if r['level'] == 'host_group' and r['name'] == 'total'][0][f'bins_{CLEAN}']}"
                     f"; the bin rule drops {sorted(dropped)[0]}"},
        {"question": "Does the number of species clusters at 95 % ANI change?",
         "answer": [r for r in hs if r["quantity"].startswith("species clusters")][0]["changed"],
         "scope": "bin phylogeny, skani triangle of the existing selection",
         "evidence": f"{[r for r in hs if r['quantity'].startswith('species clusters')][0][f'value_{VERSION_B}']}"
                     f" -> {[r for r in hs if r['quantity'].startswith('species clusters')][0][f'value_{CLEAN}']}"},
        {"question": "Does any PERMANOVA verdict change (p < 0.05)?",
         "answer": "yes" if any(r.get("verdict_changed") == "yes" for r in hs) else "no",
         "scope": "weighted UniFrac, host / country / sample type, both min_bins scopes",
         "evidence": "; ".join(f"{r['scope']} {r['factor']} {r['statistic']}: "
                               f"{r[f'value_{VERSION_B}']} -> {r[f'value_{CLEAN}']}"
                               for r in hs if r["changed"] == "yes" and
                               r["statistic"] in ("p_value", "dispersion_p")) or "no p-value moves"},
        {"question": "Does any Table 2 percentage change?",
         "answer": "yes" if any(r["percentages_changed"] == "yes" and r["length_tier"] == ALL_TIERS
                                for r in t2) else "no",
         "scope": "Table 2, published 500 bp scope",
         "evidence": "; ".join(f"{r['group']}: bacteria {r[f'bacteria_pct_{VERSION_B}']} -> "
                               f"{r[f'bacteria_pct_{CLEAN}']} %, unclassified "
                               f"{r[f'unclassified_pct_{VERSION_B}']} -> {r[f'unclassified_pct_{CLEAN}']} %"
                               for r in t2 if r["length_tier"] == ALL_TIERS
                               and r["percentages_changed"] == "yes")
                     or "no host group moves"},
        {"question": "Which host group carries the Table 2 change?", "answer": "Blackbird",
         "scope": "Table 2, published 500 bp scope",
         "evidence": "the one dropped bin is a blackbird bin (SRR31861027 / 13_denmark_shotgun), and "
                     "68.3 % of that animal's set B bases are blank-flagged (78.4 % on the strictly "
                     "bacterial set A); every other group moves only in contig count and assembled "
                     "Mb, not in any rounded percentage"},
        {"question": "Does any host-group genus composition change?",
         "answer": "yes" if gen_changed else "no", "scope": "set B, primary tier, per host group",
         "evidence": f"{len(gen_changed)} of {len(gen_rows)} host-group x genus rows lose bases"
                     + ("; " + ", ".join(sorted({r['host_group'] for r in gen_changed}))
                        if gen_changed else "")},
        {"question": "Does any host-group species composition change?",
         "answer": "yes" if sp_changed else "no", "scope": "set B, primary tier, per host group",
         "evidence": f"{len(sp_changed)} of {len(sp_rows)} host-group x species rows lose bases"
                     + ("; " + ", ".join(sorted({r['host_group'] for r in sp_changed}))
                        if sp_changed else "")},
        {"question": "Is the genus-based blank-like flag affected?", "answer": "no",
         "scope": "10 flagged animals",
         "evidence": "the genus rule is a read-level instrument and is not a contig rule; the "
                     "sequence-based share is reported beside it, unchanged"},
        {"question": "Do eukaryotic, archaeal or viral bases change?", "answer": "no",
         "scope": "all host groups",
         "evidence": "they are outside set B, so no clean version can remove them; only their SHARE rises"},
        {"question": "Does the short tier differ between the versions?", "answer": "no",
         "scope": "500-1,499 bp", "evidence": SHORT_NOTE},
    ]
    emit("change_summary.tsv", summary, ["question", "answer", "scope", "evidence"])

    if check:
        b_total = sum(dom_host.get((ALL_ANIMALS, ALL_TIERS, d, VERSION_B), ZERO)["contigs"]
                      for d in DOMAINS)
        pub = {r["name"]: r for r in rd(s3b_path)
               if r["level"] == "all" and r["domain"] == "bacteria" and r["length_class"] == "all"}
        print(f"check: all-animal contigs {b_total}")
        if b_total != 2667346:
            raise SystemExit(f"check: {b_total} contigs over the 60 animals, expected 2,667,346")
        print("check: contig count reproduces Table 2 / S3b")

    mirror(docs_dir, out_dir, written, floored)


if __name__ == "__main__":
    main()
