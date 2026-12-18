"""Acquired resistance and the other Table 4 categories of our 60 animals in two versions: B and B-clean-density.

The same rebuild as resistome_contig_rules.py (e2714fd), under contig rules v5 (634b9b6), restricted to the two
versions the author kept: `B` (set B unfiltered) and `B_clean_density` (B without the contigs graded
strong_by_density - at least 1.0 blank read per kb or two or more rules - AND without every contig of a bin the
bin rule drops, `ContigRules.keep_contig_in_version`). Nothing is re-searched, the public bat run is not read or
written, and no original table is overwritten: every call set is read from the existing Stage 3c /
resistome_curated / level_comparison tables and only the contig set changes.

- Length floor: the main result is the `primary` tier (>= 1500 bp); the `short` tier (500-1,499 bp, partial
  genes, no blank evidence) is reported beside it and never pooled into it. `all_tiers` is the published 500 bp
  scope and serves as the regression check only.
- The bin rule acts on the version as a whole (v5): a contig of a dropped bin leaves B_clean_density at the contig
  level too, flagged or not, in either tier. Bin membership for that rule is read from all 538 refined bins; the
  bin-level columns stay on the 509 analysis bins.
- Denominators: kept megabases per animal, version and tier recomputed on the same contig set as the numerator.
- Regression checks (`--check` makes them fatal): B / all_tiers reproduces acquired_v5_by_animal.tsv and
  table4_v2.tsv; B in every tier reproduces the B columns of the e2714fd tables (B is unchanged by v4/v5).

Outputs (OUT_DIR = results/resistome_b_clean_density, mirrored to docs/resistome_b_clean_density)
  by_animal.tsv, animal_genes.tsv, table4_b_clean_density.tsv, level_comparison_b_clean_density.tsv,
  S10d_b_clean_density.tsv (+ _columns; also written to SUPPLEMENT_DIR), comparison.tsv, change_summary.tsv,
  flagged_acquired_contigs.tsv, short_tier_only_genes.tsv, versions.tsv.

usage: resistome_b_clean_density.py @<settings json> <supplement_s10.py> <out dir> <supplement dir>
       [<docs dir>] [--check]
"""
import csv
import glob
import importlib.util
import json
import os
import re
import statistics
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import (ContigRules, PRIMARY_TIER, SHORT_TIER,  # noqa: E402
                                 VERSION_B_CLEAN_DENSITY)
from contig_domain_common import contig_domains  # noqa: E402
from resistome_curation_common import Curation  # noqa: E402

csv.field_size_limit(10**9)

ALL_TIERS = "all_tiers"
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
ALL_ANIMALS = "All animals"
OTHER_DBS = ["ResFinder", "AMRFinderPlus", "MEGARes", "SARG"]
DBS = ["CARD"] + OTHER_DBS
CARD_FLOOR = 80.0
N_BINS, N_ANIMALS = 509, 60
CATEGORIES = ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]
MALLARD, BAT = "Mallard", "Nathusius' bat"
CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = ["B", CLEAN]
N_ALL_BINS = 538


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs):
    return ";".join(sorted(set(xs), key=str.lower))


MIRROR = {"dir": None, "under": None}


def write_tsv(path, cols, rows):
    """Write one table, and mirror it into the docs directory when one was given.

    results/ is git-ignored in this repository, so the committed copy of every table lives under
    docs/<analysis>/ - the mirror keeps the two from drifting.
    """
    targets = [path]
    if MIRROR["dir"] and os.path.dirname(os.path.abspath(path)) == MIRROR["under"]:
        targets.append(os.path.join(MIRROR["dir"], os.path.basename(path)))
    for target in targets:
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {' and '.join(targets)} ({len(rows)} rows)")


def load_statistics(path):
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    args = [a for a in sys.argv[1:] if a != "--check"]
    check = "--check" in sys.argv[1:]
    if len(args) not in (4, 5) or not args[0].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(args[0][1:]))
    st = load_statistics(args[1])
    out_dir, sup_dir = args[2].rstrip("/"), args[3].rstrip("/")
    os.makedirs(out_dir, exist_ok=True)
    if len(args) == 5:
        MIRROR["dir"] = args[4].rstrip("/")
        MIRROR["under"] = os.path.dirname(os.path.abspath(out_dir + "/x"))
        os.makedirs(MIRROR["dir"], exist_ok=True)

    cr = ContigRules.from_block(S["contig_rules"])
    cr.assert_not_public_write(out_dir)
    if not set(VERSIONS) <= set(cr.versions()):
        sys.exit(f"contig_rules has versions {cr.versions()}, this analysis needs {VERSIONS}")
    if CLEAN not in cr.bin_rule_versions():
        sys.exit("contig_rules v5 applies the bin rule to B_clean_density; this block does not "
                 "(blank_similar.density_grade.apply_bin_rule)")
    versions = VERSIONS
    tiers = [PRIMARY_TIER, SHORT_TIER, ALL_TIERS]
    res = S["results"].rstrip("/")

    # ---------- animals, bins, the bin keep flags -------------------------------------------------
    animals, host_label = {}, dict(HOSTS)
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        if r["host_group"] != "blank":
            animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
    if len(animals) != N_ANIMALS:
        sys.exit(f"expected {N_ANIMALS} animals, found {len(animals)}")
    runs = sorted(animals, key=lambda x: ([h for h, _ in HOSTS].index(animals[x][0]), animals[x][1]))

    bins509 = cr.analysis_bin_ids()
    if len(bins509) != N_BINS:
        sys.exit(f"expected {N_BINS} analysis bins, found {len(bins509)}")
    bin_of = {}  # (run, contig) -> bin_id, the 509 analysis bins only
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
        run = fa.split("/")[-3]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in bins509:
            continue
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = bin_id
    if len(set(bin_of.values())) != N_BINS:
        sys.exit(f"found FASTAs for {len(set(bin_of.values()))} of the {N_BINS} bins")
    bin_kept = {(v, b): cr.keep_bin(v, b) for v in versions for b in bins509}
    # all 538 refined bins, for the bin rule at the contig level (v5: the rule removes the bin's contigs)
    all_bins = cr.all_bin_ids()
    any_bin_of = {}
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/runs/*/refined_bins/*.fa")):
        run = fa.split("/")[-3]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in all_bins:
            continue
        for line in open(fa):
            if line.startswith(">"):
                any_bin_of[(run, line[1:].split()[0])] = bin_id
    if len(set(any_bin_of.values())) != N_ALL_BINS:
        sys.exit(f"found FASTAs for {len(set(any_bin_of.values()))} of the {N_ALL_BINS} bins")
    rule_dropped_bins = sorted(b for b in all_bins if not cr.keep_bin(CLEAN, b))
    bin_rule_bp = defaultdict(int)  # (run, tier) -> set B bases B_clean_density loses to the bin rule alone

    def keep_in(version, run, contig, dom, bp, tier):
        """The version's final contig set: contig filter AND (v5) the bin rule."""
        return cr.keep_contig_in_version(version, run, contig, dom, bp,
                                         any_bin_of.get((run, contig), ""), tier)

    # ---------- the call set, per animal / gene unit / database ------------------------------------
    cur = Curation(S["curation"])
    alias, alias_keys = {}, defaultdict(set)
    for a in rd(S["aliases"]):
        alias[a["card_model_name"]] = a
        alias_keys[a["gene_key"]].add((a["category"], a["gene_key"]))

    def curation_of(gene_key, name):
        key = re.sub(r"[^a-z0-9]", "", name.lower())
        row = cur.by_key_override.get(key) or cur.by_key_override.get("bla" + key) \
            or cur.resfinder_row(gene_key, name)
        if row is not None:
            return row["category"], row["gene_key"], row["headline"] == "1"
        if name in alias:
            return alias[name]["category"], alias[name]["gene_key"], True
        if len(alias_keys.get(gene_key, ())) == 1:
            cat, unit = next(iter(alias_keys[gene_key]))
            return cat, unit, True
        return None

    # calls[(run, unit)][db] = {contig -> best identity or None}; CARD identities drive rule 1
    calls = defaultdict(lambda: defaultdict(dict))
    cls_of = defaultdict(set)
    card_nonheadline = set()      # (run, unit) whose CARD call sits on a non-headline curation row
    resfinder_only = set()
    # Table 4 / level_comparison instrument: (run, category) -> {unit -> contigs}
    curated = {c: defaultdict(lambda: defaultdict(set)) for c in CATEGORIES}

    for r in rd(f"{res}/resistome_curated/hits.tsv"):
        run = r["run_accession"]
        if r["route"] != "contigs" or run not in animals or r["bacteria_only"] != "1":
            continue
        if r["curation_rule"].startswith("resfinder_only"):
            resfinder_only.add(r["gene_unit"])
        cat = r["curated_category"]
        if cat == "acquired" and r["curated_headline"] == "1":
            curated["acquired"][run][r["gene_unit"]].add(r["contig"])
        elif cat in ("intrinsic", "species_intrinsic", "biocide_metal"):
            curated[cat][run][r["gene_unit"]].add(r["contig"])
        if cat == "acquired":
            db = "MEGARes" if r["database"] == "megares4" else "ResFinder"
            calls[(run, r["gene_unit"])][db].setdefault(r["contig"], None)
            cls_of[r["gene_unit"]].update(c for c in r["class"].split(";") if c)

    pending, seen = [], set()
    for suffix in S["stage3c_sets"]:
        for r in rd(f"{res}/stage3c_assembly{suffix}/hits_card_internal.tsv"):
            run, contig = r["run_accession"], r["contig"]
            if run not in animals or r["main"] != "1":
                continue
            if r["tool"].startswith("rgi"):
                db = "CARD"
            elif r["database"] == "amrfinderplus_tool":
                db = "AMRFinderPlus"
                if r["element_type"].startswith("VIRULENCE"):
                    continue
            elif r["database"] == "sarg":
                db = "SARG"
            else:
                continue
            key = (db, run, contig, r["start"], r["end"], r["strand"], r["gene"])
            if key in seen:
                continue
            seen.add(key)
            got = curation_of(r["gene_key"], r["gene"])
            if got is None:
                pending.append((db, dict(r)))
                continue
            cat, unit, headline = got
            if cat != "acquired":
                continue
            if db == "CARD":
                ident = float(r["identity"])
                prev = calls[(run, unit)]["CARD"].get(contig)
                calls[(run, unit)]["CARD"][contig] = ident if prev is None else max(prev, ident)
                if not headline:
                    card_nonheadline.add((run, unit))
            else:
                calls[(run, unit)][db].setdefault(contig, None)
            cls_of[unit].update(c for c in r["class"].split(";") if c)
    unmapped = defaultdict(set)
    for db, r in pending:
        if r["gene_key"] in resfinder_only:
            calls[(r["run_accession"], r["gene_key"])][db].setdefault(r["contig"], None)
            cls_of[r["gene_key"]].update(c for c in r["class"].split(";") if c)
        else:
            unmapped[f"{db}:{r['gene']}"].add(r["run_accession"])
    exclude = set(S["exclude_units"])

    # ---------- contig lengths, domains and the recomputed denominators ----------------------------
    wanted = {(run, c) for (run, _), d in calls.items() for contigs in d.values() for c in contigs}
    wanted |= {(run, c) for cat in CATEGORIES for run, units in curated[cat].items()
               for cs in units.values() for c in cs}
    contig_bp, contig_dom = {}, {}
    kept_bp = defaultdict(int)        # (run, version, tier) -> kept bases
    kept_contigs = defaultdict(int)
    flagged_bp = defaultdict(int)     # (run, tier, grade) -> bases, information columns
    for run in runs:
        asm = S["assembly_dir"].rstrip("/")
        for contig, (dom, _group, _name, _taxid, bp) in contig_domains(asm, run).items():
            tier = cr.length_tier(bp)
            if (run, contig) in wanted:
                contig_bp[(run, contig)] = bp
                contig_dom[(run, contig)] = dom
            if tier is None or not cr.in_set_b(dom):
                continue
            if cr.keep_contig(CLEAN, run, contig, dom, bp, tier) and not keep_in(CLEAN, run, contig, dom, bp, tier):
                bin_rule_bp[(run, tier)] += bp
            for v in versions:
                if keep_in(v, run, contig, dom, bp, tier):
                    kept_bp[(run, v, tier)] += bp
                    kept_contigs[(run, v, tier)] += 1
                    kept_bp[(run, v, ALL_TIERS)] += bp
                    kept_contigs[(run, v, ALL_TIERS)] += 1
            grade = cr.density_grade(run, contig) if cr.is_blank_similar(run, contig) else "none"
            if grade != "none":
                flagged_bp[(run, tier, grade)] += bp
                flagged_bp[(run, ALL_TIERS, grade)] += bp
    missing = [k for k in wanted if k not in contig_bp]
    if missing:
        sys.exit(f"{len(missing)} called contigs have no assembly length, e.g. {missing[:3]}")

    def keeps(version, tier, run, contig):
        """Does this version keep this called contig in this tier?"""
        bp, dom = contig_bp[(run, contig)], contig_dom[(run, contig)]
        if tier == ALL_TIERS:
            t = cr.length_tier(bp)
            return t is not None and keep_in(version, run, contig, dom, bp, t)
        return keep_in(version, run, contig, dom, bp, tier)

    # ---------- the version 5 rule, per version and tier --------------------------------------------
    # acq[(version, tier)][(run, unit)] = {"rule", "dbs", "contigs", "bins"}
    acq, not_counted = {}, {}
    for v in versions:
        for tier in tiers:
            kept, reasons = {}, defaultdict(lambda: defaultdict(set))
            for (run, unit), d in calls.items():
                present = {}
                for db, contigs in d.items():
                    good = {c: i for c, i in contigs.items() if keeps(v, tier, run, c)}
                    if good:
                        present[db] = good
                if not present:
                    continue
                if "CARD" in present:
                    if (run, unit) in card_nonheadline:
                        reasons[run]["card_nonheadline"].add(unit)
                        continue
                    best = max(i for i in present["CARD"].values() if i is not None)
                    if best < CARD_FLOOR:
                        reasons[run]["card_below80"].add(unit)
                        continue
                    rule = "CARD >= 80% identity"
                    contigs = {c for c, i in present["CARD"].items() if i is not None and i >= CARD_FLOOR}
                    dbs = [x for x in DBS if x in present]
                else:
                    dbs = [x for x in OTHER_DBS if x in present]
                    if len(dbs) < 2:
                        reasons[run]["single_database"].add(unit)
                        continue
                    rule = "CARD absent, >= 2 of 4 databases"
                    contigs = set().union(*[set(present[x]) for x in dbs])
                if unit in exclude:
                    reasons[run]["excluded"].add(unit)
                    continue
                bins = {bin_of[(run, c)] for c in contigs if (run, c) in bin_of}
                bins = {b for b in bins if bin_kept[(v, b)]}
                kept[(run, unit)] = {"rule": rule, "dbs": dbs, "contigs": contigs, "bins": bins}
            acq[(v, tier)] = kept
            not_counted[(v, tier)] = reasons

    # the v2 / Table 4 instrument, per version and tier
    cur_sets = {}  # (version, tier, category)[run] -> {unit -> (contigs, bins)}
    for v in versions:
        for tier in tiers:
            for cat in CATEGORIES:
                per_run = {}
                for run in runs:
                    units = {}
                    for unit, contigs in curated[cat].get(run, {}).items():
                        good = {c for c in contigs if keeps(v, tier, run, c)}
                        if not good:
                            continue
                        bins = {bin_of[(run, c)] for c in good if (run, c) in bin_of}
                        units[unit] = (good, {b for b in bins if bin_kept[(v, b)]})
                    per_run[run] = units
                cur_sets[(v, tier, cat)] = per_run

    def v5_units(v, tier, run, level="contig"):
        return {u for (r, u), e in acq[(v, tier)].items() if r == run and (level == "contig" or e["bins"])}

    def v2_units(v, tier, run, level="contig"):
        units = cur_sets[(v, tier, "acquired")][run]
        return {u for u, (_c, b) in units.items() if level == "contig" or b}

    # ---------- the published originals, for the regression check and the comparison ----------------
    orig_by_animal = {r["run_accession"]: r for r in rd(S["original_by_animal"])}
    orig_t4 = {r["host_group"]: r for r in rd(S["original_table4_v2"])}
    orig_s10d = [r for r in rd(S["original_s10d"])]
    problems = []
    for run in runs:
        o = orig_by_animal[run]
        got = v5_units("B", ALL_TIERS, run)
        want = {x for x in o["acquired_genes_contig"].split(";") if x}
        if got != want:
            problems.append(f"{run}: B/all_tiers v5 contig genes {j(got)} vs published {j(want)}")
        gotb = v5_units("B", ALL_TIERS, run, "bin")
        wantb = {x for x in o["acquired_genes_bin"].split(";") if x}
        if gotb != wantb:
            problems.append(f"{run}: B/all_tiers v5 bin genes {j(gotb)} vs published {j(wantb)}")
        gotv2 = v2_units("B", ALL_TIERS, run)
        wantv2 = {x for x in o["v2_acquired_genes_contig"].split(";") if x}
        if gotv2 != wantv2:
            problems.append(f"{run}: B/all_tiers v2 contig genes {j(gotv2)} vs published {j(wantv2)}")
    for key, lab in HOSTS + [(None, ALL_ANIMALS)]:
        rr = [r for r in runs if key is None or animals[r][0] == key]
        got = f"{sum(1 for r in rr if v2_units('B', ALL_TIERS, r))}/{len(rr)}"
        if orig_t4[lab]["animals_with_acquired_gene_curated_contig_of_n"] != got:
            problems.append(f"{lab}: B/all_tiers v2 carriers {got} vs table4_v2 "
                            f"{orig_t4[lab]['animals_with_acquired_gene_curated_contig_of_n']}")
    if problems:
        msg = "regression check against the published tables failed:\n  " + "\n  ".join(problems)
        if check:
            sys.exit(msg)
        print("WARNING: " + msg)
    else:
        print("regression check: B / all_tiers reproduces acquired_v5_by_animal.tsv and table4_v2.tsv")

    # ---------- (a) per animal ------------------------------------------------------------------
    def vcols(quantity):
        return [f"{quantity}_{v}" for v in versions]

    short_note = (cr.short_tier_note() + "; the bin rule still removes the short contigs of a dropped bin from "
                  "B_clean_density")
    acols = ["host_group", "run_accession", "sample_id", "length_tier", "length_tier_label", "contig_set",
             "blank_evidence"]
    for q in ["carrier_v5", "acquired_genes_contig_n", "acquired_genes_bin_n", "carrier_v2",
              "v2_acquired_genes_contig_n", "v2_acquired_genes_bin_n", "kept_contigs", "kept_mb",
              "acquired_genes_contig_per_mb"]:
        acols += vcols(q)
    acols += vcols("acquired_genes_contig") + vcols("acquired_genes_bin") + [
              "genes_lost_B_clean_density", "acquired_genes_contig_on_flagged_below_density",
              "flagged_mb_strong_by_density", "flagged_mb_below_density", "mb_removed_by_bin_rule_alone",
              "not_counted_card_below80", "not_counted_card_nonheadline", "not_counted_single_database",
              "excluded_not_counted", "note"]
    acols = list(dict.fromkeys(acols))
    arows = []
    for run in runs:
        host, sid = animals[run]
        for tier in tiers:
            row = {"host_group": host_label[host], "run_accession": run, "sample_id": sid,
                   "length_tier": tier,
                   "length_tier_label": cr.tier_label(tier) if tier != ALL_TIERS
                   else "primary and short tier pooled (the published scope)",
                   "contig_set": cr.set_label(),
                   "blank_evidence": "yes" if tier != SHORT_TIER else "no",
                   "note": short_note if tier == SHORT_TIER else ""}
            per_v = {}
            for v in versions:
                c5, b5 = v5_units(v, tier, run), v5_units(v, tier, run, "bin")
                c2, b2 = v2_units(v, tier, run), v2_units(v, tier, run, "bin")
                per_v[v] = c5
                mb = kept_bp[(run, v, tier)] / 1e6
                row[f"carrier_v5_{v}"] = int(bool(c5))
                row[f"acquired_genes_contig_n_{v}"] = len(c5)
                row[f"acquired_genes_bin_n_{v}"] = len(b5)
                row[f"carrier_v2_{v}"] = int(bool(c2))
                row[f"v2_acquired_genes_contig_n_{v}"] = len(c2)
                row[f"v2_acquired_genes_bin_n_{v}"] = len(b2)
                row[f"kept_contigs_{v}"] = kept_contigs[(run, v, tier)]
                row[f"kept_mb_{v}"] = f"{mb:.3f}"
                row[f"acquired_genes_contig_per_mb_{v}"] = f"{len(c5) / mb:.4f}" if mb else "NA"
                row[f"acquired_genes_contig_{v}"] = j(c5)
                row[f"acquired_genes_bin_{v}"] = j(b5)
            row["genes_lost_B_clean_density"] = j(per_v["B"] - per_v[CLEAN])
            # units B_clean_density keeps that still sit on a flagged contig graded below density
            row["acquired_genes_contig_on_flagged_below_density"] = j(
                u for (r, u), e in acq[(CLEAN, tier)].items()
                if r == run and any(cr.is_blank_similar(run, c) for c in e["contigs"]))
            row["flagged_mb_strong_by_density"] = f"{flagged_bp[(run, tier, 'strong_by_density')] / 1e6:.3f}"
            row["flagged_mb_below_density"] = f"{flagged_bp[(run, tier, 'flagged_below_density')] / 1e6:.3f}"
            row["mb_removed_by_bin_rule_alone"] = f"{bin_rule_bp[(run, tier)] / 1e6:.3f}" \
                if tier != ALL_TIERS else f"{(bin_rule_bp[(run, PRIMARY_TIER)] + bin_rule_bp[(run, SHORT_TIER)]) / 1e6:.3f}"
            nc = not_counted[("B", tier)][run]
            row["not_counted_card_below80"] = j(nc["card_below80"])
            row["not_counted_card_nonheadline"] = j(nc["card_nonheadline"])
            row["not_counted_single_database"] = j(nc["single_database"])
            row["excluded_not_counted"] = j(nc["excluded"])
            arows.append(row)
    write_tsv(f"{out_dir}/by_animal.tsv", acols, arows)

    # ---------- (b) the gene-by-animal list --------------------------------------------------------
    gcols = ["host_group", "run_accession", "sample_id", "length_tier", "gene_unit", "class"]
    for q in ["in_acquired_set", "rule", "supporting_databases", "contigs", "contigs_n", "bins_509"]:
        gcols += vcols(q)
    gcols += ["contig_blank_grades", "contig_density_grades", "contig_bins_bin_rule_dropped", "dropped_by",
              "note"]
    grows = []
    for run in runs:
        host, sid = animals[run]
        for tier in tiers:
            units = set()
            for v in versions:
                units |= v5_units(v, tier, run) | v2_units(v, tier, run)
            for unit in sorted(units, key=str.lower):
                row = {"host_group": host_label[host], "run_accession": run, "sample_id": sid,
                       "length_tier": tier, "gene_unit": unit, "class": j(cls_of[unit]),
                       "note": short_note if tier == SHORT_TIER else ""}
                grades, dgrades, binned = set(), set(), set()
                for v in versions:
                    e = acq[(v, tier)].get((run, unit))
                    row[f"in_acquired_set_{v}"] = int(e is not None)
                    row[f"rule_{v}"] = e["rule"] if e else ""
                    row[f"supporting_databases_{v}"] = ",".join(e["dbs"]) if e else ""
                    row[f"contigs_{v}"] = j(e["contigs"]) if e else ""
                    row[f"contigs_n_{v}"] = len(e["contigs"]) if e else 0
                    row[f"bins_509_{v}"] = j(e["bins"]) if e else ""
                    if e:
                        grades |= {cr.blank_grade(run, c) for c in e["contigs"]}
                        dgrades |= {cr.density_grade(run, c) for c in e["contigs"]}
                        binned |= {any_bin_of[(run, c)] for c in e["contigs"]
                                   if any_bin_of.get((run, c)) in rule_dropped_bins}
                row["contig_blank_grades"] = j(grades)
                row["contig_density_grades"] = j(dgrades)
                row["contig_bins_bin_rule_dropped"] = j(binned)
                row["dropped_by"] = (CLEAN if row["in_acquired_set_B"] and not row[f"in_acquired_set_{CLEAN}"]
                                     else "")
                grows.append(row)
    write_tsv(f"{out_dir}/animal_genes.tsv", gcols, grows)

    # ---------- (c) Table 4 ------------------------------------------------------------------------
    read_supported = defaultdict(set)
    for r in rd(S["read_supported"]):
        if r["host_group"] != "blank" and r["read_supported"] == "1":
            read_supported[r["host_group"]].add(r["gene"])
    read_supported[None] = set().union(*read_supported.values()) if read_supported else set()

    tcols = ["host_group", "animals_n", "length_tier", "length_tier_label", "acquired_genes_read_supported"]
    quantities = ["animals_with_acquired_gene_curated_contig", "acquired_genes_contig", "acquired_genes_bin_509",
                  "acquired_v5_carriers", "acquired_v5_genes_contig", "acquired_v5_genes_bin_509",
                  "intrinsic_genes_contig", "intrinsic_genes_bin_509",
                  "species_intrinsic_genes_contig", "species_intrinsic_genes_bin_509",
                  "biocide_metal_genes_contig", "biocide_metal_genes_bin_509"]
    for q in quantities:
        tcols += vcols(q)
    tcols += ["published_table4_v2_carriers", "published_table4_v2_acquired_genes_contig",
              "published_table4_v2_acquired_genes_bin_509", "note"]
    trows = []
    for key, lab in HOSTS + [(None, ALL_ANIMALS)]:
        rr = [r for r in runs if key is None or animals[r][0] == key]
        for tier in tiers:
            row = {"host_group": lab, "animals_n": len(rr), "length_tier": tier,
                   "length_tier_label": cr.tier_label(tier) if tier != ALL_TIERS
                   else "primary and short tier pooled (the published scope)",
                   "acquired_genes_read_supported": len(read_supported[key] if key else read_supported[None]),
                   "published_table4_v2_carriers":
                       orig_t4[lab]["animals_with_acquired_gene_curated_contig_of_n"],
                   "published_table4_v2_acquired_genes_contig": orig_t4[lab]["acquired_genes_contig"],
                   "published_table4_v2_acquired_genes_bin_509": orig_t4[lab]["acquired_genes_bin_509"],
                   "note": short_note if tier == SHORT_TIER else ""}
            for v in versions:
                carriers = sum(1 for r in rr if v2_units(v, tier, r))
                row[f"animals_with_acquired_gene_curated_contig_{v}"] = f"{carriers}/{len(rr)}"
                row[f"acquired_v5_carriers_{v}"] = f"{sum(1 for r in rr if v5_units(v, tier, r))}/{len(rr)}"
                row[f"acquired_v5_genes_contig_{v}"] = len({u for r in rr for u in v5_units(v, tier, r)})
                row[f"acquired_v5_genes_bin_509_{v}"] = len({u for r in rr for u in v5_units(v, tier, r, "bin")})
                for cat in CATEGORIES:
                    prefix = "acquired" if cat == "acquired" else cat
                    units = cur_sets[(v, tier, cat)]
                    contig_genes = {u for r in rr for u in units[r]}
                    bin_genes = {u for r in rr for u, (_c, b) in units[r].items() if b}
                    row[f"{prefix}_genes_contig_{v}"] = len(contig_genes)
                    row[f"{prefix}_genes_bin_509_{v}"] = len(bin_genes)
            trows.append(row)
    write_tsv(f"{out_dir}/table4_b_clean_density.tsv", tcols, trows)

    # second regression check: version B is untouched by v4/v5, so it must equal the B columns of e2714fd
    prev = S["previous_rebuild_dir"].rstrip("/")
    prev_t4 = {(r["host_group"], r["length_tier"]): r for r in rd(f"{prev}/table4_contig_rules.tsv")}
    prev_an = {(r["run_accession"], r["length_tier"]): r for r in rd(f"{prev}/by_animal.tsv")}
    problems = []
    for r in trows:
        p = prev_t4[(r["host_group"], r["length_tier"])]
        for q in quantities:
            if str(r[f"{q}_B"]) != p[f"{q}_B"]:
                problems.append(f"table4 {r['host_group']}/{r['length_tier']} {q}_B {r[f'{q}_B']} vs {p[f'{q}_B']}")
    for r in arows:
        p = prev_an[(r["run_accession"], r["length_tier"])]
        for q in ("acquired_genes_contig_B", "acquired_genes_bin_B", "kept_contigs_B", "kept_mb_B",
                  "v2_acquired_genes_contig_n_B"):
            if str(r[q]) != p[q]:
                problems.append(f"by_animal {r['run_accession']}/{r['length_tier']} {q} {r[q]} vs {p[q]}")
    if problems:
        msg = "B does not reproduce e2714fd:\n  " + "\n  ".join(problems[:20])
        if check:
            sys.exit(msg)
        print("WARNING: " + msg)
    else:
        print("regression check: B reproduces the B columns of e2714fd (table4 and by_animal, every tier)")

    # ---------- (d) the three-level table ------------------------------------------------------------
    LC_SET = {"resistome_acquired": "acquired", "resistome_intrinsic": "intrinsic",
              "resistome_species_intrinsic": "species_intrinsic"}
    reads = defaultdict(set)  # (host_group or None, category, level) -> genes
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        cat = LC_SET.get(r["gene_set"])
        if cat is None or r["host_group"] == "blank":
            continue
        for level in ("reads_unfiltered", "reads"):
            if r[level] == "1":
                reads[(r["host_group"], cat, level)].add(r["gene"])
                reads[(None, cat, level)].add(r["gene"])
    lcols = ["host_group", "animals_n", "gene_set", "length_tier", "length_tier_label",
             "reads_unfiltered", "reads", "reads_note"]
    for q in ["contigs", "bins_509"]:
        lcols += vcols(q)
    lcols += ["contigs_lost_B_clean_density", "bins_509_lost_B_clean_density", "note"]
    lrows = []
    for key, lab in HOSTS + [(None, ALL_ANIMALS)]:
        rr = [r for r in runs if key is None or animals[r][0] == key]
        for cat in ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]:
            for tier in tiers:
                row = {"host_group": lab, "animals_n": len(rr), "gene_set": cat, "length_tier": tier,
                       "length_tier_label": cr.tier_label(tier) if tier != ALL_TIERS
                       else "primary and short tier pooled (the published scope)",
                       "reads_unfiltered": len(reads[(key, cat, "reads_unfiltered")]) if cat != "biocide_metal"
                       else "NA",
                       "reads": len(reads[(key, cat, "reads")]) if cat != "biocide_metal" else "NA",
                       "reads_note": "the read level carries no contig, so it is identical in both versions "
                                     "and in both tiers" + ("" if cat != "biocide_metal"
                                                            else "; level_comparison has no biocide/metal gene set"),
                       "note": short_note if tier == SHORT_TIER else ""}
                sets_by_v, bins_by_v = {}, {}
                for v in versions:
                    units = cur_sets[(v, tier, cat)]
                    contig_genes = {u for r in rr for u in units[r]}
                    bin_genes = {u for r in rr for u, (_c, b) in units[r].items() if b}
                    sets_by_v[v] = contig_genes
                    bins_by_v[v] = bin_genes
                    row[f"contigs_{v}"] = len(contig_genes)
                    row[f"bins_509_{v}"] = len(bin_genes)
                row["contigs_lost_B_clean_density"] = j(sets_by_v["B"] - sets_by_v[CLEAN])
                row["bins_509_lost_B_clean_density"] = j(bins_by_v["B"] - bins_by_v[CLEAN])
                lrows.append(row)
    write_tsv(f"{out_dir}/level_comparison_b_clean_density.tsv", lcols, lrows)

    # ---------- (e) S10d in the two versions ------------------------------------------------------------
    load, host_of = {}, {}
    for r in rd(S["samples"]):
        if r["group"] != "sample":
            continue
        host = {"Mallard": MALLARD, "Nathusius bat": BAT}.get(r["host"])
        if host is None:
            continue
        host_of[r["run_accession"]] = host
        load[r["run_accession"]] = float(r["cell_equivalents"])
    for host, n in ((MALLARD, 13), (BAT, 18)):
        got = sum(1 for v in host_of.values() if v == host)
        if got != n:
            sys.exit(f"{host}: {got} animals in S1, expected {n}")
    low, high = float(S["load_low"]), float(S["load_high"])
    subsets = [("all animals", 0.0), (f"cell equivalents >= {low:g}", low),
               (f"cell equivalents >= {high:g}", high)]

    srows = []
    for v in versions:
        for tier in tiers:
            genes_of = {r: v5_units(v, tier, r) for r in host_of}
            block = []
            for subset, floor in subsets:
                m = sorted(r for r, h in host_of.items() if h == MALLARD and load[r] >= floor)
                b = sorted(r for r, h in host_of.items() if h == BAT and load[r] >= floor)
                lists = {"mallard_genes": j(set().union(*[genes_of[r] for r in m]) if m else set()),
                         "bat_genes": j(set().union(*[genes_of[r] for r in b]) if b else set())}
                a, c = sum(1 for r in m if genes_of[r]), sum(1 for r in b if genes_of[r])
                tab = (a, len(m) - a, c, len(b) - c)
                or_, lo, hi, corrected = st.odds_ratio_ci(*tab)
                block.append({
                    "version": v, "version_label": cr.version_label(v), "length_tier": tier,
                    "comparison_id": "1_acquired_v5_carriers",
                    "comparison": "Animals carrying at least one acquired resistance gene (acquired genes v5)",
                    "unit": "animals", "subset": subset, "test": "Fisher's exact test, two-sided",
                    "mallard_n": len(m), "bat_n": len(b),
                    "mallard_summary": f"{a}/{len(m)} ({100.0 * a / len(m):.1f}%)",
                    "bat_summary": f"{c}/{len(b)} ({100.0 * c / len(b):.1f}%)",
                    "mallard_value": st.fmt(100.0 * a / len(m), 1), "bat_value": st.fmt(100.0 * c / len(b), 1),
                    "statistic": "NA", "p_raw": st.fisher_exact(*tab),
                    "effect_measure": "odds ratio (mallard vs bat)",
                    "effect": st.fmt(or_), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi), **lists,
                    "note": ("; 0.5 added to every cell of the odds ratio (a cell was zero)" if corrected else "")
                            + (("; " if corrected else "") + short_note if tier == SHORT_TIER else "")})
                mv, bv = [len(genes_of[r]) for r in m], [len(genes_of[r]) for r in b]
                u, p, how = st.mann_whitney(mv, bv)
                d, dlo, dhi = st.cliffs_delta_ci(mv, bv)
                block.append({
                    "version": v, "version_label": cr.version_label(v), "length_tier": tier,
                    "comparison_id": "2_acquired_v5_genes_per_animal",
                    "comparison": "Distinct acquired resistance genes per animal (acquired genes v5)",
                    "unit": "genes per animal", "subset": subset,
                    "test": f"Mann-Whitney U, two-sided ({how})", "mallard_n": len(m), "bat_n": len(b),
                    "mallard_summary": st.med_range(mv, 1), "bat_summary": st.med_range(bv, 1),
                    "mallard_value": st.fmt(statistics.median(mv), 1),
                    "bat_value": st.fmt(statistics.median(bv), 1),
                    "statistic": f"{u:g}", "p_raw": p,
                    "effect_measure": "Cliff's delta (mallard vs bat)",
                    "effect": st.fmt(d), "ci_low": st.fmt(dlo), "ci_high": st.fmt(dhi), **lists,
                    "note": short_note if tier == SHORT_TIER else ""})
            # Holm within this version and tier: six rows, exactly as the published S10d is corrected
            for row, ph in zip(block, st.holm([r["p_raw"] for r in block])):
                row["p_holm_within_version"] = ph
            srows += block
    for row, ph in zip(srows, st.holm([r["p_raw"] for r in srows])):
        row["p_holm_whole_table"] = ph
    pub = {(r["comparison_id"], r["subset"]): r for r in orig_s10d}
    scols = ["version", "version_label", "length_tier", "comparison_id", "comparison", "unit", "subset", "test",
             "mallard_n", "bat_n", "mallard_summary", "bat_summary", "mallard_value", "bat_value", "statistic",
             "p_value", "p_holm_within_version", "p_holm_whole_table", "effect_measure", "effect", "ci_low",
             "ci_high", "published_p_value", "published_p_holm", "published_effect", "mallard_genes", "bat_genes",
             "note"]
    out_s10d = []
    for r in srows:
        p = pub.get((r["comparison_id"], r["subset"]), {})
        out_s10d.append(dict(r, p_value=st.fmt_p(r["p_raw"]),
                             p_holm_within_version=st.fmt_p(r["p_holm_within_version"]),
                             p_holm_whole_table=st.fmt_p(r["p_holm_whole_table"]),
                             published_p_value=p.get("p_value", "NA"),
                             published_p_holm=p.get("p_holm", "NA"),
                             published_effect=p.get("effect", "NA")))
    for r in out_s10d:
        r.pop("p_raw", None)
    write_tsv(f"{out_dir}/S10d_b_clean_density.tsv", scols, out_s10d)
    write_tsv(f"{sup_dir}/S10d_b_clean_density.tsv", scols, out_s10d)
    dictionary = [
        ("version", "Contig rules version (v5, 634b9b6): B (set B unfiltered) or B_clean_density (without the "
                    "contigs graded strong_by_density, >= 1.0 blank read per kb or two or more rules, and without "
                    "every contig of a bin the bin rule drops)."),
        ("version_label", "The version's label from the contig_rules config block."),
        ("length_tier", "primary (>= 1500 bp, the main result), short (500-1,499 bp, partial genes, not "
                        "blank-cleaned) or all_tiers (the two pooled, which is the published scope and the "
                        "regression check)."),
        ("comparison_id", "Stable identifier of the comparison; the same id appears once per version, tier and "
                          "load subset."),
        ("comparison", "What is compared between mallards and Nathusius' bats."),
        ("unit", "The unit each group value is in."),
        ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                   "equivalents (S1_samples.tsv cell_equivalents)."),
        ("test", "Fisher's exact test for the carrier proportion, Mann-Whitney U for the gene count, with how the "
                 "Mann-Whitney p was obtained."),
        ("mallard_n", "Mallards in the subset."),
        ("bat_n", "Nathusius' bats in the subset."),
        ("mallard_summary", "Mallards: carriers/n (%) for the proportion, median (min-max) for the gene count."),
        ("bat_summary", "Nathusius' bats, on the same basis."),
        ("mallard_value", "The single mallard figure tested."),
        ("bat_value", "The same figure for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats; NA for the Fisher rows."),
        ("p_value", "Two-sided p of the test in `test`, uncorrected."),
        ("p_holm_within_version", "Holm-Bonferroni adjusted p over the SIX rows of this version and tier - the "
                                  "correction the published S10d uses, and the one to read."),
        ("p_holm_whole_table", "Holm over all rows of this table, as an information column only: correcting a "
                               "version comparison over the versions being compared would weaken every row for a "
                               "reason that has nothing to do with the contig rules."),
        ("effect_measure", "The effect size in `effect`, oriented mallard against bat: above 1 (odds ratio) or "
                           "above 0 (Cliff's delta) means the mallards are higher."),
        ("effect", "Odds ratio, or Cliff's delta."),
        ("ci_low", "Lower bound of the 95% interval."),
        ("ci_high", "Upper bound of the same interval."),
        ("published_p_value", "The corresponding p of supplement/S10d_acquired_v5_comparisons.tsv; the version B / "
                              "all_tiers rows must reproduce it."),
        ("published_p_holm", "The published Holm-adjusted p, on the same basis."),
        ("published_effect", "The published effect size, on the same basis."),
        ("mallard_genes", "Distinct acquired gene units over the mallards of the subset, in this version and tier."),
        ("bat_genes", "The same for the bats."),
        ("note", "Anything that qualifies the row, including the short tier's missing blank evidence."),
    ]
    assert [c for c, _ in dictionary] == scols, "the S10d column dictionary must cover every column, in order"
    write_tsv(f"{out_dir}/S10d_b_clean_density_columns.tsv", ["column", "description"],
              [{"column": c, "description": d} for c, d in dictionary])
    write_tsv(f"{sup_dir}/S10d_b_clean_density_columns.tsv", ["column", "description"],
              [{"column": c, "description": d} for c, d in dictionary])

    # ---------- (f) the comparison table ---------------------------------------------------------------
    ccols = ["quantity", "category", "scope", "length_tier"] + vcols("value") + [
        f"difference_{CLEAN}_minus_B", "changed", "what_changed"]
    crows = []

    def add_cmp(quantity, category, scope, tier, values, what=""):
        vb, vc = values["B"], values[CLEAN]
        row = {"quantity": quantity, "category": category, "scope": scope, "length_tier": tier,
               "value_B": vb, f"value_{CLEAN}": vc}
        if isinstance(vb, (int, float)) and isinstance(vc, (int, float)):
            diff = vc - vb
            row[f"difference_{CLEAN}_minus_B"] = round(diff, 6) if isinstance(diff, float) else diff
        else:
            row[f"difference_{CLEAN}_minus_B"] = "same" if vb == vc else f"{vb} -> {vc}"
        row["changed"] = "yes" if str(vb) != str(vc) else "no"
        row["what_changed"] = what if row["changed"] == "yes" else ""
        crows.append(row)

    def lost(a, b):
        return "lost: " + j(a - b) if a - b else ""

    for key, lab in HOSTS + [(None, ALL_ANIMALS)]:
        rr = [r for r in runs if key is None or animals[r][0] == key]
        for tier in tiers:
            car = {v: [r for r in rr if v5_units(v, tier, r)] for v in versions}
            add_cmp("acquired v5 carriers", "acquired", lab, tier, {v: f"{len(car[v])}/{len(rr)}" for v in versions},
                    "carrier status lost: " + j(f"{animals[r][1]} ({r})" for r in set(car["B"]) - set(car[CLEAN])))
            gs = {v: {u for r in rr for u in v5_units(v, tier, r)} for v in versions}
            add_cmp("acquired v5 distinct genes, contig level", "acquired", lab, tier,
                    {v: len(gs[v]) for v in versions}, lost(gs["B"], gs[CLEAN]))
            gb = {v: {u for r in rr for u in v5_units(v, tier, r, "bin")} for v in versions}
            add_cmp("acquired v5 distinct genes, 509 bins", "acquired", lab, tier,
                    {v: len(gb[v]) for v in versions}, lost(gb["B"], gb[CLEAN]))
            car2 = {v: [r for r in rr if v2_units(v, tier, r)] for v in versions}
            add_cmp("Table 4 v2 carriers", "acquired", lab, tier, {v: f"{len(car2[v])}/{len(rr)}" for v in versions},
                    "carrier status lost: " + j(f"{animals[r][1]} ({r})" for r in set(car2["B"]) - set(car2[CLEAN])))
            for cat in CATEGORIES:
                for level, label in (("contig", "contig level"), ("bin", "509 bins")):
                    sets = {}
                    for v in versions:
                        units = cur_sets[(v, tier, cat)]
                        sets[v] = {u for r in rr for u, (_c, b) in units[r].items() if level == "contig" or b}
                    add_cmp(f"Table 4 {cat} distinct genes, {label}", cat, lab, tier,
                            {v: len(sets[v]) for v in versions}, lost(sets["B"], sets[CLEAN]))
            add_cmp("kept megabases (recomputed denominator)", "denominator", lab, tier,
                    {v: round(sum(kept_bp[(r, v, tier)] for r in rr) / 1e6, 3) for v in versions})
            add_cmp("kept contigs (recomputed denominator)", "denominator", lab, tier,
                    {v: sum(kept_contigs[(r, v, tier)] for r in rr) for v in versions})
    for tier in tiers:
        for cid in ("1_acquired_v5_carriers", "2_acquired_v5_genes_per_animal"):
            for subset, _floor in subsets:
                sel = {r["version"]: r for r in srows
                       if r["length_tier"] == tier and r["comparison_id"] == cid and r["subset"] == subset}
                add_cmp(f"S10d {cid} mallard", "S10d", subset, tier, {v: sel[v]["mallard_summary"] for v in versions})
                add_cmp(f"S10d {cid} bat", "S10d", subset, tier, {v: sel[v]["bat_summary"] for v in versions})
                add_cmp(f"S10d {cid} p (uncorrected)", "S10d", subset, tier,
                        {v: float(f"{sel[v]['p_raw']:.4g}") for v in versions})
                add_cmp(f"S10d {cid} Holm p (within version)", "S10d", subset, tier,
                        {v: float(f"{sel[v]['p_holm_within_version']:.4g}") for v in versions})
                add_cmp(f"S10d {cid} effect", "S10d", subset, tier, {v: sel[v]["effect"] for v in versions})
                add_cmp(f"S10d {cid} significant at Holm < 0.05", "S10d", subset, tier,
                        {v: "yes" if sel[v]["p_holm_within_version"] < 0.05 else "no" for v in versions})
                add_cmp(f"S10d {cid} direction (mallard higher)", "S10d", subset, tier,
                        {v: direction(sel[v]) for v in versions})

    # ---------- (g) the change summary ------------------------------------------------------------------
    primary = [r for r in crows if r["length_tier"] == PRIMARY_TIER]

    def ev(rows, empty):
        return "; ".join(f"{r['quantity']} [{r['scope']}]: {r['value_B']} -> {r[f'value_{CLEAN}']}"
                         + (f" ({r['what_changed']})" if r["what_changed"] else "") for r in rows) or empty

    def question(q, scope, rows, empty):
        moved = [r for r in rows if r["changed"] == "yes"]
        return {"question": q, "answer": "yes" if moved else "no", "scope": scope, "evidence": ev(moved, empty)}

    dir_rows = [r for r in primary if "direction" in r["quantity"]]
    sig_rows = [r for r in primary if "significant at Holm" in r["quantity"]]
    carrier_rows = [r for r in primary if r["quantity"] in ("acquired v5 carriers", "Table 4 v2 carriers")]
    gene_rows = [r for r in primary if "distinct genes" in r["quantity"]]
    lost_units = sorted({f"{r['sample_id']} ({r['run_accession']}): {g}" for r in arows
                         if r["length_tier"] == PRIMARY_TIER for g in r["genes_lost_B_clean_density"].split(";") if g})
    qcols = ["question", "answer", "scope", "evidence"]
    qrows = [
        question("Does any direction change (mallard vs bat)?", "primary tier, S10d, 6 rows", dir_rows,
                 f"all {len(dir_rows)} direction rows identical in B and B-clean-density"),
        question("Does any significance change (Holm < 0.05 within version)?", "primary tier, S10d, 6 rows",
                 sig_rows, f"all {len(sig_rows)} Holm verdicts identical in B and B-clean-density"),
        {"question": "Does any named finding change (an animal loses an acquired gene unit)?",
         "answer": "yes" if lost_units else "no", "scope": "primary tier, acquired genes v5, per animal",
         "evidence": "; ".join(lost_units) or "no animal loses an acquired gene unit"},
        question("Does any carrier change (an animal gains or loses carrier status)?",
                 "primary tier, v5 and Table 4 v2, all host groups", carrier_rows,
                 f"all {len(carrier_rows)} carrier rows identical in B and B-clean-density"),
        question("Does any host-group gene count change (any category, contig or 509-bin level)?",
                 "primary tier, Table 4 categories and acquired v5, all host groups", gene_rows,
                 f"all {len(gene_rows)} gene-count rows identical in B and B-clean-density"),
    ]
    for cat in ("intrinsic", "biocide_metal", "species_intrinsic", "acquired"):
        rows = [r for r in gene_rows if r["scope"] == MALLARD and r["category"] == cat
                and r["quantity"].startswith("Table 4")]
        qrows.append(question(f"Do the mallard {cat} counts change?", "primary tier, Mallard, Table 4, contig and "
                              "509-bin level", rows,
                              "same in both versions: " + "; ".join(f"{r['quantity']} {r['value_B']}" for r in rows)))
    pub_all = {r["host_group"]: r for r in trows if r["length_tier"] == ALL_TIERS}
    prim_all = {r["host_group"]: r for r in trows if r["length_tier"] == PRIMARY_TIER}
    floor_moves = [f"{h}: v5 carriers {pub_all[h]['acquired_v5_carriers_B']} -> "
                   f"{prim_all[h]['acquired_v5_carriers_B']}, genes "
                   f"{pub_all[h]['acquired_v5_genes_contig_B']} -> {prim_all[h]['acquired_v5_genes_contig_B']}"
                   for h in pub_all
                   if (pub_all[h]["acquired_v5_carriers_B"] != prim_all[h]["acquired_v5_carriers_B"]
                       or pub_all[h]["acquired_v5_genes_contig_B"] != prim_all[h]["acquired_v5_genes_contig_B"])]
    qrows.append({"question": "Does the 1.5 kb floor alone (B, published scope -> primary tier) change anything?",
                  "answer": "no" if not floor_moves else "yes", "scope": "version B, all host groups",
                  "evidence": "; ".join(floor_moves) or "the published scope and the primary tier agree in B"})
    write_tsv(f"{out_dir}/change_summary.tsv", qcols, qrows)
    # the same answers as the closing lines of the one comparison table
    for q in qrows:
        crows.append({"quantity": "CHANGE: " + q["question"], "category": "change summary", "scope": q["scope"],
                      "length_tier": ALL_TIERS if "floor" in q["question"] else PRIMARY_TIER,
                      "value_B": "", f"value_{CLEAN}": "", f"difference_{CLEAN}_minus_B": "",
                      "changed": q["answer"], "what_changed": q["evidence"]})
    write_tsv(f"{out_dir}/comparison.tsv", ccols, crows)

    # ---------- (h) the flagged contigs that carry an acquired gene ---------------------------------------
    review = cr.acquired_review_contigs()
    fcols = ["run_accession", "sample_id", "host", "contig", "contig_bp", "length_tier", "kraken2_genus", "bin",
             "in_analysis_bin", f"bin_kept_{CLEAN}", "acquired_genes", "grade", "blank_reads_per_kb",
             "density_grade", "flagged_by", "blank_read_total", "blank_kmer_share", "kept_B", f"kept_{CLEAN}",
             "gene_still_called_in_B_clean_density", "note"]
    frows = []
    for r in review:
        run, contig = r["run_accession"], r["contig"]
        bp = int(r["contig_bp"])
        tier = cr.length_tier(bp)
        keep = {v: keep_in(v, run, contig, r["contig_domain"], bp, tier) for v in versions}
        still = []
        for u in [u for u in r["acquired_genes"].split(";") if u]:
            if keep[CLEAN]:
                still.append(f"{u}: contig kept")
            else:
                still.append(f"{u}: {'still called' if acq[(CLEAN, PRIMARY_TIER)].get((run, u)) else 'lost'}")
        frows.append({
            "run_accession": run, "sample_id": r["sample_id"], "host": r["host"], "contig": contig,
            "contig_bp": bp, "length_tier": tier, "kraken2_genus": r["kraken2_genus"], "bin": r["bin"],
            "in_analysis_bin": r["in_analysis_bin"],
            f"bin_kept_{CLEAN}": "yes" if r["bin"] in ("", "NA") or cr.keep_bin(CLEAN, r["bin"]) else "no",
            "acquired_genes": r["acquired_genes"], "grade": r["grade"],
            "blank_reads_per_kb": f"{cr.blank_reads_per_kb(run, contig):.3f}",
            "density_grade": cr.density_grade(run, contig), "flagged_by": r["flagged_by"],
            "blank_read_total": r["blank_read_total"], "blank_kmer_share": r["blank_kmer_share"],
            "kept_B": "yes" if keep["B"] else "no", f"kept_{CLEAN}": "yes" if keep[CLEAN] else "no",
            "gene_still_called_in_B_clean_density": "; ".join(still),
            "note": "review list: this contig is never excluded without the author's confirmation "
                    "(contig_rules.acquired_review)"})
    write_tsv(f"{out_dir}/flagged_acquired_contigs.tsv", fcols, frows)

    # ---------- (i) gene units that exist only below 1.5 kb -------------------------------------------------
    ocols = ["host_group", "run_accession", "sample_id", "gene_unit", "class", "instrument", "rule",
             "supporting_databases", "contigs", "contig_bp", "in_primary_tier", "in_short_tier", "note"]
    orows = []
    for run in runs:
        host, sid = animals[run]
        for instrument, prim, short in (("acquired v5", v5_units("B", PRIMARY_TIER, run),
                                         v5_units("B", SHORT_TIER, run)),
                                        ("Table 4 v2", v2_units("B", PRIMARY_TIER, run),
                                         v2_units("B", SHORT_TIER, run))):
            for unit in sorted(short - prim, key=str.lower):
                if instrument == "acquired v5":
                    e = acq[("B", SHORT_TIER)][(run, unit)]
                    contigs, rule, dbs = e["contigs"], e["rule"], ",".join(e["dbs"])
                else:
                    contigs = cur_sets[("B", SHORT_TIER, "acquired")][run][unit][0]
                    rule, dbs = "curated headline acquired call", ""
                orows.append({
                    "host_group": host_label[host], "run_accession": run, "sample_id": sid, "gene_unit": unit,
                    "class": j(cls_of[unit]), "instrument": instrument, "rule": rule,
                    "supporting_databases": dbs,
                    "contigs": ";".join(sorted(contigs, key=str.lower)),
                    "contig_bp": ";".join(str(contig_bp[(run, c)])
                                          for c in sorted(contigs, key=str.lower)),
                    "in_primary_tier": "no", "in_short_tier": "yes",
                    "note": "partial gene on a short contig; " + short_note})
    write_tsv(f"{out_dir}/short_tier_only_genes.tsv", ocols, orows)

    # ---------- (j) the definitions this run used ------------------------------------------------------------
    vcols2 = ["version_id", "label", "contig_set", "length_tier", "partial_genes", "drops_grades",
              "blank_cleaned", "bins_dropped", "note"]
    vrows = []
    for tier in (PRIMARY_TIER, SHORT_TIER):
        for row in cr.version_rows(tier):
            if row["version_id"] not in versions:
                continue
            note = row["note"] + ("; " if row["note"] else "") + ("bin rule applied (v5): its bins' contigs are "
                                                                  "removed at the contig level too"
                                                                  if row["version_id"] == CLEAN else "")
            vrows.append(dict(row, bins_dropped=j(rule_dropped_bins) if row["version_id"] == CLEAN else "",
                              note=note))
    write_tsv(f"{out_dir}/versions.tsv", vcols2, vrows)

    print("bins dropped by the bin rule:", j(rule_dropped_bins) or "none")
    print("unmapped database names:", j(unmapped) or "none")
    for q in qrows:
        print(f"{q['question']} {q['answer'].upper()} - {q['evidence']}")


def direction(row):
    """`mallard higher`, `bat higher` or `equal`, from the effect size of an S10d row."""
    try:
        effect = float(row["effect"])
    except (TypeError, ValueError):
        return "undefined"
    neutral = 1.0 if row["effect_measure"].startswith("odds ratio") else 0.0
    if effect > neutral:
        return "mallard higher"
    if effect < neutral:
        return "bat higher"
    return "equal"


if __name__ == "__main__":
    main()
