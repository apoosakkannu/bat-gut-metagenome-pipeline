"""Resistance gene calls on the Erwiniaceae-related bins of the bats, under the published final rules.

Follow-up to e785f7f / ec067ba (docs/erwiniaceae_cross_check). Item 1 of the request: for every bin of T1a that
is also one of the 508 analysis bins, list the resistance gene calls that sit on that bin's contigs, with the
database, identity, coverage, the acquired verdict of the published rule, the contig length and the contig's
geNomad plasmid/chromosome call.

Nothing is re-searched, no call and no rule is changed, no existing table is overwritten and the public bat run
is neither read nor written. Every number is read from tables that are already committed:

  results/stage3c_assembly{,_blackbird,_nathusius_bat,_wood_pigeon}/hits_card_internal.tsv
                                   the per-contig hit tables - database, gene, identity, coverage, contig
                                   length, geNomad plasmid/chromosome/virus scores and call
  results/resistome_curated/hits.tsv  the ResFinder/MEGARes route and the curation category of every call
  config/megares_curation.tsv, config/card_aliases.tsv   the gene-unit curation
  supplement/S4_bins_508.tsv       the 508 analysis bins (analysis_set = yes AND bacterial = yes)
  supplement/S6e_bat_panel_origin_final.tsv   the only committed table with mobile-element-within-a-flank
                                   evidence; it covers the bat panel genes only
  docs/erwiniaceae_cross_check/T1a_T2_bins_gtdb_silva_ani.tsv   the 36 bins of item 1a
  results/stage3m_binning/{analysis/,}runs/*/refined_bins/*.fa  contig -> bin membership

The rule, unchanged
-------------------
The acquired verdict is the version 5 rule of acquired_genes_v3.py as rebuilt by resistome_b_clean_density.py
(02a2e88) under contig rules v5 (634b9b6), at version `B_clean_density` and the `primary` tier (>= 1.5 kb),
which is the published final rule:

  1. CARD present on a kept contig of the gene unit, on a headline curation row, best CARD identity >= 80 %
     -> acquired, rule "CARD >= 80% identity".
  2. CARD absent, at least two of ResFinder / AMRFinderPlus / MEGARes / SARG on kept contigs
     -> acquired, rule "CARD absent, >= 2 of 4 databases".
  3. Otherwise not counted; the reason is recorded (card_below80, card_nonheadline, single_database, excluded).

The origin check is the curation itself: only gene units whose curation category is `acquired` can be counted,
and a CARD call on a non-headline curation row disqualifies the unit (`card_nonheadline`). The other three
categories - `intrinsic`, `species_intrinsic`, `biocide_metal` - are reported beside the acquired calls as
counts, never pooled into them. `mphb` is the one excluded unit, as in version 5.

The verdict is a property of the (animal, gene unit) pair, not of a single contig: it is computed over the
animal's whole kept contig set exactly as the published script does, and then attached to each call row of that
unit. Rows on contigs of this bin alone can therefore not be used to re-derive the verdict.

Blank cleaning. `B_clean_density` already removes the density-graded blank-similar contigs and every contig of a
bin the bin rule drops. The read-level blank removal (e0b2b41) changes only per-cell measures; the resistome is
counted over gene units and contigs and never divides by cells, so the cleaned and unfiltered runs give the same
calls. `--check` proves it by rebuilding both.

Regression check (`--check`, fatal): the acquired gene units this script derives per animal at
(B_clean_density, primary) must equal docs/resistome_b_clean_density/animal_genes.tsv column
`in_acquired_set_B_clean_density`, with the same rule and the same supporting databases.

Outputs (OUT_DIR, mirrored to DOCS_DIR)
  T6a_resistance_calls_on_erwiniaceae_bins.tsv  one row per bin / contig / database / gene call
  T6b_resistance_per_bin.tsv                    per bin: calls, units, acquired units, classes
  T6c_resistance_per_genus.tsv                  the same per GTDB genus and for the 34 bins together
  T6d_acquired_units_with_hosts.tsv             every acquired unit on these bins, with animal and host group
  T6e_other_enterobacterales_bat_bins.tsv       the comparison set: the other Enterobacterales bins of the bats
  T6f_bins_with_and_without_acquired.tsv        bins with / without an acquired gene, both groups
  columns_T6.tsv                                column dictionary

usage: erwiniaceae_resistance_on_bins.py @<settings json> <out dir> <docs dir> [--check]
"""
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules, PRIMARY_TIER, VERSION_B_CLEAN_DENSITY  # noqa: E402
from contig_domain_common import contig_domains  # noqa: E402
from resistome_curation_common import Curation  # noqa: E402

csv.field_size_limit(10**9)

OTHER_DBS = ["ResFinder", "AMRFinderPlus", "MEGARes", "SARG"]
DBS = ["CARD"] + OTHER_DBS
CARD_FLOOR = 80.0
CATEGORIES = ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]
CLEAN = VERSION_B_CLEAN_DENSITY
N_BINS, N_ALL_BINS, N_ANIMALS = 509, 538, 60
MOBILE_FLANK_BP = 5000
BAT = "nathusius_bat"
EXTRA_GENUS = "Pseudomonas_E"
G_T1A = "T1a Erwiniaceae-related"
G_OTHER = "other Enterobacterales (bats)"
G_EXTRA = "Pseudomonas_E (bats), requested separately"


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs, sep=";"):
    return sep.join(sorted(set(x for x in xs if x), key=str.lower))


def write_tsv(paths, cols, rows):
    for target in paths:
        os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {' and '.join(paths)} ({len(rows)} rows)")


def num(x, nd=2):
    try:
        return f"{float(x):.{nd}f}"
    except (TypeError, ValueError):
        return ""


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    check = "--check" in sys.argv
    settings_arg, out_dir, docs_dir = args[0], args[1], args[2]
    S = json.load(open(settings_arg.lstrip("@")))
    res = S["results"].rstrip("/")
    cr = ContigRules(S["contig_rules"])

    # ---------- animals ---------------------------------------------------------------------------
    animals = {}
    for r in rd(f"{res}/level_comparison/genes.tsv"):
        if r["host_group"] != "blank":
            animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
    if len(animals) != N_ANIMALS:
        sys.exit(f"expected {N_ANIMALS} animals, found {len(animals)}")

    # ---------- the bins --------------------------------------------------------------------------
    s4 = {r["bin_id"]: r for r in rd(S["bins_508"])}
    set508 = {b for b, r in s4.items() if r["analysis_set"] == "yes" and r["bacterial"] == "yes"}
    if len(set508) != 508:
        sys.exit(f"expected 508 analysis bins, found {len(set508)}")
    t1a = [r for r in rd(S["t1a"])]
    target = [r["bin_id"] for r in t1a if r["bin_id"] in set508]
    dropped_t1a = [r["bin_id"] for r in t1a if r["bin_id"] not in set508]
    target_set = set(target)
    # the comparison set: the other Enterobacterales bins of the bats, in the 508
    others = sorted(b for b in set508
                    if s4[b]["host_group"] == BAT and s4[b]["gtdb_order"] == "Enterobacterales"
                    and b not in target_set)
    # The request names "Pseudomonas_E 2" among the seven genera. T1a has no Pseudomonas_E - its two
    # remaining bins are Rosenbergiella, which is Erwiniaceae and Pseudomonas_E is not. Both bins exist, so
    # the Pseudomonas_E bins of the bats are reported as a third, separately labelled group rather than
    # folded into either set.
    extra = sorted(b for b in set508
                   if s4[b]["host_group"] == BAT and s4[b]["gtdb_genus"] == EXTRA_GENUS
                   and b not in target_set and b not in set(others))

    bins509 = cr.analysis_bin_ids()
    if len(bins509) != N_BINS:
        sys.exit(f"expected {N_BINS} analysis bins (contig rules), found {len(bins509)}")
    bin_of = {}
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
    # contigs of the bins we report on
    report_bins = target + others + extra
    contigs_of_bin = defaultdict(set)
    for (run, contig), b in bin_of.items():
        if b in target_set or b in set(others):
            contigs_of_bin[b].add((run, contig))

    # ---------- the call set, exactly as resistome_b_clean_density.py builds it --------------------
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

    calls = defaultdict(lambda: defaultdict(dict))     # (run, unit)[db] = {contig -> best CARD identity or None}
    cls_of = defaultdict(set)
    card_nonheadline, resfinder_only = set(), set()
    curated = {c: defaultdict(lambda: defaultdict(set)) for c in CATEGORIES}
    # evidence[(run, contig, db, unit)] = list of detail dicts, for the per-call rows
    evidence = defaultdict(list)
    cat_of_unit = {}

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
        if cat:
            cat_of_unit[r["gene_unit"]] = cat
            db = "MEGARes" if r["database"] == "megares4" else "ResFinder"
            evidence[(run, r["contig"], db, r["gene_unit"])].append(
                {"gene": r["gene"], "gene_key": r["gene_key"], "source_database": r["database"],
                 "class": r["class"], "category": cat, "headline": r["curated_headline"],
                 "identity": "", "coverage": "", "start": "", "end": "", "strand": "",
                 "reference": "", "contig_length": "", "plasmid_score": "", "chromosome_score": "",
                 "genomad_call": "", "megares_group": r.get("megares_group", "")})

    pending, seen = [], set()
    hit_rows = {}          # (run, contig) -> geNomad / length, from the per-contig tables
    for suffix in S["stage3c_sets"]:
        for r in rd(f"{res}/stage3c_assembly{suffix}/hits_card_internal.tsv"):
            run, contig = r["run_accession"], r["contig"]
            if run not in animals:
                continue
            hit_rows.setdefault((run, contig), {
                "contig_length": r["contig_length"], "plasmid_score": r["plasmid_score"],
                "chromosome_score": r["chromosome_score"], "virus_score": r["virus_score"],
                "genomad_call": r["genomad_call"], "taxon": r["taxon"], "taxon_rank": r["taxon_rank"]})
            if r["main"] != "1":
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
            cat_of_unit[unit] = cat
            detail = {"gene": r["gene"], "gene_key": r["gene_key"], "source_database": r["database"],
                      "class": r["class"], "category": cat, "headline": "1" if headline else "0",
                      "identity": r["identity"], "coverage": r["coverage"], "start": r["start"],
                      "end": r["end"], "strand": r["strand"], "reference": r["reference"],
                      "contig_length": r["contig_length"], "plasmid_score": r["plasmid_score"],
                      "chromosome_score": r["chromosome_score"], "genomad_call": r["genomad_call"],
                      "megares_group": ""}
            evidence[(run, contig, db, unit)].append(detail)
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
    for db, r in pending:
        if r["gene_key"] in resfinder_only:
            calls[(r["run_accession"], r["gene_key"])][db].setdefault(r["contig"], None)
            cls_of[r["gene_key"]].update(c for c in r["class"].split(";") if c)
            cat_of_unit.setdefault(r["gene_key"], "acquired")
            evidence[(r["run_accession"], r["contig"], db, r["gene_key"])].append(
                {"gene": r["gene"], "gene_key": r["gene_key"], "source_database": r["database"],
                 "class": r["class"], "category": "acquired", "headline": "1",
                 "identity": r["identity"], "coverage": r["coverage"], "start": r["start"],
                 "end": r["end"], "strand": r["strand"], "reference": r["reference"],
                 "contig_length": r["contig_length"], "plasmid_score": r["plasmid_score"],
                 "chromosome_score": r["chromosome_score"], "genomad_call": r["genomad_call"],
                 "megares_group": ""})
    exclude = set(S["exclude_units"])

    # ---------- contig lengths, domains, the version filter ---------------------------------------
    wanted = {(run, c) for (run, _), d in calls.items() for cs in d.values() for c in cs}
    wanted |= {(run, c) for cat in CATEGORIES for run, units in curated[cat].items()
               for cs in units.values() for c in cs}
    wanted |= {(run, c) for (run, c, _db, _u) in evidence}
    wanted |= {rc for b in report_bins for rc in contigs_of_bin[b]}
    contig_bp, contig_dom = {}, {}
    for run in sorted(animals):
        asm = S["assembly_dir"].rstrip("/")
        for contig, (dom, _group, _name, _taxid, bp) in contig_domains(asm, run).items():
            if (run, contig) in wanted:
                contig_bp[(run, contig)] = bp
                contig_dom[(run, contig)] = dom
    missing = [k for k in wanted if k not in contig_bp]
    if missing:
        sys.exit(f"{len(missing)} contigs have no assembly length, e.g. {sorted(missing)[:3]}")

    def keeps(run, contig):
        """Does B_clean_density keep this contig in the primary tier?"""
        bp, dom = contig_bp[(run, contig)], contig_dom[(run, contig)]
        if cr.length_tier(bp) != PRIMARY_TIER:
            return False
        return cr.keep_contig_in_version(CLEAN, run, contig, dom, bp,
                                         any_bin_of.get((run, contig), ""), PRIMARY_TIER)

    # ---------- the version 5 rule at (B_clean_density, primary) ----------------------------------
    verdict = {}          # (run, unit) -> dict(counted, rule, dbs, contigs, reason)
    for (run, unit), d in calls.items():
        present = {}
        for db, contigs in d.items():
            good = {c: i for c, i in contigs.items() if keeps(run, c)}
            if good:
                present[db] = good
        if not present:
            verdict[(run, unit)] = {"counted": False, "rule": "", "dbs": [], "contigs": set(),
                                    "reason": "no kept contig in the primary tier"}
            continue
        if "CARD" in present:
            if (run, unit) in card_nonheadline:
                verdict[(run, unit)] = {"counted": False, "rule": "", "dbs": [x for x in DBS if x in present],
                                        "contigs": set(), "reason": "card_nonheadline"}
                continue
            best = max(i for i in present["CARD"].values() if i is not None)
            if best < CARD_FLOOR:
                verdict[(run, unit)] = {"counted": False, "rule": "", "dbs": [x for x in DBS if x in present],
                                        "contigs": set(),
                                        "reason": f"card_below80 (best CARD identity {best:.2f} %)"}
                continue
            rule = "CARD >= 80% identity"
            contigs = {c for c, i in present["CARD"].items() if i is not None and i >= CARD_FLOOR}
            dbs = [x for x in DBS if x in present]
        else:
            dbs = [x for x in OTHER_DBS if x in present]
            if len(dbs) < 2:
                verdict[(run, unit)] = {"counted": False, "rule": "", "dbs": dbs, "contigs": set(),
                                        "reason": "single_database"}
                continue
            rule = "CARD absent, >= 2 of 4 databases"
            contigs = set().union(*[set(present[x]) for x in dbs])
        if unit in exclude:
            verdict[(run, unit)] = {"counted": False, "rule": rule, "dbs": dbs, "contigs": set(),
                                    "reason": "excluded from version 5 (mphb)"}
            continue
        verdict[(run, unit)] = {"counted": True, "rule": rule, "dbs": dbs, "contigs": contigs, "reason": ""}

    # ---------- the regression check --------------------------------------------------------------
    if check:
        want = {}
        for r in rd(S["published_animal_genes"]):
            if r["length_tier"] != PRIMARY_TIER or r["in_acquired_set_B_clean_density"] != "1":
                continue
            want[(r["run_accession"], r["gene_unit"])] = (r["rule_B_clean_density"],
                                                          r["supporting_databases_B_clean_density"])
        got = {k: (v["rule"], ",".join(v["dbs"])) for k, v in verdict.items() if v["counted"]}
        if got != want:
            only_got = sorted(set(got) - set(want))
            only_want = sorted(set(want) - set(got))
            bad = sorted(k for k in set(got) & set(want) if got[k] != want[k])
            sys.exit(f"regression check FAILED: {len(only_got)} extra {only_got[:5]}, "
                     f"{len(only_want)} missing {only_want[:5]}, {len(bad)} differing {bad[:5]}")
        print(f"regression check: {len(got)} acquired (animal, gene unit) pairs at "
              f"({CLEAN}, {PRIMARY_TIER}) reproduce animal_genes.tsv exactly")

    # ---------- the committed mobile-element evidence ---------------------------------------------
    mobile = {}
    for r in rd(S["panel_origin"]):
        if not r["contig"]:
            continue
        mobile[(r["run_accession"], r["contig"])] = r
    mobile_bins = set()
    for (run, contig) in mobile:
        if (run, contig) in bin_of:
            mobile_bins.add(bin_of[(run, contig)])

    # ---------- T6a: one row per bin / contig / database / call -----------------------------------
    def bin_fields(b):
        r, t = s4[b], t1a_by_bin.get(b)
        return {"bin_id": b, "run_accession": r["run_accession"], "sample_id": r["sample_id"],
                "host": r["host"], "host_group": r["host_group"],
                "gtdb_genus": r["gtdb_genus"], "gtdb_species": r["gtdb_species"],
                "gtdb_family": r["gtdb_family"], "gtdb_order": r["gtdb_order"],
                "ncbi_family_of_genus": (t or {}).get("ncbi_family_of_genus", ""),
                "bin_group": G_T1A if b in target_set
                             else (G_EXTRA if b in set(extra) else G_OTHER)}

    t1a_by_bin = {r["bin_id"]: r for r in t1a}

    a_cols = ["bin_group", "bin_id", "run_accession", "sample_id", "host", "host_group", "gtdb_genus",
              "gtdb_species", "gtdb_family", "gtdb_order", "ncbi_family_of_genus", "contig",
              "contig_length_bp", "length_tier", "kept_in_B_clean_density", "contig_taxon",
              "genomad_call", "plasmid_score", "chromosome_score", "plasmid_or_chromosome",
              "database", "source_database", "gene", "gene_key", "gene_unit", "curation_category",
              "curated_headline", "class", "identity_pct", "coverage_pct", "start", "end", "strand",
              "reference", "acquired_rule", "counted_as_acquired", "not_counted_reason",
              "supporting_databases_of_unit", "unit_is_card_alone", "mobile_element_genes_n",
              "nearest_mobile_element_bp", "mobile_element_within_5kb", "mobile_element_source"]
    a_rows = []
    for b in report_bins:
        bf = bin_fields(b)
        for (run, contig) in sorted(contigs_of_bin[b], key=lambda x: x[1]):
            bp = contig_bp[(run, contig)]
            tier = cr.length_tier(bp) or "below 500 bp"
            kept = keeps(run, contig)
            hr = hit_rows.get((run, contig), {})
            ps, cs_ = hr.get("plasmid_score", ""), hr.get("chromosome_score", "")
            gcall = hr.get("genomad_call", "")
            if gcall:
                poc = gcall
            elif ps and cs_:
                poc = "plasmid" if float(ps) > float(cs_) else "chromosome"
            else:
                poc = "not called"
            mob = mobile.get((run, contig))
            for (r2, c2, db, unit), details in evidence.items():
                if (r2, c2) != (run, contig):
                    continue
                v = verdict.get((run, unit))
                for d in details:
                    a_rows.append({
                        **bf, "contig": contig, "contig_length_bp": bp, "length_tier": tier,
                        "kept_in_B_clean_density": "yes" if kept else "no",
                        "contig_taxon": hr.get("taxon", ""), "genomad_call": gcall,
                        "plasmid_score": num(ps, 4), "chromosome_score": num(cs_, 4),
                        "plasmid_or_chromosome": poc,
                        "database": db, "source_database": d["source_database"], "gene": d["gene"],
                        "gene_key": d["gene_key"], "gene_unit": unit,
                        "curation_category": d["category"], "curated_headline": d["headline"],
                        "class": d["class"] or j(cls_of.get(unit, ()), ";"),
                        "identity_pct": num(d["identity"]), "coverage_pct": num(d["coverage"]),
                        "start": d["start"], "end": d["end"], "strand": d["strand"],
                        "reference": d["reference"],
                        "acquired_rule": (v or {}).get("rule", "") if d["category"] == "acquired" else
                                         "not an acquired-category gene unit",
                        "counted_as_acquired": ("yes" if v and v["counted"] else "no")
                                               if d["category"] == "acquired" else "no",
                        "not_counted_reason": (v or {}).get("reason", "") if d["category"] == "acquired" else "",
                        "supporting_databases_of_unit": ",".join((v or {}).get("dbs", ())),
                        "unit_is_card_alone": "yes" if v and v["counted"] and v["dbs"] == ["CARD"] else "no",
                        "mobile_element_genes_n": (mob or {}).get("mobile_element_genes_n", ""),
                        "nearest_mobile_element_bp": (mob or {}).get("nearest_mobile_element_bp", ""),
                        "mobile_element_within_5kb": (
                            "" if mob is None else
                            ("yes" if (mob["nearest_mobile_element_bp"] or "").strip() not in ("", "NA")
                             and float(mob["nearest_mobile_element_bp"]) <= MOBILE_FLANK_BP else "no")),
                        "mobile_element_source": "S6e_bat_panel_origin_final.tsv" if mob else
                                                 "no committed table covers this contig",
                    })
    a_rows.sort(key=lambda r: (r["bin_group"], r["gtdb_genus"], r["bin_id"], r["contig"],
                               r["gene_unit"], r["database"]))
    write_tsv([f"{out_dir}/T6a_resistance_calls_on_erwiniaceae_bins.tsv",
               f"{docs_dir}/T6a_resistance_calls_on_erwiniaceae_bins.tsv"], a_cols, a_rows)

    # ---------- T6b: per bin ----------------------------------------------------------------------
    by_bin = defaultdict(list)
    for r in a_rows:
        by_bin[r["bin_id"]].append(r)

    def unit_rows(rows, cat=None, kept_only=True):
        out = defaultdict(set)
        for r in rows:
            if kept_only and r["kept_in_B_clean_density"] != "yes":
                continue
            if cat and r["curation_category"] != cat:
                continue
            out[r["gene_unit"]].add(r["database"])
        return out

    b_cols = ["bin_group", "bin_id", "gtdb_genus", "gtdb_species", "sample_id", "host", "host_group",
              "bin_contigs", "bin_contigs_kept_primary", "calls_total", "calls_on_kept_contigs",
              "gene_units_total", "gene_units_acquired_category", "acquired_units_counted",
              "acquired_units_card_alone", "acquired_units_card_plus_support",
              "acquired_units_two_database_rule", "acquired_gene_units", "acquired_classes",
              "acquired_not_counted_units", "acquired_not_counted_reasons",
              "intrinsic_units", "species_intrinsic_units", "biocide_metal_units",
              "all_classes", "has_acquired_gene"]
    b_rows = []
    for b in report_bins:
        rows = by_bin.get(b, [])
        bf = bin_fields(b)
        kept_rows = [r for r in rows if r["kept_in_B_clean_density"] == "yes"]
        acq_units = sorted({r["gene_unit"] for r in kept_rows
                            if r["counted_as_acquired"] == "yes"}, key=str.lower)
        card_alone = sorted({r["gene_unit"] for r in kept_rows if r["unit_is_card_alone"] == "yes"},
                            key=str.lower)
        rule1 = sorted({r["gene_unit"] for r in kept_rows if r["counted_as_acquired"] == "yes"
                        and r["acquired_rule"] == "CARD >= 80% identity"}, key=str.lower)
        rule2 = sorted({r["gene_unit"] for r in kept_rows if r["counted_as_acquired"] == "yes"
                        and r["acquired_rule"] == "CARD absent, >= 2 of 4 databases"}, key=str.lower)
        notc = {}
        for r in kept_rows:
            if r["curation_category"] == "acquired" and r["counted_as_acquired"] == "no":
                notc[r["gene_unit"]] = r["not_counted_reason"]
        b_rows.append({
            "bin_group": bf["bin_group"], "bin_id": b, "gtdb_genus": bf["gtdb_genus"],
            "gtdb_species": bf["gtdb_species"], "sample_id": bf["sample_id"], "host": bf["host"],
            "host_group": bf["host_group"],
            "bin_contigs": len(contigs_of_bin[b]),
            "bin_contigs_kept_primary": sum(1 for rc in contigs_of_bin[b] if keeps(*rc)),
            "calls_total": len(rows), "calls_on_kept_contigs": len(kept_rows),
            "gene_units_total": len({r["gene_unit"] for r in kept_rows}),
            "gene_units_acquired_category": len(unit_rows(rows, "acquired")),
            "acquired_units_counted": len(acq_units),
            "acquired_units_card_alone": len(card_alone),
            "acquired_units_card_plus_support": len([u for u in rule1 if u not in card_alone]),
            "acquired_units_two_database_rule": len(rule2),
            "acquired_gene_units": j(acq_units, ";"),
            "acquired_classes": j((c for r in kept_rows if r["counted_as_acquired"] == "yes"
                                   for c in r["class"].split(";")), ";"),
            "acquired_not_counted_units": j(notc, ";"),
            "acquired_not_counted_reasons": j((f"{u}: {w}" for u, w in notc.items()), "; "),
            "intrinsic_units": j(unit_rows(rows, "intrinsic"), ";"),
            "species_intrinsic_units": j(unit_rows(rows, "species_intrinsic"), ";"),
            "biocide_metal_units": len(unit_rows(rows, "biocide_metal")),
            "all_classes": j((c for r in kept_rows for c in r["class"].split(";")), ";"),
            "has_acquired_gene": "yes" if acq_units else "no"})
    write_tsv([f"{out_dir}/T6b_resistance_per_bin.tsv", f"{docs_dir}/T6b_resistance_per_bin.tsv"],
              b_cols, b_rows)

    # ---------- T6c: per genus --------------------------------------------------------------------
    c_cols = ["group", "gtdb_genus", "bins", "bins_with_acquired_gene", "bins_without_acquired_gene",
              "calls_on_kept_contigs", "gene_units", "acquired_category_units", "acquired_units_counted",
              "acquired_units_card_alone", "acquired_units_two_database_rule",
              "distinct_acquired_gene_units", "acquired_classes", "all_classes"]
    c_rows = []

    def summarise(label, genus, bins):
        rows = [r for b in bins for r in by_bin.get(b, []) if r["kept_in_B_clean_density"] == "yes"]
        acq = {r["gene_unit"] for r in rows if r["counted_as_acquired"] == "yes"}
        with_acq = [b for b in bins if any(r["counted_as_acquired"] == "yes" for r in by_bin.get(b, [])
                                           if r["kept_in_B_clean_density"] == "yes")]
        return {"group": label, "gtdb_genus": genus, "bins": len(bins),
                "bins_with_acquired_gene": len(with_acq),
                "bins_without_acquired_gene": len(bins) - len(with_acq),
                "calls_on_kept_contigs": len(rows),
                "gene_units": len({r["gene_unit"] for r in rows}),
                "acquired_category_units": len({r["gene_unit"] for r in rows
                                                if r["curation_category"] == "acquired"}),
                "acquired_units_counted": len(acq),
                "acquired_units_card_alone": len({r["gene_unit"] for r in rows
                                                  if r["unit_is_card_alone"] == "yes"}),
                "acquired_units_two_database_rule": len(
                    {r["gene_unit"] for r in rows if r["counted_as_acquired"] == "yes"
                     and r["acquired_rule"] == "CARD absent, >= 2 of 4 databases"}),
                "distinct_acquired_gene_units": j(acq, ";"),
                "acquired_classes": j((c for r in rows if r["counted_as_acquired"] == "yes"
                                       for c in r["class"].split(";")), ";"),
                "all_classes": j((c for r in rows for c in r["class"].split(";")), ";")}

    genera = sorted({s4[b]["gtdb_genus"] for b in target})
    for g in genera:
        c_rows.append(summarise(G_T1A, g, [b for b in target if s4[b]["gtdb_genus"] == g]))
    c_rows.append(summarise(G_T1A, f"ALL {len(target)} BINS", target))
    for g in sorted({s4[b]["gtdb_genus"] or "(unnamed genus)" for b in others}):
        c_rows.append(summarise(G_OTHER, g,
                                [b for b in others if (s4[b]["gtdb_genus"] or "(unnamed genus)") == g]))
    c_rows.append(summarise(G_OTHER, f"ALL {len(others)} BINS", others))
    c_rows.append(summarise(G_EXTRA, EXTRA_GENUS, extra))
    write_tsv([f"{out_dir}/T6c_resistance_per_genus.tsv", f"{docs_dir}/T6c_resistance_per_genus.tsv"],
              c_cols, c_rows)

    # ---------- T6d: the acquired units with hosts ------------------------------------------------
    d_cols = ["bin_group", "gene_unit", "class", "bin_id", "gtdb_genus", "gtdb_species", "sample_id",
              "host", "host_group", "acquired_rule", "supporting_databases", "contigs",
              "contig_lengths_bp", "identities_pct", "coverages_pct", "plasmid_or_chromosome",
              "plasmid_scores", "mobile_element_within_5kb", "mobile_element_source"]
    d_rows = []
    for r in a_rows:
        if r["counted_as_acquired"] != "yes" or r["kept_in_B_clean_density"] != "yes":
            continue
        d_rows.append(r)
    grouped = defaultdict(list)
    for r in d_rows:
        grouped[(r["bin_group"], r["gene_unit"], r["bin_id"])].append(r)
    d_out = []
    for (bg, unit, b), rows in sorted(grouped.items(), key=lambda kv: (kv[0][0], kv[0][1].lower(), kv[0][2])):
        r0 = rows[0]
        d_out.append({
            "bin_group": bg, "gene_unit": unit, "class": j((c for r in rows
                                                            for c in r["class"].split(";")), ";"),
            "bin_id": b, "gtdb_genus": r0["gtdb_genus"], "gtdb_species": r0["gtdb_species"],
            "sample_id": r0["sample_id"], "host": r0["host"], "host_group": r0["host_group"],
            "acquired_rule": r0["acquired_rule"],
            "supporting_databases": r0["supporting_databases_of_unit"],
            "contigs": j((r["contig"] for r in rows), ";"),
            "contig_lengths_bp": j((str(r["contig_length_bp"]) for r in rows), ";"),
            "identities_pct": j((f'{r["database"]}:{r["identity_pct"]}' for r in rows
                                 if r["identity_pct"]), ";"),
            "coverages_pct": j((f'{r["database"]}:{r["coverage_pct"]}' for r in rows
                                if r["coverage_pct"]), ";"),
            "plasmid_or_chromosome": j((r["plasmid_or_chromosome"] for r in rows), ";"),
            "plasmid_scores": j((r["plasmid_score"] for r in rows), ";"),
            "mobile_element_within_5kb": j((r["mobile_element_within_5kb"] for r in rows), ";"),
            "mobile_element_source": j((r["mobile_element_source"] for r in rows), ";")})
    write_tsv([f"{out_dir}/T6d_acquired_units_with_hosts.tsv",
               f"{docs_dir}/T6d_acquired_units_with_hosts.tsv"], d_cols, d_out)

    # ---------- T6e: the comparison set -----------------------------------------------------------
    e_cols = b_cols
    write_tsv([f"{out_dir}/T6e_other_enterobacterales_bat_bins.tsv",
               f"{docs_dir}/T6e_other_enterobacterales_bat_bins.tsv"], e_cols,
              [r for r in b_rows if r["bin_group"] in (G_OTHER, G_EXTRA)])

    # ---------- T6f: with / without --------------------------------------------------------------
    f_cols = ["group", "bins", "bins_with_an_acquired_gene", "bins_without_an_acquired_gene",
              "share_with_acquired_pct", "bins_with_list", "note"]
    f_rows = []
    for label, bins in [(f"T1a Erwiniaceae-related bins of the bats ({len(target)})", target),
                        (f"other Enterobacterales bins of the bats ({len(others)})", others),
                        (f"Pseudomonas_E bins of the bats ({len(extra)}), requested separately", extra)]:
        with_acq = [b for b in bins if any(r["counted_as_acquired"] == "yes"
                                           for r in by_bin.get(b, [])
                                           if r["kept_in_B_clean_density"] == "yes")]
        f_rows.append({"group": label, "bins": len(bins), "bins_with_an_acquired_gene": len(with_acq),
                       "bins_without_an_acquired_gene": len(bins) - len(with_acq),
                       "share_with_acquired_pct": f"{100.0 * len(with_acq) / len(bins):.1f}",
                       "bins_with_list": j(with_acq, ";"),
                       "note": f"version {CLEAN}, {PRIMARY_TIER} tier; acquired = version 5 rule, unchanged"})
    write_tsv([f"{out_dir}/T6f_bins_with_and_without_acquired.tsv",
               f"{docs_dir}/T6f_bins_with_and_without_acquired.tsv"], f_cols, f_rows)

    # ---------- T6g: every acquired unit of the bats, binned or not -------------------------------
    # The question "which bins carry oqxB" only has an answer once the unbinned carriers are visible
    # beside the binned ones, so this table lists all of them.
    g_cols = ["run_accession", "sample_id", "host_group", "gene_unit", "class", "acquired_rule",
              "supporting_databases", "contig", "contig_length_bp", "plasmid_or_chromosome",
              "plasmid_score", "identities_pct", "coverages_pct", "bin_id", "bin_status",
              "gtdb_genus", "gtdb_species", "in_508_analysis_set"]
    g_rows = []
    for (run, unit), v in sorted(verdict.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        if not v["counted"] or animals[run][0] != BAT:
            continue
        for contig in sorted(v["contigs"]):
            hr = hit_rows.get((run, contig), {})
            b = bin_of.get((run, contig)) or any_bin_of.get((run, contig), "")
            idents, covs = [], []
            for db in DBS:
                for d in evidence.get((run, contig, db, unit), []):
                    if d["identity"]:
                        idents.append(f'{db}:{num(d["identity"])}')
                    if d["coverage"]:
                        covs.append(f'{db}:{num(d["coverage"])}')
            g_rows.append({
                "run_accession": run, "sample_id": animals[run][1], "host_group": animals[run][0],
                "gene_unit": unit, "class": j(cls_of.get(unit, ()), ";"), "acquired_rule": v["rule"],
                "supporting_databases": ",".join(v["dbs"]), "contig": contig,
                "contig_length_bp": contig_bp[(run, contig)],
                "plasmid_or_chromosome": hr.get("genomad_call", ""),
                "plasmid_score": num(hr.get("plasmid_score", ""), 4),
                "identities_pct": j(idents, ";"), "coverages_pct": j(covs, ";"),
                "bin_id": b, "bin_status": "binned" if b else "unbinned (no refined bin)",
                "gtdb_genus": s4.get(b, {}).get("gtdb_genus", ""),
                "gtdb_species": s4.get(b, {}).get("gtdb_species", ""),
                "in_508_analysis_set": "yes" if b in set508 else ("no" if b else "")})
    write_tsv([f"{out_dir}/T6g_bat_acquired_units_binned_and_unbinned.tsv",
               f"{docs_dir}/T6g_bat_acquired_units_binned_and_unbinned.tsv"], g_cols, g_rows)

    print(f"T1a bins outside the 508 analysis set: {dropped_t1a}")
    print(f"target bins {len(target)}, comparison bins {len(others)}, "
          f"Pseudomonas_E bins {len(extra)}: {extra}")
    print(f"bins with a committed mobile-element row: {sorted(mobile_bins & set(report_bins))}")


if __name__ == "__main__":
    main()
