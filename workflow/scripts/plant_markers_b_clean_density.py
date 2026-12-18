"""The two plant marker panels of our 60 animals in two versions: B and B-clean-density.

The same shape of rebuild as resistome_b_clean_density.py (02a2e88), function_b_clean_density.py (06ec7e0) and
virulence_b_clean_density.py (e38d766), under the shared contig rules v5 (634b9b6), restricted to the two versions
the author asked for: `B` (contig set B unfiltered) and `B_clean_density` (B without the contigs graded
strong_by_density - at least 1.0 blank read per kb, or two or more rules - AND without every contig of a bin the
v5 bin rule drops, `ContigRules.keep_contig_in_version`).

Two panels, side by side in every table:

  plant_pathogen      the plant-pathogen marker panel of commit a429c2e (`plant_pathogen_markers`): hrp/hrc,
                      the AvrE / DspE / Hop effectors, the amylovoran operon amsA-amsL, pectinases,
                      levansucrase, auxin, pPATH, coronatine, syringomycin, ice nucleation and HiVir, with the
                      flagellar / capsule / SPI-1 / SPI-2 / LEE decoys;
  plant_association   the plant-association marker panel of commit db03ee3 (`plant_association_markers`),
                      47 marker references in 10 families and 38 decoys in 13 families.

NOTHING IS RE-SEARCHED. Every hit is read from the DIAMOND hit tables those two runs already wrote
(`results/plant_pathogen_markers/hits.tsv.gz`, `results/plant_pathogen_markers_public/hits.tsv.gz`,
`results/plant_association_markers/hits.tsv.gz`), and the gene -> contig tables from the same runs. Only the
contig set, the length tier and the acceptance tier change. No original table is overwritten: every output goes
to this analysis's own directory.

Tiers. Two things called a tier are kept apart in every table:

  length_tier  the contig-rules length floor: `primary` (>= 1500 bp, the main result) and `short`
               (500-1,499 bp, partial genes, no blank evidence, never pooled into the main result);
  panel_tier   the contig-rules gene-panel acceptance tier (definition 8): `primary` 80 % identity with both
               covers at 80 %, `sens60` 60/80/80 and `sens40` 40/80/80.

The plant-pathogen search of a429c2e called genes on >= 1500 bp contigs only, and never covered Blank2, so that
panel has no short tier and no Blank2 row here; both are written as NA with the reason, and neither can be filled
without a new search. The plant-association search covered both length classes and Blank2, so its short tier is
real. Its published `sens40` and `short` rows used 40/50/50, not the contig-rules 40/80/80, so only the published
`primary` and `sens60` rows are reproducible as a regression check; `regression_checks.tsv` records all of them.

The bin rule acts on the version as a whole (v5): a contig of a dropped bin leaves B_clean_density at the contig
level too, flagged or not, in either tier. Bin membership comes from all 538 refined bins; membership in the 509
bacterial analysis bins stays a flag column, never a pre-filter.

Per-megabase denominators are recomputed on the SAME contig set as the numerator, per version and per length
tier, from the assembly FASTA headers of the 60 animals and Blank2 (the way the plant-association run built its
own denominators) - never reused across versions.

Public bats are contig set B, unfiltered and READ ONLY (contig rules definition 7). Their values are therefore
identical in both versions; they enter only the plant-eating vs insect-eating comparison, and nothing under
results/public_bats is written.

The comparison (contig rules definition 10): the animal is the unit, Mann-Whitney U, Holm over every row of
comparisons.tsv, Cliff's delta with its 95 % interval, in two marker subsets - all panel markers, and the panel
without hrpR, hrpS and the amylovoran ams markers.

Outputs (OUT_DIR, mirrored to the docs directory)
  versions.tsv, tier_summary.tsv, family_summary.tsv, marker_summary.tsv, by_animal.tsv, named_bins.tsv,
  amylovoran_by_bin.tsv, comparisons.tsv, blank2.tsv, comparison.tsv, change_summary.tsv,
  regression_checks.tsv.

usage: plant_markers_b_clean_density.py @<settings json> <out dir> [<docs dir>] [--check]
"""
import collections
import csv
import glob
import gzip
import importlib.util
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import (ContigRules, PRIMARY_TIER, SHORT_TIER,  # noqa: E402
                                 VERSION_B, VERSION_B_CLEAN_DENSITY)

csv.field_size_limit(10 ** 9)

SEP = "__"
CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = [VERSION_B, CLEAN]
LENGTH_TIERS = [PRIMARY_TIER, SHORT_TIER]
PANELS = ["plant_pathogen", "plant_association"]
MALLARD, BAT = "Mallard", "Nathusius bat"
# The markers the author asked to see the comparison without, beside the comparison with them.
EXCLUDED_MARKERS = ("hrpR", "hrpS")
EXCLUDED_FAMILY = "amylovoran"
SUBSETS = [("all", "every panel marker"),
           ("no_hrpRS_ams", "without hrpR, hrpS and the amylovoran ams markers")]
NA = "NA"
NO_SHORT = "the a429c2e search called genes on >= 1500 bp contigs only: no short tier without a new search"
NO_BLANK = "Blank2 was not in the a429c2e search: no Blank2 row without a new search"

MIRROR = {"dir": None, "under": None}


def die(msg):
    sys.exit(f"plant_markers_b_clean_density: {msg}")


def _open(path):
    return gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else open(path, newline="")


def rd(path):
    return csv.DictReader(_open(path), delimiter="\t")


def num(x, nd=3):
    return NA if x is None else f"{x:.{nd}f}"


def write_tsv(path, cols, rows):
    """Write one table, and mirror it into the docs directory when one was given.

    results/ is git-ignored for these outputs, so the committed copy of every table lives under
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
    print(f"wrote {' and '.join(targets)} ({len(rows)} rows)", file=sys.stderr)


def load_stats(path):
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- panels


def pathogen_panel(cfg):
    """marker -> (family_id, family_name, specific, decoy), in the config order of the references."""
    families = {f["family_id"]: f for f in cfg["families"]}
    out = {}
    for ref in cfg["references"]:
        mk, fam = ref["marker"], ref["family"]
        if mk in out:
            if out[mk][0] != fam:
                die(f"marker {mk} is listed in two families")
            continue
        f = families[fam]
        out[mk] = (fam, f["name"], bool(f["specific"]), bool(f["decoy"]))
    return out


def association_panel(path):
    """The db03ee3 panel table: marker -> (family_id, family_name, specific, decoy)."""
    out = {}
    for r in rd(path):
        mk = r["marker"]
        if mk in out:
            if out[mk][0] != r["family_id"]:
                die(f"marker {mk} is listed in two families")
            continue
        out[mk] = (r["family_id"], r["family_name"], r["specific"] == "true", r["role"] == "decoy")
    return out


def best_markers(hits_path, panel, max_evalue, min_id, min_qc, min_sc):
    """query -> (marker, accession, identity, qcov, scov, evalue, bitscore), at one panel tier.

    The a429c2e decoy rule, unchanged: the best hit of a gene decides, and a gene whose best hit is a decoy is
    not a marker gene however well it also hits a marker. Ties break on the panel order of the marker.
    """
    rank = {mk: i for i, mk in enumerate(panel)}
    decoys = {mk for mk, v in panel.items() if v[3]}
    best, best_marker, rejected = {}, {}, 0
    for r in rd(hits_path):
        evalue, pident = float(r["evalue"]), float(r["pident"])
        qcov, scov = float(r["qcovhsp"]), float(r["scovhsp"])
        if evalue > max_evalue or pident < min_id or qcov < min_qc or scov < min_sc:
            rejected += 1
            continue
        marker, accession = r["sseqid"].split("|", 1)
        if marker not in rank:
            die(f"hit to {r['sseqid']}: marker {marker!r} is not in the panel")
        key = (evalue, -float(r["bitscore"]), rank[marker])
        call = (marker, accession, pident, qcov, scov, evalue, float(r["bitscore"]))
        q = r["qseqid"]
        if q not in best or key < best[q][0]:
            best[q] = (key, call)
        if marker not in decoys:
            if q not in best_marker or key < best_marker[q][0]:
                best_marker[q] = (key, call)
    kept, to_decoy = {}, collections.Counter()
    for q, (_, call) in best.items():
        if call[0] in decoys:
            runner_up = best_marker.get(q)
            if runner_up is not None:
                to_decoy[runner_up[1][0]] += 1
            continue
        kept[q] = call
    return kept, to_decoy, rejected


# ---------------------------------------------------------------- the contig universe


def contig_lengths(path):
    """MEGAHIT header lengths of one assembly: contig -> bp."""
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                f = line[1:].split()
                lengths[f[0]] = int(next(x for x in f if x.startswith("len=")).split("=")[1])
    return lengths


def bin_membership(cfg):
    """(run, bin) -> row over all 538 refined bins, (run, contig) -> bin, and the 509 analysis bins."""
    allbins = {}
    for r in rd(cfg["all_bins"]):
        allbins[(r["run_accession"], r["bin"])] = r
    if len(allbins) != int(cfg["expected_all_bins"]):
        die(f"{len(allbins)} bins in {cfg['all_bins']}, expected {cfg['expected_all_bins']}")
    analysis = {(r["run_accession"], r["bin"]) for r in rd(cfg["analysis_bins"])}
    if len(analysis) != int(cfg["expected_analysis_bins"]):
        die(f"{len(analysis)} analysis bins, expected {cfg['expected_analysis_bins']}")
    contig_bin, root = {}, cfg["all_bin_dir"].rstrip("/")
    for (run, name) in allbins:
        fa = f"{root}/{run}/refined_bins/{name}.fa"
        if not os.path.exists(fa):
            die(f"missing bin FASTA {fa}")
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    contig_bin[(run, line[1:].split()[0])] = name
    return allbins, contig_bin, analysis


def animal_contigs(cfg, cr, contig_bin, wanted):
    """Per-version, per-tier megabases of every animal, and the records of the contigs that carry a hit.

    One streaming pass over the assembly headers, so the 15 million contigs of the 61 runs never have to be
    held: only the sums, and the few thousand contigs a marker gene sits on.
    """
    runs = list(cfg["animal_runs"]) + [cfg["blank_run"]]
    want = set(runs)
    labels = collections.defaultdict(dict)
    for r in rd(cfg["labels"]):
        if r["run_accession"] in want:
            labels[r["run_accession"]][r["contig"]] = r["domain"]
    asm = cfg["assembly_dir"].rstrip("/")
    mb = collections.Counter()       # (run, version, length_tier) -> bp
    published = collections.Counter()  # (run, length_tier, domain) -> bp, the a429c2e/6c0f0e2 denominator
    records = {}
    for run in runs:
        lengths = contig_lengths(f"{asm}/{run}/megahit/asm/{run}.contigs.fa")
        missing = set(lengths) - set(labels[run])
        if missing:
            die(f"{run}: {len(missing)} contigs without a domain label, e.g. {sorted(missing)[0]}")
        for contig, bp in lengths.items():
            domain = labels[run][contig]
            tier = cr.length_tier(bp)
            if tier is None or not cr.in_set_b(domain):
                continue
            bin_name = contig_bin.get((run, contig), "")
            bin_id = f"{run}{SEP}{bin_name}" if bin_name else ""
            published[(run, tier, domain)] += bp
            for version in VERSIONS:
                if cr.keep_contig_in_version(version, run, contig, domain, bp, bin_id, tier):
                    mb[(run, version, tier)] += bp
            if (run, contig) in wanted:
                records[(run, contig)] = (bp, domain, bin_name, tier)
        print(f"  {run}: {len(lengths)} contigs", file=sys.stderr)
    return mb, published, records


def public_denominators(cfg):
    """(sample, length_tier) -> bp of the public bats' set B contigs, read from the two runs' own tables."""
    mb = collections.Counter()
    for r in rd(cfg["pam_public_denom"]):
        tier = PRIMARY_TIER if r["length_class"] == "long" else SHORT_TIER
        mb[("plant_association", r["unit"], tier)] += int(r["contig_bp"])
    for path in sorted(glob.glob(f"{cfg['ppm_public_genes_dir']}/*.contigs.tsv")):
        for r in rd(path):
            mb[("plant_pathogen", r["sample"], PRIMARY_TIER)] += int(r["contig_bp"])
    return mb


def public_bins(cfg, samples):
    """(sample, contig) -> bin for the public bats' refined bins. results/public_bats is only read."""
    out = {}
    for s in samples:
        for fa in sorted(glob.glob(f"{cfg['public_dir']}/{s}/bins/refined_bins/*.fa")):
            name = os.path.basename(fa)[: -len(".fa")]
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        out[(s, line[1:].split()[0])] = name
    return out


# ---------------------------------------------------------------- gene tables


def pathogen_genes(cfg, accepted):
    """query -> (cohort, unit, contig, bp, domain) for the plant-pathogen search, both cohorts."""
    out = {}
    for r in rd(cfg["ppm_genes"]):
        if r["query"] in accepted:
            out[r["query"]] = ("animals", r["run_accession"], r["contig"], int(r["contig_bp"]),
                               r["domain"])
    for path in sorted(glob.glob(f"{cfg['ppm_public_genes_dir']}/*.genes.tsv.gz")):
        for r in rd(path):
            if r["query"] in accepted:
                out[r["query"]] = ("public_bats", r["sample"], r["contig"], int(r["contig_bp"]),
                                   r["domain"])
    return out


def association_genes(cfg, accepted):
    """query -> (cohort, unit, contig, bp, domain); the control cohorts of 6c0f0e2 are skipped."""
    out = {}
    for path in cfg["pam_gene_tables"]:
        for r in rd(path):
            if r["query"] in accepted:
                out[r["query"]] = (r["cohort"], r["unit"], r["contig"], int(r["contig_bp"]),
                                   r["domain"])
    return out


# ---------------------------------------------------------------- the rebuild


def rebuild(cfg, out_dir, docs_dir, check):
    cr = ContigRules.from_block(cfg["contig_rules"])
    cr.public_bat_policy()
    for d in (out_dir, docs_dir):
        if d:
            cr.assert_not_public_write(d)
            os.makedirs(d, exist_ok=True)
    MIRROR["dir"] = docs_dir
    MIRROR["under"] = os.path.abspath(out_dir)
    st = load_stats(cfg["stats_module"])
    panel_tiers = cr.panel_tiers()
    max_evalue = float(cfg["max_evalue"])

    panels = {"plant_pathogen": pathogen_panel(cfg["ppm"]),
              "plant_association": association_panel(cfg["pam_panel_tsv"])}
    hits = {"plant_pathogen": [cfg["ppm_hits"], cfg["ppm_public_hits"]],
            "plant_association": [cfg["pam_hits"]]}

    # ---------- the marker call of every panel at every panel tier, on the hit files alone
    calls = {}
    for panel_id in PANELS:
        for t in panel_tiers:
            kept, to_decoy, rejected = {}, collections.Counter(), 0
            for path in hits[panel_id]:
                k, d, rej = best_markers(path, panels[panel_id], max_evalue, t["min_identity"],
                                         t["min_query_cover"], t["min_subject_cover"])
                kept.update(k)
                to_decoy.update(d)
                rejected += rej
            calls[(panel_id, t["tier_id"])] = (kept, to_decoy, rejected)
            print(f"{panel_id} {t['tier_id']}: {len(kept)} genes with a marker call, "
                  f"{sum(to_decoy.values())} dropped to a decoy, {rejected} hits rejected", file=sys.stderr)

    accepted = {p: set() for p in PANELS}
    for (panel_id, _t), (kept, _d, _r) in calls.items():
        accepted[panel_id] |= set(kept)

    genes = {"plant_pathogen": pathogen_genes(cfg, accepted["plant_pathogen"]),
             "plant_association": association_genes(cfg, accepted["plant_association"])}

    # ---------- the contig universe and the per-version denominators
    allbins, contig_bin, analysis = bin_membership(cfg)
    wanted = {(u, c) for g in genes.values() for (coh, u, c, _bp, _dm) in g.values() if coh == "animals"}
    print(f"{len(wanted)} animal contigs carry a marker gene at some tier", file=sys.stderr)
    mb, published_bp, records = animal_contigs(cfg, cr, contig_bin, wanted)
    pub_mb = public_denominators(cfg)
    pam_public = list(cfg["pam_public_samples"])
    ppm_public = list(cfg["ppm_public_samples"])
    pub_contig_bin = public_bins(cfg, sorted(set(pam_public) | set(ppm_public)))

    s1 = {r["run_accession"]: r for r in rd(cfg["samples"])}
    animal_runs = list(cfg["animal_runs"])
    blank = cfg["blank_run"]
    blank_like = {r["run_accession"] for r in rd(cfg["blank_like"])}
    load = {r: float(s1[r]["cell_equivalents"]) for r in animal_runs}
    flags = {r: {"blank_like": r in blank_like, "low_load": load[r] < float(cfg["load_low"])}
             for r in animal_runs}
    got = {k: sum(f[k] for f in flags.values()) for k in ("blank_like", "low_load")}
    if got != {k: int(v) for k, v in cfg["expected_flags"].items()}:
        die(f"flag counts {got}, expected {cfg['expected_flags']}")

    diet = {r["sample_alias"]: r for r in rd(cfg["public_diet_table"])}
    plant_diets, insect_diets = set(cfg["plant_diets"]), set(cfg["insect_diets"])
    nathusius = [r for r in animal_runs if s1[r]["host"] == BAT]
    mallards = [r for r in animal_runs if s1[r]["host"] == MALLARD]

    named = {f"{r['run_accession']}{SEP}{r['bin']}": r["label"] for r in cfg["named_bins"]}

    # ---------- the call grid: (panel, version, length_tier, panel_tier) -> accepted marker genes
    # A row is one accepted gene in one cell of the grid; everything else is counted off these rows.
    grid = {}
    for panel_id in PANELS:
        panel = panels[panel_id]
        for t in panel_tiers:
            kept, to_decoy, rejected = calls[(panel_id, t["tier_id"])]
            for ltier in LENGTH_TIERS:
                for version in VERSIONS:
                    rows = []
                    for q, call in kept.items():
                        g = genes[panel_id].get(q)
                        if g is None:
                            continue                      # a control-cohort gene of the 6c0f0e2 search
                        cohort, unit, contig, gene_bp, gene_domain = g
                        if cohort == "animals":
                            rec = records.get((unit, contig))
                            if rec is None:
                                die(f"{unit}:{contig} carries a marker gene but is not in the assembly set")
                            bp, domain, bin_name, rec_tier = rec
                            if rec_tier != ltier:
                                continue
                            bin_id = f"{unit}{SEP}{bin_name}" if bin_name else ""
                            if not cr.keep_contig_in_version(version, unit, contig, domain, bp, bin_id, ltier):
                                continue
                            in_analysis = "yes" if bin_name and (unit, bin_name) in analysis else "no"
                        else:
                            # Public bats: set B, unfiltered, read only - the same rows in both versions.
                            bp, domain = gene_bp, gene_domain
                            if cr.length_tier(bp) != ltier:
                                continue
                            bin_name = pub_contig_bin.get((unit, contig), "")
                            bin_id = f"{unit}{SEP}{bin_name}" if bin_name else ""
                            in_analysis = NA
                        marker = call[0]
                        rows.append({"panel": panel_id, "version": version, "length_tier": ltier,
                                     "panel_tier": t["tier_id"], "cohort": cohort, "unit": unit,
                                     "contig": contig, "contig_bp": bp, "domain": domain,
                                     "bin_id": bin_id, "in_analysis_bin": in_analysis,
                                     "gene": q, "marker": marker, "family_id": panel[marker][0],
                                     "family": panel[marker][1],
                                     "specific": "yes" if panel[marker][2] else "no",
                                     "identity": call[2], "query_cover": call[3], "subject_cover": call[4],
                                     "evalue": call[5], "bitscore": call[6], "accession": call[1]})
                    grid[(panel_id, version, ltier, t["tier_id"])] = rows

    # ---------- helpers off the grid
    def unit_mb(panel_id, cohort, unit, version, ltier):
        if cohort == "animals":
            return mb.get((unit, version, ltier), 0) / 1e6
        return pub_mb.get((panel_id, unit, ltier), 0) / 1e6

    def available(panel_id, ltier):
        return not (panel_id == "plant_pathogen" and ltier == SHORT_TIER)

    def cell(panel_id, version, ltier, ptier, subset="all", units=None):
        rows = grid[(panel_id, version, ltier, ptier)]
        if subset == "no_hrpRS_ams":
            rows = [r for r in rows
                    if r["marker"] not in EXCLUDED_MARKERS and r["family_id"] != EXCLUDED_FAMILY]
        if units is not None:
            rows = [r for r in rows if r["unit"] in units]
        return rows

    # ---------- versions.tsv
    version_rows = []
    for ltier in LENGTH_TIERS:
        for row in cr.version_rows(ltier):
            if row["version_id"] in VERSIONS:
                version_rows.append(row)
    write_tsv(f"{out_dir}/versions.tsv", list(version_rows[0]), version_rows)

    # ---------- tier_summary.tsv: genes, markers, contigs, bins, animals, per Mb
    tier_rows = []
    for panel_id in PANELS:
        for ltier in LENGTH_TIERS:
            for t in panel_tiers:
                for version in VERSIONS:
                    note = "" if available(panel_id, ltier) else NO_SHORT
                    rows = cell(panel_id, version, ltier, t["tier_id"]) if not note else []
                    ours = [r for r in rows if r["cohort"] == "animals" and r["unit"] != blank]
                    denom = sum(mb.get((u, version, ltier), 0) for u in animal_runs) / 1e6
                    tier_rows.append({
                        "panel": panel_id, "version": version, "version_label": cr.version_label(version),
                        "length_tier": ltier, "length_tier_label": cr.tier_label(ltier),
                        "partial_genes": "yes" if cr.is_partial_gene_tier(ltier) else "no",
                        "panel_tier": t["tier_id"], "min_identity": t["min_identity"],
                        "min_query_cover": t["min_query_cover"], "min_subject_cover": t["min_subject_cover"],
                        "genes": NA if note else len(ours),
                        "markers": NA if note else len({r["marker"] for r in ours}),
                        "specific_markers": NA if note else len({r["marker"] for r in ours
                                                                 if r["specific"] == "yes"}),
                        "panel_markers": sum(1 for v in panels[panel_id].values() if not v[3]),
                        "contigs": NA if note else len({(r["unit"], r["contig"]) for r in ours}),
                        "bins": NA if note else len({r["bin_id"] for r in ours if r["bin_id"]}),
                        "analysis_bins": NA if note else len({r["bin_id"] for r in ours
                                                              if r["bin_id"] and r["in_analysis_bin"] == "yes"}),
                        "animals": NA if note else len({r["unit"] for r in ours if r["unit"] != blank}),
                        "set_b_mb": num(denom),
                        "genes_per_mb": NA if note or not denom else num(len(ours) / denom),
                        "markers_per_mb": NA if note or not denom else num(
                            len({r["marker"] for r in ours}) / denom),
                        "blank_cleaned": "no" if (version == VERSION_B or ltier == SHORT_TIER) else "yes",
                        "note": note or ("" if ltier == PRIMARY_TIER else cr.short_tier_note()),
                    })
    write_tsv(f"{out_dir}/tier_summary.tsv", list(tier_rows[0]), tier_rows)

    # ---------- family_summary.tsv and marker_summary.tsv
    def grouped(keyfn, label):
        out = []
        for panel_id in PANELS:
            panel = panels[panel_id]
            keys = sorted({keyfn({"marker": m, "family_id": v[0]}) for m, v in panel.items() if not v[3]})
            for ltier in LENGTH_TIERS:
                for t in panel_tiers:
                    for version in VERSIONS:
                        note = "" if available(panel_id, ltier) else NO_SHORT
                        rows = cell(panel_id, version, ltier, t["tier_id"]) if not note else []
                        ours = [r for r in rows if r["cohort"] == "animals" and r["unit"] != blank]
                        denom = sum(mb.get((u, version, ltier), 0) for u in animal_runs) / 1e6
                        by = collections.defaultdict(list)
                        for r in ours:
                            by[keyfn(r)].append(r)
                        for k in keys:
                            rr = by.get(k, [])
                            if label == "family_id":
                                name = next(v[1] for v in panel.values() if v[0] == k)
                                spec = next(v[2] for v in panel.values() if v[0] == k)
                            else:
                                name, spec = panel[k][1], panel[k][2]
                            out.append({
                                "panel": panel_id, "version": version, "length_tier": ltier,
                                "panel_tier": t["tier_id"], label: k, "name": name,
                                "specific": "yes" if spec else "no",
                                "genes": NA if note else len(rr),
                                "markers": NA if note else len({r["marker"] for r in rr}),
                                "contigs": NA if note else len({(r["unit"], r["contig"]) for r in rr}),
                                "bins": NA if note else len({r["bin_id"] for r in rr if r["bin_id"]}),
                                "animals": NA if note else len({r["unit"] for r in rr if r["unit"] != blank}),
                                "genes_per_mb": NA if note or not denom else num(len(rr) / denom),
                                "note": note,
                            })
        return out

    fam_rows = grouped(lambda r: r["family_id"], "family_id")
    write_tsv(f"{out_dir}/family_summary.tsv", list(fam_rows[0]), fam_rows)
    mk_rows = grouped(lambda r: r["marker"], "marker")
    write_tsv(f"{out_dir}/marker_summary.tsv", list(mk_rows[0]), mk_rows)

    # ---------- by_animal.tsv, including Blank2 and the public bats
    animal_rows = []
    for panel_id in PANELS:
        cohorts = [("animals", animal_runs + [blank]),
                   ("public_bats", ppm_public if panel_id == "plant_pathogen" else pam_public)]
        for ltier in LENGTH_TIERS:
            for t in panel_tiers:
                for version in VERSIONS:
                    note = "" if available(panel_id, ltier) else NO_SHORT
                    rows = cell(panel_id, version, ltier, t["tier_id"]) if not note else []
                    by_unit = collections.defaultdict(list)
                    for r in rows:
                        by_unit[r["unit"]].append(r)
                    for cohort, units in cohorts:
                        for unit in units:
                            unote = note
                            if cohort == "animals" and unit == blank and panel_id == "plant_pathogen":
                                unote = NO_BLANK
                            rr = [] if unote else by_unit.get(unit, [])
                            m = 0.0 if unote else unit_mb(panel_id, cohort, unit, version, ltier)
                            if cohort == "animals":
                                host = s1[unit]["host"]
                                group = "blank" if unit == blank else "animal"
                                dgroup = host
                                bl = NA if unit == blank else ("yes" if flags[unit]["blank_like"] else "no")
                                ll = NA if unit == blank else ("yes" if flags[unit]["low_load"] else "no")
                                cells, sid = s1[unit]["cell_equivalents"], s1[unit]["sample_id"]
                            else:
                                d = diet.get(unit, {})
                                host = d.get("host_species", NA)
                                group, dgroup = "public_bat", d.get("diet", NA)
                                bl, ll, cells, sid = NA, NA, NA, unit
                            animal_rows.append({
                                "panel": panel_id, "version": version, "length_tier": ltier,
                                "panel_tier": t["tier_id"], "cohort": cohort, "unit": unit,
                                "sample_id": sid, "host": host, "group": group, "diet_or_host": dgroup,
                                "blank_like": bl, "low_load": ll, "cell_equivalents": cells,
                                "set_b_mb": NA if unote else num(m),
                                "genes": NA if unote else len(rr),
                                "markers": NA if unote else len({r["marker"] for r in rr}),
                                "specific_markers": NA if unote else len({r["marker"] for r in rr
                                                                          if r["specific"] == "yes"}),
                                "genes_per_mb": NA if unote or not m else num(len(rr) / m),
                                "markers_per_mb": NA if unote or not m else num(
                                    len({r["marker"] for r in rr}) / m),
                                "note": unote,
                            })
    write_tsv(f"{out_dir}/by_animal.tsv", list(animal_rows[0]), animal_rows)

    # ---------- blank2.tsv
    blank_rows = [r for r in animal_rows if r["unit"] == blank]
    write_tsv(f"{out_dir}/blank2.tsv", list(blank_rows[0]), blank_rows)

    # ---------- named_bins.tsv
    named_rows = []
    for bin_id, label in sorted(named.items(), key=lambda kv: kv[1]):
        run, bname = bin_id.split(SEP, 1)
        rec = allbins.get((run, bname))
        if rec is None:
            die(f"named bin {bin_id} is not in the 538-bin set")
        for panel_id in PANELS:
            for ltier in LENGTH_TIERS:
                for t in panel_tiers:
                    for version in VERSIONS:
                        note = "" if available(panel_id, ltier) else NO_SHORT
                        rows = [r for r in cell(panel_id, version, ltier, t["tier_id"])
                                if r["bin_id"] == bin_id] if not note else []
                        named_rows.append({
                            "bin_id": bin_id, "label": label, "run_accession": run,
                            "sample_id": rec["sample_id"], "host": rec["host"], "bin": bname,
                            "quality": rec["quality"],
                            "checkm2_completeness": rec["checkm2_completeness"],
                            "in_analysis_bin": "yes" if (run, bname) in analysis else "no",
                            "panel": panel_id, "version": version, "length_tier": ltier,
                            "panel_tier": t["tier_id"],
                            "kept_by_bin_rule": "yes" if cr.keep_bin(version, bin_id) else "no",
                            "genes": NA if note else len(rows),
                            "markers": NA if note else len({r["marker"] for r in rows}),
                            "contigs": NA if note else len({r["contig"] for r in rows}),
                            "marker_ids": NA if note else ";".join(sorted({r["marker"] for r in rows})),
                            "families": NA if note else ";".join(sorted({r["family_id"] for r in rows})),
                            "note": note,
                        })
    write_tsv(f"{out_dir}/named_bins.tsv", list(named_rows[0]), named_rows)

    # ---------- amylovoran_by_bin.tsv: the full table, every ams marker of every bin that carries one
    ams_markers = [m for m, v in panels["plant_pathogen"].items() if v[0] == EXCLUDED_FAMILY]
    ams_rows = []
    for ltier in LENGTH_TIERS:
        for t in panel_tiers:
            for version in VERSIONS:
                note = "" if available("plant_pathogen", ltier) else NO_SHORT
                rows = [r for r in cell("plant_pathogen", version, ltier, t["tier_id"])
                        if r["family_id"] == EXCLUDED_FAMILY and r["cohort"] == "animals"] if not note else []
                by_bin = collections.defaultdict(list)
                for r in rows:
                    # Unbinned contigs stay per animal, so the row is still one assembly's amylovoran.
                    by_bin[r["bin_id"] or f"(unbinned) {r['unit']}"].append(r)
                for bin_id in sorted(by_bin):
                    rr = by_bin[bin_id]
                    if bin_id.startswith("(unbinned) "):
                        rec, run, bname = None, rr[0]["unit"], ""
                    else:
                        run, bname = bin_id.split(SEP, 1)
                        rec = allbins[(run, bname)]
                    present = sorted({r["marker"] for r in rr})
                    row = {"version": version, "length_tier": ltier, "panel_tier": t["tier_id"],
                           "bin_id": bin_id, "run_accession": run,
                           "sample_id": rec["sample_id"] if rec else s1[run]["sample_id"],
                           "host": rec["host"] if rec else s1[run]["host"],
                           "bin": bname or NA,
                           "quality": rec["quality"] if rec else NA,
                           "checkm2_completeness": rec["checkm2_completeness"] if rec else NA,
                           "in_analysis_bin": ("yes" if rec and (run, bname) in analysis else "no"),
                           "named_bin": named.get(bin_id, ""),
                           "ams_markers": len(present), "ams_genes": len(rr),
                           "ams_marker_ids": ";".join(present),
                           "best_identity": f"{max(r['identity'] for r in rr):.1f}",
                           "operon_share": num(len(present) / len(ams_markers))}
                    for mk in sorted(ams_markers):
                        row[mk] = sum(1 for r in rr if r["marker"] == mk)
                    ams_rows.append(row)
    if ams_rows:
        write_tsv(f"{out_dir}/amylovoran_by_bin.tsv", list(ams_rows[0]), ams_rows)

    # ---------- comparisons.tsv
    comp_rows = []
    for panel_id in PANELS:
        for ltier in LENGTH_TIERS:
            if not available(panel_id, ltier):
                continue
            public = ppm_public if panel_id == "plant_pathogen" else pam_public
            plant_eating = sorted(s for s in public if diet.get(s, {}).get("diet") in plant_diets)
            insect_public = sorted(s for s in public if diet.get(s, {}).get("diet") in insect_diets)
            for t in panel_tiers:
                for version in VERSIONS:
                    for subset, subset_label in SUBSETS:
                        rows = cell(panel_id, version, ltier, t["tier_id"], subset)
                        by_unit = collections.defaultdict(list)
                        for r in rows:
                            by_unit[r["unit"]].append(r)

                        def per_animal(units, measure, cohort):
                            out = []
                            for u in units:
                                m = unit_mb(panel_id, cohort, u, version, ltier)
                                if not m:
                                    continue
                                rr = by_unit.get(u, [])
                                v = len(rr) if measure == "genes" else len({r["marker"] for r in rr})
                                out.append(v / m)
                            return out

                        for measure in ("genes", "markers"):
                            bm = unit_mb(panel_id, "animals", blank, version, ltier)
                            if panel_id == "plant_pathogen":
                                blank_v = None
                            else:
                                rr = by_unit.get(blank, [])
                                bv = len(rr) if measure == "genes" else len({r["marker"] for r in rr})
                                blank_v = bv / bm if bm else None
                            for label, xs, ys, xn, yn, xc, yc in (
                                ("mallard vs Nathusius bat", mallards, nathusius, "mallard", "bat",
                                 "animals", "animals"),
                                ("plant-eating vs insect-eating bat", plant_eating,
                                 insect_public + nathusius, "plant_eating", "insect_eating",
                                 "public_bats", "mixed"),
                            ):
                                if yc == "mixed":
                                    y = (per_animal(insect_public, measure, "public_bats")
                                         + per_animal(nathusius, measure, "animals"))
                                else:
                                    y = per_animal(ys, measure, yc)
                                x = per_animal(xs, measure, xc)
                                if not x or not y:
                                    continue
                                u, p, how = st.mann_whitney(x, y)
                                d, lo, hi = st.cliffs_delta_ci(x, y)
                                comp_rows.append({
                                    "panel": panel_id, "version": version, "length_tier": ltier,
                                    "panel_tier": t["tier_id"], "marker_subset": subset,
                                    "marker_subset_label": subset_label, "comparison": label,
                                    "measure": f"{measure}_per_mb", "group1": xn, "group2": yn,
                                    "n1": len(x), "n2": len(y),
                                    "median1": num(statistics.median(x)),
                                    "median2": num(statistics.median(y)),
                                    "range1": f"{min(x):.3f}-{max(x):.3f}",
                                    "range2": f"{min(y):.3f}-{max(y):.3f}",
                                    "statistic": num(u, 1), "_p": p, "test": how,
                                    "effect": num(d), "ci_low": num(lo), "ci_high": num(hi),
                                    "blank2_value": num(blank_v),
                                })
    for r, p in zip(comp_rows, st.holm([r["_p"] for r in comp_rows])):
        r["_p_holm"] = p
    comp_cols = ["panel", "version", "length_tier", "panel_tier", "marker_subset", "marker_subset_label",
                 "comparison", "measure", "group1", "group2", "n1", "n2", "median1", "median2", "range1",
                 "range2", "statistic", "p_value", "p_holm", "test", "effect", "ci_low", "ci_high",
                 "blank2_value"]
    out_comp = []
    for r in comp_rows:
        row = {k: r[k] for k in comp_cols if k in r}
        row["p_value"] = st.fmt_p(r["_p"])
        row["p_holm"] = st.fmt_p(r["_p_holm"])
        out_comp.append(row)
    write_tsv(f"{out_dir}/comparisons.tsv", comp_cols, out_comp)

    # ---------- comparison.tsv: the two versions side by side, one row per quantity
    side = []

    def add(scope, quantity, b, c, note=""):
        if b == NA or c == NA:
            delta, changed = NA, NA
        else:
            try:
                fb, fc = float(b), float(c)
            except ValueError:
                delta, changed = NA, ("yes" if str(b) != str(c) else "no")
            else:
                delta, changed = num(fc - fb), ("yes" if fc != fb else "no")
        side.append({"scope": scope, "quantity": quantity, "B": b, "B_clean_density": c,
                     "delta": delta, "changed": changed, "note": note})

    quantities = ["genes", "markers", "specific_markers", "contigs", "bins", "analysis_bins", "animals",
                  "set_b_mb", "genes_per_mb", "markers_per_mb"]
    tier_by_key = {(r["panel"], r["version"], r["length_tier"], r["panel_tier"]): r for r in tier_rows}
    for panel_id in PANELS:
        for ltier in LENGTH_TIERS:
            for t in panel_tiers:
                b = tier_by_key[(panel_id, VERSION_B, ltier, t["tier_id"])]
                c = tier_by_key[(panel_id, CLEAN, ltier, t["tier_id"])]
                for q in quantities:
                    add(f"{panel_id} / {ltier} / {t['tier_id']}", q, b[q], c[q], b["note"])
    fam_by_key = {(r["panel"], r["version"], r["length_tier"], r["panel_tier"], r["family_id"]): r
                  for r in fam_rows}
    for (panel_id, version, ltier, ptier, fid), r in sorted(fam_by_key.items()):
        if version != VERSION_B:
            continue
        c = fam_by_key[(panel_id, CLEAN, ltier, ptier, fid)]
        for q in ("genes", "markers", "contigs", "bins", "animals", "genes_per_mb"):
            add(f"{panel_id} / {ltier} / {ptier} / family {fid}", q, r[q], c[q], r["note"])
    named_by_key = {(r["bin_id"], r["panel"], r["version"], r["length_tier"], r["panel_tier"]): r
                    for r in named_rows}
    for (bin_id, panel_id, version, ltier, ptier), r in sorted(named_by_key.items()):
        if version != VERSION_B:
            continue
        c = named_by_key[(bin_id, panel_id, CLEAN, ltier, ptier)]
        for q in ("genes", "markers", "contigs"):
            add(f"named bin {r['label']} ({bin_id}) / {panel_id} / {ltier} / {ptier}", q, r[q], c[q],
                r["note"])
    comp_by_key = {(r["panel"], r["version"], r["length_tier"], r["panel_tier"], r["marker_subset"],
                    r["comparison"], r["measure"]): r for r in comp_rows}
    for key, r in sorted(comp_by_key.items()):
        if key[1] != VERSION_B:
            continue
        c = comp_by_key[(key[0], CLEAN) + key[2:]]
        scope = (f"{key[0]} / {key[2]} / {key[3]} / {key[4]} / {key[5]} / {key[6]}")
        add(scope, "median_group1", r["median1"], c["median1"])
        add(scope, "median_group2", r["median2"], c["median2"])
        add(scope, "effect_cliffs_delta", r["effect"], c["effect"])
        add(scope, "p_value", f"{r['_p']:.6f}", f"{c['_p']:.6f}")
        add(scope, "p_holm", f"{r['_p_holm']:.6f}", f"{c['_p_holm']:.6f}")
        add(scope, "significant_holm_0.05", "yes" if r["_p_holm"] < 0.05 else "no",
            "yes" if c["_p_holm"] < 0.05 else "no")
        add(scope, "direction", "group1_higher" if float(r["effect"]) > 0 else
            ("group2_higher" if float(r["effect"]) < 0 else "equal"),
            "group1_higher" if float(c["effect"]) > 0 else
            ("group2_higher" if float(c["effect"]) < 0 else "equal"))
    blank_by_key = {(r["panel"], r["version"], r["length_tier"], r["panel_tier"]): r for r in blank_rows}
    for key, r in sorted(blank_by_key.items()):
        if key[1] != VERSION_B:
            continue
        c = blank_by_key[(key[0], CLEAN, key[2], key[3])]
        for q in ("genes", "markers", "genes_per_mb", "markers_per_mb", "set_b_mb"):
            add(f"Blank2 / {key[0]} / {key[2]} / {key[3]}", q, r[q], c[q], r["note"])
    write_tsv(f"{out_dir}/comparison.tsv",
              ["scope", "quantity", "B", "B_clean_density", "delta", "changed", "note"], side)

    # ---------- change_summary.tsv: does any direction, significance or named finding change?
    moved = [r for r in side if r["changed"] == "yes"]
    dir_rows = [r for r in side if r["quantity"] == "direction"]
    sig_rows = [r for r in side if r["quantity"] == "significant_holm_0.05"]
    named_moved = sorted({r["scope"] for r in moved if r["scope"].startswith("named bin ")})
    change_rows = [
        {"question": "any quantity at all moves between B and B-clean-density",
         "answer": "yes" if moved else "no",
         "detail": f"{len(moved)} of {len(side)} compared quantities differ"},
        {"question": "any comparison changes DIRECTION (sign of Cliff's delta)",
         "answer": "yes" if any(r["changed"] == "yes" for r in dir_rows) else "no",
         "detail": f"{sum(1 for r in dir_rows if r['changed'] == 'yes')} of {len(dir_rows)} "
                   f"comparison rows change direction"},
        {"question": "any comparison changes SIGNIFICANCE (Holm < 0.05)",
         "answer": "yes" if any(r["changed"] == "yes" for r in sig_rows) else "no",
         "detail": f"{sum(1 for r in sig_rows if r['changed'] == 'yes')} of {len(sig_rows)} "
                   f"comparison rows change significance"},
        {"question": "any NAMED BIN finding changes",
         "answer": "yes" if named_moved else "no",
         "detail": "; ".join(named_moved) if named_moved else
                   "L. populi 10_7, E. tasmaniensis 3551 and Pseudomonas_E 4550 are unchanged in both "
                   "panels at every tier"},
        {"question": "which bins the v5 bin rule drops",
         "answer": ";".join(sorted(b for b in cr.all_bin_ids() if not cr.keep_bin(CLEAN, b))),
         "detail": "the bin rule: >= 500 blank reads/Mb, an asm5 alignment to a blank contig and "
                   ">= 10 % of the bin's bases on flagged contigs"},
    ]
    write_tsv(f"{out_dir}/change_summary.tsv", ["question", "answer", "detail"], change_rows)

    # ---------- regression_checks.tsv
    checks = []

    def record(name, got_v, want_v):
        ok = str(got_v) == str(want_v)
        checks.append({"check": name, "got": got_v, "expected": want_v,
                       "result": "PASS" if ok else "FAIL"})
        return ok

    # B / primary length tier reproduces the published plant-association tiers that share our thresholds.
    # The published `bacterial_genes` row counts every cohort of the search at that tier, so the check does
    # too: our 60 animals, Blank2 and the 21 public bats, Kraken2-Bacteria contigs only.
    for ptier, want_genes, want_markers in cfg["pam_published_primary"]:
        rows = [r for r in cell("plant_association", VERSION_B, PRIMARY_TIER, ptier)
                if r["domain"] == cfg["bacteria_domain"]]
        record(f"plant_association B/primary/{ptier}: Kraken2-Bacteria marker genes",
               len(rows), want_genes)
        record(f"plant_association B/primary/{ptier}: markers found",
               len({r["marker"] for r in rows}), want_markers)
    # The published plant-pathogen run used its own 40/50/50 acceptance over set B >= 1500 bp, so it is
    # replayed at those thresholds (the hit file is unchanged) and compared with markers_by_contig.tsv.gz.
    ppm_pub = cfg["ppm_published"]
    kept, _d, _r = best_markers(cfg["ppm_hits"], panels["plant_pathogen"], max_evalue,
                                float(ppm_pub["min_identity"]), float(ppm_pub["min_query_cover"]),
                                float(ppm_pub["min_subject_cover"]))
    gmap = genes["plant_pathogen"]
    extra = pathogen_genes({"ppm_genes": cfg["ppm_genes"], "ppm_public_genes_dir": os.devnull},
                           set(kept) - set(gmap))
    ppm_rows = [(q, gmap.get(q) or extra.get(q)) for q in kept]
    ppm_rows = [(q, g) for q, g in ppm_rows if g and g[0] == "animals"]
    record("plant_pathogen B/primary at the published 40/50/50: marker genes",
           len(ppm_rows), ppm_pub["genes"])
    record("plant_pathogen B/primary at the published 40/50/50: markers found",
           len({kept[q][0] for q, _g in ppm_rows}), ppm_pub["markers"])
    # The published plant-association denominators are reproduced contig for contig.
    pub_denom_ok = True
    for r in rd(cfg["pam_animal_denom"]):
        tier = PRIMARY_TIER if r["length_class"] == "long" else SHORT_TIER
        if published_bp.get((r["unit"], tier, r["domain"]), 0) != int(r["contig_bp"]):
            pub_denom_ok = False
    record("plant_association denominators reproduced from the assembly headers",
           "yes" if pub_denom_ok else "no", "yes")
    record("bins dropped by the v5 bin rule",
           ";".join(sorted(b for b in cr.all_bin_ids() if not cr.keep_bin(CLEAN, b))),
           ";".join(sorted(cfg["expected_dropped_bins"])))
    write_tsv(f"{out_dir}/regression_checks.tsv", ["check", "got", "expected", "result"], checks)
    failed = [c for c in checks if c["result"] == "FAIL"]
    if failed:
        print(f"{len(failed)} regression checks FAILED: "
              f"{'; '.join(c['check'] for c in failed)}", file=sys.stderr)
        if check:
            die("regression checks failed")
    else:
        print(f"all {len(checks)} regression checks pass", file=sys.stderr)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--check"]
    if not args or not args[0].startswith("@"):
        die(__doc__.strip().splitlines()[-1])
    settings = json.load(open(args[0][1:]))
    rebuild(settings, args[1], args[2] if len(args) > 2 else None, "--check" in sys.argv)
