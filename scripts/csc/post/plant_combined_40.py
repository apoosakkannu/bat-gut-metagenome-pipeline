"""Patch 40: the plant-pathogen markers reported as ONE panel — the existing panel and the extension together.

usage: python3 -I plant_combined_40.py animals   <settings json> <out dir>
       python3 -I plant_combined_40.py families  <settings json> <out dir>
       python3 -I plant_combined_40.py noninsect <settings json> <out dir>
       python3 -I plant_combined_40.py bins      <settings json> <out dir>
       python3 -I plant_combined_40.py compare   <settings json> <out dir>

Check only. Nothing of patches 10h, 10i or 37 is re-run or rewritten; every table here is a new file, and the old
tables (S16a-c and S16g-i for the existing panel, S16d-f for the extension, S17e and S17g) keep their numbers and
their contents. No screen is run: both panels' per-animal screen tables are already on disk, the existing panel's
from scripts/csc/rules/plant_screens.smk and the extension's from patch 37's post_plant_ext_37_tables.

The combined panel's id is `plant_pathogen_combined`. A marker is counted once per panel, so a marker name that
occurs in both panels (the extension repeats some hrc and hrp names of the existing panel) is two markers of the
combined panel, keyed `<panel>__<marker>`; the marker_list columns are written in that form. The plant-association
panel is NOT part of the combined panel and is not read anywhere here.

animals   (Tables S16j, S16k, S16l, S16q)
  Per animal, tier and marker set, from the per-animal `markers_by_contig_<panel>_<tier>.tsv.gz` files of both
  panels: the markers of the combined panel, the markers of a family the panel marks `specific`, the genes, and the
  genes per megabase of set B (the megabases come from each panel's markers_by_sample.tsv, which must agree between
  the panels for the same animal, as both screens search the same contigs).
  by_diet.tsv (S16j) is the counterpart of Table S16a with two numerators beside each other, animals with at least
  one marker and animals with at least one marker of a specific family; tests.tsv (S16k) is the counterpart of Table
  S16b, Kruskal-Wallis between the diets of the animals of the set with Benjamini-Hochberg q over the 8 tests
  (2 marker sets x 4 measures) of each tier and animal set; by_animal.tsv (S16l) is the counterpart of S16c and S16f
  and holds the per-animal numbers the other two are built from.
  Animal sets are patch 10h's: all, set_b_<MIN>mb and two_studies.

  Patch 47 (18 December), on the same per-animal numbers, with no new screen and no new analysis:
    - by_animal.tsv gains, per tier and marker set, `specific_genes` and the four per-megabase values
      `genes_per_mb`, `specific_genes_per_mb`, `markers_per_mb` and `specific_markers_per_mb`, so that every
      summary below can be rebuilt from the per-animal rows. `genes_per_mb` counts EVERY marker gene of the
      combined panel, specific or not; the `specific_` values count only the markers of a family the panel
      marks specific.
    - per_mb.tsv (S16q) is the distribution of those four values in the form of Table S14aa: every animal of the
      animal set, 0 for an animal without a hit, divided by its megabases of screened contigs (set B), with the
      animals carrying a hit, the median, the quartiles, the range and the mean. The median, the quartiles and
      the mean are Table S14aa's own (scripts/csc/post/relative_14.py stats, quantile type 7).
    - per_mb.tsv and by_diet.tsv carry an `all_diets` row beside the five diets: every animal of the set once
      (the 270 animals of the set `all`). The Kruskal-Wallis tests of S16k and S16o are untouched; they test
      BETWEEN the diets and never see that row.
    - the S16j column that only repeated the number of animals is renamed `animals_with_screened_mb`, which is
      what it counts: the animals of the row whose set B megabases are known, the denominator of
      `median_genes_per_mb`.

families  (Tables S16m, S16n, S16o)
  The same animals by marker family over BOTH panels, in the form of Tables S16g, S16h and S16i. Every family of
  either panel is a row, including the extension's eps/xps, effector, t3ss, toxin and cwde families, with the
  `specific` flag of its own panel: the existing panel's from docs/plant_markers_loose_tier/loose_tier_panel.tsv and
  the extension's from resources/plant_pathogen_markers_ext/reference_proteins.tsv. Both flags are checked against
  the `specific` column the screens themselves wrote, and a disagreement stops the step.

noninsect (Table S16p)
  One row per marker gene of every animal OUTSIDE the insect-eating group, primary tier, both panels: the animal and
  its diet, the marker, its family and `specific` flag, the panel, the contig with its Kraken2 genus, the bin and
  the bin's GTDB genus when the contig is binned, and the hit's identity and covers. `excluded_marker` is carried so
  that the amylovoran and hrpR/hrpS rows can be seen as such.

bins      (Tables S17l and S17n)
  Bins of each GTDB genus with at least one marker, out of all bins of that genus, per tier, over both panels
  together and over each panel on its own, against the two denominators of Table S17g: every bin of the genus in
  Table S4 (`bins_s4`) and the high- and medium-quality bins of it (`bins_hq_mq`). The counting is patch 37's
  (scripts/csc/post/plant_panel_check_37.py, imported), run on the two panels' markers_by_bin.tsv together, with
  the animals of the genus beside the bins (`animals_with_marker`).
  The same step writes Table S17n, the animals per genus and marker family at each identity cut-off of
  `identity_cutoffs` (80, 85 and 90 %). That is a grain of its own — family and identity, counted in animals and
  including the genes on unbinned contigs — so it is a table beside the bin table, not a column of it, and the
  genus is given both as the Kraken2 genus of the contig and as the GTDB-Tk genus of the bin.

multifamily (Tables S17o, S17p)
  Per bin at the sens60 tier (identity >= 60 %): the different markers, the marker families and how many of them
  the panel marks specific, with the bin's animal and diet, its quality, and its genus — the GTDB-Tk genus where
  the bin has one and otherwise the commonest Kraken2 genus of the contigs its marker genes lie on. Two flags:
  `multi_marker_bin` (at least `multifamily_min_markers` different markers, at least one of a specific family)
  and `multi_family_bin` (at least `multifamily_min_families` families, at least one specific). Everything is
  given for the existing panel alone, the extension alone and the two together (`panel_scope`), because the
  counts the paper has so far are the existing panel's.
  The genus table (S17p) gives the animals and diets of the flagged bins and the full distribution of bins by
  marker count (1, 2, 3, 4, 5 or more), which is the evidence for where the cut sits, and the checks file counts
  the commensal control genera and the bins that reach the marker count with no specific family at all.

contigs   (Tables S17q, S17r)
  Per animal and Kraken2 genus of the contig at the sens60 tier, on contigs rather than bins, so that the
  unbinned marker genes are in: the different markers of that genus, how many are of a specific family, and the
  largest number of different markers sitting on ONE contig. An animal is flagged for a genus at
  `contig_min_markers` different markers with at least one of a specific family. Both marker sets (`all` and
  `no_hrpR_hrpS_ams`) and all three panel scopes are rows. The genus table (S17r) counts the flagged animals per
  diet, names their bat species, and carries an `any_genus` row that counts an animal once however many genera
  flag it.

compare   (Table S17m)
  Why Table S17e (patch 10i, the plant marker gene trees) and Table S17g (patch 37, bins per genus) do not hold the
  same bins, bin by bin. Both come from the same combined markers_by_bin.tsv of the existing panel at the primary
  tier, so the difference is entirely in the four filters patch 10i's `collect` step applies on top and patch 37
  does not:
    left_out_taxon          the bin is in patch 10's excluded_bins.tsv (the left-out taxa of the bin analysis)
    not_in_analysis_set     in_analysis_set is not `yes` (CSC analyses high- and medium-quality bins only)
    no_protein_recovered    no protein of the marker's best contig is in the sample's pyrodigal FASTA with a hit of
                            that marker, so the bin has no sequence for the tree (patch 10i's
                            bat_hits_without_protein.tsv)
    marker_not_in_panel     the marker is not a marker row of the tree step's panel files
  A bin can be dropped by more than one of them; every reason that applies is listed. The comparison is made on the
  existing panel at the primary tier, because that is the grain Table S17e has; the extension has no counterpart in
  Table S17e and is reported in the `panels` column only.

Standard library only. The Kruskal-Wallis test with the tie correction, the chi-square tail, the median and the
Benjamini-Hochberg q are patch 10h's (scripts/csc/post/plant_diet_10h.py, loaded by path and not changed); the
per-genus bin counting is patch 37's (scripts/csc/post/plant_panel_check_37.py, likewise).
"""
import collections
import csv
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
DIET_ORDER = ["plant", "insect", "blood", "meat", "fish"]
COMBINED = "plant_pathogen_combined"
MEASURES = [("markers", "markers of the combined panel"),
            ("genes_per_mb", "marker genes per megabase of set B"),
            ("specific_markers", "markers of a family the panel marks specific"),
            ("has_marker", "carries at least one marker of the combined panel (0/1)")]
FAM_MEASURES = [("specific_families", "distinct specific families of the animal"),
                ("specific_markers", "markers of a specific family of the animal"),
                ("has_specific_family", "carries at least one marker of a specific family (0/1)")]

DIET_COLS = ["animal_set", "tier", "panel", "marker_set", "diet", "animals", "animals_with_marker",
             "animals_with_marker_pct", "animals_with_specific_marker", "animals_with_specific_marker_pct",
             "median_markers", "median_specific_markers", "animals_with_screened_mb", "median_genes_per_mb",
             "animals_with_both_panels"]
# Patch 47: the diets of Table S16j and of the per-megabase table S16q, with `all_diets` as the last row — every
# animal of the animal set once, the 270 animals in the set `all`. The Kruskal-Wallis blocks are untouched: they
# test BETWEEN the five diets and never see this row.
ALL_DIETS = "all_diets"
# Patch 47 (Table S16q): per-megabase measures on the basis of Table S14aa — every animal of the set, 0 for an
# animal without a hit, divided by its megabases of screened contigs (set B), and the distribution of those values.
PER_MB_MEASURES = [
    ("specific_markers_per_mb", "markers of a family the panel marks specific, per Mb of screened contigs"),
    ("specific_genes_per_mb", "marker genes of a specific family, per Mb of screened contigs"),
    ("markers_per_mb", "markers of the combined panel, per Mb of screened contigs"),
    ("genes_per_mb", "marker genes of the combined panel, per Mb of screened contigs"),
]
PER_MB_COUNT = {"specific_markers_per_mb": "specific_markers", "specific_genes_per_mb": "specific_genes",
                "markers_per_mb": "markers", "genes_per_mb": "genes"}
PER_MB_COLS = ["animal_set", "tier", "panel", "marker_set", "measure", "description", "diet", "animals",
               "animals_with_screened_mb", "animals_with_a_hit", "animals_with_a_hit_pct", "per_mb_median",
               "per_mb_q1", "per_mb_q3", "per_mb_min", "per_mb_max", "per_mb_mean"]
TEST_COLS = ["animal_set", "tier", "panel", "marker_set", "measure", "description", "diets", "animals", "H", "df",
             "p", "q_bh", "bh_tests"]
FAM_COLS = ["panel", "family_id", "family", "specific", "diet", "animals", "animals_with_family",
            "animals_with_family_pct"]
FAM_DIET_COLS = ["animal_set", "tier", "panel", "marker_set", "diet", "animals", "animals_with_marker",
                 "animals_with_marker_pct", "animals_with_specific_family", "animals_with_specific_family_pct",
                 "median_specific_families", "median_specific_markers"]
FAM_TEST_COLS = ["animal_set", "tier", "panel", "marker_set", "measure", "description", "diets", "animals", "H",
                 "df", "p", "q_bh", "bh_tests"]
NONINSECT_COLS = ["sample", "study", "diet_sheet", "diet", "panel", "marker", "family_id", "family", "specific",
                  "excluded_marker", "tier", "contig", "contig_bp", "kraken2_genus", "length_class", "bin",
                  "gtdb_genus", "gtdb_name", "bin_quality", "gene", "reference_accession", "identity",
                  "query_cover", "subject_cover", "evalue", "bitscore"]
CMP_COLS = ["bin_id", "sample", "bin", "gtdb_genus", "gtdb_name", "quality", "in_analysis_set", "in_s17g", "in_s17e",
            "where", "reasons", "panels", "markers_s17g", "markers_s17e", "marker_list_s17g", "marker_list_s17e"]
CHECK_COLS = ["check", "value", "detail"]


def die(msg):
    sys.exit(f"plant_combined_40: {msg}")


def load(name):
    spec = importlib.util.spec_from_file_location(name, f"{HERE}/{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rd(path, opener=open):
    with opener(path, "rt", newline="") as h:
        return list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "NA") for c in cols})


def need(st, *keys):
    for k in keys:
        if k not in st:
            die(f"the settings have no {k}")
    return [st[k] for k in keys]


def panel_ids(st):
    return [p["panel_id"] for p in st["panels"]]


def contig_file(panel, tier):
    return f"markers_by_contig_{panel['panel_id']}_{tier}.tsv.gz"


def sheet_of(st):
    """{sample: row} of the set's sample table, with the five diets and the study."""
    rows = rd(st["samples_tsv"])
    sheet = {}
    for r in rows:
        r["diet5"] = DIET5.get(r.get("diet", ""), "")
        sheet[r["sample"]] = r
    if not sheet:
        die(f"{st['samples_tsv']}: no animal")
    return sheet


def panel_families(st):
    """{(panel_id, family_id): (family name, specific yes/no)} of both panels, decoy families left out.

    The existing panel's flag comes from the loose-tier panel table (`specific` yes/no, role marker) and the
    extension's from its own reference_proteins.tsv (`specific` true/false, decoy false), so each panel keeps the
    flag of the file that defines it.
    """
    out, src = {}, {}
    for p in st["panels"]:
        pid = p["panel_id"]
        path = p.get("families_tsv") or p["reference_tsv"]
        for r in rd(path):
            if r.get("role", "marker") != "marker":
                continue
            if str(r.get("decoy", "false")).lower() in ("true", "yes"):
                continue
            fid = r["family_id"]
            spec = "yes" if str(r["specific"]).lower() in ("true", "yes") else "no"
            key = (pid, fid)
            if key in out and out[key][1] != spec:
                die(f"{path}: family {fid} is both specific and not specific")
            out[key] = (r["family"], spec)
            src[key] = path
    if not out:
        die("no marker family in either panel's table")
    return out, src


def read_contigs(st, sheet, tiers):
    """{(sample, panel, tier): [row]} of the per-animal screen tables, read by path, plus which files were missing."""
    rows, missing, found = {}, [], collections.defaultdict(list)
    for s in sorted(sheet):
        for p in st["panels"]:
            for t in tiers:
                path = f"{p['runs_dir']}/{s}/{contig_file(p, t)}"
                if not os.path.exists(path):
                    missing.append({"sample": s, "panel": p["panel_id"], "tier": t, "path": path})
                    continue
                rows[(s, p["panel_id"], t)] = rd(path, gzip.open)
                found[(p["panel_id"], t)].append(s)
    if not rows:
        die("no markers_by_contig_<panel>_<tier>.tsv.gz of either panel for any animal of the sample table; the "
            "screens of the existing panel and post_plant_ext_37_tables of the extension must have finished")
    # The diet is only required of the animals that actually have a screen table.
    bad = sorted({s for (s, _p, _t) in rows if not sheet[s]["diet5"]})
    if bad:
        die(f"{st['samples_tsv']}: {bad[0]} has diet {sheet[bad[0]].get('diet')!r}, none of {sorted(DIET5)} "
            f"({len(bad)} animals)")
    return rows, missing, found


def set_b_mb(st, animals):
    """{sample: megabases of set B}, from each panel's markers_by_sample.tsv; the panels must agree."""
    mb, disagree = {}, []
    for p in st["panels"]:
        path = p["markers_by_sample"]
        if not os.path.exists(path):
            die(f"no {path}: the combined table of panel {p['panel_id']} is not there")
        for r in rd(path):
            s = r["sample"]
            if s not in animals:
                continue
            v = r.get("set_b_mb", "NA")
            if v in ("", "NA"):
                continue
            v = float(v)
            if s in mb and abs(mb[s] - v) > 1e-6:
                disagree.append({"sample": s, "panel": p["panel_id"], "a": mb[s], "b": v})
            mb[s] = v
    return mb, disagree


def sample_markers(st, animals):
    """{(sample, panel, tier, marker_set): markers} as each panel's own markers_by_sample.tsv counts them."""
    out = {}
    for p in st["panels"]:
        for r in rd(p["markers_by_sample"]):
            if r["panel"] != p["panel_id"] or r["sample"] not in animals:
                continue
            out[(r["sample"], r["panel"], r["tier"], r["marker_set"])] = int(r["markers"])
    return out


def per_animal(st, sheet, rows, families, tiers, marker_sets):
    """{(sample, tier, marker_set): counts} over both panels, and the families each animal carries."""
    out, fams = {}, {}
    for s in sorted(sheet):
        for t in tiers:
            for ms in marker_sets:
                genes, spec_genes = 0, 0
                marks, spec_marks, fam_keys, spec_fams, panels = set(), set(), set(), set(), set()
                for pid in panel_ids(st):
                    for r in rows.get((s, pid, t), []):
                        if ms != "all" and r.get("excluded_marker") == "yes":
                            continue
                        key = (pid, r["family_id"])
                        if key not in families:          # a decoy family, or a family of another panel
                            continue
                        genes += 1
                        mk = f"{pid}__{r['marker']}"
                        marks.add(mk)
                        fam_keys.add(key)
                        panels.add(pid)
                        if families[key][1] == "yes":
                            spec_genes += 1
                            spec_marks.add(mk)
                            spec_fams.add(key)
                out[(s, t, ms)] = {"genes": genes, "specific_genes": spec_genes, "markers": sorted(marks),
                                   "specific_markers": sorted(spec_marks),
                                   "families": sorted(fam_keys), "specific_families": sorted(spec_fams),
                                   "panels": sorted(panels)}
                if t == st.get("family_tier") and ms == st.get("family_marker_set"):
                    fams[s] = out[(s, t, ms)]
    return out, fams


def animal_sets(st, sheet, mb, animals):
    """[(name, [sample])]: patch 10h's three sets, built from the same sample table."""
    studies = set(st["studies"])
    sets = [("all", list(animals)),
            (f"set_b_{int(float(st['min_set_b_mb']))}mb",
             [s for s in animals if mb.get(s) is not None and mb[s] >= float(st["min_set_b_mb"])]),
            ("two_studies", [s for s in animals if sheet[s].get("study") in studies])]
    return sets


def diet_groups(sheet, animals):
    return {d: [s for s in animals if sheet[s]["diet5"] == d] for d in DIET_ORDER}


def step_animals(st, out_dir):
    m = load("plant_diet_10h")
    tiers, marker_sets = st["tiers"], st["marker_sets"]
    sheet = sheet_of(st)
    families, _src = panel_families(st)
    rows, missing, found = read_contigs(st, sheet, tiers)
    animals = sorted({s for (s, _p, _t) in rows})
    mb, mb_disagree = set_b_mb(st, set(animals))
    counts, _fams = per_animal(st, sheet, rows, families, tiers, marker_sets)

    # by_animal
    cols = ["sample", "study", "batch", "species", "diet_sheet", "diet", "set_b_mb"]
    sets = animal_sets(st, sheet, mb, animals)
    cols += [f"in_{name}" for name, _ in sets if name != "all"]
    measure_cols = [f"{t}__{ms}__{k}" for t in tiers for ms in marker_sets
                    for k in ("markers", "specific_markers", "genes", "specific_genes", "genes_per_mb",
                              "specific_genes_per_mb", "markers_per_mb", "specific_markers_per_mb",
                              "panels_with_marker")]
    cols += measure_cols + ["marker_list_primary_all"]
    members = {name: set(ss) for name, ss in sets}
    an_rows = []
    for s in animals:
        r = {"sample": s, "study": sheet[s].get("study", "NA"), "batch": sheet[s].get("batch", "NA"),
             "species": sheet[s].get("species", "NA"), "diet_sheet": sheet[s].get("diet", "NA"),
             "diet": sheet[s]["diet5"],
             "set_b_mb": m.num(mb.get(s), "{:.3f}") if mb.get(s) is not None else "NA"}
        for name, _ in sets:
            if name != "all":
                r[f"in_{name}"] = "yes" if s in members[name] else "no"
        for t in tiers:
            for ms in marker_sets:
                c = counts[(s, t, ms)]
                r[f"{t}__{ms}__markers"] = len(c["markers"])
                r[f"{t}__{ms}__specific_markers"] = len(c["specific_markers"])
                r[f"{t}__{ms}__genes"] = c["genes"]
                r[f"{t}__{ms}__specific_genes"] = c["specific_genes"]
                r[f"{t}__{ms}__genes_per_mb"] = (m.num(c["genes"] / mb[s]) if mb.get(s) else "NA")
                r[f"{t}__{ms}__specific_genes_per_mb"] = (m.num(c["specific_genes"] / mb[s]) if mb.get(s) else "NA")
                r[f"{t}__{ms}__markers_per_mb"] = (m.num(len(c["markers"]) / mb[s]) if mb.get(s) else "NA")
                r[f"{t}__{ms}__specific_markers_per_mb"] = (m.num(len(c["specific_markers"]) / mb[s])
                                                            if mb.get(s) else "NA")
                r[f"{t}__{ms}__panels_with_marker"] = len(c["panels"])
        r["marker_list_primary_all"] = ";".join(counts[(s, "primary", "all")]["markers"]) or "NA"
        an_rows.append(r)
    wr(f"{out_dir}/by_animal.tsv", cols, an_rows)

    def value(s, t, ms, key):
        c = counts[(s, t, ms)]
        if key == "markers":
            return len(c["markers"])
        if key == "specific_markers":
            return len(c["specific_markers"])
        if key == "specific_genes":
            return c["specific_genes"]
        if key == "genes":
            return c["genes"]
        if key == "has_marker":
            return 1 if c["markers"] else 0
        if not mb.get(s):                      # every per-megabase measure needs the animal's screened megabases
            return None
        if key == "specific_genes_per_mb":
            return c["specific_genes"] / mb[s]
        if key == "markers_per_mb":
            return len(c["markers"]) / mb[s]
        if key == "specific_markers_per_mb":
            return len(c["specific_markers"]) / mb[s]
        return c["genes"] / mb[s]

    diet_rows, test_rows, per_mb_rows = [], [], []
    p14 = load("relative_14")               # Table S14aa's own median, quartiles, range and mean
    for sname, ss in sets:
        by_diet = diet_groups(sheet, ss)
        # The five diets and, as the last row, every animal of the set together (patch 47).
        diet_items = [(d, by_diet[d]) for d in DIET_ORDER] + [(ALL_DIETS, sorted(ss))]
        for t in tiers:
            block = []
            for ms in marker_sets:
                for key, desc in PER_MB_MEASURES:
                    cnt = PER_MB_COUNT[key]
                    for d, group in diet_items:
                        if not group:
                            continue
                        vals = [(s, value(s, t, ms, key)) for s in group]
                        have = [(s, v) for s, v in vals if v is not None]
                        hit = [s for s, _v in have if value(s, t, ms, cnt)]
                        per_mb_rows.append({
                            "animal_set": sname, "tier": t, "panel": COMBINED, "marker_set": ms,
                            "measure": key, "description": desc, "diet": d, "animals": len(group),
                            "animals_with_screened_mb": len(have), "animals_with_a_hit": len(hit),
                            "animals_with_a_hit_pct": (m.num(100 * len(hit) / len(have), "{:.1f}")
                                                       if have else "NA"),
                            **p14.stats([v for _s, v in have], prefix="per_mb_")})
                for d, group in diet_items:
                    if not group:
                        continue
                    with_mk = [s for s in group if counts[(s, t, ms)]["markers"]]
                    with_sp = [s for s in group if counts[(s, t, ms)]["specific_markers"]]
                    both = [s for s in group if len(counts[(s, t, ms)]["panels"]) > 1]
                    gpm = [value(s, t, ms, "genes_per_mb") for s in group]
                    gpm = [v for v in gpm if v is not None]
                    diet_rows.append({
                        "animal_set": sname, "tier": t, "panel": COMBINED, "marker_set": ms, "diet": d,
                        "animals": len(group), "animals_with_marker": len(with_mk),
                        "animals_with_marker_pct": m.num(100 * len(with_mk) / len(group), "{:.1f}"),
                        "animals_with_specific_marker": len(with_sp),
                        "animals_with_specific_marker_pct": m.num(100 * len(with_sp) / len(group), "{:.1f}"),
                        "median_markers": m.num(m.median([value(s, t, ms, "markers") for s in group]), "{:g}"),
                        "median_specific_markers":
                            m.num(m.median([value(s, t, ms, "specific_markers") for s in group]), "{:g}"),
                        "animals_with_screened_mb": len(gpm),
                        "median_genes_per_mb": m.num(m.median(gpm)) if gpm else "NA",
                        "animals_with_both_panels": len(both)})
                for key, desc in MEASURES:
                    groups = []
                    for d in DIET_ORDER:
                        if not by_diet[d]:
                            continue
                        vals = [value(s, t, ms, key) for s in by_diet[d]]
                        groups.append([v for v in vals if v is not None])
                    h, df, p = m.kruskal(groups)
                    block.append({"animal_set": sname, "tier": t, "panel": COMBINED, "marker_set": ms,
                                  "measure": key, "description": desc,
                                  "diets": sum(1 for g in groups if g), "animals": sum(len(g) for g in groups),
                                  "H": m.num(h), "df": "NA" if df is None else df, "p": p})
            q, n_tests = m.bh([r["p"] for r in block])
            for r, qq in zip(block, q):
                r["p"], r["q_bh"], r["bh_tests"] = m.sig(r["p"]), m.sig(qq), n_tests
            test_rows += block
    wr(f"{out_dir}/by_diet.tsv", DIET_COLS, diet_rows)
    wr(f"{out_dir}/tests.tsv", TEST_COLS, test_rows)
    wr(f"{out_dir}/per_mb.tsv", PER_MB_COLS, per_mb_rows)

    # checks, including the cross-check against each panel's own markers_by_sample.tsv
    own = sample_markers(st, set(animals))
    mismatch = []
    for (s, pid, t), rr in sorted(rows.items()):
        for ms in marker_sets:
            if (s, pid, t, ms) not in own:
                continue
            mine = len({r["marker"] for r in rr
                        if (ms == "all" or r.get("excluded_marker") != "yes") and (pid, r["family_id"]) in families})
            if mine != own[(s, pid, t, ms)]:
                mismatch.append(f"{s}/{pid}/{t}/{ms}: {mine} vs {own[(s, pid, t, ms)]}")
    excluded_rows = [r for (s, pid, t), rr in rows.items() if t == "primary" for r in rr
                     if r.get("excluded_marker") == "yes"]
    excluded_animals = {s for (s, pid, t), rr in rows.items() if t == "primary"
                        for r in rr if r.get("excluded_marker") == "yes"}
    checks = [
        {"check": "animals with at least one screen table", "value": len(animals),
         "detail": f"{len(sheet)} in {st['samples_tsv']}"},
        {"check": "missing per-animal screen tables", "value": len(missing),
         "detail": ";".join(f"{x['panel']}/{x['tier']}/{x['sample']}" for x in missing[:20]) or "none"},
        {"check": "animals read per panel and tier", "value": len(found),
         "detail": ";".join(f"{p}/{t}={len(v)}" for (p, t), v in sorted(found.items()))},
        {"check": "set_b_mb disagreements between the panels", "value": len(mb_disagree),
         "detail": ";".join(f"{x['sample']} {x['a']} vs {x['b']}" for x in mb_disagree[:10]) or "none"},
        {"check": "markers disagreeing with the panel's markers_by_sample.tsv", "value": len(mismatch),
         "detail": ";".join(mismatch[:10]) or "none"},
        {"check": "animals of the all_diets row, all animals, primary tier", "value": len(sets[0][1]),
         "detail": "every animal of the set once; the five diet rows of the same block add up to it"},
        {"check": "animals with a specific marker per Mb, all animals, primary tier, marker set all",
         "value": next((r["animals_with_a_hit"] for r in per_mb_rows
                        if r["animal_set"] == "all" and r["tier"] == "primary" and r["marker_set"] == "all"
                        and r["measure"] == "specific_markers_per_mb" and r["diet"] == ALL_DIETS), "NA"),
         "detail": "Table S16q, the all_diets row; the animals without a hit are in the distribution with 0"},
        {"check": "marker families of the combined panel", "value": len(families),
         "detail": f"{sum(1 for v in families.values() if v[1] == 'yes')} specific"},
        {"check": "primary-tier genes flagged excluded_marker", "value": len(excluded_rows),
         "detail": f"{len({r['marker'] for r in excluded_rows})} markers "
                   f"({';'.join(sorted({r['marker'] for r in excluded_rows})[:20]) or 'none'}) in "
                   f"{len(excluded_animals)} animals; they are in marker_set `all` and out of "
                   f"`no_hrpR_hrpS_ams`"},
    ]
    wr(f"{out_dir}/animal_checks.tsv", CHECK_COLS, checks)
    for name, ss in sets:
        print(f"{name}: {len(ss)} animals", file=sys.stderr)
    if mb_disagree:
        die(f"the two panels report different set_b_mb for {mb_disagree[0]['sample']}; they search the same contigs")
    if mismatch:
        die(f"the contig tables and markers_by_sample.tsv disagree on the markers of {mismatch[0]}")
    prim = [r for r in diet_rows if r["animal_set"] == "all" and r["tier"] == "primary" and r["marker_set"] == "all"
            and r["diet"] != ALL_DIETS]
    print(f"all animals, primary tier, marker set all: "
          f"{sum(r['animals_with_marker'] for r in prim)} of {sum(r['animals'] for r in prim)} with a marker, "
          f"{sum(r['animals_with_specific_marker'] for r in prim)} with a specific one, "
          f"{sum(r['animals_with_both_panels'] for r in prim)} with markers of both panels", file=sys.stderr)


def step_families(st, out_dir):
    m = load("plant_diet_10h")
    tier, ms = st["family_tier"], st["family_marker_set"]
    sheet = sheet_of(st)
    families, src = panel_families(st)
    rows, _missing, _found = read_contigs(st, sheet, [tier])
    animals = sorted({s for (s, _p, _t) in rows})
    counts, _f = per_animal(st, sheet, rows, families, [tier], [ms])
    by_diet = diet_groups(sheet, animals)

    # the screens write a `specific` column of their own; it must agree with the panel files
    disagree = set()
    for (s, pid, t), rr in rows.items():
        for r in rr:
            key = (pid, r["family_id"])
            if key in families and r.get("specific", families[key][1]) != families[key][1]:
                disagree.add(f"{pid}/{r['family_id']}")

    fam_rows = []
    for (pid, fid), (name, spec) in sorted(families.items()):
        for d in DIET_ORDER:
            group = by_diet[d]
            if not group:
                continue
            n = sum(1 for s in group if (pid, fid) in set(counts[(s, tier, ms)]["families"]))
            fam_rows.append({"panel": pid, "family_id": fid, "family": name, "specific": spec, "diet": d,
                             "animals": len(group), "animals_with_family": n,
                             "animals_with_family_pct": m.num(100 * n / len(group), "{:.1f}")})
    wr(f"{out_dir}/by_family_diet.tsv", FAM_COLS, fam_rows)

    diet_rows = []
    for d in DIET_ORDER:
        group = by_diet[d]
        if not group:
            continue
        with_mk = sum(1 for s in group if counts[(s, tier, ms)]["markers"])
        with_sp = sum(1 for s in group if counts[(s, tier, ms)]["specific_families"])
        diet_rows.append({
            "animal_set": "all", "tier": tier, "panel": COMBINED, "marker_set": ms, "diet": d,
            "animals": len(group), "animals_with_marker": with_mk,
            "animals_with_marker_pct": m.num(100 * with_mk / len(group), "{:.1f}"),
            "animals_with_specific_family": with_sp,
            "animals_with_specific_family_pct": m.num(100 * with_sp / len(group), "{:.1f}"),
            "median_specific_families":
                m.num(m.median([len(counts[(s, tier, ms)]["specific_families"]) for s in group]), "{:g}"),
            "median_specific_markers":
                m.num(m.median([len(counts[(s, tier, ms)]["specific_markers"]) for s in group]), "{:g}")})
    wr(f"{out_dir}/specific_by_diet.tsv", FAM_DIET_COLS, diet_rows)

    block = []
    for key, desc in FAM_MEASURES:
        groups = []
        for d in DIET_ORDER:
            if not by_diet[d]:
                continue
            vals = []
            for s in by_diet[d]:
                c = counts[(s, tier, ms)]
                if key == "has_specific_family":
                    vals.append(1 if c["specific_families"] else 0)
                else:
                    vals.append(len(c[key]))
            groups.append(vals)
        h, df, p = m.kruskal(groups)
        block.append({"animal_set": "all", "tier": tier, "panel": COMBINED, "marker_set": ms, "measure": key,
                      "description": desc, "diets": sum(1 for g in groups if g),
                      "animals": sum(len(g) for g in groups), "H": m.num(h),
                      "df": "NA" if df is None else df, "p": p})
    q, n_tests = m.bh([r["p"] for r in block])
    for r, qq in zip(block, q):
        r["p"], r["q_bh"], r["bh_tests"] = m.sig(r["p"]), m.sig(qq), n_tests
    wr(f"{out_dir}/specific_tests.tsv", FAM_TEST_COLS, block)

    checks = [{"check": "animals read", "value": len(animals), "detail": f"tier {tier}, marker set {ms}"},
              {"check": "marker families", "value": len(families),
               "detail": ";".join(f"{p}:{f}={'specific' if v[1] == 'yes' else 'not specific'}"
                                  for (p, f), v in sorted(families.items()))},
              {"check": "specific-flag sources", "value": len(set(src.values())),
               "detail": ";".join(sorted(set(src.values())))},
              {"check": "families whose specific flag disagrees with the screens", "value": len(disagree),
               "detail": ";".join(sorted(disagree)) or "none"}]
    wr(f"{out_dir}/family_checks.tsv", CHECK_COLS, checks)
    if disagree:
        die(f"the `specific` column of the screens disagrees with the panel files for {sorted(disagree)}")
    print(f"{len(families)} families of {len(panel_ids(st))} panels, {len(animals)} animals", file=sys.stderr)


def step_noninsect(st, out_dir):
    tier = st["family_tier"]
    insect = st.get("insect_diet", "insect")
    sheet = sheet_of(st)
    families, _src = panel_families(st)
    rows, _missing, _found = read_contigs(st, sheet, [tier])
    out = []
    for (s, pid, t), rr in sorted(rows.items()):
        if sheet[s]["diet5"] == insect:
            continue
        for r in rr:
            key = (pid, r["family_id"])
            if key not in families:
                continue
            out.append({"sample": s, "study": sheet[s].get("study", "NA"),
                        "diet_sheet": sheet[s].get("diet", "NA"), "diet": sheet[s]["diet5"], "panel": pid,
                        "marker": r["marker"], "family_id": r["family_id"], "family": families[key][0],
                        "specific": families[key][1], "excluded_marker": r.get("excluded_marker", "NA"),
                        "tier": t, "contig": r.get("contig", "NA"), "contig_bp": r.get("contig_bp", "NA"),
                        "kraken2_genus": r.get("kraken2_genus", "NA"),
                        "length_class": r.get("length_class", "NA"), "bin": r.get("bin") or "none",
                        "gtdb_genus": r.get("gtdb_genus", "NA"), "gtdb_name": r.get("gtdb_name", "NA"),
                        "bin_quality": r.get("bin_quality", "NA"), "gene": r.get("gene", "NA"),
                        "reference_accession": r.get("reference_accession", "NA"),
                        "identity": r.get("identity", "NA"), "query_cover": r.get("query_cover", "NA"),
                        "subject_cover": r.get("subject_cover", "NA"), "evalue": r.get("evalue", "NA"),
                        "bitscore": r.get("bitscore", "NA")})
    out.sort(key=lambda r: (r["diet"], r["sample"], r["panel"], r["marker"], r["contig"]))
    wr(f"{out_dir}/markers_outside_insect.tsv", NONINSECT_COLS, out)
    animals = {r["sample"] for r in out}
    print(f"{len(out)} marker genes of {len(animals)} animals outside the {insect}-eating group "
          f"({len({(r['sample'], r['panel'], r['marker']) for r in out})} animal-markers)", file=sys.stderr)


def step_bins(st, out_dir):
    """Bins per GTDB genus over both panels, with patch 37's counting (imported, not restated).

    Anbu, 17 December: `bins_with_specific_marker` and `animals_with_specific_marker` beside the marker columns,
    so the Results can cite this table for the specific markers directly instead of going through Table S16m. A
    marker is specific when the family table of its own panel marks its family so, which is `panel_families`'s
    rule: the loose-tier panel for the existing panel and reference_proteins.tsv for the extension.
    """
    check = load("plant_panel_check_37")
    families, _fam_src = panel_families(st)
    s4 = st["s4_bins"]
    if not os.path.exists(s4):
        die(f"no {s4}: run the paper tables first (it is Table S4, read by path)")
    qualities = set(st["qualities"])
    allbins = rd(s4)
    if not allbins:
        die(f"{s4}: no bin rows")
    genus = {b["bin_id"]: (b["gtdb_genus"] or "NA") or "NA" for b in allbins}
    good = {b["bin_id"] for b in allbins if b["quality"] in qualities}
    total_s4 = collections.Counter(genus.values())
    total_good = collections.Counter(genus[b] for b in good)

    hits = collections.defaultdict(lambda: {"bins": set(), "markers": set(), "animals": set(),
                                            "spec_bins": set(), "spec_animals": set(), "spec_markers": set()})
    tiers = set()
    for p in st["panels"]:
        path = p["markers_by_bin"]
        if not os.path.exists(path):
            die(f"no {path}: the combined bin table of panel {p['panel_id']} is not there")
        for r in rd(path):
            if r["panel"] != p["panel_id"]:
                continue
            bin_id = f"{r['sample']}__{r['bin']}"
            if bin_id not in genus:
                continue
            tiers.add(r["tier"])
            mk = f"{r['panel']}__{r['marker']}"
            fam = families.get((r["panel"], r["family_id"]))
            specific = bool(fam) and fam[1] == "yes"
            for who in (r["panel"], COMBINED):
                h = hits[(who, r["tier"], genus[bin_id])]
                h["bins"].add(bin_id)
                h["markers"].add(mk)
                h["animals"].add(r["sample"])
                if specific:
                    h["spec_bins"].add(bin_id)
                    h["spec_animals"].add(r["sample"])
                    h["spec_markers"].add(mk)
    if not tiers:
        die("no bin row of either panel is a bin of Table S4")

    empty = {"bins": set(), "markers": set(), "animals": set(), "spec_bins": set(), "spec_animals": set(),
             "spec_markers": set()}
    rows = []
    for who in panel_ids(st) + [COMBINED]:
        for tier in sorted(tiers):
            for g in sorted(total_s4):
                h = hits.get((who, tier, g), empty)
                n_good = len(h["bins"] & good)
                rows.append({"panel": who, "tier": tier, "gtdb_genus": g, "bins_s4": total_s4[g],
                             "bins_hq_mq": total_good[g], "bins_with_marker": len(h["bins"]),
                             "bins_with_marker_hq_mq": n_good,
                             "bins_with_specific_marker": len(h["spec_bins"]),
                             "bins_with_specific_marker_hq_mq": len(h["spec_bins"] & good),
                             "bins_with_marker_pct_s4": check.pct(len(h["bins"]), total_s4[g]),
                             "bins_with_marker_pct_hq_mq": check.pct(n_good, total_good[g]),
                             "bins_with_specific_marker_pct_s4": check.pct(len(h["spec_bins"]), total_s4[g]),
                             "animals_with_marker": len(h["animals"]),
                             "animals_with_specific_marker": len(h["spec_animals"]),
                             "markers": len(h["markers"]),
                             "specific_markers": len(h["spec_markers"]),
                             "marker_list": ";".join(sorted(h["markers"])) or "NA",
                             "specific_marker_list": ";".join(sorted(h["spec_markers"])) or "NA"})
    cols = (check.BINS_COLS[:6]
            + ["bins_with_marker_hq_mq", "bins_with_specific_marker", "bins_with_specific_marker_hq_mq"]
            + check.BINS_COLS[6:8] + ["bins_with_specific_marker_pct_s4",
                                      "animals_with_marker", "animals_with_specific_marker"]
            + check.BINS_COLS[8:9] + ["specific_markers"] + check.BINS_COLS[9:] + ["specific_marker_list"])
    wr(f"{out_dir}/bins_by_genus.tsv", cols, rows)
    bins_checks_40(st, out_dir, rows)
    step_identity(st, out_dir)
    print(f"{len(total_s4)} GTDB genera, {sum(total_s4.values())} bins in Table S4 "
          f"({sum(total_good.values())} high or medium); "
          f"{len({r['gtdb_genus'] for r in rows if r['panel'] == COMBINED and r['bins_with_marker']})} genera with a "
          f"marker of the combined panel", file=sys.stderr)


def bins_checks_40(st, out_dir, rows):
    """The hand counts of the specific-marker columns beside the observed ones (Anbu, 17 December).

    One row per genus the hand list names, plus every genus that carries a specific marker and is not named, so
    the file says what the table adds as well as what it confirms. A disagreement is reported, not fatal.
    """
    tier = st["specific_check_tier"]
    panel = st["specific_check_panel"]
    obs = {r["gtdb_genus"]: r for r in rows if r["panel"] == panel and r["tier"] == tier}
    hand = {g: int(n) for g, n in (st.get("specific_check_bins") or [])}
    out = []
    for g, n in sorted(hand.items()):
        r = obs.get(g)
        got = r["bins_with_specific_marker"] if r else "NA"
        detail = "agree" if got == n else ("DISAGREE: the genus is not a row of Table S4" if r is None
                                           else "DISAGREE")
        out.append({"check": f"bins_with_specific_marker {g}", "value": f"hand {n} / table {got}",
                    "detail": detail})
    extra = sorted(g for g, r in obs.items() if r["bins_with_specific_marker"] and g not in hand)
    out.append({"check": "genera_with_a_specific_marker_not_named_by_hand", "value": len(extra),
                "detail": ";".join(f'{g}:{obs[g]["bins_with_specific_marker"]}' for g in extra)[:4000] or "none"})
    out.append({"check": "genera_with_a_specific_marker", "value": sum(
                    1 for r in obs.values() if r["bins_with_specific_marker"]),
                "detail": f"panel {panel}, tier {tier}"})
    wr(f"{out_dir}/bins_checks.tsv", CHECK_COLS, out)
    bad = [r for r in out if r["detail"] == "DISAGREE"]
    print(f"bins: {len(hand)} hand counts of bins_with_specific_marker, {len(bad)} disagree"
          + (": " + ";".join(f'{r["check"]} {r["value"]}' for r in bad) if bad else ""), file=sys.stderr)


def step_identity(st, out_dir):
    """Animals per genus and marker family at the identity cut-offs of `identity_cutoffs` (Anbu, 17 December).

    The bin table above counts BINS per genus; this counts ANIMALS per genus and family, which is a grain of its
    own, so it is a table beside it rather than a column of it. The genus is given twice, because a marker gene
    does not have to be in a bin: `contig_kraken2` is the Kraken2 genus of the contig the gene is on (the genus
    column of the per-animal screen tables, which also covers the unbinned contigs — RAE_6's amylovoran contigs are
    unbinned), and `bin_gtdb` the GTDB-Tk genus of its bin, counted on the binned genes only.
    The cut-offs sit on top of the primary tier, so the lowest of them cannot be below that tier's 80 % identity.
    """
    cutoffs = [float(x) for x in st["identity_cutoffs"]]
    tier = st["family_tier"]
    sheet = sheet_of(st)
    families, _src = panel_families(st)
    rows, _missing, _found = read_contigs(st, sheet, [tier])
    agg = collections.defaultdict(lambda: {c: {"animals": set(), "genes": 0, "markers": set()} for c in cutoffs})
    for (s, pid, _t), rr in sorted(rows.items()):
        for r in rr:
            key = (pid, r["family_id"])
            if key not in families:
                continue
            ident = float(r["identity"])
            for source, g in (("contig_kraken2", r.get("kraken2_genus") or "NA"),
                              ("bin_gtdb", r.get("gtdb_genus") or "NA")):
                if source == "bin_gtdb" and not (r.get("bin") or "").strip():
                    continue
                for c in cutoffs:
                    if ident < c:
                        continue
                    a = agg[(source, g, pid, r["family_id"])][c]
                    a["animals"].add(s)
                    a["genes"] += 1
                    a["markers"].add(r["marker"])
    cols = ["genus_source", "genus", "panel", "family_id", "family", "specific", "tier"]
    for c in cutoffs:
        cols += [f"animals_ge{c:g}", f"genes_ge{c:g}", f"markers_ge{c:g}", f"marker_list_ge{c:g}"]
    out = []
    for (source, g, pid, fid), per in sorted(agg.items()):
        r = {"genus_source": source, "genus": g, "panel": pid, "family_id": fid,
             "family": families[(pid, fid)][0], "specific": families[(pid, fid)][1], "tier": tier}
        for c in cutoffs:
            r[f"animals_ge{c:g}"] = len(per[c]["animals"])
            r[f"genes_ge{c:g}"] = per[c]["genes"]
            r[f"markers_ge{c:g}"] = len(per[c]["markers"])
            r[f"marker_list_ge{c:g}"] = ";".join(sorted(per[c]["markers"])) or "NA"
        out.append(r)
    wr(f"{out_dir}/animals_by_genus_family_identity.tsv", cols, out)
    print(f"{len(out)} genus x family rows at the cut-offs {cutoffs}", file=sys.stderr)


def step_compare(st, out_dir):
    """Table S17e against Table S17g, bin by bin, with the reason for every difference."""
    tier, pid = st["compare_tier"], st["compare_panel"]
    s4, bat_hits, missing_path, excluded_path = need(st, "s4_bins", "bat_hits", "bat_hits_missing", "excluded_bins")
    for path, what in ((s4, "Table S4 (the paper tables)"),
                       (bat_hits, "Table S17e (post_plant_trees_10i_collect, patch 10i)"),
                       (missing_path, "patch 10i's bat_hits_without_protein.tsv")):
        if not os.path.exists(path):
            die(f"no {path}: {what} has not been built in this set; it is read by path, not as a rule input")
    s4rows = rd(s4)
    info = {b["bin_id"]: b for b in s4rows}

    by_bin = None
    for p in st["panels"]:
        if p["panel_id"] == pid:
            by_bin = p["markers_by_bin"]
    if by_bin is None:
        die(f"{pid} is not one of the panels of the settings")

    s17g, s17g_meta = collections.defaultdict(set), {}
    for r in rd(by_bin):
        if r["panel"] != pid or r["tier"] != tier:
            continue
        bid = f"{r['sample']}__{r['bin']}"
        s17g[bid].add(r["marker"])
        s17g_meta[bid] = r

    s17e, s17e_panels = collections.defaultdict(set), collections.defaultdict(set)
    for r in rd(bat_hits):
        bid = f"{r['sample']}__{r['bin']}"
        s17e_panels[bid].add(r["panel"])
        if r["panel"] == pid:
            s17e[bid].add(r["marker"])

    no_protein = collections.defaultdict(set)
    for r in rd(missing_path):
        if r.get("panel", pid) == pid:
            no_protein[f"{r['sample']}__{r['bin']}"].add(r["marker"])
    left_out = set()
    if excluded_path and excluded_path != "NONE" and os.path.exists(excluded_path):
        left_out = {f"{r['sample']}__{r['bin']}" for r in rd(excluded_path)}

    tree_markers = set()
    for p in st["panels"]:
        if p["panel_id"] != pid:
            continue
        for r in rd(p.get("families_tsv") or p["reference_tsv"]):
            if r.get("role", "marker") == "marker" and str(r.get("decoy", "false")).lower() not in ("true", "yes"):
                tree_markers.add(r["marker"])

    rows = []
    for bid in sorted(set(s17g) | set(s17e)):
        in_g, in_e = bid in s17g, bid in s17e
        meta = s17g_meta.get(bid, {})
        b = info.get(bid, {})
        analysis = meta.get("in_analysis_set", b.get("analysis_set", "NA"))
        reasons = []
        if in_g and not in_e:
            if bid in left_out:
                reasons.append("left_out_taxon")
            if analysis != "yes":
                reasons.append("not_in_analysis_set")
            if bid in no_protein:
                reasons.append("no_protein_recovered")
            if tree_markers and not (s17g[bid] & tree_markers):
                reasons.append("marker_not_in_panel")
            if not reasons:
                reasons.append("unexplained")
        elif in_e and not in_g:
            reasons.append("only_in_s17e")
        rows.append({
            "bin_id": bid, "sample": bid.rsplit("__", 1)[0], "bin": bid.rsplit("__", 1)[-1],
            "gtdb_genus": meta.get("gtdb_genus") or b.get("gtdb_genus", "NA"),
            "gtdb_name": meta.get("gtdb_name") or b.get("gtdb_species", "NA"),
            "quality": meta.get("quality") or b.get("quality", "NA"), "in_analysis_set": analysis,
            "in_s17g": "yes" if in_g else "no", "in_s17e": "yes" if in_e else "no",
            "where": "both" if in_g and in_e else ("s17g_only" if in_g else "s17e_only"),
            "reasons": ";".join(reasons) or "none",
            "panels": ";".join(sorted(s17e_panels.get(bid, {pid}))),
            "markers_s17g": len(s17g.get(bid, ())), "markers_s17e": len(s17e.get(bid, ())),
            "marker_list_s17g": ";".join(sorted(s17g.get(bid, ()))) or "NA",
            "marker_list_s17e": ";".join(sorted(s17e.get(bid, ()))) or "NA"})
    rows.sort(key=lambda r: (r["where"], r["gtdb_genus"], r["bin_id"]))
    wr(f"{out_dir}/s17e_vs_s17g.tsv", CMP_COLS, rows)

    counts = collections.Counter(r["where"] for r in rows)
    reasons = collections.Counter(x for r in rows for x in r["reasons"].split(";") if x != "none")
    checks = [{"check": "bins in both tables", "value": counts["both"], "detail": f"panel {pid}, tier {tier}"},
              {"check": "bins in Table S17g only", "value": counts["s17g_only"],
               "detail": ";".join(f"{k}={v}" for k, v in sorted(reasons.items())) or "none"},
              {"check": "bins in Table S17e only", "value": counts["s17e_only"],
               "detail": ";".join(r["bin_id"] for r in rows if r["where"] == "s17e_only")[:400] or "none"},
              {"check": "bins with no reason found", "value": sum(1 for r in rows if r["reasons"] == "unexplained"),
               "detail": ";".join(r["bin_id"] for r in rows if r["reasons"] == "unexplained")[:400] or "none"}]
    wr(f"{out_dir}/s17e_vs_s17g_checks.tsv", CHECK_COLS, checks)
    print(f"{counts['both']} bins in both, {counts['s17g_only']} in S17g only, {counts['s17e_only']} in S17e only; "
          f"reasons {dict(reasons)}", file=sys.stderr)


def step_multifamily(st, out_dir):
    """Per bin at the sensitivity tier: markers, marker families and specific families (Anbu, 17 December).

    Two flags, both read on the same bins, so that the cut can be judged rather than assumed:
      multi_marker_bin   at least `multifamily_min_markers` different markers, of which at least one belongs to a
                         family the panel marks specific
      multi_family_bin   at least `multifamily_min_families` different families, of which at least one is specific
    Everything is given three times, in the `panel_scope` column: the existing panel alone, the extension alone
    and the two together, because the counts the paper has so far are the existing panel's.

    The genus is the bin's GTDB-Tk genus where it has one, and otherwise the commonest Kraken2 genus of the
    contigs the bin's marker genes lie on (`genus_source` says which, and both are kept as columns).

    The genus table beside it gives the animals and diets of the flagged bins and the whole distribution of bins
    by marker count (1, 2, 3, 4, 5 or more), which is the evidence for where the cut sits: a genus whose bins all
    carry one or two markers is carrying shared genes, not a cluster.
    """
    tier = st["multifamily_tier"]
    min_fam = int(st["multifamily_min_families"])
    min_spec = int(st["multifamily_min_specific"])
    min_mk = int(st["multifamily_min_markers"])
    families, _src = panel_families(st)
    sheet = sheet_of(st)

    # the Kraken2 genus of the contigs a bin's marker genes lie on, for the bins GTDB-Tk did not name
    contig_rows, _missing, _found = read_contigs(st, sheet, [tier])
    kraken = collections.defaultdict(collections.Counter)
    for (s, pid, _t), rr in contig_rows.items():
        for r in rr:
            b = (r.get("bin") or "").strip()
            if b and (r.get("kraken2_genus") or "NA") != "NA":
                kraken[f"{s}__{b}"][r["kraken2_genus"]] += 1

    bins = {}
    for p in st["panels"]:
        path = p["markers_by_bin"]
        if not os.path.exists(path):
            die(f"no {path}: the combined bin table of panel {p['panel_id']} is not there")
        for r in rd(path):
            if r["panel"] != p["panel_id"] or r["tier"] != tier:
                continue
            key = (p["panel_id"], r["family_id"])
            if key not in families:
                continue
            bid = f"{r['sample']}__{r['bin']}"
            b = bins.setdefault(bid, {"sample": r["sample"], "bin": r["bin"],
                                      "gtdb_genus": (r.get("gtdb_genus") or "NA") or "NA",
                                      "gtdb_name": (r.get("gtdb_name") or "NA") or "NA",
                                      "quality": r.get("quality", "NA"),
                                      "in_analysis_set": r.get("in_analysis_set", "NA"),
                                      "per_scope": collections.defaultdict(
                                          lambda: {"markers": set(), "families": set(), "specific": set()})})
            for scope in (p["panel_id"], COMBINED):
                v = b["per_scope"][scope]
                v["markers"].add(f"{p['panel_id']}__{r['marker']}")
                v["families"].add(key)
                if families[key][1] == "yes":
                    v["specific"].add(key)
    if not bins:
        die(f"no bin of either panel has a marker at tier {tier}")

    scopes = panel_ids(st) + [COMBINED]
    rows = []
    for bid, b in sorted(bins.items()):
        gtdb = b["gtdb_genus"]
        k2 = kraken[bid].most_common(1)[0][0] if kraken.get(bid) else "NA"
        genus = gtdb if gtdb not in ("", "NA") else k2
        source = "gtdbtk" if gtdb not in ("", "NA") else ("kraken2_contigs" if k2 != "NA" else "none")
        diet = sheet.get(b["sample"], {}).get("diet5", "NA") or "NA"
        for scope in scopes:
            v = b["per_scope"].get(scope)
            if not v or not v["markers"]:
                continue
            rows.append({
                "panel_scope": scope, "bin_id": bid, "sample": b["sample"],
                "diet": diet, "bin": b["bin"], "tier": tier, "genus": genus, "genus_source": source,
                "gtdb_genus": gtdb, "gtdb_name": b["gtdb_name"], "kraken2_genus": k2,
                "quality": b["quality"], "in_analysis_set": b["in_analysis_set"],
                "markers": len(v["markers"]), "families": len(v["families"]),
                "specific_families": len(v["specific"]),
                "multi_marker_bin": "yes" if (len(v["markers"]) >= min_mk and v["specific"]) else "no",
                "multi_family_bin": "yes" if (len(v["families"]) >= min_fam and len(v["specific"]) >= min_spec)
                                    else "no",
                "family_list": ";".join(f"{p}:{f}" for p, f in sorted(v["families"])),
                "specific_family_list": ";".join(f"{p}:{f}" for p, f in sorted(v["specific"])) or "NA",
                "marker_list": ";".join(sorted(v["markers"]))})
    rows.sort(key=lambda r: (r["panel_scope"], r["multi_marker_bin"] == "no", -r["markers"], r["genus"],
                             r["bin_id"]))
    cols = ["panel_scope", "bin_id", "sample", "diet", "bin", "tier", "genus", "genus_source", "gtdb_genus",
            "gtdb_name", "kraken2_genus", "quality", "in_analysis_set", "markers", "families",
            "specific_families", "multi_marker_bin", "multi_family_bin", "family_list", "specific_family_list",
            "marker_list"]
    wr(f"{out_dir}/bins_by_family_count.tsv", cols, rows)

    buckets = ["1", "2", "3", "4", "5_or_more"]

    def bucket(n):
        return str(n) if n < 5 else "5_or_more"

    per = collections.defaultdict(lambda: {"bins": 0, "animals": set(), "diets": set(),
                                           "dist": collections.Counter(), "mk": [], "fam": [],
                                           "five_plus": 0, "max": 0})
    for r in rows:
        g = per[(r["panel_scope"], r["genus"])]
        g["bins"] += 1
        g["animals"].add(r["sample"])
        g["diets"].add(r["diet"])
        g["dist"][bucket(r["markers"])] += 1
        g["max"] = max(g["max"], r["markers"])
        if r["markers"] >= min_mk:
            g["five_plus"] += 1
        if r["multi_marker_bin"] == "yes":
            g["mk"].append(r)
        if r["multi_family_bin"] == "yes":
            g["fam"].append(r)
    gcols = (["panel_scope", "genus", "tier", "bins_with_markers", "animals_with_markers", "diets",
              "max_markers_in_a_bin"] + [f"bins_with_{b}_markers" for b in buckets]
             + ["bins_with_min_markers", "multi_marker_bins", "multi_marker_animals", "multi_marker_diets",
                "multi_marker_animal_diets", "multi_marker_bin_list", "multi_family_bins",
                "multi_family_bin_list"])
    grows = []
    for (scope, g), v in sorted(per.items(), key=lambda kv: (kv[0][0], -len(kv[1]["mk"]), -kv[1]["bins"],
                                                             kv[0][1])):
        r = {"panel_scope": scope, "genus": g, "tier": tier, "bins_with_markers": v["bins"],
             "animals_with_markers": len(v["animals"]), "diets": ";".join(sorted(v["diets"])),
             "max_markers_in_a_bin": v["max"], "bins_with_min_markers": v["five_plus"],
             "multi_marker_bins": len(v["mk"]),
             "multi_marker_animals": len({x["sample"] for x in v["mk"]}),
             "multi_marker_diets": ";".join(sorted({x["diet"] for x in v["mk"]})) or "NA",
             "multi_marker_animal_diets": ";".join(sorted({f"{x['sample']}({x['diet']})" for x in v["mk"]}))
                                          or "NA",
             "multi_marker_bin_list": ";".join(sorted(x["bin_id"] for x in v["mk"])) or "NA",
             "multi_family_bins": len(v["fam"]),
             "multi_family_bin_list": ";".join(sorted(x["bin_id"] for x in v["fam"])) or "NA"}
        for b in buckets:
            r[f"bins_with_{b}_markers"] = v["dist"][b]
        grows.append(r)
    wr(f"{out_dir}/multi_family_by_genus.tsv", gcols, grows)

    controls = st.get("multifamily_control_genera", [])
    checks = []
    for scope in scopes:
        sub = [r for r in rows if r["panel_scope"] == scope]
        flagged = [r for r in sub if r["multi_marker_bin"] == "yes"]
        five = [r for r in sub if r["markers"] >= min_mk]
        by_genus = collections.Counter(r["genus"] for r in flagged)
        checks += [
            {"check": f"{scope}: bins with at least one marker", "value": len(sub),
             "detail": f"tier {tier}, {len({r['genus'] for r in sub})} genera"},
            {"check": f"{scope}: bins with at least {min_mk} markers", "value": len(five),
             "detail": ";".join(f"{g}={n}" for g, n in
                                sorted(collections.Counter(r["genus"] for r in five).items()))or "none"},
            {"check": f"{scope}: multi-marker bins (>= {min_mk} markers, >= 1 specific)", "value": len(flagged),
             "detail": ";".join(f"{g}={n}" for g, n in sorted(by_genus.items())) or "none"},
            {"check": f"{scope}: bins with {min_mk}+ markers but no specific family",
             "value": len(five) - len(flagged),
             "detail": ";".join(sorted(r["bin_id"] + f"({r['genus']})" for r in five
                                       if r["multi_marker_bin"] == "no")) or "none"},
            {"check": f"{scope}: multi-family bins (>= {min_fam} families, >= {min_specific_label(min_spec)})",
             "value": sum(1 for r in sub if r["multi_family_bin"] == "yes"),
             "detail": ";".join(f"{g}={n}" for g, n in sorted(collections.Counter(
                 r["genus"] for r in sub if r["multi_family_bin"] == "yes").items())) or "none"},
            {"check": f"{scope}: the commensal control genera", "value": len(controls),
             "detail": ";".join(f"{g}: {sum(1 for r in flagged if r['genus'] == g)} flagged of "
                                f"{sum(1 for r in sub if r['genus'] == g)} bins with a marker"
                                for g in controls) or "none"},
            {"check": f"{scope}: bins whose genus came from the Kraken2 contigs", "value":
                sum(1 for r in sub if r["genus_source"] == "kraken2_contigs"),
             "detail": ";".join(sorted(r["bin_id"] for r in sub if r["genus_source"] == "kraken2_contigs"))[:400]
                       or "none"},
        ]
    wr(f"{out_dir}/multi_family_checks.tsv", CHECK_COLS, checks)
    comb = [r for r in rows if r["panel_scope"] == COMBINED]
    old = [r for r in rows if r["panel_scope"] == "plant_pathogen"]
    print(f"tier {tier}: existing panel {len(old)} bins with a marker, "
          f"{sum(1 for r in old if r['multi_marker_bin'] == 'yes')} multi-marker "
          f"({sum(1 for r in old if r['markers'] >= min_mk)} with >= {min_mk} markers); "
          f"combined {len(comb)} bins, {sum(1 for r in comb if r['multi_marker_bin'] == 'yes')} multi-marker",
          file=sys.stderr)


def step_contigs(st, out_dir):
    """Per animal and Kraken2 genus of the contig, at the sensitivity tier (Anbu, 17 December).

    The grain is the CONTIG, not the bin: a marker gene is counted wherever it lies, so the unbinned contigs are
    in (RAE_6's amylovoran contigs are unbinned). For every animal and every Kraken2 genus its marker contigs are
    assigned to, the different markers of that genus, how many belong to a family the panel marks specific, and
    the largest number of different markers that sit on ONE contig of that genus.

    An animal is flagged `multi_marker_animal_genus` for a genus when it has at least `contig_min_markers`
    different markers of that genus and at least one of them belongs to a specific family.

    Everything is given for both marker sets (`all` and `no_hrpR_hrpS_ams`, the set without amsA-amsL, hrpR and
    hrpS) and for the three panel scopes, because the counts the paper has so far are the existing panel's on the
    whole marker set.

    The genus table beside it counts the flagged animals per diet, lists their bat species and carries the
    largest marker count on one contig. Its `any_genus` row counts an animal once if it is flagged for any genus
    at all, which is the total an animal-level statement needs.
    """
    tier = st["contig_tier"]
    min_mk = int(st["contig_min_markers"])
    marker_sets = st["marker_sets"]
    families, _src = panel_families(st)
    sheet = sheet_of(st)
    rows_in, missing, _found = read_contigs(st, sheet, [tier])

    # (scope, marker_set, sample, genus) -> counts, and the per-contig marker sets inside it
    agg = collections.defaultdict(lambda: {"markers": set(), "specific": set(), "families": set(),
                                           "specific_families": set(), "genes": 0, "contigs": set(),
                                           "per_contig": collections.defaultdict(set)})
    scopes = panel_ids(st) + [COMBINED]
    for (sample, pid, _t), rr in sorted(rows_in.items()):
        for r in rr:
            key = (pid, r["family_id"])
            if key not in families:
                continue
            genus = (r.get("kraken2_genus") or "NA") or "NA"
            mk = f"{pid}__{r['marker']}"
            contig = r.get("contig", "NA")
            for ms in marker_sets:
                if ms != "all" and r.get("excluded_marker") == "yes":
                    continue
                for scope in (pid, COMBINED):
                    a = agg[(scope, ms, sample, genus)]
                    a["markers"].add(mk)
                    a["families"].add(key)
                    a["genes"] += 1
                    a["contigs"].add(contig)
                    a["per_contig"][contig].add(mk)
                    if families[key][1] == "yes":
                        a["specific"].add(mk)
                        a["specific_families"].add(key)
    if not agg:
        die(f"no marker gene of either panel at tier {tier}")

    rows = []
    for (scope, ms, sample, genus), a in sorted(agg.items()):
        best_contig, best_n = "NA", 0
        for contig, mks in sorted(a["per_contig"].items()):
            if len(mks) > best_n:
                best_contig, best_n = contig, len(mks)
        meta = sheet.get(sample, {})
        rows.append({
            "panel_scope": scope, "marker_set": ms, "sample": sample, "diet": meta.get("diet5", "NA"),
            "diet_sheet": meta.get("diet", "NA"), "host_species": meta.get("species", "NA"),
            "study": meta.get("study", "NA"), "tier": tier, "kraken2_genus": genus,
            "markers": len(a["markers"]), "specific_markers": len(a["specific"]),
            "families": len(a["families"]), "specific_families": len(a["specific_families"]),
            "genes": a["genes"], "contigs": len(a["contigs"]),
            "max_markers_on_one_contig": best_n, "best_contig": best_contig,
            "multi_marker_animal_genus": "yes" if (len(a["markers"]) >= min_mk and a["specific"]) else "no",
            "marker_list": ";".join(sorted(a["markers"])),
            "specific_marker_list": ";".join(sorted(a["specific"])) or "NA",
            "family_list": ";".join(f"{p}:{f}" for p, f in sorted(a["families"]))})
    rows.sort(key=lambda r: (r["panel_scope"], r["marker_set"], r["multi_marker_animal_genus"] == "no",
                             -r["markers"], r["kraken2_genus"], r["sample"]))
    cols = ["panel_scope", "marker_set", "sample", "diet", "diet_sheet", "host_species", "study", "tier",
            "kraken2_genus", "markers", "specific_markers", "families", "specific_families", "genes", "contigs",
            "max_markers_on_one_contig", "best_contig", "multi_marker_animal_genus", "marker_list",
            "specific_marker_list", "family_list"]
    wr(f"{out_dir}/animal_genus_markers.tsv", cols, rows)

    # the genus summary, with an any_genus roll-up that counts an animal once
    gcols = (["panel_scope", "marker_set", "kraken2_genus", "animals_with_markers", "flagged_animals",
              "flagged_animals_pct"] + [f"flagged_{d}_eating" for d in DIET_ORDER]
             + ["max_markers_in_one_animal", "max_markers_on_one_contig", "flagged_host_species",
                "flagged_animal_list"])
    grows = []
    for scope in scopes:
        for ms in marker_sets:
            sub = [r for r in rows if r["panel_scope"] == scope and r["marker_set"] == ms]
            if not sub:
                continue
            genera = sorted({r["kraken2_genus"] for r in sub})
            for genus in genera + ["any_genus"]:
                part = sub if genus == "any_genus" else [r for r in sub if r["kraken2_genus"] == genus]
                flagged = [r for r in part if r["multi_marker_animal_genus"] == "yes"]
                animals = {r["sample"] for r in part}
                fanimals = {r["sample"] for r in flagged}
                row = {"panel_scope": scope, "marker_set": ms, "kraken2_genus": genus,
                       "animals_with_markers": len(animals), "flagged_animals": len(fanimals),
                       "flagged_animals_pct": f"{100.0 * len(fanimals) / len(animals):.1f}" if animals else "NA",
                       "max_markers_in_one_animal": max((r["markers"] for r in part), default=0),
                       "max_markers_on_one_contig": max((r["max_markers_on_one_contig"] for r in part),
                                                        default=0),
                       "flagged_host_species": ";".join(sorted({r["host_species"] for r in flagged})) or "NA",
                       "flagged_animal_list": ";".join(sorted(fanimals)) or "NA"}
                for d in DIET_ORDER:
                    row[f"flagged_{d}_eating"] = len({r["sample"] for r in flagged if r["diet"] == d})
                grows.append(row)
    wr(f"{out_dir}/genus_summary.tsv", gcols, grows)

    checks = [{"check": "rule", "value": f">= {min_mk} different markers of the genus and >= 1 of a specific "
                                         f"family", "detail": f"tier {tier}, Kraken2 genus of the contig"},
              {"check": "animals with a screen table", "value": len({r["sample"] for r in rows}),
               "detail": f"{len(missing)} of the sample table without one"}]
    for scope in scopes:
        for ms in marker_sets:
            sub = [r for r in rows if r["panel_scope"] == scope and r["marker_set"] == ms]
            flagged = [r for r in sub if r["multi_marker_animal_genus"] == "yes"]
            fanimals = {r["sample"] for r in flagged}
            per_diet = collections.Counter()
            for d in DIET_ORDER:
                per_diet[d] = len({r["sample"] for r in flagged if r["diet"] == d})
            per_genus = collections.Counter()
            for r in flagged:
                per_genus[r["kraken2_genus"]] += 1
            checks.append({"check": f"{scope} / {ms}: flagged animals (any genus)", "value": len(fanimals),
                           "detail": "; ".join(f"{d}-eating {per_diet[d]}" for d in DIET_ORDER if per_diet[d])
                                     + " | " + ";".join(f"{g}={n}" for g, n in per_genus.most_common())})
            checks.append({"check": f"{scope} / {ms}: largest markers on one contig", "value":
                           max((r["max_markers_on_one_contig"] for r in sub), default=0),
                           "detail": ";".join(f"{g}={n}" for g, n in sorted(
                               {r["kraken2_genus"]: r["max_markers_on_one_contig"] for r in
                                sorted(sub, key=lambda x: x["max_markers_on_one_contig"])}.items()))[:400]})
    wr(f"{out_dir}/contig_checks.tsv", CHECK_COLS, checks)
    head = [r for r in rows if r["panel_scope"] == "plant_pathogen" and r["marker_set"] == "all"]
    print(f"tier {tier}: existing panel, whole marker set — "
          f"{len({r['sample'] for r in head if r['multi_marker_animal_genus'] == 'yes'})} flagged animals in "
          f"{len({r['kraken2_genus'] for r in head if r['multi_marker_animal_genus'] == 'yes'})} genera",
          file=sys.stderr)


def min_specific_label(n):
    return f"{n} specific family" if n == 1 else f"{n} specific families"


STEPS = {"animals": step_animals, "families": step_families, "noninsect": step_noninsect, "bins": step_bins,
         "compare": step_compare, "multifamily": step_multifamily, "contigs": step_contigs}


def main(argv):
    if len(argv) != 3 or argv[0] not in STEPS:
        die(__doc__)
    step, settings, out_dir = argv
    os.makedirs(out_dir, exist_ok=True)
    st = json.loads(settings)
    STEPS[step](st, out_dir)


if __name__ == "__main__":
    main(sys.argv[1:])
