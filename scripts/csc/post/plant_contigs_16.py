"""Patch 16: the plant-pathogen list on contigs with the presence rule of S12x, and the GTDB-Tk ANI and aligned fraction
of the bins of chosen species (scripts/csc/post/rules/p16_plant_contigs.smk). Anbu, 2026-12-14.

usage:
  plant_contigs_16.py bins PLANT_LIST PLANT_TAXA SALTER RULE_B SIDE_ONLY S4 SHEET P9_SETTINGS OUT_DIR
  plant_contigs_16.py taxa PLANT_LIST PLANT_TAXA CONVERSION RULE_B SIDE_ONLY SAMPLES POST_SAMPLES SAMPLES_DIR S4
                           BINS_DIR EXCLUDED_BINS MARKERS_BY_SAMPLE P9_TAXA PLANT_BIN_SCREEN SETTINGS OUT_DIR
                           STUDY [STUDY ...]
  plant_contigs_16.py ani S4 SHEET BINS_DIR EXCLUDED_BINS SPECIES OUT_TSV

The list (PLANT_LIST, config/csc/post/plant_list_patch16.tsv)
  56 rows: the 53 species of config/plant_pathogen_taxa.tsv with a reference genome (list_group plant_pathogen_taxa;
  the step stops if they differ from PLANT_TAXA) and Gibbsiella quercinecans, Pantoea allii and the genus Xylella of
  patch 9's plant group (list_group added). `category` in the tables is the list_group.

bins
  patch 9's method unchanged (pathogen_extended.main: GTDB-Tk names of S4's analysis bins, list names + aliases +
  suffix rule, rules A, B and C with patch 9's settings) run on this list instead of patch 9's. OUT_DIR gets
  pathogen_bins_extended.tsv / pathogen_taxa_extended.tsv etc. for the 56 taxa. The three taxa on both lists
  (P. ananatis, P. agglomerans, Lonsdalea populi) and the three added ones therefore get exactly patch 9's bins.

taxa
  pathogen_contigs_12.taxa (patch 12 and 14: set B contigs >= 500 bp, Kraken2 names, presence when the taxon's
  contigs are >= presence_pct % of the animal's set B contigs, the three animal sets, the permutation chi-square and
  Kruskal-Wallis tests) on this list, with BINS_DIR as its patch 9 tables. Nothing of the method is copied: the
  function is called with the list swapped. Then taxa_contigs.tsv gets
    bins_ani_screen, bin_animals_ani_screen  patch 4's plant_taxa_bin_screen.tsv (skani best reference of the species,
                                             ANIb >= 95 %: anib_confirms_ge95 = yes) on the same kept bins; NA when
                                             the file does not exist or for the three added taxa (no reference genome)
    p9_bins, p9_bin_animals                  patch 9's own kept bins of the taxon (P9_TAXA), for the six taxa of its
                                             plant group; NA otherwise. The log says whether they equal `bins`.

ani
  One row per S4 bin whose GTDB-Tk species is SPECIES (every bin, analysed or not), with GTDB-Tk's closest reference,
  ANI and aligned fraction (S4 gtdb_closest_reference / gtdb_closest_ani / gtdb_closest_af / gtdb_ani_source), CheckM2,
  the animal and diet, and whether the bin is analysed, left out by patch 10 or kept in the bins step.

Standard library only.
"""
import csv
import importlib.util
import json
import os
import sys
import types

HERE = os.path.dirname(os.path.abspath(__file__))
LIST_GROUPS = ["plant_pathogen_taxa", "added"]
LIST_NAME = "plant_pathogen_list"
EXPECTED = {"plant_pathogen_taxa": 53, "added": 3}
EXT_HEADER = "action\tlabel\trank\tncbi_name\tgtdb_aliases\tgrain\tgroup\tnote\n"


def die(msg):
    sys.exit(f"plant_contigs_16: {msg}")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def write(path, cols, rows):
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def check_list(list_path, plant_taxa_path):
    """The list rows, after checking the 53 against config/plant_pathogen_taxa.tsv (rows with a genome file)."""
    rows = read(list_path)
    labels = [r["label"] for r in rows]
    if len(set(labels)) != len(labels):
        die(f"{list_path} has a label twice")
    for g, n in EXPECTED.items():
        got = sum(1 for r in rows if r["list_group"] == g)
        if got != n:
            die(f"{list_path}: {got} rows of list_group {g}, expected {n}")
    other = sorted({r["list_group"] for r in rows} - set(LIST_GROUPS))
    if other:
        die(f"{list_path}: unknown list_group {other}")
    ref = {f"{r['genus']} {r['species']}" for r in read(plant_taxa_path) if r.get("genomic_file", "").strip()}
    mine = {r["ncbi_name"] for r in rows if r["list_group"] == "plant_pathogen_taxa"}
    if mine != ref:
        die(f"the 53 rows of {list_path} differ from the species with a genome in {plant_taxa_path}: "
            f"only in the list {sorted(mine - ref)}, only in the table {sorted(ref - mine)}")
    return rows


def empty_extension(out):
    os.makedirs(out, exist_ok=True)
    path = f"{out}/.no_extension.tsv"
    with open(path, "w") as h:
        h.write(EXT_HEADER)
    return path


# ---- bins: patch 9 on this list ------------------------------------------------------------------------------------
def bins(list_path, plant_taxa_path, salter, rule_b, side_only, s4, sheet, p9_settings, out):
    check_list(list_path, plant_taxa_path)
    p9 = load("pathogen_extended", os.path.join(HERE, "pathogen_extended.py"))
    p9.main(list_path, empty_extension(out), salter, rule_b, side_only, s4, sheet, p9_settings, out)


# ---- taxa: patch 12 / 14 on this list ------------------------------------------------------------------------------
def taxa(list_path, plant_taxa_path, conv, rule_b, side_only, samples, post_samples, sdir, s4, bins_dir, excluded,
         markers, p9_taxa_path, screen_path, settings_json, out, studies):
    rows = check_list(list_path, plant_taxa_path)
    group_of = {r["label"]: r["list_group"] for r in rows}
    p9 = load("pathogen_extended", os.path.join(HERE, "pathogen_extended.py"))
    p12 = load("pathogen_contigs_12", os.path.join(HERE, "pathogen_contigs_12.py"))

    def load_targets(base, ext, side):
        targets, renames = p9.load_targets(base, ext, side)
        for t in targets:
            t["group"] = group_of[t["label"]]
        return targets, renames

    p12.load_p9 = lambda: types.SimpleNamespace(norm=p9.norm, load_targets=load_targets)
    p12.LIST_GROUPS = LIST_GROUPS
    p12.LIST_NAME = LIST_NAME
    st = {**json.loads(settings_json), "expected_targets": len(rows), "lists": {}, "list_categories": []}
    p12.taxa(list_path, empty_extension(out), rule_b, side_only, conv, samples, post_samples, sdir, s4,
             f"{bins_dir}/pathogen_bins_extended.tsv", f"{bins_dir}/pathogen_taxa_extended.tsv", excluded, markers,
             json.dumps(st), out, studies)

    # ---- the extra columns of taxa_contigs.tsv --------------------------------------------------------------------
    norm = p9.norm
    sheet = p12.sheet_index(read(samples))
    left_out_bins = {r["bin_id"] for r in read(excluded)} if os.path.getsize(excluded) else set()
    kept = {}
    for b in read(s4):
        if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes" and b.get("eukaryotic_flag") != "yes" \
                and b["bin_id"] not in left_out_bins:
            sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", ""))
            if sr is not None:
                kept[(b["run_accession"], b["bin"])] = sr["sample"]
    screen = None
    if screen_path and os.path.exists(screen_path):
        screen = {}
        for r in read(screen_path):
            if r.get("anib_confirms_ge95") != "yes" or (r["run_accession"], r["bin"]) not in kept:
                continue
            sp = norm(f"{r['skani_best_genus']} {r['skani_best_species']}")
            e = screen.setdefault(sp, {"bins": 0, "animals": set()})
            e["bins"] += 1
            e["animals"].add(kept[(r["run_accession"], r["bin"])])
    p9_taxa = {r["label"]: r for r in read(p9_taxa_path) if r.get("group") == "plant"}
    p9_bins_path = os.path.join(os.path.dirname(p9_taxa_path), "pathogen_bins_extended.tsv")
    p9_kept = {}
    if p9_taxa:
        rule_a = {lab for lab, r in p9_taxa.items() if r.get("left_out") == "yes"}
        for r in read(p9_bins_path):
            if r["label"] in p9_taxa and r.get("left_out") == "no" and r["label"] not in rule_a \
                    and r["bin_id"] not in left_out_bins:
                sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
                if sr is not None:
                    e = p9_kept.setdefault(r["label"], {"bins": 0, "animals": set()})
                    e["bins"] += 1
                    e["animals"].add(sr["sample"])
    tpath = f"{out}/taxa_contigs.tsv"
    trows = read(tpath)
    cols = list(trows[0].keys())
    at = cols.index("bins") + 1
    new = ["bins_ani_screen", "bin_animals_ani_screen", "p9_bins", "p9_bin_animals"]
    cols = cols[:at] + new + cols[at:]
    differ = []
    for r in trows:
        lab = r["label"]
        if screen is None or group_of[lab] != "plant_pathogen_taxa":
            r["bins_ani_screen"] = r["bin_animals_ani_screen"] = "NA"
        else:
            e = screen.get(norm(lab), {"bins": 0, "animals": set()})
            r["bins_ani_screen"], r["bin_animals_ani_screen"] = e["bins"], len(e["animals"])
        if lab in p9_taxa:
            e = p9_kept.get(lab, {"bins": 0, "animals": set()})
            r["p9_bins"], r["p9_bin_animals"] = e["bins"], len(e["animals"])
            if (str(e["bins"]), str(len(e["animals"]))) != (r["bins"], r["bin_animals"]):
                differ.append(lab)
        else:
            r["p9_bins"] = r["p9_bin_animals"] = "NA"
    write(tpath, cols, trows)
    summ = read(f"{out}/summary.tsv")
    summ += [{"item": "taxa of the list per list_group",
              "value": "; ".join(f"{g} {sum(1 for r in rows if r['list_group'] == g)}" for g in LIST_GROUPS)},
             {"item": "taxa as bins (GTDB-Tk names, patch 9's method)", "value": sum(1 for r in trows if int(r["bins"]))},
             {"item": "bins of list taxa (GTDB-Tk names; a bin under a genus and a species row counts twice)",
              "value": sum(int(r["bins"]) for r in trows)},
             {"item": "taxa as bins by patch 4's ANI screen (ANIb >= 95 %)",
              "value": "NA (no plant_taxa_bin_screen.tsv)" if screen is None
              else sum(1 for r in trows if r["bins_ani_screen"] not in ("NA", 0))},
             {"item": "patch 9 plant-group taxa whose bins differ from patch 9's", "value": ";".join(differ) or "none"}]
    write(f"{out}/summary.tsv", ["item", "value"], summ)
    print("\n".join(f"{r['item']}: {r['value']}" for r in summ[-5:]))


# ---- ani: GTDB-Tk ANI and aligned fraction of the bins of a species -----------------------------------------------
ANI_COLS = ["bin_id", "run_accession", "sample", "study", "host", "diet", "bin", "quality", "checkm2_completeness",
            "checkm2_contamination", "size_bp", "contigs", "mean_depth", "gtdb_species", "gtdb_closest_reference",
            "gtdb_closest_ani", "gtdb_closest_af", "gtdb_ani_source", "species_at_95ani", "analysis_set", "bacterial",
            "left_out_patch10", "kept_in_bins_step"]


def ani(s4, samples, bins_dir, excluded, species, out):
    p9 = load("pathogen_extended", os.path.join(HERE, "pathogen_extended.py"))
    p12 = load("pathogen_contigs_12", os.path.join(HERE, "pathogen_contigs_12.py"))
    sheet = p12.sheet_index(read(samples))
    left_out_bins = {r["bin_id"] for r in read(excluded)} if os.path.getsize(excluded) else set()
    kept = {r["bin_id"] for r in read(f"{bins_dir}/pathogen_bins_extended.tsv")
            if r["label"] == species and r.get("left_out") == "no"}
    rows = []
    for b in read(s4):
        if p9.norm(b.get("gtdb_species", "")) != p9.norm(species):
            continue
        sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", "")) or {}
        rows.append({**b, "sample": sr.get("sample", ""), "study": sr.get("study", ""),
                     "diet": p12.DIET5.get(sr.get("diet", ""), sr.get("diet", "")),
                     "left_out_patch10": "yes" if b["bin_id"] in left_out_bins else "no",
                     "kept_in_bins_step": "yes" if b["bin_id"] in kept and b["bin_id"] not in left_out_bins else "no"})
    write(out, ANI_COLS, rows)
    print(f"{species}: {len(rows)} bins in S4 ({sum(1 for r in rows if r['analysis_set'] == 'yes')} analysed, "
          f"{sum(1 for r in rows if r['kept_in_bins_step'] == 'yes')} kept): "
          + "; ".join(f"{r['bin_id']} ANI {r['gtdb_closest_ani']} AF {r['gtdb_closest_af']}" for r in rows)
          + f" -> {out}")


if __name__ == "__main__":
    a = sys.argv
    if len(a) == 11 and a[1] == "bins":
        bins(*a[2:11])
    elif len(a) >= 19 and a[1] == "taxa":
        taxa(*a[2:18], a[18:])
    elif len(a) == 8 and a[1] == "ani":
        ani(*a[2:8])
    else:
        sys.exit(__doc__)
