"""The second paper's extended pathogen list, the leaving-out rules and the per-diet tables (patch 9).

Patch 8 matched config/csc/post/pathogen_taxa_second_paper.tsv against the set's S4 bins. This step adds, all of
it from files that already exist, nothing re-screened:

  * the extension list (config/csc/post/pathogen_taxa_second_paper_extension.tsv): two GTDB name fixes carried as
    aliases rather than as edits of the patch 8 file, and the new animal/human, human-opportunist, plant and
    plant-associated targets, each with the proposed `group` as a column;
  * the two leaving-out rules, as columns on every row and as one excluded table;
  * per-diet tables for the new rows and for the plant_associated group, with the sequencing depth of the carrier
    animals beside the counts, so a taxon seen only in shallow samples is visible as such.

The leaving-out rules
---------------------
Rule B (bin level, species). A bin GTDB has named to a species that is not reported as a pathogen is left out,
even when its genus is a target: config/csc/post/rule_b_non_pathogen_species.tsv, whose first entry is
*Yersinia entomophaga*. A bin GTDB names only to the genus is NOT judged by rule B; it keeps patch 8's `grain`
flag (genus or genus_fallback), which says that a genus match there is a genus-level call.

Rule A (target level, reagent contamination). A target whose genus is on the reagent-contaminant list of Salter
et al. 2014 (config/csc/post/reagent_contaminants_salter_2014.tsv) is left out when its carriers look like
contamination rather than like carriage:

  a  at least 2 carrier animals and all of them from one study  -> one study, so a batch of one laboratory
  b  exactly 1 carrier animal and that animal below the depth floor (default 5 Gbp)
  c  carriers in more than one animal but every one of them below the depth floor

b is the single-animal case of c; both are written out, so which one fired is on the row. A target with no bin is
never "left out": there is nothing to leave out, and `left_out` stays `no`.

Rule A is deliberately NOT a per-bin depth rule. On this set 31 of the 51 Escherichia coli animals are below
5 Gbp only because 32 of them come from one shallow vampire-bat study, so a per-bin depth rule would delete the
best-supported taxon of the set. That is why the conditions are about the spread over studies and animals.

Rule C (bin level, coverage of the bin inside its own sample) is OFF unless `bin_mean_depth_floor` is set, and is
then applied to single bins. Its input is S4's `mean_depth`: see docs/csc/post/p9_pathogen_extension.md for where
that number comes from and why no new file has to be read for it. The depth columns are written either way.

No bin is counted twice
-----------------------
A bin that matches targets in several groups is assigned to the first group of
pathogen > animal_human > human_opportunist > plant > plant_associated (`primary_group`), and every group total
counts bins by that column. Per-target counts stay as in patch 8: one row per (target, bin), so a bin can appear
under both the Shigella genus target and a species target of the same genus, exactly as before.
config/csc/post/group_genus_pathogen_side_only.tsv is enforced at load: a genus-rank target of Enterobacter,
Klebsiella, Serratia, Pantoea or Erwinia outside the pathogen side stops this script.

usage: pathogen_extended.py <base taxa> <extension> <salter> <rule B> <pathogen-side genera> <S4 bins>
                            <samples sheet> <settings json> <out dir>

Outputs (all TSV, in <out dir>):
  pathogen_bins_extended.tsv       one row per (target, bin) kept, with group, grain and the rule columns
  pathogen_taxa_extended.tsv       one row per target: counts, studies, depth and the rule columns
  pathogen_taxa_excluded.tsv       the excluded table: taxon, rule, reason, animals, studies, animals below the
                                   floor, median Gbp
  plant_taxa_table.tsv             the plant and plant_associated targets in one table, with `group` as a column
  taxa_by_diet.tsv                 one row per (target, diet group) for the new targets and plant_associated
  group_by_diet.tsv                one row per (group, diet group), bins counted once through primary_group
  reagent_contaminant_genera.tsv   every Salter genus present in the set's bins, target or not, with the rule A
                                   conditions evaluated. An audit table: nothing is excluded through it.
  animals.tsv                      the carrier-animal view: diet group, study and Gbp per animal

Standard library only.
"""
import csv
import json
import os
import re
import statistics
import sys

SUFFIX = re.compile(r"_[A-Z]+$")
GROUP_ORDER = ["pathogen", "animal_human", "human_opportunist", "plant", "plant_associated"]
PLANT_GROUPS = ["plant", "plant_associated"]
DEFAULTS = {
    # The sequencing depth below which an animal is "shallow", in Gbp of the sample (config/csc/samples.tsv `gbp`).
    "gbp_floor": 5.0,
    # Sheet diet values merged into one reported diet group. Fruit and nectar are both plant material.
    "diet_merge": {"fruit": "plant", "nectar": "plant"},
    # The diet groups of the per-diet tables, in reporting order.
    "diet_groups": ["plant", "insect", "meat", "fish", "blood"],
    # Rule C, off by default: the mean read depth below which a single bin is left out. See the module docstring.
    "bin_mean_depth_floor": None,
}


def rd(path):
    with open(path, newline="") as h:
        return [r for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t")]


def write(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def norm(name):
    """A GTDB name without its alphabet suffixes, as workflow/scripts/pathogen_profile.py reads it."""
    return " ".join(SUFFIX.sub("", p) for p in (name or "").replace("s__", "").replace("g__", "").split() if p)


def genus_of(target):
    """The genus a target sits in: the name itself for a genus target, its first word for a species target."""
    return norm(target["ncbi_name"]).split(" ")[0]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def med(values):
    vs = [v for v in values if v is not None]
    return f"{statistics.median(vs):.2f}" if vs else ""


# ---- the target list ---------------------------------------------------------------------------------------------
def load_targets(base_path, ext_path, side_only_path):
    targets = []
    for t in rd(base_path):
        targets.append({"label": t["label"], "rank": t["rank"], "ncbi_name": t["ncbi_name"],
                        "aliases": [a for a in t.get("gtdb_aliases", "").split(";") if a.strip()],
                        "grain": t.get("grain") or t["rank"], "group": "pathogen", "source": "patch_8_list",
                        "note": t.get("note", "")})
    by_label = {t["label"]: t for t in targets}
    renames = {}
    for e in rd(ext_path):
        action, label = e["action"].strip(), e["label"].strip()
        if action == "alias":
            if label not in by_label:
                sys.exit(f"alias row for an unknown label: {label!r}")
            added = [a for a in e.get("gtdb_aliases", "").split(";") if a.strip()]
            if not added:
                sys.exit(f"alias row without gtdb_aliases: {label!r}")
            by_label[label]["aliases"] += added
            by_label[label]["note"] = " ".join(x for x in (by_label[label]["note"], e.get("note", "")) if x)
        elif action == "rename":
            gtdb_name = norm(e["ncbi_name"])
            if not gtdb_name or not label:
                sys.exit("rename row needs both ncbi_name (the GTDB spelling) and label (the reported name)")
            renames[gtdb_name] = label
        elif action == "add":
            if label in by_label:
                sys.exit(f"the extension adds a label the list already has: {label!r}")
            if e["rank"] not in ("genus", "species"):
                sys.exit(f"rank must be genus or species: {label!r}")
            t = {"label": label, "rank": e["rank"], "ncbi_name": e["ncbi_name"],
                 "aliases": [a for a in e.get("gtdb_aliases", "").split(";") if a.strip()],
                 "grain": e.get("grain") or e["rank"], "group": e["group"], "source": "patch_9_extension",
                 "note": e.get("note", "")}
            if t["group"] not in GROUP_ORDER:
                sys.exit(f"unknown group {t['group']!r} for {label!r}; known: {GROUP_ORDER}")
            targets.append(t)
            by_label[label] = t
        else:
            sys.exit(f"unknown action {action!r}; expected add, alias or rename")

    # The no-double-count guard: these genera stay on the pathogen side, so a genus target of one of them must not
    # be put in a plant group. Enforced here so that editing the extension list cannot lose the rule silently.
    side_only = {r["genus"] for r in rd(side_only_path)}
    for t in targets:
        if t["rank"] == "genus" and genus_of(t) in side_only and t["group"] in PLANT_GROUPS:
            sys.exit(f"{t['label']!r} is a genus target of {genus_of(t)}, which "
                     f"config/csc/post/group_genus_pathogen_side_only.tsv keeps on the pathogen side; "
                     f"it cannot be in group {t['group']}")
    for t in targets:
        t["names"] = {norm(t["ncbi_name"])} | {norm(a) for a in t["aliases"]}
    return targets, renames


# ---- the animals -------------------------------------------------------------------------------------------------
def load_animals(sheet_path, settings):
    """run or sample name -> {diet group, study, gbp}. Both the sheet's `sample` and every name in `runs` are keys,
    because S4's run_accession is the sheet sample for some sets and the SRA run for others."""
    merge, groups = settings["diet_merge"], settings["diet_groups"]
    animals, unknown = {}, set()
    for r in rd(sheet_path):
        diet = merge.get(r["diet"], r["diet"])
        if diet not in groups:
            unknown.add(f"{r['diet']} -> {diet}")
        a = {"sample": r["sample"], "diet_recorded": r["diet"], "diet_group": diet, "study": r["study"],
             "gbp": num(r.get("gbp"))}
        for key in [r["sample"]] + [x for x in re.split(r"[;,]", r.get("runs", "")) if x.strip()]:
            animals[key.strip()] = a
    if unknown:
        sys.exit(f"diet values outside diet_groups {groups}: {sorted(unknown)}; "
                 f"add them to diet_merge or to diet_groups in the rule's settings")
    return animals


BIN_COLS = ["label", "group", "primary_group", "rank", "grain", "matched_on", "bin_id", "run_accession",
            "sample_id", "host", "diet_group", "study", "sample_gbp", "below_gbp_floor", "quality",
            "gtdb_genus", "gtdb_species", "reported_species", "has_gtdb_species", "mean_depth",
            "checkm2_completeness", "checkm2_contamination", "size_bp", "contigs", "left_out", "left_out_rule",
            "left_out_reason", "other_group_matches"]
TAXON_COLS = ["label", "group", "rank", "grain", "ncbi_name", "source", "bins", "animals", "studies",
              "studies_list", "animals_below_gbp_floor", "median_sample_gbp", "min_sample_gbp",
              "median_bin_mean_depth", "min_bin_mean_depth", "species_named_bins", "genus_level_only",
              "gtdb_species_seen", "diet_groups", "left_out", "left_out_rule", "left_out_reason",
              "rule_a_genus", "rule_a_entry", "rule_a_conditions", "note"]
EXCLUDED_COLS = ["taxon", "group", "rule", "reason", "bins", "animals", "studies", "studies_list",
                 "animals_below_gbp_floor", "median_sample_gbp", "rule_a_genus", "rule_a_entry",
                 "rule_a_conditions", "grain"]
DIET_COLS = ["label", "group", "grain", "diet_group", "bins", "animals", "animals_in_diet_with_bins",
             "share_of_diet_animals_pct", "median_sample_gbp_of_carriers", "animals_below_gbp_floor",
             "median_bin_mean_depth"]
GROUP_DIET_COLS = ["group", "diet_group", "bins", "animals", "animals_in_diet_with_bins",
                   "share_of_diet_animals_pct", "median_sample_gbp_of_carriers"]
CONTAM_COLS = ["genus", "source", "verified", "is_target", "targets", "bins", "animals", "studies",
               "studies_list", "animals_below_gbp_floor", "median_sample_gbp", "rule_a_conditions",
               "would_be_left_out", "note"]
ANIMAL_COLS = ["run_accession", "sample_id", "sheet_sample", "host", "diet_recorded", "diet_group", "study",
               "sample_gbp", "below_gbp_floor", "analysis_bins"]


def stats(rows, animals_of, floor):
    """Counts, studies and depth of a set of (target, bin) rows."""
    runs = sorted({r["run_accession"] for r in rows})
    meta = [animals_of[r] for r in runs]
    gbps = [m["gbp"] for m in meta]
    studies = sorted({m["study"] for m in meta})
    depths = [num(r.get("mean_depth")) for r in rows]
    return {"bins": len(rows), "animals": len(runs), "studies": len(studies), "studies_list": ";".join(studies),
            "animals_below_gbp_floor": sum(1 for g in gbps if g is not None and g < floor),
            "median_sample_gbp": med(gbps),
            "min_sample_gbp": f"{min(g for g in gbps if g is not None):.2f}" if any(g is not None for g in gbps) else "",
            "median_bin_mean_depth": med(depths),
            "min_bin_mean_depth": f"{min(d for d in depths if d is not None):.2f}" if any(d is not None for d in depths) else "",
            "_runs": runs, "_gbps": gbps}


def rule_a(st, floor):
    """The conditions of rule A on one target's carriers. Returns the list of conditions that fire."""
    if not st["bins"]:
        return []
    gbps = [g for g in st["_gbps"] if g is not None]
    fired = []
    if st["animals"] >= 2 and st["studies"] == 1:
        fired.append("a_one_study")
    if st["animals"] == 1 and gbps and all(g < floor for g in gbps):
        fired.append("b_single_shallow_animal")
    if st["animals"] >= 2 and gbps and len(gbps) == st["animals"] and all(g < floor for g in gbps):
        fired.append("c_all_animals_shallow")
    return fired


def main(base_path, ext_path, salter_path, ruleb_path, side_only_path, s4_path, sheet_path, settings_json, out):
    settings = {**DEFAULTS, **(json.loads(settings_json) if settings_json.strip() else {})}
    floor = float(settings["gbp_floor"])
    depth_floor = settings["bin_mean_depth_floor"]
    depth_floor = None if depth_floor in (None, "", "null") else float(depth_floor)

    targets, renames = load_targets(base_path, ext_path, side_only_path)
    contaminants = {r["genus"]: r for r in rd(salter_path)}
    non_pathogen = {norm(r["species"]): r for r in rd(ruleb_path)}
    sheet = load_animals(sheet_path, settings)

    bins = rd(s4_path)
    missing = sorted({b["run_accession"] for b in bins
                      if b["run_accession"] not in sheet and b.get("sample_id") not in sheet})
    if missing:
        sys.exit(f"{len(missing)} bin animals are not in {sheet_path}: {missing[:10]}; "
                 f"the study, diet and depth columns cannot be filled for them")

    def animal(b):
        return sheet.get(b["run_accession"]) or sheet[b["sample_id"]]

    kept_bins = [b for b in bins if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes"]
    analysis_runs = {b["run_accession"] for b in kept_bins}
    animals_of = {}
    animal_rows = []
    per_run_bins = {}
    for b in kept_bins:
        per_run_bins[b["run_accession"]] = per_run_bins.get(b["run_accession"], 0) + 1
    for run in sorted(analysis_runs):
        b = next(x for x in kept_bins if x["run_accession"] == run)
        a = animal(b)
        animals_of[run] = a
        animal_rows.append({"run_accession": run, "sample_id": b.get("sample_id", ""), "sheet_sample": a["sample"],
                            "host": b.get("host", ""), "diet_recorded": a["diet_recorded"],
                            "diet_group": a["diet_group"], "study": a["study"],
                            "sample_gbp": "" if a["gbp"] is None else f"{a['gbp']:.2f}",
                            "below_gbp_floor": "yes" if a["gbp"] is not None and a["gbp"] < floor else "no",
                            "analysis_bins": per_run_bins[run]})
    # The denominator of every per-diet share: animals of that diet that have at least one analysis bin.
    diet_total = {d: sum(1 for r in animal_rows if r["diet_group"] == d) for d in settings["diet_groups"]}

    # ---- match ----------------------------------------------------------------------------------------------
    matches = []           # (target, bin) before any rule
    for b in kept_bins:
        genus, species = norm(b.get("gtdb_genus", "")), norm(b.get("gtdb_species", ""))
        for t in targets:
            on = ("genus" if t["rank"] == "genus" and genus in t["names"]
                  else "species" if species and species in t["names"] else "")
            if on:
                matches.append((t, b, on))

    # primary_group: the first group of GROUP_ORDER this bin matches, so no bin is counted twice in a group total.
    groups_of_bin = {}
    for t, b, _ in matches:
        groups_of_bin.setdefault(b["bin_id"], set()).add(t["group"])
    primary = {k: next(g for g in GROUP_ORDER if g in v) for k, v in groups_of_bin.items()}

    bin_rows, by_target = [], {t["label"]: [] for t in targets}
    excluded_bins = {}     # (label, rule) -> rows
    for t, b, on in matches:
        a = animal(b)
        species = norm(b.get("gtdb_species", ""))
        row = {"label": t["label"], "group": t["group"], "primary_group": primary[b["bin_id"]], "rank": t["rank"],
               "grain": t["grain"], "matched_on": on, "diet_group": a["diet_group"], "study": a["study"],
               "sample_gbp": "" if a["gbp"] is None else f"{a['gbp']:.2f}",
               "below_gbp_floor": "yes" if a["gbp"] is not None and a["gbp"] < floor else "no",
               "reported_species": renames.get(species, species),
               "other_group_matches": ";".join(sorted(groups_of_bin[b["bin_id"]] - {t["group"]})),
               "left_out": "no", "left_out_rule": "", "left_out_reason": "", **b}
        if species in non_pathogen:
            row.update({"left_out": "yes", "left_out_rule": "B",
                        "left_out_reason": non_pathogen[species]["reason"]})
            excluded_bins.setdefault((t["label"], "B"), []).append(row)
        elif depth_floor is not None and num(b.get("mean_depth")) is not None and num(b["mean_depth"]) < depth_floor:
            row.update({"left_out": "yes", "left_out_rule": "C",
                        "left_out_reason": f"mean_depth {b['mean_depth']} below the bin depth floor {depth_floor}"})
            excluded_bins.setdefault((t["label"], "C"), []).append(row)
        else:
            by_target[t["label"]].append(row)
        bin_rows.append(row)

    # ---- per target -----------------------------------------------------------------------------------------
    taxon_rows, excluded_rows = [], []
    for t in targets:
        rows = by_target[t["label"]]
        st = stats(rows, animals_of, floor) if rows else stats([], animals_of, floor)
        named = [r for r in rows if norm(r.get("gtdb_species", ""))]
        g = genus_of(t)
        entry = contaminants.get(g)
        fired = rule_a(st, floor) if entry else []
        out_row = {
            "label": t["label"], "group": t["group"], "rank": t["rank"], "grain": t["grain"],
            "ncbi_name": t["ncbi_name"], "source": t["source"],
            "species_named_bins": len(named),
            "genus_level_only": "yes" if rows and not named else "no",
            "gtdb_species_seen": ";".join(sorted({renames.get(norm(r["gtdb_species"]), norm(r["gtdb_species"]))
                                                  for r in named})),
            "diet_groups": ";".join(sorted({r["diet_group"] for r in rows})),
            "rule_a_genus": g if entry else "", "rule_a_entry": f"{g} ({entry['source']})" if entry else "",
            "rule_a_conditions": ";".join(fired), "note": t["note"],
            "left_out": "yes" if fired else "no", "left_out_rule": "A" if fired else "",
            "left_out_reason": (f"{g} is on the reagent-contaminant list of Salter et al. 2014 and the carriers "
                                f"meet rule A ({', '.join(fired)})") if fired else "",
            **{k: v for k, v in st.items() if not k.startswith("_")}}
        taxon_rows.append(out_row)
        if fired:
            excluded_rows.append({"taxon": t["label"], "group": t["group"], "rule": "A",
                                  "reason": out_row["left_out_reason"], "grain": t["grain"],
                                  "rule_a_genus": g, "rule_a_entry": out_row["rule_a_entry"],
                                  "rule_a_conditions": out_row["rule_a_conditions"],
                                  **{k: st[k] for k in ("bins", "animals", "studies", "studies_list",
                                                        "animals_below_gbp_floor", "median_sample_gbp")}})
    for (label, rule), rows in sorted(excluded_bins.items()):
        st = stats(rows, animals_of, floor)
        t = next(x for x in targets if x["label"] == label)
        excluded_rows.append({"taxon": label, "group": t["group"], "rule": rule, "grain": t["grain"],
                              "reason": rows[0]["left_out_reason"], "rule_a_genus": "", "rule_a_entry": "",
                              "rule_a_conditions": "",
                              **{k: st[k] for k in ("bins", "animals", "studies", "studies_list",
                                                    "animals_below_gbp_floor", "median_sample_gbp")}})

    # ---- per diet -------------------------------------------------------------------------------------------
    diet_rows = []
    for t in targets:
        if t["source"] != "patch_9_extension" and t["group"] != "plant_associated":
            continue
        kept = [r for r in by_target[t["label"]]]
        for d in settings["diet_groups"]:
            rows = [r for r in kept if r["diet_group"] == d]
            st = stats(rows, animals_of, floor)
            total = diet_total[d]
            diet_rows.append({"label": t["label"], "group": t["group"], "grain": t["grain"], "diet_group": d,
                              "bins": st["bins"], "animals": st["animals"], "animals_in_diet_with_bins": total,
                              "share_of_diet_animals_pct": f"{100 * st['animals'] / total:.1f}" if total else "",
                              "median_sample_gbp_of_carriers": st["median_sample_gbp"],
                              "animals_below_gbp_floor": st["animals_below_gbp_floor"],
                              "median_bin_mean_depth": st["median_bin_mean_depth"]})

    # Group totals count each bin once, through primary_group.
    # A target that rule A leaves out contributes no bin to any group total either, so the tables agree, and
    # primary_group is settled over what survives every rule: a bin whose only pathogen-side target was left out
    # belongs to the next group it still matches, not to the group it has lost.
    group_rows = []
    left_out_labels = {r["label"] for r in taxon_rows if r["left_out"] == "yes"}
    surviving = {}
    for label, rows in by_target.items():
        if label in left_out_labels:
            continue
        for r in rows:
            surviving.setdefault(r["bin_id"], set()).add(r["group"])
    primary = {k: next(g for g in GROUP_ORDER if g in v) for k, v in surviving.items()}
    for r in bin_rows:
        r["primary_group"] = primary.get(r["bin_id"], "")
    kept_by_bin = {}
    for label, rows in by_target.items():
        if label in left_out_labels:
            continue
        for r in rows:
            kept_by_bin[r["bin_id"]] = r
    for grp in GROUP_ORDER:
        for d in settings["diet_groups"]:
            rows = [r for r in kept_by_bin.values() if r["primary_group"] == grp and r["diet_group"] == d]
            st = stats(rows, animals_of, floor)
            total = diet_total[d]
            group_rows.append({"group": grp, "diet_group": d, "bins": st["bins"], "animals": st["animals"],
                               "animals_in_diet_with_bins": total,
                               "share_of_diet_animals_pct": f"{100 * st['animals'] / total:.1f}" if total else "",
                               "median_sample_gbp_of_carriers": st["median_sample_gbp"]})

    # ---- the reagent-contaminant audit ------------------------------------------------------------------------
    # Every Salter genus that has a bin in this set, whether or not it is a target. Nothing is excluded through
    # this table: it exists so that a contaminant genus which is not on the list (Bradyrhizobium is the case on
    # this set) is still visible with its rule A conditions evaluated.
    contam_rows = []
    target_genera = {}
    for t in targets:
        target_genera.setdefault(genus_of(t), []).append(t["label"])
    for genus, entry in contaminants.items():
        rows = [{"run_accession": b["run_accession"], "mean_depth": b.get("mean_depth", "")}
                for b in kept_bins if norm(b.get("gtdb_genus", "")) == genus]
        if not rows:
            continue
        st = stats(rows, animals_of, floor)
        fired = rule_a(st, floor)
        contam_rows.append({"genus": genus, "source": entry["source"], "verified": entry["verified"],
                            "is_target": "yes" if genus in target_genera else "no",
                            "targets": ";".join(sorted(target_genera.get(genus, []))),
                            "rule_a_conditions": ";".join(fired),
                            "would_be_left_out": "yes" if fired else "no", "note": entry.get("note", ""),
                            **{k: v for k, v in st.items() if not k.startswith("_")}})

    plant_rows = [r for r in taxon_rows if r["group"] in PLANT_GROUPS]

    write(f"{out}/pathogen_bins_extended.tsv", BIN_COLS, bin_rows)
    write(f"{out}/pathogen_taxa_extended.tsv", TAXON_COLS, taxon_rows)
    write(f"{out}/pathogen_taxa_excluded.tsv", EXCLUDED_COLS, excluded_rows)
    write(f"{out}/plant_taxa_table.tsv", TAXON_COLS, plant_rows)
    write(f"{out}/taxa_by_diet.tsv", DIET_COLS, diet_rows)
    write(f"{out}/group_by_diet.tsv", GROUP_DIET_COLS, group_rows)
    write(f"{out}/reagent_contaminant_genera.tsv", CONTAM_COLS, contam_rows)
    write(f"{out}/animals.tsv", ANIMAL_COLS, animal_rows)

    left_out = [r["label"] for r in taxon_rows if r["left_out"] == "yes"]
    ruleb = sorted({label for (label, rule) in excluded_bins if rule == "B"})
    print(f"{len(kept_bins)} analysis bins in {len(analysis_runs)} animals, {len(targets)} targets "
          f"({sum(1 for t in targets if t['source'] == 'patch_9_extension')} new); "
          f"{len(bin_rows)} (target, bin) matches, {sum(1 for r in taxon_rows if r['bins'])} targets with a bin; "
          f"rule A leaves out {left_out}; rule B leaves out bins of {ruleb}; "
          f"rule C {'off' if depth_floor is None else f'at {depth_floor}'}; "
          f"diet denominators {diet_total} -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 10:
        sys.exit(__doc__)
    main(*sys.argv[1:10])
