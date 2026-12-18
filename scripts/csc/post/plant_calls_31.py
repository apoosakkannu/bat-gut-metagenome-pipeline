"""Patch 31 step 1 (request D3): the plant-pathogen results on the plant calls of Table S12bh (S12at until patch
33 replaced it; `plant_calls_table`, which the rule reads out of the numbering files) instead of the
56-taxon list of Table S12u, and the Figure 3 panel B tree inputs - WITHOUT REDRAWING ANYTHING
(Anbu, 2026-12-16; docs/csc/post/p31_plant_calls.md).

usage: python3 -I plant_calls_31.py MAP S12AT S12AN PLANT_LIST MARKERS BAT_HITS REF_COPIES SETTINGS_JSON OUT_DIR

THIS STEP DRAWS NO FIGURE. It writes what the new plant list is, which of its species carry a marker of Figure 3,
who the members of each of those trees are now, and how many of them survive the new list - and then stops, so the
counts can be read before anything is redrawn. The redraw is a separate target (post_figure3_panelb_31) that takes
the two filtered member tables written here and the unchanged figure3_16.py.

The plant list
  S12AT is patch 33's pathogen_calls_animal_plant.tsv (S12bh), read AS IT STANDS AFTER THE RUN: it is patch 27's
  pathogen_calls.tsv without the human rows, so its host_group `plant` rows are unchanged. Those rows called
  established or emerging (`plant_calls`). This replaces config/csc/post/plant_list_patch16.tsv, the 56 taxa of
  Table S12u, which is still read here - as PLANT_LIST - only to say which taxa the two lists share and which each
  one holds alone. Nothing of S12u is recomputed and its table keeps its number.

  S12AN is patch 26's taxa_found.tsv, which says in how many animals a species was found on contigs.

The join
  A bin reaches a species through MAP, patch 29's bin_species_map.tsv, by NCBI taxon number, and in no other way.
  This step carries no name across itself. A bin whose map row has no `ncbi_taxid` is in no species.

The trees of Figure 3
  MARKERS, BAT_HITS and REF_COPIES are patch 10i's markers.tsv, bat_hits.tsv and reference_copies.tsv. For every
  tree_key of `figure_markers` (the amsH tree of panel B, and any other marker named there) the step lists the
  members the tree has today, says for each bat member which bin and which species it is and whether that species
  is on the new plant list, and counts what would be left under each membership rule:

    all_bat_bins              today's rule: every bat bin carrying the marker, whatever its species
    plant_call_species_only   only the bat members whose species is called established or emerging for plants

  The reference members are not touched by either rule; their count is reported so a change there is visible too.
  `expect_bat` and `expect_ref` (15 and 35) are the counts figure3_16.py asserts today, and
  tree_member_comparison.tsv puts the three numbers side by side. THE STEP NEVER CHOOSES A RULE: it writes
  bat_hits_plant.tsv and reference_copies_plant.tsv under `member_rule` for the redraw target to use, and the
  comparison says what that would cost.

Tables (numbered in config/csc/post/paper_numbering_patch31.tsv)
  plant_species.tsv          S12bb  the new plant list: species, call, animals on contigs, bins and animals with a
                                    bin, and whether the species was on the 56-taxon list
  plant_species_markers.tsv  S12bc  which plant-list species carry which plant marker, with the bins and the
                                    sequences, and which of those markers are the trees of Figure 3
  tree_members.tsv           S12bd  every member of every Figure 3 tree: bat or reference, its bin and species,
                                    and whether it survives the new list
  tree_member_comparison.tsv        not numbered: bat and reference members now, under the new list, and what
                                    figure3_16.py expects. READ THIS BEFORE REDRAWING
  plant_list_comparison.tsv         not numbered: the 56 taxa of S12u against the new plant list
  bat_hits_plant.tsv                not numbered: BAT_HITS filtered by `member_rule`, for the redraw target
  reference_copies_plant.tsv        not numbered: REF_COPIES as they are, for the redraw target

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import sys

csv.field_size_limit(10 ** 9)

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = _load("pathogen_contigs_12")
read, write = P12.read, P12.write

RULES = ["all_bat_bins", "plant_call_species_only"]
# `plant_calls_table` is the NUMBER of the table the plant calls come from, written into the text of why_not in
# S12bd. The rule takes it from the numbering files (patch 34, 17 December), so it follows a renumbering instead of
# going stale: patch 33 replaced S12at with S12bh and the text still said S12at.
DEFAULTS = {"plant_calls": ["established", "emerging"],
            "plant_calls_table": "S12bh",
            "figure_markers": ["plant_pathogen__amsH"],
            "member_rule": "plant_call_species_only",
            "expect_bat": 15, "expect_ref": 35}


def die(msg):
    sys.exit(f"plant_calls_31: {msg}")


def header(path):
    """The column names of a table, read from its first line that is not a # comment (as read() does)."""
    with open(path, newline="") as h:
        for line in h:
            if not line.startswith("#"):
                return line.rstrip("\r\n").split("\t")
    return []


def need(path, cols, what):
    """Stop when a column this step reads is not in the table: a missing column must never read as empty (patch 29
    read a has_gtdb_species column lens_by_bin.tsv does not have and named no bin at all)."""
    have = header(path)
    miss = [c for c in cols if c not in have]
    if miss:
        die(f"{path} ({what}) has no column {miss}; its columns are {have[:15]}{' ...' if len(have) > 15 else ''}")
    return have


# every column the step reads, per input. BAT_HITS also needs its bin: bin_id, or sample and bin (see bin_key)
NEED = {"map": ["bin_id", "ncbi_taxid", "run_accession"],
        "s12at": ["species", "taxid", "host_group", "call"],
        "s12an": ["rank", "taxid", "animals"],
        "plant_list": ["ncbi_name"],
        "markers": ["tree_key"],
        "bat_hits": ["tree_key", "marker", "panel", "label", "gtdb_name", "identity", "bitscore"],
        "reference_copies": ["tree_key", "label", "organism", "accession"]}


def clean(s):
    return " ".join((s or "").replace(" ", " ").split())


def bin_key(row):
    """The bin identifier of a patch 10i row, in the form patch 29's map uses."""
    if clean(row.get("bin_id", "")):
        return clean(row["bin_id"])
    sample, b = clean(row.get("sample", "")), clean(row.get("bin", ""))
    if "__" in b or not sample:
        return b
    return f"{sample}__{b}"


# ---- the new plant list ----------------------------------------------------------------------------------------------
def plant_species(s12at_path, s12an_path, plant_list_path, map_path, st, out):
    """The plant calls with their bins, and the comparison with the 56-taxon list of S12u."""
    rows = read(s12at_path)
    if rows and not {"host_group", "call", "taxid"} <= set(rows[0]):
        die(f"{s12at_path} has no host_group / call / taxid column (is it Table {st['plant_calls_table']}?)")
    mine = {}
    for r in rows:
        if clean(r.get("host_group", "")) == "plant" and clean(r.get("call", "")) in st["plant_calls"]:
            taxid = clean(r.get("taxid", ""))
            if taxid:
                mine[taxid] = {"species": clean(r.get("species", "")), "call": clean(r["call"])}
    if not mine:
        die(f"{s12at_path} names no plant species called {st['plant_calls']}; nothing to build")

    found = {clean(r.get("taxid", "")): r for r in read(s12an_path) if r.get("rank") == "species"}
    bins_of = {}
    for r in read(map_path):
        taxid = clean(r.get("ncbi_taxid", ""))
        if taxid:
            bins_of.setdefault(taxid, []).append(r)

    old = read(plant_list_path) if plant_list_path != "-" else []
    old_names = {clean(r.get("ncbi_name", "")).lower() for r in old if clean(r.get("ncbi_name", ""))}

    srows = []
    for taxid, m in sorted(mine.items(), key=lambda x: x[1]["species"].lower()):
        mybins = bins_of.get(taxid, [])
        srows.append({"species": m["species"], "taxid": taxid, "call": m["call"],
                      "animals_on_contigs": clean(found.get(taxid, {}).get("animals", "0")) or "0",
                      "bins": len(mybins),
                      "animals_with_a_bin": len({clean(b.get("run_accession", "")) for b in mybins} - {""}),
                      "on_the_56_taxon_list": "yes" if m["species"].lower() in old_names else "no"})
    write(f"{out}/plant_species.tsv",
          ["species", "taxid", "call", "animals_on_contigs", "bins", "animals_with_a_bin",
           "on_the_56_taxon_list"], srows)

    new_names = {r["species"].lower() for r in srows}
    comp = [{"taxon": r["species"], "taxid": r["taxid"], "on_the_56_taxon_list": r["on_the_56_taxon_list"],
             "on_the_new_plant_list": "yes", "call": r["call"], "where": "both" if r["on_the_56_taxon_list"] == "yes"
             else "the new plant list only"} for r in srows]
    for r in old:
        name = clean(r.get("ncbi_name", ""))
        if name and name.lower() not in new_names:
            comp.append({"taxon": name, "taxid": "", "on_the_56_taxon_list": "yes",
                         "on_the_new_plant_list": "no", "call": "",
                         "where": "the 56-taxon list only"})
    comp.sort(key=lambda r: (r["where"], r["taxon"].lower()))
    write(f"{out}/plant_list_comparison.tsv",
          ["taxon", "taxid", "call", "on_the_56_taxon_list", "on_the_new_plant_list", "where"], comp)
    return {r["taxid"]: r for r in srows}, bins_of


# ---- the markers and the trees of Figure 3 ---------------------------------------------------------------------------
def markers_and_trees(species, bins_of, markers_path, bat_path, ref_path, st, out):
    bat = read(bat_path)
    refs = read(ref_path)
    built = {clean(r.get("tree_key", "")): r for r in read(markers_path)}
    missing = [k for k in st["figure_markers"] if k not in built]
    if missing:
        die(f"{markers_path} has no row for the tree_key(s) {missing}; it has "
            + ", ".join(sorted(k for k in built if k)[:8]))

    # taxid of a bin, and the species row behind it
    taxid_of = {}
    for taxid, rows in bins_of.items():
        for b in rows:
            taxid_of[clean(b.get("bin_id", ""))] = taxid

    # (b) which plant-list species carry which marker
    mrows = []
    for r in bat:
        key, marker = clean(r.get("tree_key", "")), clean(r.get("marker", ""))
        taxid = taxid_of.get(bin_key(r), "")
        if taxid not in species:
            continue
        mrows.append({"species": species[taxid]["species"], "taxid": taxid, "call": species[taxid]["call"],
                      "panel": clean(r.get("panel", "")), "marker": marker, "tree_key": key,
                      "in_a_figure_3_tree": "yes" if key in st["figure_markers"] else "no",
                      "bin_id": bin_key(r), "sample": clean(r.get("sample", "")),
                      "gtdb_name": clean(r.get("gtdb_name", "")), "label": clean(r.get("label", "")),
                      "identity": clean(r.get("identity", "")), "bitscore": clean(r.get("bitscore", ""))})
    mrows.sort(key=lambda r: (r["in_a_figure_3_tree"] == "no", r["marker"], r["species"].lower()))
    write(f"{out}/plant_species_markers.tsv",
          ["species", "taxid", "call", "panel", "marker", "tree_key", "in_a_figure_3_tree", "bin_id", "sample",
           "gtdb_name", "label", "identity", "bitscore"], mrows)

    # (c) the members of each Figure 3 tree, and whether the new list keeps them
    members, comparison, keep_labels = [], [], set()
    for key in st["figure_markers"]:
        mine_bat = [r for r in bat if clean(r.get("tree_key", "")) == key]
        mine_ref = [r for r in refs if clean(r.get("tree_key", "")) == key]
        for r in mine_bat:
            taxid = taxid_of.get(bin_key(r), "")
            kept = taxid in species
            if kept:
                keep_labels.add((key, clean(r.get("label", ""))))
            members.append({"tree_key": key, "member": "bat", "label": clean(r.get("label", "")),
                            "bin_id": bin_key(r), "sample": clean(r.get("sample", "")),
                            "gtdb_name": clean(r.get("gtdb_name", "")),
                            "species": species.get(taxid, {}).get("species", ""), "taxid": taxid,
                            "call": species.get(taxid, {}).get("call", ""),
                            "kept_by_the_new_plant_list": "yes" if kept else "no",
                            "why_not": "" if kept else ("the bin reaches no NCBI species in the map"
                                                        if not taxid else
                                                        f"its species is on no plant call of Table "
                                                        f"{st['plant_calls_table']}"),
                            "organism": "", "accession": ""})
        for r in mine_ref:
            members.append({"tree_key": key, "member": "reference", "label": clean(r.get("label", "")),
                            "bin_id": "", "sample": "", "gtdb_name": "", "species": "", "taxid": "", "call": "",
                            "kept_by_the_new_plant_list": "yes",
                            "why_not": "", "organism": clean(r.get("organism", "")),
                            "accession": clean(r.get("accession", ""))})
        n_bat_kept = sum(1 for m in members
                         if m["tree_key"] == key and m["member"] == "bat"
                         and m["kept_by_the_new_plant_list"] == "yes")
        comparison.append({"tree_key": key, "member": "bat", "now": len(mine_bat),
                           "under_all_bat_bins": len(mine_bat), "under_plant_call_species_only": n_bat_kept,
                           "figure3_16_expects": st["expect_bat"],
                           "changes_under_the_chosen_rule":
                               "yes" if (n_bat_kept if st["member_rule"] == "plant_call_species_only"
                                         else len(mine_bat)) != len(mine_bat) else "no",
                           "chosen_rule": st["member_rule"]})
        comparison.append({"tree_key": key, "member": "reference", "now": len(mine_ref),
                           "under_all_bat_bins": len(mine_ref), "under_plant_call_species_only": len(mine_ref),
                           "figure3_16_expects": st["expect_ref"],
                           "changes_under_the_chosen_rule": "no", "chosen_rule": st["member_rule"]})
    write(f"{out}/tree_members.tsv",
          ["tree_key", "member", "label", "bin_id", "sample", "gtdb_name", "species", "taxid", "call",
           "kept_by_the_new_plant_list", "why_not", "organism", "accession"], members)
    write(f"{out}/tree_member_comparison.tsv",
          ["tree_key", "member", "now", "under_all_bat_bins", "under_plant_call_species_only",
           "figure3_16_expects", "chosen_rule", "changes_under_the_chosen_rule"], comparison)

    # the filtered member tables the redraw target reads; figure3_16.py itself is not touched
    if st["member_rule"] not in RULES:
        die(f"member_rule {st['member_rule']!r} is none of {RULES}")
    if st["member_rule"] == "plant_call_species_only":
        kept_bat = [r for r in bat if (clean(r.get("tree_key", "")) not in st["figure_markers"])
                    or ((clean(r.get("tree_key", "")), clean(r.get("label", ""))) in keep_labels)]
    else:
        kept_bat = bat
    write(f"{out}/bat_hits_plant.tsv", list(bat[0]) if bat else ["label"], kept_bat)
    write(f"{out}/reference_copies_plant.tsv", list(refs[0]) if refs else ["label"], refs)
    return comparison


def main(map_path, s12at_path, s12an_path, plant_list_path, markers_path, bat_path, ref_path, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    for what, path in (("map", map_path), ("s12at", s12at_path), ("s12an", s12an_path),
                       ("plant_list", plant_list_path), ("markers", markers_path), ("bat_hits", bat_path),
                       ("reference_copies", ref_path)):
        if path != "-":
            have = need(path, NEED[what], what)
            if what == "bat_hits" and "bin_id" not in have and not {"sample", "bin"} <= set(have):
                die(f"{path} (bat_hits) has neither bin_id nor both sample and bin, so no bat member can reach its "
                    f"bin; its columns are {have[:15]}")
    os.makedirs(out, exist_ok=True)
    species, bins_of = plant_species(s12at_path, s12an_path, plant_list_path, map_path, st, out)
    comparison = markers_and_trees(species, bins_of, markers_path, bat_path, ref_path, st, out)

    print(f"the new plant list: {len(species)} species called {', '.join(st['plant_calls'])} for plants")
    print("NOTHING WAS DRAWN. The Figure 3 tree members, before and after:")
    for c in comparison:
        print(f"  {c['tree_key']} {c['member']}: now {c['now']}, under {st['member_rule']} "
              f"{c['under_plant_call_species_only'] if st['member_rule'] == 'plant_call_species_only' else c['now']}"
              f", figure3_16.py expects {c['figure3_16_expects']}"
              + ("  <-- CHANGES" if c["changes_under_the_chosen_rule"] == "yes" else ""))
    print("Read tree_member_comparison.tsv, then ask for post_figure3_panelb_31 if the numbers are right.")


if __name__ == "__main__":
    if len(sys.argv) != 10:
        die(__doc__)
    main(*sys.argv[1:])
