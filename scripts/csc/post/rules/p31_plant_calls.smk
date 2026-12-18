"""Patch 31 (request D3): the plant-pathogen results on the plant calls of Table S12at instead of the 56-taxon list
of Table S12u, in two steps (Anbu, 2026-12-16; docs/csc/post/p31_plant_calls.md).

  post_plant_calls_31         STEP 1, and the default target: plant_calls_31.py writes the new plant list, which of
                              its species carry a marker of Figure 3, the members of those trees and
                              tree_member_comparison.tsv - and STOPS. It draws nothing.
  post_figure3_panelb_31      STEP 2, asked for by hand after the comparison has been read: Figure 3 panel B drawn
                              again from the filtered member tables of step 1, with figure3_16.py UNCHANGED.

Step 2 is gated on purpose. It refuses to run until the file below exists, so no figure is ever redrawn before the
member counts have been looked at:

    touch results/public_bats_csc/post/<set>/plant_calls_31/APPROVED_REDRAW

figure3_16.py reads its member tables out of its settings (`bat_hits`, `reference_copies`), so step 2 points those
two settings at the filtered copies step 1 wrote and the drawing code itself is byte-identical. The figure goes to
plant_calls_31/figures/, NOT over figures_16/figure_3.*: the current Figure 3 is left where it is until you replace
it yourself.

Table S12u and the 56-taxon list keep their numbers and are still built; plant_list_comparison.tsv says what the
two lists share. Sorts after p10i_ (the trees), p16b_ (Figure 3's settings), p26_, p29_ (the map) and p33_.
Patch 34 (17 December): the plant calls are read from S12bh (patch 33's pathogen_calls_animal_plant.tsv) instead of
S12at, which patch 33 replaced. S12bh is S12at without its human rows, so the plant rows - and this patch's output -
are unchanged; the point is only that no step outside patch 33 reads a replaced table any more. As in p30, this file
is included before p33_human_combined.smk, so the folder is spelled out in P31_P33 rather than taken from P33.
Inputs are read only. New files only; no existing table or figure is rewritten.
"""
P31 = f"{O}/plant_calls_31"
# patch 33's folder (P33 in p33_human_combined.smk, which is included after this file - see the note above)
P31_P33 = f"{O}/human_combined_33"
P31_PAPER = f"{P31}/paper_31"
P31_FIG = f"{P31}/figures"
P31_APPROVED = f"{P31}/APPROVED_REDRAW"
NUMBERING_P31 = "config/csc/post/paper_numbering_patch31.tsv"
P31_TABLES = ["plant_species", "plant_species_markers", "tree_members"]
P31_SIDE = ["tree_member_comparison", "plant_list_comparison", "bat_hits_plant", "reference_copies_plant"]

# The plant calls that make the new list, the trees of Figure 3, the membership rule step 2 would draw, and the
# member counts figure3_16.py asserts today (P16B_FIG3). Overridable in the runtime configuration.
# The NUMBER of the plant-call table, written into the why_not text of S12bd: taken from the numbering files, so it
# follows a renumbering instead of going stale (patch 34, 17 December; it still said S12at after patch 33).
P31_SETTINGS_D = {"plant_calls": ["established", "emerging"],
                  "plant_calls_table": p21_number("paper_numbering_patch33.tsv",
                                                  "pathogen_calls_animal_plant.tsv"),
                  "figure_markers": [P16B_FIG3["tree_key"]],
                  "member_rule": "plant_call_species_only",
                  "expect_bat": P16B_FIG3["expect_bat"], "expect_ref": P16B_FIG3["expect_ref"]}
P31_SETTINGS_D.update(config.get("plant_calls_31") or {})
P31_SETTINGS = json.dumps(P31_SETTINGS_D, separators=(",", ":"))


def p31_approved(_wildcards=None):
    """Step 2 runs only after the member comparison of step 1 has been read and the gate file written by hand."""
    if not os.path.exists(P31_APPROVED):
        raise WorkflowError(
            "patch 31: Figure 3 panel B is not redrawn until the tree member counts have been read.\n"
            f"Step 1 writes them to {P31}/tree_member_comparison.tsv (bat and reference members now, under the "
            "new plant list, and what figure3_16.py expects).\n\nWhen the numbers are right:\n\n  touch "
            + P31_APPROVED + "\n\nand ask for post_figure3_panelb_31 again.")
    return P31_APPROVED


localrules: post_plant_calls_31_tables, post_plant_calls_31, post_figure3_panelb_31


rule post_plant_calls_31_tables:
    """Step 1: the new plant list, its markers, the Figure 3 tree members and the comparison. Draws nothing."""
    input:
        map=f"{P29}/bin_species_map.tsv",
        s12at=f"{P31_P33}/pathogen_calls_animal_plant.tsv",
        s12an=f"{P26}/taxa_found.tsv",
        plant_list="config/csc/post/plant_list_patch16.tsv",
        markers=f"{PT}/markers.tsv",
        bat=f"{PT}/bat_hits.tsv",
        refs=f"{PT}/reference_copies.tsv",
        script=f"{POST}/plant_calls_31.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P31}/{n}.tsv" for n in P31_TABLES + P31_SIDE],
    params:
        settings=P31_SETTINGS,
    log:
        f"{PLOGS}/plant_calls_31.log",
    shell:
        "python -I {input.script} {input.map} {input.s12at} {input.s12an} {input.plant_list} {input.markers} "
        "{input.bat} {input.refs} {params.settings:q} {P31} > {log} 2>&1"


rule post_plant_calls_31:
    """Step 1's tables numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P31}/{n}.tsv" for n in P31_TABLES],
        numbering=NUMBERING_P31,
    output:
        captions=f"{P31_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P31)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P31):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P31_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P31}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 31")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P31_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 31 step 1 (the plant calls; nothing redrawn)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)


rule post_figure3_panelb_31:
    """Step 2, by hand: Figure 3 panel B from the filtered member tables, with figure3_16.py unchanged."""
    input:
        approved=p31_approved,
        bat=f"{P31}/bat_hits_plant.tsv",
        refs=f"{P31}/reference_copies_plant.tsv",
        comparison=f"{P31}/tree_member_comparison.tsv",
        s16a=f"{PD}/by_diet.tsv",
        s16b=f"{PD}/tests.tsv",
        plant_bins_by_diet=f"{P16B_TWO_GROUPS}/plant_bins_by_diet.tsv",
        plant_bins_diet_test=f"{P16B_TWO_GROUPS}/plant_bins_diet_test.tsv",
        markers=f"{PT}/markers.tsv",
        hits=f"{PT}/bat_hits.tsv",
        copies=f"{PT}/reference_copies.tsv",
        script=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
    output:
        [f"{P31_FIG}/figure_3{s}.{e}" for s in ("", "b") for e in ("pdf", "png")],
        legend=f"{P31_FIG}/figure_3_legend.txt",
        listing=f"{P31_FIG}/figure_3.tsv",
    params:
        settings=lambda w, input: json.dumps(
            {**P16B_FIG3, "s16a": input.s16a, "s16b": input.s16b,
             "plant_bins_by_diet": input.plant_bins_by_diet,
             "plant_bins_diet_test": input.plant_bins_diet_test, "markers": input.markers,
             # the only change: the member tables are patch 31's filtered copies
             "bat_hits": input.bat, "reference_copies": input.refs,
             "expect_bat": p31_expect(input.comparison, "bat"),
             "expect_ref": p31_expect(input.comparison, "reference"),
             "outgroup_genera": PT_SETTINGS["outgroup_genera"], "bootstrap": PT_SETTINGS["bootstrap"],
             "software": {k: p16b_versions().get(k, "NA") for k in ("mafft", "iqtree3")}}, separators=(",", ":")),
    log:
        f"{PLOGS}/figure3_panelb_31.log",
    shell:
        "({POST_TOOLS}; mkdir -p {P31_FIG}; treeplot_python -I {input.script} {params.settings:q} {PT_TREES} "
        "{P31_FIG}) > {log} 2>&1"


def p31_expect(comparison_path, member):
    """The member count step 1 says the chosen rule leaves, so step 2 asserts the new number and not the old one."""
    with open(comparison_path, newline="") as h:
        for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"):
            if r["member"] == member and r["tree_key"] == P31_SETTINGS_D["figure_markers"][0]:
                col = ("under_plant_call_species_only" if r["chosen_rule"] == "plant_call_species_only"
                       else "under_all_bat_bins")
                return int(r[col])
    raise ValueError(f"{comparison_path} has no {member} row for {P31_SETTINGS_D['figure_markers'][0]}")
