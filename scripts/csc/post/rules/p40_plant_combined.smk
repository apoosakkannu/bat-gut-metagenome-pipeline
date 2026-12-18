"""Patch 40: the plant-pathogen markers of the paper as ONE panel — the existing panel and patch 37's extension
reported together (docs/csc/post/p40_plant_combined.md).

Check only. Every output is a new file beside the old ones. No rule here rebuilds or renumbers a table of patches
10h, 10i or 37: Tables S16a-c (existing panel per diet), S16d-f (extension per diet), S16g-i (existing panel per
family), S17e (plant marker gene trees, bat hits) and S17g (bins per genus) keep their numbers and their contents.
No screen is run: both panels' per-animal tables are on disk already, the existing panel's from
scripts/csc/rules/plant_screens.smk and the extension's from patch 37's post_plant_ext_37_tables.

  post_plant_combined_40_animals    the animals of each diet with at least one marker of either panel, and with at
                                    least one marker of a specific family, for the three animal sets and the three
                                    tiers, with the Kruskal-Wallis q of Table S16b (S16j, S16k, S16l), and the
                                    per-megabase distribution of the markers in the form of Table S14aa (S16q,
                                    patch 47: every animal of the set with 0 where it has no hit, per diet and
                                    for every diet together)
  post_plant_combined_40_families   the same animals by marker family over both panels, with the `specific` flag of
                                    each panel's own definition, in the form of Tables S16g, S16h and S16i
                                    (S16m, S16n, S16o)
  post_plant_combined_40_noninsect  every marker gene of every animal outside the insect-eating group, with the
                                    marker, its family and the genus of its contig (S16p)
  post_plant_combined_40_bins       bins per GTDB genus over both panels against the two denominators of Table S17g,
                                    with the animals of the genus and the bins and animals carrying a marker of a
                                    specific family (S17l), and the animals per genus and family at 80, 85 and
                                    90 % identity (S17n)
  post_plant_combined_40_multifamily  per bin at the 60 % tier: the markers, the marker families, how many of
                                    them are specific, the multi-marker and multi-family flags, and the genus
                                    summary with the animals, diets and the distribution of bins by marker
                                    count (S17o, S17p)
  post_plant_combined_40_contigs    per animal and Kraken2 genus of the contig at the 60 % tier, both marker
                                    sets: the different markers of the genus, the largest number on one contig,
                                    and the flagged animals per diet with their bat species (S17q, S17r)
  post_plant_combined_40_compare    which bins Table S17e and Table S17g do not share, and why (S17m)
  post_plant_combined_40            target: every table numbered and captioned with
                                    config/csc/post/paper_numbering_patch40.tsv, in plant_combined_40/paper_40/

Numbers: the next free letters of Additional file 16 (S16a-c patch 10h, S16d-i patch 37) and of Additional file 17
(S17a-e patch 10i, S17f-k patch 37). Nothing of either file is renumbered or rewritten.

Read by PATH, not declared as rule inputs, each with an instruction in the shell when the file is not there:
  - the per-animal markers_by_contig_<panel>_<tier>.tsv.gz of both panels, for patch 37's reason (they are outputs
    of the screens job, which this DAG must not plan; the extension's are guarded by its .sample_done instead);
  - Table S4 (`{O}/paper/work/S4_bins.tsv`), which as an input pulls the paper's table rules into this DAG;
  - patch 10i's bat_hits.tsv and bat_hits_without_protein.tsv (Table S17e), which as inputs pull the MAFFT and
    IQ-TREE tree jobs of patch 10i into this DAG;
  - patch 10's excluded_bins.tsv, as patch 10i reads it.
"""
P40 = f"{O}/plant_combined_40"
P40_PAPER = f"{P40}/paper_40"
NUMBERING_P40 = "config/csc/post/paper_numbering_patch40.tsv"
P40_PPM = "resources/plant_pathogen_markers"
P40_EXT_PANEL = "resources/plant_pathogen_markers_ext"
P40_LOOSE_PANEL = "docs/plant_markers_loose_tier/loose_tier_panel.tsv"

# The combined panel: the existing plant-pathogen panel and patch 37's extension. The plant-association panel is
# NOT part of it and is not read here. Both halves are described by the same four paths, so the script has one
# code path for them; the ids are the panel ids the two screens write into their own tables.
P40_PANELS = [
    {
        "panel_id": "plant_pathogen",
        "runs_dir": P37_SCREEN_RUNS,
        "markers_by_sample": f"{P37_TABLES}/markers_by_sample.tsv",
        "markers_by_bin": f"{P37_TABLES}/markers_by_bin.tsv",
        "reference_tsv": f"{P40_PPM}/reference_proteins.tsv",
        # The `specific` flag of the existing panel is the loose-tier panel's, as Table S16g uses it.
        "families_tsv": P40_LOOSE_PANEL,
    },
    {
        "panel_id": "plant_pathogen_ext",
        "runs_dir": P37_RUNS,
        "markers_by_sample": f"{P37_EXT}/markers_by_sample.tsv",
        "markers_by_bin": f"{P37_EXT}/markers_by_bin.tsv",
        "reference_tsv": f"{P40_EXT_PANEL}/reference_proteins.tsv",
    },
]
# The tiers, the marker sets, the animal sets and the five diets are patch 10h's and the screens', read from their
# own files so that nothing is restated: the tiers from csc_contig_screens.plant_tiers, the second marker set from
# public_bat_plant_markers_23.excluded_markers (hrpR, hrpS, amsA-amsL), the minimum set B megabases and the sample
# table from patch 10h's rule file.
P40_TIERS = [t["tier_id"] for t in P37_TIERS]
P40_MARKER_SETS = ["all", "no_hrpR_hrpS_ams"]
P40_FAMILY_TIER = "primary"
# The family, non-insect and identity tables are read on the panel as it stands, every marker included; which
# markers the second set drops is a column of Tables S16j-S16l, where both sets are rows.
P40_FAMILY_MARKER_SET = "all"
P40_INSECT_DIET = "insect"
# Anbu, 17 December: the animals per genus and family at these identity cut-offs, on top of the primary tier.
P40_IDENTITY_CUTOFFS = [80, 85, 90]
# Anbu, 17 December: Table S17l also carries bins_with_specific_marker and animals_with_specific_marker, so the
# Results can cite it for the specific markers directly. These are the hand counts of the combined panel at the
# primary tier, compared in bins_checks.tsv; a disagreement is reported there and does not stop the step.
P40_SPECIFIC_CHECK_TIER = "primary"
P40_SPECIFIC_CHECK_PANEL = "plant_pathogen_combined"
P40_SPECIFIC_CHECK_BINS = [["Erwinia", 11], ["Pantoea", 7]]
# Anbu, 17 December: the bin-level family count at the 60 % tier, and the flag for a bin with a cluster rather
# than one shared gene. The control genera are the large commensal ones the flag has to be read against; they are
# named here rather than in the script so that the table says what it was tested on.
P40_MULTIFAMILY_TIER = "sens60"
P40_MULTIFAMILY_MIN_MARKERS = 5
P40_MULTIFAMILY_MIN_FAMILIES = 3
P40_MULTIFAMILY_MIN_SPECIFIC = 1
P40_MULTIFAMILY_CONTROL_GENERA = ["Enterobacter", "Serratia"]
# Anbu, 17 December: the same question on CONTIGS rather than bins, per animal and Kraken2 genus, at the same
# tier, so that the unbinned marker genes are counted too.
P40_CONTIG_TIER = "sens60"
P40_CONTIG_MIN_MARKERS = 5

P40_SETTINGS = json.dumps(
    {
        "panels": P40_PANELS,
        "tiers": P40_TIERS,
        "marker_sets": P40_MARKER_SETS,
        "family_tier": P40_FAMILY_TIER,
        "family_marker_set": P40_FAMILY_MARKER_SET,
        "insect_diet": P40_INSECT_DIET,
        "identity_cutoffs": P40_IDENTITY_CUTOFFS,
        "specific_check_tier": P40_SPECIFIC_CHECK_TIER,
        "specific_check_panel": P40_SPECIFIC_CHECK_PANEL,
        "specific_check_bins": P40_SPECIFIC_CHECK_BINS,
        "multifamily_tier": P40_MULTIFAMILY_TIER,
        "multifamily_min_markers": P40_MULTIFAMILY_MIN_MARKERS,
        "multifamily_min_families": P40_MULTIFAMILY_MIN_FAMILIES,
        "multifamily_min_specific": P40_MULTIFAMILY_MIN_SPECIFIC,
        "multifamily_control_genera": P40_MULTIFAMILY_CONTROL_GENERA,
        "contig_tier": P40_CONTIG_TIER,
        "contig_min_markers": P40_CONTIG_MIN_MARKERS,
        "samples_tsv": P37_SAMPLES_TABLE,
        "min_set_b_mb": P37_MIN_SET_B_MB,
        "studies": [],                      # filled in by the rule, from the same sample table (pd_studies)
        "qualities": config["binning"]["analysis_qualities"],
        "s4_bins": f"{O}/paper/work/S4_bins.tsv",
        "bat_hits": f"{PT}/bat_hits.tsv",
        "bat_hits_missing": f"{PT}/bat_hits_without_protein.tsv",
        "excluded_bins": PT_SETTINGS["excluded_bins"],
        "compare_tier": P40_FAMILY_TIER,
        "compare_panel": "plant_pathogen",
    },
    separators=(",", ":"),
)


def p40_settings(samples_path=None):
    """The settings with the third animal set filled in, which is patch 10h's list of studies."""
    st = json.loads(P40_SETTINGS)
    st["studies"] = pd_studies(samples_path or P37_SAMPLES_TABLE)
    return json.dumps(st, separators=(",", ":"))


def p40_rows(path=NUMBERING_P40):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_plant_combined_40_animals, post_plant_combined_40_families, post_plant_combined_40_noninsect, \
            post_plant_combined_40_bins, post_plant_combined_40_multifamily, post_plant_combined_40_contigs, \
            post_plant_combined_40_compare, post_plant_combined_40


rule post_plant_combined_40_animals:
    """The combined panel per diet, with the Kruskal-Wallis q of Table S16b (S16j, S16k, S16l)."""
    input:
        samples=P37_SAMPLES_TABLE,
        old=f"{P37_TABLES}/markers_by_sample.tsv",
        ext=rules.post_plant_ext_37_combine.output.samples,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
        helper=f"{POST}/plant_diet_10h.py",
    output:
        by_diet=f"{P40}/animals/by_diet.tsv",
        tests=f"{P40}/animals/tests.tsv",
        by_animal=f"{P40}/animals/by_animal.tsv",
        # Patch 47: the per-megabase distribution of Table S16q, written by the same step from the same numbers.
        per_mb=f"{P40}/animals/per_mb.tsv",
        checks=f"{P40}/animals/animal_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
    log:
        f"{PLOGS}/plant_combined_40_animals.log",
    shell:
        "python -I {input.script} animals '{params.settings}' {P40}/animals > {log} 2>&1"


rule post_plant_combined_40_families:
    """The combined panel by marker family and diet, with each panel's own specific flag (S16m, S16n, S16o)."""
    input:
        samples=P37_SAMPLES_TABLE,
        ext=rules.post_plant_ext_37_combine.output.samples,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
        helper=f"{POST}/plant_diet_10h.py",
    output:
        families=f"{P40}/family/by_family_diet.tsv",
        diets=f"{P40}/family/specific_by_diet.tsv",
        tests=f"{P40}/family/specific_tests.tsv",
        checks=f"{P40}/family/family_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
    log:
        f"{PLOGS}/plant_combined_40_families.log",
    shell:
        "python -I {input.script} families '{params.settings}' {P40}/family > {log} 2>&1"


rule post_plant_combined_40_noninsect:
    """Every marker gene of the animals outside the insect-eating group, with the genus of the contig (S16p)."""
    input:
        samples=P37_SAMPLES_TABLE,
        ext=rules.post_plant_ext_37_combine.output.samples,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
    output:
        markers=f"{P40}/noninsect/markers_outside_insect.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
    log:
        f"{PLOGS}/plant_combined_40_noninsect.log",
    shell:
        "python -I {input.script} noninsect '{params.settings}' {P40}/noninsect > {log} 2>&1"


rule post_plant_combined_40_bins:
    """Bins per GTDB genus over both panels (S17l) and animals per genus and family by identity (S17n)."""
    input:
        old=f"{P37_TABLES}/markers_by_bin.tsv",
        ext=rules.post_plant_ext_37_combine.output.bins,
        samples=P37_SAMPLES_TABLE,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
        check=f"{POST}/plant_panel_check_37.py",
    output:
        bins=f"{P40}/bins/bins_by_genus.tsv",
        identity=f"{P40}/bins/animals_by_genus_family_identity.tsv",
        checks=f"{P40}/bins/bins_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
        # Table S4, read by PATH for patch 37's reason: as an input it pulls the paper's table rules into this DAG.
        bin_gtdb=f"{O}/paper/work/S4_bins.tsv",
    log:
        f"{PLOGS}/plant_combined_40_bins.log",
    shell:
        "(set -e; test -s {params.bin_gtdb} || {{ echo 'no {params.bin_gtdb}: run the paper tables first'; "
        "exit 1; }}; python -I {input.script} bins '{params.settings}' {P40}/bins) > {log} 2>&1"


rule post_plant_combined_40_multifamily:
    """Per bin at the 60 % tier: marker families, specific families and the multi-family flag (S17o, S17p)."""
    input:
        old=f"{P37_TABLES}/markers_by_bin.tsv",
        ext=rules.post_plant_ext_37_combine.output.bins,
        samples=P37_SAMPLES_TABLE,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
    output:
        bins=f"{P40}/multifamily/bins_by_family_count.tsv",
        genera=f"{P40}/multifamily/multi_family_by_genus.tsv",
        checks=f"{P40}/multifamily/multi_family_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
    log:
        f"{PLOGS}/plant_combined_40_multifamily.log",
    shell:
        "python -I {input.script} multifamily '{params.settings}' {P40}/multifamily > {log} 2>&1"


rule post_plant_combined_40_contigs:
    """Per animal and Kraken2 genus of the contig at the 60 % tier, both marker sets (S17q, S17r)."""
    input:
        samples=P37_SAMPLES_TABLE,
        ext=rules.post_plant_ext_37_combine.output.samples,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
    output:
        animals=f"{P40}/contigs/animal_genus_markers.tsv",
        genera=f"{P40}/contigs/genus_summary.tsv",
        checks=f"{P40}/contigs/contig_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
    log:
        f"{PLOGS}/plant_combined_40_contigs.log",
    shell:
        "python -I {input.script} contigs '{params.settings}' {P40}/contigs > {log} 2>&1"


rule post_plant_combined_40_compare:
    """Which bins Tables S17e and S17g do not share, and which filter of patch 10i drops each one (S17m)."""
    input:
        old=f"{P37_TABLES}/markers_by_bin.tsv",
        samples=P37_SAMPLES_TABLE,
        panel=P40_LOOSE_PANEL,
        ext_panel=f"{P40_EXT_PANEL}/reference_proteins.tsv",
        script=f"{POST}/plant_combined_40.py",
    output:
        compare=f"{P40}/compare/s17e_vs_s17g.tsv",
        checks=f"{P40}/compare/s17e_vs_s17g_checks.tsv",
    params:
        settings=lambda wc, input: p40_settings(input.samples),
        # Patch 10i's two tables and Table S4, read by PATH: as inputs they pull patch 10i's MAFFT and IQ-TREE
        # jobs, and the paper's table rules, into this DAG. Patch 40 rebuilds neither.
        bat_hits=f"{PT}/bat_hits.tsv",
        bin_gtdb=f"{O}/paper/work/S4_bins.tsv",
    log:
        f"{PLOGS}/plant_combined_40_compare.log",
    shell:
        "(set -e; test -s {params.bat_hits} || {{ echo 'no {params.bat_hits}: Table S17e is not built in this set; "
        "run post_plant_trees_10i first'; exit 1; }}; "
        "test -s {params.bin_gtdb} || {{ echo 'no {params.bin_gtdb}: run the paper tables first'; exit 1; }}; "
        "python -I {input.script} compare '{params.settings}' {P40}/compare) > {log} 2>&1"


rule post_plant_combined_40:
    """Target: every table of patch 40 numbered and captioned, in the numbering file's order."""
    input:
        animals=rules.post_plant_combined_40_animals.output,
        families=rules.post_plant_combined_40_families.output,
        noninsect=rules.post_plant_combined_40_noninsect.output,
        bins=rules.post_plant_combined_40_bins.output,
        multifamily=rules.post_plant_combined_40_multifamily.output,
        contigs=rules.post_plant_combined_40_contigs.output,
        compare=rules.post_plant_combined_40_compare.output,
        numbering=NUMBERING_P40,
    output:
        captions=f"{P40_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = [r for r in p40_rows() if r["target"] == "post_plant_combined_40"]
        mine = {(r["additional_file"], r["number"]) for r in p40_rows()}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P40):
                continue
            taken = {(r.get("additional_file"), r.get("number")) for r in p40_rows(other)}
            if mine & taken:
                raise ValueError(f"number {sorted(mine & taken)} is also used in {other}")
        os.makedirs(P40_PAPER, exist_ok=True)
        have = {os.path.abspath(p) for v in input.items() for p in (v[1] if isinstance(v[1], list) else [v[1]])}
        seen, caps = set(), []
        for r in rows:
            src = f"{P40}/{r['source']}"
            if os.path.abspath(src) not in have:
                raise ValueError(f"{r['number']}: {r['source']} is not an output of patch 40")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P40}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P40_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 40 (the plant-pathogen markers as one panel)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
