"""Patch 9: the extended pathogen list of the second paper, the leaving-out rules and the per-diet tables
(docs/csc/post/p9_pathogen_extension.md).

  post_pathogen_extended   pathogen_taxa_extended.tsv, pathogen_bins_extended.tsv, pathogen_taxa_excluded.tsv,
                           plant_taxa_table.tsv, taxa_by_diet.tsv, group_by_diet.tsv,
                           reagent_contaminant_genera.tsv, animals.tsv
  post_pathogen_paper      the same tables under their Additional file numbers + captions.tsv

Same contract as patches 7 and 8: new files only. Nothing is re-screened; no sample, screens, function or GTDB-Tk
job is run, changed or read; no existing output is rewritten. The inputs are patch 6's S4_bins.tsv, patch 8's
taxon list and config/csc/samples.tsv, all read-only. config/pathogen_taxa.tsv (a frozen first-manuscript input)
and config/csc/post/pathogen_taxa_second_paper.tsv (patch 8) are both left exactly as they are: the two GTDB name
fixes are alias rows of config/csc/post/pathogen_taxa_second_paper_extension.tsv.

Patch 6's config/csc/post/paper_numbering.tsv is not touched either; the numbering of these tables lives in
config/csc/post/paper_numbering_patch9.tsv and is applied by post_pathogen_paper into its own folder, so
post_paper_tables is unchanged and does not depend on this patch.

Target: post_pathogen_extension.
"""
PGX = f"{O}/pathogens_extended"
PGX_PAPER = f"{PGX}/paper"
PATHOGEN_TAXA_EXTENSION = "config/csc/post/pathogen_taxa_second_paper_extension.tsv"
REAGENT_CONTAMINANTS = "config/csc/post/reagent_contaminants_none.tsv"
RULE_B_SPECIES = "config/csc/post/rule_b_non_pathogen_species.tsv"
GENUS_PATHOGEN_SIDE_ONLY = "config/csc/post/group_genus_pathogen_side_only.tsv"
NUMBERING_P9 = "config/csc/post/paper_numbering_patch9.tsv"
# Patch 16: numbered tables that get the GTDB-Tk and NCBI family columns of patch 15's taxon_families.tsv when copied
# (number -> the table's taxon column; scripts/csc/post/taxon_families_15.py add). The source table stays as it is.
P9_PAPER_FAMILIES = {"S12o": "label"}

# The tunable numbers of the leaving-out rules (docs/csc/post/p9_pathogen_extension.md).
#   gbp_floor            an animal is shallow below this many Gbp (config/csc/samples.tsv `gbp`)
#   diet_merge           sheet diet values merged into one reported group: fruit and nectar are both plant
#   diet_groups          the diet groups of the per-diet tables, in reporting order
#   bin_mean_depth_floor rule C (coverage of the bin inside its own sample) is OFF while this is None. Set a
#                        number here to switch it on; the depth columns are written either way.
PATHOGEN_EXT_SETTINGS = {
    "gbp_floor": 5.0,
    "diet_merge": {"fruit": "plant", "nectar": "plant"},
    "diet_groups": ["plant", "insect", "meat", "fish", "blood"],
    "bin_mean_depth_floor": None,
}


localrules: post_pathogen_extended, post_pathogen_two_groups, post_resistance_v3_tables, post_function_substrate, post_plant_bins, post_taxa_diet_test, post_strain_sharing, post_plant_list_levels, post_paper_figures, post_pathogen_paper, post_pathogen_extension


rule post_pathogen_extended:
    """The extended list, the rule columns, the excluded table and the per-diet tables (pathogen_extended.py)."""
    input:
        base=PATHOGEN_TAXA_SECOND_PAPER,
        extension=PATHOGEN_TAXA_EXTENSION,
        salter=REAGENT_CONTAMINANTS,
        rule_b=RULE_B_SPECIES,
        side_only=GENUS_PATHOGEN_SIDE_ONLY,
        s4=rules.post_paper_s4.output.s4,
        sheet=SHEET,
        script=f"{POST}/pathogen_extended.py",
    output:
        taxa=f"{PGX}/pathogen_taxa_extended.tsv",
        bins=f"{PGX}/pathogen_bins_extended.tsv",
        excluded=f"{PGX}/pathogen_taxa_excluded.tsv",
        plant=f"{PGX}/plant_taxa_table.tsv",
        by_diet=f"{PGX}/taxa_by_diet.tsv",
        group_diet=f"{PGX}/group_by_diet.tsv",
        contaminants=f"{PGX}/reagent_contaminant_genera.tsv",
        animals=f"{PGX}/animals.tsv",
    params:
        settings=json.dumps(PATHOGEN_EXT_SETTINGS, separators=(",", ":")),
        out=PGX,
    log:
        f"{PLOGS}/pathogen_extended.log",
    benchmark:
        f"{PLOGS}/pathogen_extended.benchmark.tsv"
    shell:
        "python -I {input.script} {input.base} {input.extension} {input.salter} {input.rule_b} "
        "{input.side_only} {input.s4} {input.sheet} '{params.settings}' {params.out} > {log} 2>&1"


rule post_pathogen_two_groups:
    """Human and animal pathogen groups: counts, diet tests, taxa status (bins / contigs only / not found), Rickettsia species, virulence counts."""
    input:
        extended=rules.post_pathogen_extended.output,
        categories="config/pathogen_categories.tsv",
        added="config/pathogen_categories_added.tsv",
        left_out="config/csc/left_out_runs.tsv",
        sheet=SHEET,
        vlens=f"{os.path.dirname(PGX)}/stage3f_virulence_lens/virulence_lens_by_bin.tsv",
        vfinder=f"{os.path.dirname(PGX)}/stage3f_virulence_lens/virulencefinder_lens_by_bin.tsv",
        script=f"{POST}/pathogen_two_groups.py",
    output:
        summary=f"{PGX}/two_groups/group_summary.tsv",
        diet=f"{PGX}/two_groups/group_by_diet_test.tsv",
        status=f"{PGX}/two_groups/taxa_status.tsv",
        rickettsia=f"{PGX}/two_groups/rickettsia_species.tsv",
        virulence=f"{PGX}/two_groups/virulence_by_group.tsv",
    log:
        f"{PLOGS}/pathogen_two_groups.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_resistance_v3_tables:
    """Version 3 acquired resistance genes: per animal and gene, summary, drug classes, per diet, diet tests."""
    input:
        calls=f"{os.path.dirname(PGX)}/excluded_bins/contigs_only/acquired_tables/acquired_v3_animal_genes.tsv",
        s15g=f"{os.path.dirname(PGX)}/excluded_bins/contigs_only/paper_10g/Additional_file_15_Table_S15g.tsv",
        sheet=SHEET,
        script=f"{POST}/resistance_v3_tables.py",
    output:
        by_gene=f"{PGX}/two_groups/resistance_v3_by_animal_gene.tsv",
        summary=f"{PGX}/two_groups/resistance_v3_summary.tsv",
        classes=f"{PGX}/two_groups/resistance_v3_drug_classes.tsv",
        by_diet=f"{PGX}/two_groups/resistance_v3_by_diet.tsv",
        test=f"{PGX}/two_groups/resistance_v3_diet_test.tsv",
    log:
        f"{PLOGS}/resistance_v3_tables.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_function_substrate:
    """Marker genes per megabase of 13 substrate families per animal and diet, with Kruskal-Wallis tests."""
    input:
        sheet=SHEET,
        script=f"{POST}/function_substrate_by_diet.py",
    output:
        by_animal=f"{PGX}/two_groups/substrate_by_animal.tsv",
        by_diet=f"{PGX}/two_groups/substrate_by_diet.tsv",
        test=f"{PGX}/two_groups/substrate_diet_test.tsv",
    log:
        f"{PLOGS}/function_substrate.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_plant_bins:
    """Bins of plant-associated and plant-pathogen taxa: shares per diet, permutation tests, taxa and a summary."""
    input:
        bins=f"{PGX}/pathogen_bins_extended.tsv",
        sheet=SHEET,
        s16c=f"{os.path.dirname(PGX)}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv",
        script=f"{POST}/plant_bins_by_diet.py",
    output:
        by_diet=f"{PGX}/two_groups/plant_bins_by_diet.tsv",
        test=f"{PGX}/two_groups/plant_bins_diet_test.tsv",
        by_taxon=f"{PGX}/two_groups/plant_bins_by_taxon.tsv",
        summary=f"{PGX}/two_groups/plant_bins_summary.tsv",
    log:
        f"{PLOGS}/plant_bins.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_plant_list_levels:
    """Taxa of the plant-pathogen list found as bins, as contigs, both or neither, with their animals."""
    input:
        bins=f"{PGX}/pathogen_bins_extended.tsv",
        taxa=f"{PGX}/plant_taxa_table.tsv",
        contigs=f"{os.path.dirname(PGX)}/plant_taxa_contigs/plant_taxa_contig_hits.tsv",
        listing="config/plant_pathogen_taxa.tsv",
        script=f"{POST}/plant_list_levels.py",
    output:
        table=f"{PGX}/two_groups/plant_list_levels.tsv",
        summary=f"{PGX}/two_groups/plant_list_summary.tsv",
    log:
        f"{PLOGS}/plant_list_levels.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_taxa_diet_test:
    """Pathogen-list taxa found as bins in at least five animals: share per diet and permutation tests between diets in three animal sets."""
    input:
        bins=f"{PGX}/pathogen_bins_extended.tsv",
        sheet=SHEET,
        s16c=f"{os.path.dirname(PGX)}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16c.tsv",
        script=f"{POST}/taxa_diet_test.py",
    output:
        test=f"{PGX}/two_groups/taxa_diet_test.tsv",
    log:
        f"{PLOGS}/taxa_diet_test.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_strain_sharing:
    """Strain clusters of bins of the same pathogen-list taxon from different animals (skani ANI), between-study pairs and a summary."""
    input:
        bins=f"{PGX}/pathogen_bins_extended.tsv",
        sheet=SHEET,
        skani=f"{os.path.dirname(PGX)}/bin_phylogeny/work/skani.tsv",
        script=f"{POST}/strain_sharing.py",
    output:
        clusters=f"{PGX}/two_groups/strain_clusters.tsv",
        pairs=f"{PGX}/two_groups/strain_pairs.tsv",
        summary=f"{PGX}/two_groups/strain_summary.tsv",
    log:
        f"{PLOGS}/strain_sharing.log",
    shell:
        "python -I {input.script} > {log} 2>&1"


rule post_pathogen_paper:
    """The patch 9 tables under their Additional file numbers (config/csc/post/paper_numbering_patch9.tsv)."""
    input:
        numbering=NUMBERING_P9,
        files=rules.post_pathogen_extended.output,
        two_groups=rules.post_pathogen_two_groups.output,
        substrate=rules.post_function_substrate.output,
        plant=rules.post_plant_bins.output,
        taxa_diet=rules.post_taxa_diet_test.output,
        strain=rules.post_strain_sharing.output,
        levels=rules.post_plant_list_levels.output,
        resistance=rules.post_resistance_v3_tables.output,
        families=rules.post_taxon_families_15.output,
        families_script=f"{POST}/taxon_families_15.py",
    output:
        captions=f"{PGX_PAPER}/captions.tsv",
    log:
        f"{PLOGS}/pathogen_paper.log",
    run:
        import glob as _glob
        import shutil
        import subprocess
        os.makedirs(PGX_PAPER, exist_ok=True)
        with open(input.numbering) as h:
            rows = list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))
        caps = []
        names = set()
        for r in rows:
            src = f"{PGX}/{r['source']}"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}.tsv", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            names.add(name)
            if r["number"] in P9_PAPER_FAMILIES:
                subprocess.run(["python", "-I", input.families_script, "add", src, P9_PAPER_FAMILIES[r["number"]],
                                input.families[0], f"{PGX_PAPER}/{name}"], check=True)
            else:
                shutil.copyfile(src, f"{PGX_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": r["source"]})
        # Patch 16: a numbered copy whose row left the numbering file (S12u, S12v) is moved to _superseded/, so the
        # manuscript folder never takes an old copy beside the new table of the same number.
        for old in sorted(_glob.glob(f"{PGX_PAPER}/Additional_file_*") + _glob.glob(f"{PGX_PAPER}/Table_*")):
            if os.path.basename(old) not in names:
                os.makedirs(f"{PGX_PAPER}/_superseded", exist_ok=True)
                shutil.move(old, f"{PGX_PAPER}/_superseded/{os.path.basename(old)}")
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
        print(f"{len(caps)} numbered tables -> {PGX_PAPER}", file=open(log[0], "w"))


rule post_paper_figures:
    """Figures 2 to 5 of the second paper (figure3_pathogens.py ... figure6_function.py), drawn from the numbered tables."""
    input:
        rules.post_pathogen_two_groups.output,
        rules.post_resistance_v3_tables.output,
        rules.post_function_substrate.output,
        rules.post_plant_bins.output,
        s15g=f"{os.path.dirname(PGX)}/excluded_bins/contigs_only/paper_10g/Additional_file_15_Table_S15g.tsv",
        s16a=f"{os.path.dirname(PGX)}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16a.tsv",
        s16b=f"{os.path.dirname(PGX)}/plant_diet_10h/paper_10h/Additional_file_16_Table_S16b.tsv",
        ams=f"{os.path.dirname(PGX)}/plant_trees_10i/figures/plant_pathogen__amsH.png",
        fig2=f"{POST}/figure3_pathogens.py",
        fig3=f"{POST}/figure4_plant.py",
        fig4=f"{POST}/figure5_resistance.py",
        fig5=f"{POST}/figure6_function.py",
    output:
        [f"{PGX}/two_groups/{n}.{e}" for n in ("figure3_pathogens", "figure4_plant", "figure5_resistance", "figure6_function") for e in ("png", "pdf")],
    params:
        post=POST,
    log:
        f"{PLOGS}/paper_figures.log",
    shell:
        "({POST_TOOLS}; for f in figure3_pathogens figure4_plant figure5_resistance figure6_function; do treeplot_python -I {params.post}/$f.py; done) > {log} 2>&1"


rule post_pathogen_extension:
    """Patch 9 target: the extended tables and their numbered copies."""
    input:
        rules.post_pathogen_extended.output,
        rules.post_pathogen_paper.output,
        rules.post_paper_figures.output,
