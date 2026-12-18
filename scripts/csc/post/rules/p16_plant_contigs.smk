"""Patch 16: the plant-pathogen list (the 53 species of config/plant_pathogen_taxa.tsv with a genome, plus Gibbsiella
quercinecans, Pantoea allii and Xylella of patch 9's plant group; config/csc/post/plant_list_patch16.tsv) on contigs
with S12x's presence rule, and the GTDB-Tk ANI and aligned fraction of the Gibbsiella quercinecans bins (Anbu,
2026-12-14; docs/csc/post/p16_plant_contigs.md). scripts/csc/post/plant_contigs_16.py holds the steps.

  post_plant_bins_16        patch 9's method (pathogen_extended.py, its settings) on the 56 taxa: the bin side
  post_plant_contigs_16_taxa patch 12/14's method (pathogen_contigs_12.taxa, P12_SETTINGS) on the 56 taxa: contigs,
                            presence >= 0.05 % (0.1 % check) of the animal's set B contigs, by animal, by diet, tests
  post_plant_ani_16         the S4 rows of the Gibbsiella quercinecans bins with GTDB-Tk's closest ANI and AF
  post_plant_contigs_16     target: the tables numbered with config/csc/post/paper_numbering_patch16.tsv, copied to
                            post/<set>/plant_contigs_16/paper_16/ with captions.tsv

Sorts after p10_ to p15_ (P12_* names are used) and before p1_ to p9_ (named by path; PATHOGEN_EXT_SETTINGS and
POST_PLANT_TAXA_READY are read inside lambdas). Inputs are read only. New files only.
"""
P16 = f"{O}/plant_contigs_16"
P16_PAPER = f"{P16}/paper_16"
NUMBERING_P16 = "config/csc/post/paper_numbering_patch16.tsv"
P16_LIST = "config/csc/post/plant_list_patch16.tsv"
# The species of the ANI table (Anbu, 14 Dec: the three Gibbsiella quercinecans bins).
P16_ANI_SPECIES = "Gibbsiella quercinecans"
P16_ANI_NAME = "gibbsiella_quercinecans_bins_ani"
P16_TAXA = ["name_conversion", "name_pairs_in_bins", "taxa_contigs", "by_animal", "by_diet", "tests",
            "taxa_per_animal_by_diet", "taxa_per_animal_tests", "taxa_found_by_list", "summary"]
P16_PLANT_SCREEN = f"{O}/plant_taxa_screen/plant_taxa_bin_screen.tsv"


def p16_rows(path=NUMBERING_P16):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_plant_bins_16, post_plant_contigs_16_taxa, post_plant_ani_16, post_plant_contigs_16


rule post_plant_bins_16:
    """Patch 9's bin matching and rules on the 56 plant taxa."""
    input:
        plant_list=P16_LIST,
        plant_taxa="config/plant_pathogen_taxa.tsv",
        salter="config/csc/post/reagent_contaminants_salter_2014.tsv",
        rule_b="config/csc/post/rule_b_non_pathogen_species.tsv",
        side_only="config/csc/post/group_genus_pathogen_side_only.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        sheet=SHEET,
        script=f"{POST}/plant_contigs_16.py",
        helper=f"{POST}/pathogen_extended.py",
    output:
        bins=f"{P16}/bins/pathogen_bins_extended.tsv",
        taxa=f"{P16}/bins/pathogen_taxa_extended.tsv",
    params:
        settings=lambda wc: json.dumps(PATHOGEN_EXT_SETTINGS, separators=(",", ":")),
        out=f"{P16}/bins",
    log:
        f"{PLOGS}/plant_bins_16.log",
    shell:
        "python -I {input.script} bins {input.plant_list} {input.plant_taxa} {input.salter} {input.rule_b} "
        "{input.side_only} {input.s4} {input.sheet} '{params.settings}' {params.out} > {log} 2>&1"


rule post_plant_contigs_16_taxa:
    """The 56 plant taxa on set B contigs: names, per taxon, per animal, per diet and the tests (patch 12/14)."""
    input:
        plant_list=P16_LIST,
        plant_taxa="config/plant_pathogen_taxa.tsv",
        conversion="config/csc/post/ncbi_to_gtdb_names_patch16.tsv",
        rule_b="config/csc/post/rule_b_non_pathogen_species.tsv",
        side_only="config/csc/post/group_genus_pathogen_side_only.tsv",
        samples=P12_SAMPLES_TABLE,
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        s4=f"{O}/paper/work/S4_bins.tsv",
        bins=rules.post_plant_bins_16.output.bins,
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        markers=f"{R}/{P['tables_dir']}/{SET}/plant_screens/markers_by_sample.tsv",
        p9_taxa=f"{O}/pathogens_extended/pathogen_taxa_extended.tsv",
        p9_bins=f"{O}/pathogens_extended/pathogen_bins_extended.tsv",
        screen=lambda wc: [P16_PLANT_SCREEN] if globals().get("POST_PLANT_TAXA_READY") else [],
        script=f"{POST}/plant_contigs_16.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/pathogen_extended.py"],
    output:
        [f"{P16}/{n}.tsv" for n in P16_TAXA],
        post_samples=f"{P16}/post_set_samples.txt",
    params:
        runs=" ".join(SAMPLES),
        settings=P12_SETTINGS,
        screen=lambda wc, input: input.screen[0] if input.screen else "",
        studies=lambda wc, input: " ".join(pd_studies(input.samples)),
        bins_dir=f"{P16}/bins",
    log:
        f"{PLOGS}/plant_contigs_16.log",
    shell:
        "(set -e; mkdir -p {P16}; printf '%s\\n' {params.runs} > {output.post_samples}; "
        "python -I {input.script} taxa {input.plant_list} {input.plant_taxa} {input.conversion} {input.rule_b} "
        "{input.side_only} {input.samples} {output.post_samples} {PB} {input.s4} {params.bins_dir} {input.excluded} "
        "{input.markers} {input.p9_taxa} '{params.screen}' '{params.settings}' {P16} {params.studies}) > {log} 2>&1"


rule post_plant_ani_16:
    """GTDB-Tk's closest reference, ANI and aligned fraction of every S4 bin of P16_ANI_SPECIES."""
    input:
        s4=f"{O}/paper/work/S4_bins.tsv",
        samples=P12_SAMPLES_TABLE,
        bins=rules.post_plant_bins_16.output.bins,
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        script=f"{POST}/plant_contigs_16.py",
    output:
        f"{P16}/{P16_ANI_NAME}.tsv",
    params:
        bins_dir=f"{P16}/bins",
    log:
        f"{PLOGS}/plant_ani_16.log",
    shell:
        "python -I {input.script} ani {input.s4} {input.samples} {params.bins_dir} {input.excluded} "
        "'{P16_ANI_SPECIES}' {output} > {log} 2>&1"


rule post_plant_contigs_16:
    """The patch 16 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P16}/{n}.tsv" for n in P16_TAXA] + [f"{P16}/{P16_ANI_NAME}.tsv"],
        numbering=NUMBERING_P16,
    output:
        captions=f"{P16_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p16_rows()
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P16):
                continue
            dup = {(r["additional_file"], r["number"]) for r in rows} & \
                  {(r.get("additional_file"), r.get("number")) for r in p16_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: remove it there or change the number "
                                 f"in {NUMBERING_P16}")
        os.makedirs(P16_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            src = f"{P16}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 16")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P16_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 16 (plant-pathogen list on contigs)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
