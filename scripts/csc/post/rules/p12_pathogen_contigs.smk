"""Patch 12: the 71-taxon human and animal list on contigs, by diet, and acquired resistance genes in bins by diet
(Anbu, 2026-12-14). scripts/csc/post/pathogen_contigs_12.py holds the method.

  post_pathogen_contigs_12_taxa      the list on set B contigs >= 500 bp (Kraken2 names converted to GTDB names with
                                     config/csc/post/ncbi_to_gtdb_names_patch12.tsv), per taxon, animal and diet, the
                                     overlap with patch 9's bins, and the permutation chi-square tests between the
                                     diets with Benjamini-Hochberg q; presence by the relative rule of patch 14
                                     (contigs >= presence_pct % of the animal's set B contigs), and the taxa present
                                     per animal by diet with the Kruskal-Wallis test (patch 14), for all animals,
                                     the animals with set B >= 20 Mb and the two studies with more than two diets
                                     (pd_studies() of patch 10h)
  post_pathogen_contigs_12_acquired  animals per diet with at least one acquired gene in a bin (version 3 since patch
                                     15: patch 10e's contigs_only/acquired_tables/acquired_v3_animal_genes.tsv, the calls
                                     of resistance_v3_tables.py, S15g / S15n; patch 12 read acquired_v5_by_animal.tsv),
                                     the same animal sets and test
  post_pathogen_contigs_12           target: the tables numbered with config/csc/post/paper_numbering_patch12.tsv,
                                     copied to post/<set>/pathogen_contigs_12/paper_12/ with captions.tsv

This file sorts before p1_ to p9_ in Snakefile_post's include, so it names their outputs and settings by path, as
patch 11 does. pd_studies() is called inside a lambda, when p10h_plant_diet.smk is loaded. Inputs are read only: the
per-sample contig_labels.tsv.gz, kraken2/report.txt and refined bin FASTAs of the sample job, S4, patch 9's tables,
patch 10's left-out bins, patch 10e's version 3 acquired table and the plant screens' set_b_mb. New files only.
"""
P12 = f"{O}/pathogen_contigs_12"
P12_PAPER = f"{P12}/paper_12"
NUMBERING_P12 = "config/csc/post/paper_numbering_patch12.tsv"
P12_SAMPLES_TABLE = f"{R}/{P['tables_dir']}/{SET}/samples.tsv"
# The tests: the bin test's settings (taxa_diet_test.py, sent by Anbu 14 Dec): 10,000 permutations of the diet labels,
# seed 7, one shuffle per permutation for every row, p = (1 + permutations >= observed) / (1 + n), taxon rows tested only
# with at least five carrier animals and Benjamini-Hochberg over the tested taxon rows of each animal set (here also
# of each presence rule). Category and list rows (not in the bin test) are tested with any carrier and get their own
# BH family. min_mb: the 20 Mb animal set of patch 10h.
# presence_pct (patch 14): a taxon is present in an animal when its contigs are at least this % of the animal's set B
# contigs >= min_bp (the numerator's own contig set); the first value is the main rule, the others are checks. Every
# value gets its own columns and rows (named <value>pct).
# list_categories (patch 14c): the human and animal lists of pathogen_two_groups.py (label -> category; the part after
# the last '_' names the list: 45 human, 26 animal taxa). config/pathogen_categories_added.tsv exists only on CSC.
P12_LIST_CATEGORIES = ["config/pathogen_categories.tsv", "config/pathogen_categories_added.tsv"]
P12_SETTINGS = json.dumps({"min_bp": 500, "min_mb": 20, "n_perm": 10000, "seed": 7, "expected_targets": 71,
                           "min_carriers_taxon_test": 5, "presence_pct": [0.05, 0.1],
                           "list_categories": P12_LIST_CATEGORIES},
                          separators=(",", ":"))
P12_TAXA = ["name_conversion", "name_pairs_in_bins", "taxa_contigs", "by_animal", "by_diet", "tests",
            "taxa_per_animal_by_diet", "taxa_per_animal_tests", "taxa_found_by_list", "summary"]
P12_ACQ = ["acquired_bins_by_animal", "acquired_bins_by_diet", "acquired_bins_tests"]


def p12_rows(path=NUMBERING_P12):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


localrules: post_pathogen_contigs_12_taxa, post_pathogen_contigs_12_acquired, post_pathogen_contigs_12


rule post_pathogen_contigs_12_taxa:
    """The 71 list taxa on set B contigs: names, per taxon, per animal, per diet and the tests."""
    input:
        base="config/csc/post/pathogen_taxa_second_paper.tsv",
        extension="config/csc/post/pathogen_taxa_second_paper_extension.tsv",
        rule_b="config/csc/post/rule_b_non_pathogen_species.tsv",
        side_only="config/csc/post/group_genus_pathogen_side_only.tsv",
        conversion="config/csc/post/ncbi_to_gtdb_names_patch12.tsv",
        list_categories=P12_LIST_CATEGORIES,
        samples=P12_SAMPLES_TABLE,
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        s4=f"{O}/paper/work/S4_bins.tsv",
        p9_bins=f"{O}/pathogens_extended/pathogen_bins_extended.tsv",
        p9_taxa=f"{O}/pathogens_extended/pathogen_taxa_extended.tsv",
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        markers=f"{R}/{P['tables_dir']}/{SET}/plant_screens/markers_by_sample.tsv",
        script=f"{POST}/pathogen_contigs_12.py",
        helper=f"{POST}/pathogen_extended.py",
    output:
        [f"{P12}/{n}.tsv" for n in P12_TAXA],
        post_samples=f"{P12}/post_set_samples.txt",
    params:
        runs=" ".join(SAMPLES),
        settings=P12_SETTINGS,
        studies=lambda wc, input: " ".join(pd_studies(input.samples)),
    log:
        f"{PLOGS}/pathogen_contigs_12_taxa.log",
    shell:
        "(set -e; mkdir -p {P12}; printf '%s\\n' {params.runs} > {output.post_samples}; "
        "python -I {input.script} taxa {input.base} {input.extension} {input.rule_b} {input.side_only} "
        "{input.conversion} {input.samples} {output.post_samples} {PB} {input.s4} {input.p9_bins} {input.p9_taxa} "
        "{input.excluded} {input.markers} '{params.settings}' {P12} {params.studies}) > {log} 2>&1"


rule post_pathogen_contigs_12_acquired:
    """Animals per diet with at least one acquired resistance gene in a bin, and the test."""
    input:
        acquired=f"{O}/excluded_bins/contigs_only/acquired_tables/acquired_v3_animal_genes.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        excluded=f"{O}/excluded_bins/excluded_bins.tsv",
        samples=P12_SAMPLES_TABLE,
        by_animal=f"{P12}/by_animal.tsv",
        script=f"{POST}/pathogen_contigs_12.py",
    output:
        [f"{P12}/{n}.tsv" for n in P12_ACQ],
    params:
        settings=P12_SETTINGS,
        studies=lambda wc, input: " ".join(pd_studies(input.samples)),
    log:
        f"{PLOGS}/pathogen_contigs_12_acquired.log",
    shell:
        "python -I {input.script} acquired {input.acquired} {input.s4} {input.excluded} {input.samples} "
        "{input.by_animal} '{params.settings}' {P12} {params.studies} > {log} 2>&1"


rule post_pathogen_contigs_12:
    """The patch 12 tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P12}/{n}.tsv" for n in P12_TAXA + P12_ACQ],
        numbering=NUMBERING_P12,
    output:
        captions=f"{P12_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p12_rows()
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P12):
                continue
            dup = {r["number"] for r in rows} & {r.get("number") for r in p12_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}: change the number in {NUMBERING_P12}")
        os.makedirs(P12_PAPER, exist_ok=True)
        seen, caps = set(), []
        for r in rows:
            src = f"{P12}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 12")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P12_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 12 (list taxa on contigs by diet)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
