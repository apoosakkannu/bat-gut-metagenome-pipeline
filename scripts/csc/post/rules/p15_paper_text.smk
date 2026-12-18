"""Patch 15: the tables the second paper's Results text is written against (Anbu, 2026-12-14;
docs/csc/post/p15_paper_text.md).

  post_s15j_v3_15          S15j again, version 3, per diet (fruit and nectar as plant), with the native-on-mobile,
                           acquired-biocide-class and needs-a-mutation counts (resistance_by_diet_15.py); numbered as
                           S15j by config/csc/post/paper_numbering_patch10g.tsv in place of table4_v2.tsv
  post_lens_tests_15       S14l: the diet tests of S14k (relative_14.py lens_tests), numbered by
                           config/csc/post/paper_numbering_patch14.tsv
  post_taxon_families_15   the GTDB-Tk and NCBI family of every patch 9 taxon (taxon_families_15.py targets): the two
                           S12o columns; S12o's rule is on CSC, `taxon_families_15.py add` puts them into it
  post_paper_text_15       target: the three above and the numbered folders they feed (paper_10g, paper_12 with S12ac /
                           S12ad on version 3, paper_14)

Sorts after p10e_ to p14_ (their names are used here) and before p1_ to p9_ (named by path). Inputs are read only. New
files, plus the numbered copies of the folders above written again.
"""
P15 = f"{O}/paper_text_15"
P15_LENS_TESTS = "lens_diet_tests"
# The S14k tests (Anbu, 14 Dec): (lens_by_bin column, per_animal | per_mb). Animal sets, n_perm and seed: patch 12's.
P15_LENS_SETTINGS = json.dumps({**json.loads(P14_SETTINGS),
                                "lens_tests": [["vfdb_hits", "per_mb"], ["vfdb_hits", "per_animal"],
                                               ["human_commensal_diagnostic_hits_bacteria_only", "per_mb"],
                                               ["animal_commensal_diagnostic_hits_bacteria_only", "per_mb"]]},
                               separators=(",", ":"))

localrules: post_s15j_v3_15, post_lens_tests_15, post_taxon_families_15, post_paper_text_15


rule post_s15j_v3_15:
    """S15j, version 3, per diet."""
    input:
        sheet=P12_SAMPLES_TABLE,
        animals=rules.post_readfree_view.output.animals,
        by_animal=f"{XEOUT}/acquired_tables/acquired_v3_by_animal.tsv",
        animal_genes=f"{XEOUT}/acquired_tables/acquired_v3_animal_genes.tsv",
        level=rules.post_xe_level_comparison.output.genes,
        hits=rules.post_xe_resistome_curated.output.hits_tsv,
        bft=rules.post_readfree_view.output.bft,
        curation=f"{O}/megares_curation/megares_curation.tsv",
        table4_v2=rules.post_xe_table4_v2.output[0],
        script=f"{POST}/resistance_by_diet_15.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        f"{XEOUT}/acquired_tables_15/s15j_v3_by_diet.tsv",
    log:
        f"{PLOGS}/s15j_v3_15.log",
    shell:
        "python -I {input.script} {input.sheet} {input.animals} {input.by_animal} {input.animal_genes} {input.level} "
        "{input.hits} {input.bft} {XEO}/stage3m_binning/analysis {input.curation} {input.table4_v2} {output} "
        "> {log} 2>&1"


rule post_lens_tests_15:
    """S14l: Kruskal-Wallis of the lens per animal and per Mb between the diets, in the three animal sets."""
    input:
        by_bin=f"{P11_WORK}/lens_by_bin.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/relative_14.py",
        helper=f"{POST}/pathogen_contigs_12.py",
    output:
        f"{P14}/{P15_LENS_TESTS}.tsv",
    params:
        settings=P15_LENS_SETTINGS,
    log:
        f"{PLOGS}/lens_tests_15.log",
    shell:
        "python -I {input.script} lens_tests {input.by_bin} {input.by_animal} {input.samples} {PB} "
        "'{params.settings}' {P14} > {log} 2>&1"


rule post_taxon_families_15:
    """GTDB-Tk family (bins) and NCBI family (Kraken2 tree) of every patch 9 taxon."""
    input:
        p9_taxa=f"{O}/pathogens_extended/pathogen_taxa_extended.tsv",
        p9_bins=f"{O}/pathogens_extended/pathogen_bins_extended.tsv",
        s4=f"{O}/paper/work/S4_bins.tsv",
        post_samples=f"{P12}/post_set_samples.txt",
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/taxon_families_15.py",
    output:
        f"{P15}/taxon_families.tsv",
    log:
        f"{PLOGS}/taxon_families_15.log",
    shell:
        "python -I {input.script} targets {input.p9_taxa} {input.p9_bins} {input.s4} {PB} {input.post_samples} "
        "{output} > {log} 2>&1"


rule post_paper_text_15:
    """Patch 15 target."""
    input:
        rules.post_s15j_v3_15.output,
        rules.post_lens_tests_15.output,
        rules.post_taxon_families_15.output,
        rules.post_contigs_only_paper_10g.output,
        rules.post_pathogen_contigs_12.output,
        rules.post_relative_14.output,
