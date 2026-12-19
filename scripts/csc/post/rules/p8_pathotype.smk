"""Patch 8: virulence genes per bin, the E. coli pathotype call, and the second paper's pathogen list
(docs/csc/post/p8_pathotype.md).

Three things the set-level results do not give today, all of them joins of tables that already exist:

  post_pathotype_bins     virulence_bin_genes.tsv, virulence_bin_gene_summary.tsv, pathotype_bins.tsv,
                          pathotype_markers_other_bins.tsv, pathotype_samples.tsv. Patch 7's merged contig calls
                          rolled up to the refined bin with the gene names kept, and the pathotype call on top.
  post_pathogen_bins      pathogen_bins.tsv, pathogen_taxa_bins.tsv, pathogen_bins_excluded.tsv. The second paper's
                          own pathogen list (config/csc/post/pathogen_taxa_second_paper.tsv) matched against the
                          set's S4 bins, with the `grain` column that says when a genus match is only a fallback.

Same contract as patch 7: new files only. No rule here runs or changes a sample, screens, function or GTDB-Tk job,
nothing re-screens anything, and no existing output is rewritten — patch 7's virulence_merged_*.tsv and patch 6's
S4 are read, not changed. config/pathogen_taxa.tsv, a frozen first-manuscript input, is not touched; the second
paper's copy lives beside it under config/csc/post/.

The two tables are not in config/csc/post/paper_numbering.tsv: they are not numbered supplements yet, so patch 6's
`post_paper_tables` is unchanged and does not depend on this patch. Target: post_pathotype.
"""
PATHW_POST = f"{O}/pathotype"
PATHOGENW_POST = f"{O}/pathogens"
PATHOTYPE_MARKERS = "config/csc/post/pathotype_markers.tsv"
PATHOGEN_TAXA_SECOND_PAPER = "config/csc/post/pathogen_taxa_second_paper.tsv"
# The two tunable numbers of the call (docs/csc/post/p8_pathotype.md). `eaec_accessory_min` is the number of
# aap / aaiC / aatA that call EAEC without aggR: 2, because aatA alone is also an avian adhesin symbol and occurs
# in this set in 19 vampire bats of a single study.
PATHOTYPE_SETTINGS = {"genus": "Escherichia", "eaec_accessory_min": 2, "expec_systems_min": 2}


localrules: post_pathotype


rule post_pathotype_bins:
    """Bin-level virulence genes and the E. coli pathotype call (pathotype.py)."""
    input:
        contigs=rules.post_virulence_merged_calls.output.contigs,
        s4=rules.post_paper_s4.output.s4,
        markers=PATHOTYPE_MARKERS,
        script=f"{POST}/pathotype.py",
    output:
        genes=f"{PATHW_POST}/virulence_bin_genes.tsv",
        summary=f"{PATHW_POST}/virulence_bin_gene_summary.tsv",
        bins=f"{PATHW_POST}/pathotype_bins.tsv",
        other=f"{PATHW_POST}/pathotype_markers_other_bins.tsv",
        samples=f"{PATHW_POST}/pathotype_samples.tsv",
    params:
        settings=json.dumps(PATHOTYPE_SETTINGS, separators=(",", ":")),
    log:
        f"{PLOGS}/pathotype_bins.log",
    benchmark:
        f"{PLOGS}/pathotype_bins.benchmark.tsv"
    shell:
        "python -I {input.script} {input.contigs} {input.markers} {input.s4} '{params.settings}' {PATHW_POST} "
        "> {log} 2>&1"


rule post_pathogen_bins:
    """The second paper's pathogen list against the set's bins (pathogen_bins.py)."""
    input:
        s4=rules.post_paper_s4.output.s4,
        taxa=PATHOGEN_TAXA_SECOND_PAPER,
        script=f"{POST}/pathogen_bins.py",
    output:
        bins=f"{PATHOGENW_POST}/pathogen_bins.tsv",
        taxa=f"{PATHOGENW_POST}/pathogen_taxa_bins.tsv",
        excluded=f"{PATHOGENW_POST}/pathogen_bins_excluded.tsv",
    log:
        f"{PLOGS}/pathogen_bins.log",
    shell:
        "python -I {input.script} {input.taxa} {input.s4} {PATHOGENW_POST} > {log} 2>&1"


rule post_pathotype:
    """Patch 8 target: the bin gene tables, the pathotype calls and the pathogen list."""
    input:
        rules.post_pathotype_bins.output,
        rules.post_pathogen_bins.output,
