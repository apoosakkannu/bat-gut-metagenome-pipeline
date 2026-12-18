"""Patch 10e: the level comparison, the acquired-gene chain, Table 4 v2, S1, Table 1 and Figure 1 from contigs and
bins alone, without any read-level input, on the set without the bins patch 10 leaves out
(docs/csc/post/p10e_contigs_only.md).

  post_readfree_view           readfree_view.py view: patch 10b's filtered view, written again under
                               excluded_bins/view_10e/ and made read-free (no Stage 3b read hit, no cells, no
                               read-supported layer, no read profile, no KMA or PHI-base read screen); per-group
                               samples.tsv and animals.tsv from the sample sheet (the set's analysed samples)
  post_xe_resistome_curated    resistome_curated.py, unchanged, on that view (its contig route only has rows; the
                               acquired chain reads its contig rows; not published)
  post_xe_level_comparison     level_comparison.py, unchanged, on that view (both layers and the merge, as patch 1)
  post_xe_level_comparison_contigs   readfree_view.py strip -> contigs_only/level_comparison/: contig and bin columns
  post_xe_table4_v2            make_table4_v2_10e.py: no acquired_genes_read_supported; animals_n from the sheet
  post_xe_card_acquired(_v2), post_xe_acquired_genes_v3 / _v5
                               card_acquired_10e.py / acquired_genes_v3_10e.py: the animals from the sheet
  post_xe_acquired_v3_calls    acquired_v3_calls.py, unchanged
  post_xe_s1, post_xe_table1   S1 without cell_equivalents and kraken2_bacterial_share; Table 1 and Figure 1 from it
                               (table1_fig1_10e.py: no cell-equivalent or Kraken2 rows, no panel C, no '< 80 cells')
  post_xe_zero_call_animals    the animals with no gene call, and the check that each is in the denominators
  post_contigs_only_10e        target: everything above, copied to excluded_bins/contigs_only/

No rule here lists a Stage 3b read table, a cells file, the read-supported layer or the read profile as an input, and
the view they read has none of them (readfree_view.py checks every link of the view). They still depend, through
patch 1's rules, on files that the first route made with the read tables present: the curation table
(megares_curation.tsv, whose draft reads the split read hits for its information columns) and the per-group contig
hit tables (post_split writes the read and contig splits in one rule). See the doc, section 3.

Same contract as patches 7 to 10d: new files only; nothing is screened, binned or classified again and no existing
output is rewritten. Like the other p10*.smk files this one sorts before p1_*.smk and p6_tables.smk, so it names
their outputs by path and reads their settings (lc_settings, LENS_REFS, PHI_*, CARD_JSON, T1_HUES, POST_TOOLS) only
inside lambdas and run blocks.

Target: post_contigs_only_10e. It does not include post_excluded_bins_10b or _10c.
"""
XE = f"{XB}/view_10e"
XEO = f"{XE}/O"                  # the read-free view of the set (plays {O})
XEF = f"{XE}/stage3f"            # the read-free view of the virulence screens (plays {S3F})
XEACQ = f"{XEO}/acquired_tables"
XEOUT = f"{XB}/contigs_only"     # what the paper takes
XEW = f"{XEOUT}/paper/work"
FIRSTMS_E = f"python -I {POST}/firstms.py {XEO}/context.json"
XE_LC = ["genes.tsv", "by_sample.tsv", "by_host_group.tsv", "summary.tsv"]
XE_RC = ["hits.tsv", "samples.tsv", "hosts.tsv", "class_adequate.tsv", "class_adequate_350.tsv", "gene_changes.tsv",
         "single_database.tsv", "bacteria_only_changes.tsv"]
XE_ACQ = ([f"card_acquired_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences")]
          + [f"card_acquired_v2_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences",
                                                   "selected_genes")]
          + [f"acquired_{v}_{n}.tsv" for v in ("v3", "v5")
             for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")]
          + ["acquired_v3_selected_calls.tsv", "table4_v2.tsv"])


# Patch 46 (Anbu, 18 December 2026): Table 1's columns by diet group, fruit and nectar together as plant-eating, in
# this order; the hand counts of 18 December, compared in table1_checks.tsv (reported, never stops the step).
# Patch 49: analysis_set_bins = the 2,231 bacterial high- and medium-quality bins of S4.
P46_TABLE1_COLUMNS = [{"label": "Plant-eating", "groups": ["fruit", "nectar"]},
                      {"label": "Insect-eating", "groups": ["insect"]},
                      {"label": "Meat-eating", "groups": ["meat"]},
                      {"label": "Fish-eating", "groups": ["fish"]},
                      {"label": "Blood-feeding", "groups": ["blood"]}]
P46_TABLE1_HAND = {"animals Plant-eating": 13, "bacterial_bins": "1870 / 361 / 130", "countries": 13,
                   "columns": "Plant-eating | Insect-eating | Meat-eating | Fish-eating | Blood-feeding | All animals",
                   "analysis_set_bins": 2231}
# Patch 49 (Anbu, 18 December 2026): Table 1's caption; {animals} is the number of animals of S1. Which S1 columns each
# row counts goes to the S1 column descriptions of the manuscript folder (table1_s1_columns.tsv, s1_table1_rows_49.py).
P49_TABLE1_CAPTION = ("Table 1. Animals, sequencing, assembly and bacterial bins by diet group. One column per diet group "
                      "of the {animals} animals, then all animals; plant-eating combines the fruit-eating and "
                      "nectar-feeding bats. Bacterial bins are counted by CheckM2 quality, and the analysis set holds "
                      "the bins of high and medium quality. Source: Supplementary Tables S1 and S4.")


localrules: post_xe_level_comparison_contigs, post_xe_zero_call_animals, post_contigs_only_10e


rule post_readfree_view:
    """The read-free filtered view (readfree_view.py view). Rebuilt from scratch every time."""
    input:
        bins=rules.post_excluded_bins_list.output.bins,
        contigs=rules.post_excluded_bins_list.output.contigs,
        taxa=rules.post_excluded_bins_list.output.taxa,
        context=f"{O}/context.json",
        all_bins=f"{O}/stage3m_binning/all/bins.tsv",
        all_summary=f"{O}/stage3m_binning/all/summary.tsv",
        analysis=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        linked=f"{O}/stage3m_binning/analysis/.runs_linked",
        labels=f"{O}/contig_domain/contig_domain_labels.tsv.gz",
        hits=f"{O}/stage3c_assembly/hits_card_internal.tsv",
        split=expand(f"{O}/stage3c_assembly_{{g}}/hits_card_internal.tsv", g=GROUPS),
        bft=f"{O}/bin_function_table/bin_function_table.tsv",
        funcgen=f"{O}/funcgen/funcgen_bins.tsv",
        sheet=SHEET,
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        script=f"{POST}/readfree_view.py",
        view_script=f"{POST}/excluded_view.py",
    output:
        readfree=f"{XE}/readfree.tsv",
        context=f"{XEO}/context.json",
        animals=f"{XEO}/animals.tsv",
        summary=f"{XEO}/stage3m_binning/all/summary.tsv",
        labels=f"{XEO}/contig_domain/contig_domain_labels.tsv.gz",
        bft=f"{XEO}/bin_function_table/bin_function_table.tsv",
        split=expand(f"{XEO}/stage3c_assembly_{{g}}/hits_card_internal.tsv", g=GROUPS),
    params:
        runs=" ".join(SAMPLES),
        group_column=P["group_column"],
    log:
        f"{PLOGS}/readfree_view.log",
    shell:
        "(set -e; mkdir -p {XE}; printf '%s\\n' {params.runs} > {XE}/view.runs; "
        "python -I {input.script} view {O} {S3F} {XB} {input.sheet} {params.group_column} {XE}/view.runs {XE}) "
        "> {log} 2>&1"


rule post_xe_resistome_curated:
    """resistome_curated.py, unchanged, on the read-free view: rows of the contig route only (the acquired chain's
    input). Its samples / hosts / class tables have no cells and are not published."""
    input:
        view=rules.post_readfree_view.output.readfree,
        curation=f"{O}/megares_curation/megares_curation.tsv",
        script=f"{FMS}/resistome_curated.py",
    output:
        **{n.replace(".", "_"): f"{XEO}/resistome_curated/{n}" for n in XE_RC},
    log:
        f"{PLOGS}/xe_resistome_curated.log",
    shell:
        "{FIRSTMS_E} {input.script} {XEO} {input.curation} {XEO}/contig_domain/contig_domain_labels.tsv.gz "
        "{XEO}/resistome_curated > {log} 2>&1"


rule post_xe_level_comparison:
    """level_comparison.py, unchanged, on the read-free view: both layers and the merge, as patch 1 runs it."""
    input:
        view=rules.post_readfree_view.output.readfree,
        curation=f"{O}/megares_curation/megares_curation.tsv",
        gutrel=lambda wc: f"{LENS_REFS}/phibase_vs_gut_relatives.tsv",
        species_lens=lambda wc: species_lens_table(),
        script=f"{FMS}/level_comparison.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        **{n.split(".")[0]: f"{XEO}/level_comparison/{n}" for n in XE_LC},
        changes=f"{XEO}/level_comparison/bacteria_only_changes.tsv",
    params:
        runs=" ".join(SAMPLES),
        settings=lambda wc: lc_settings(),
        phi=lambda wc: f"{PHI_META} {PHI_FAA}",
        layers=f"{XEO}/level_comparison/.layers",
        specs="genes.tsv:run_accession,gene_set,gene by_sample.tsv:run_accession,gene_set "
              "by_host_group.tsv:host_group,gene_set summary.tsv:host_group,gene_set",
    log:
        f"{PLOGS}/xe_level_comparison.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only; "
        "printf '%s\\n' {params.runs} > {XEO}/level_comparison/level_comparison.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; else cd={XEO}/contig_domain/contig_domain_labels.tsv.gz; fi; "
        "  {FIRSTMS_E} {input.script} {XEO} {input.curation} {XEF} {XEO}/stage3m_binning/analysis {S3C}/runs "
        "    {params.phi} {input.gutrel} '{params.settings}' {XEO}/level_comparison/level_comparison.runs $L/$layer $cd; "
        "done; "
        "for spec in {params.specs}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {XEO}/level_comparison/$name $L/changes.$name; "
        "done; head -1 $L/changes.by_sample.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


rule post_xe_level_comparison_contigs:
    """The level comparison with its contig and bin columns only (readfree_view.py strip)."""
    input:
        tables=rules.post_xe_level_comparison.output,
        script=f"{POST}/readfree_view.py",
    output:
        **{n.split(".")[0]: f"{XEOUT}/level_comparison/{n}" for n in XE_LC},
        changes=f"{XEOUT}/level_comparison/bacteria_only_changes.tsv",
        dropped=f"{XEOUT}/level_comparison/columns_dropped.tsv",
    log:
        f"{PLOGS}/xe_level_comparison_contigs.log",
    shell:
        "python -I {input.script} strip {XEO}/level_comparison {XEOUT}/level_comparison "
        + " ".join(XE_LC) + " bacteria_only_changes.tsv > {log} 2>&1"


XE_ACQ_IN = dict(view=rules.post_readfree_view.output.readfree, curation=f"{O}/megares_curation/megares_curation.tsv",
                 aliases="config/card_aliases.tsv", animals=rules.post_readfree_view.output.animals,
                 hits=rules.post_xe_resistome_curated.output.hits_tsv, level=rules.post_xe_level_comparison.output.genes,
                 bft=rules.post_readfree_view.output.bft)


rule post_xe_table4_v2:
    input:
        **XE_ACQ_IN,
        script=f"{POST}/make_table4_v2_10e.py",
    output:
        f"{XEACQ}/table4_v2.tsv",
    log:
        f"{PLOGS}/xe_table4_v2.log",
    shell:
        "{FIRSTMS_E} {input.script} {input.animals} {input.level} {input.hits} {input.bft} "
        "{XEO}/stage3m_binning/analysis {output} > {log} 2>&1"


rule post_xe_card_acquired:
    input:
        **XE_ACQ_IN,
        script=f"{POST}/card_acquired_10e.py",
    output:
        [f"{XEACQ}/card_acquired_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/xe_card_acquired.log",
    shell:
        "{FIRSTMS_E} {input.script} {XEO} {input.curation} {input.aliases} {input.bft} {XEACQ} > {log} 2>&1"


rule post_xe_card_acquired_v2:
    input:
        **XE_ACQ_IN,
        card_json=lambda wc: CARD_JSON,
        script=f"{POST}/card_acquired_10e.py",
    output:
        [f"{XEACQ}/card_acquired_v2_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences",
                                                       "selected_genes")],
    params:
        floor=first_ms_constant("card_acquired_v2.smk", "CARD_V2_FLOOR"),
        genes=",".join(first_ms_constant("card_acquired_v2.smk", "CARD_V2_GENES")),
    log:
        f"{PLOGS}/xe_card_acquired_v2.log",
    shell:
        "{FIRSTMS_E} {input.script} {XEO} {input.curation} {input.aliases} {input.bft} {XEACQ} --identity-floor "
        "{params.floor} --suffix _v2 --detail-genes {params.genes} --card-json {input.card_json} > {log} 2>&1"


rule post_xe_acquired_genes_v3:
    input:
        **XE_ACQ_IN,
        table4_v2=rules.post_xe_table4_v2.output[0],
        script=f"{POST}/acquired_genes_v3_10e.py",
    output:
        [f"{XEACQ}/acquired_v3_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/xe_acquired_genes_v3.log",
    shell:
        "{FIRSTMS_E} {input.script} {XEO} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {XEACQ} "
        "--version v3 > {log} 2>&1"


rule post_xe_acquired_v3_calls:
    """acquired_v3_calls.py, unchanged (it takes its animals from acquired_v3_animal_genes.tsv). Units with no call
    left are dropped from the list as in patch 10b; with none left, a header-only table (readfree_view.py
    calls_header) instead of patch 10b's copy of the set's file."""
    input:
        **XE_ACQ_IN,
        card_json=lambda wc: CARD_JSON,
        animal_genes=rules.post_xe_acquired_genes_v3.output[1],
        script=f"{FMS}/acquired_v3_calls.py",
        helper=f"{POST}/readfree_view.py",
    output:
        f"{XEACQ}/acquired_v3_selected_calls.tsv",
    params:
        units=",".join(first_ms_constant("acquired_v3_calls.smk", "ACQ_V3_CALL_UNITS")),
    log:
        f"{PLOGS}/xe_acquired_v3_calls.log",
    shell:
        "(set -e; export PATH=$PATH:$PWD/{POST}/bin; "
        "u=$(python -I {POST}/excluded_view.py present {input.animal_genes} {params.units} {XEACQ}/units_rerun_v3_calls.tsv v3_calls); "
        "if [ -z \"$u\" ]; then python -I {input.helper} calls_header {input.script} {output}; "
        "else blastp -version; {FIRSTMS_E} {input.script} {XEO} {input.curation} {input.aliases} {input.bft} "
        "{input.card_json} {input.animal_genes} {output} --units $u; fi) > {log} 2>&1"


rule post_xe_acquired_genes_v5:
    input:
        **XE_ACQ_IN,
        table4_v2=rules.post_xe_table4_v2.output[0],
        v3_genes=rules.post_xe_acquired_genes_v3.output[1],
        script=f"{POST}/acquired_genes_v3_10e.py",
    output:
        [f"{XEACQ}/acquired_v5_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    params:
        exclude=",".join(config["acquired_genes_v5"]["exclude"]),
    log:
        f"{PLOGS}/xe_acquired_genes_v5.log",
    shell:
        "(set -e; u=$(python -I {POST}/excluded_view.py present {input.v3_genes} {params.exclude} {XEACQ}/units_rerun_v5.tsv v5); "
        "{FIRSTMS_E} {input.script} {XEO} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {XEACQ} "
        "--version v5 $([ -n \"$u\" ] && echo --exclude $u)) > {log} 2>&1"


rule post_xe_zero_call_animals:
    """The animals with no gene call in the read-free level comparison: each must still count in Table 4 v2's
    animals_n and have its row in acquired v5's by-animal table (readfree_view.py zero; stops otherwise)."""
    input:
        context=rules.post_readfree_view.output.context,
        animals=rules.post_readfree_view.output.animals,
        genes=rules.post_xe_level_comparison.output.genes,
        table4_v2=rules.post_xe_table4_v2.output[0],
        v5=rules.post_xe_acquired_genes_v5.output[0],
        script=f"{POST}/readfree_view.py",
    output:
        f"{XEOUT}/animals_without_call.tsv",
    log:
        f"{PLOGS}/xe_zero_call_animals.log",
    shell:
        "python -I {input.script} zero {input.context} {input.animals} {input.genes} {input.table4_v2} {input.v5} "
        "{output} > {log} 2>&1"


# ---- S1, Table 1, Figure 1 --------------------------------------------------------------------------------------------
rule post_xe_s1:
    """S1 (paper_inputs.py s1) on the read-free view, without cell_equivalents and kraken2_bacterial_share; patch 44
    adds `study` after run_accession (s1_study_44.py, the study column of config/csc/samples.tsv via sheet.tsv);
    patch 46 adds the bacterial bins of each run by quality after bins_low_quality (s1_bacterial_bins_46.py, from the
    paper's Table S4, patch 10's filtered S4)."""
    input:
        context=rules.post_readfree_view.output.context,
        summary=rules.post_readfree_view.output.summary,
        samples=f"{R}/{P['tables_dir']}/{SET}/samples.tsv",
        asm=f"{O}/stage3c_assembly/assembly_stats.tsv",
        script=f"{POST}/readfree_view.py",
        paper_inputs=f"{POST}/paper_inputs.py",
        sheet=f"{O}/sheet.tsv",
        study_script=f"{POST}/s1_study_44.py",
        s4=f"{XBF}/paper/work/S4_bins.tsv",
        bins_script=f"{POST}/s1_bacterial_bins_46.py",
    output:
        s1=f"{XEW}/S1_samples.tsv",
        columns=f"{XEW}/S1_samples.columns.tsv",
    log:
        f"{PLOGS}/xe_s1.log",
    shell:
        "mkdir -p {XEW}; python -I {input.script} s1 {XEO} {input.context} {input.samples} {output.s1} > {log} 2>&1 && "
        "python -I {input.study_script} {input.sheet} {output.s1} {output.columns} >> {log} 2>&1 && "
        "python -I {input.bins_script} {input.s4} {output.s1} {output.columns} >> {log} 2>&1"


rule post_xe_table1:
    """Table 1 and Figure 1 (table1_fig1_10e.py) on the read-free S1, with patch 6's hues; no load setting."""
    input:
        s1=rules.post_xe_s1.output.s1,
        context=rules.post_readfree_view.output.context,
        script=f"{POST}/table1_fig1_10e.py",
    output:
        table=f"{XEW}/table1_display.tsv",
        blanks=f"{XEW}/table1_blanks.tsv",
        png=f"{XEW}/fig1_sequencing_bins.png",
        pdf=f"{XEW}/fig1_sequencing_bins.pdf",
        caption=f"{XEW}/fig1_sequencing_bins_caption.txt",
        table_caption=f"{XEW}/table1_caption.txt",
        checks=f"{XEW}/table1_checks.tsv",
        s1_columns=f"{XEW}/table1_s1_columns.tsv",
    log:
        f"{PLOGS}/xe_table1.log",
    run:
        ctx = json.load(open(input.context))
        with open(input.s1) as h:
            s1 = list(csv.DictReader(h, delimiter="\t"))
        n = sum(1 for r in s1 if r["group"] == "sample")
        blanks = sorted(r["sample_id"].replace("_shotgun", "") for r in s1 if r["group"] == "control")
        settings = {"expected_animals": n, "expected_blanks": blanks, "jitter_seed": 1,
                    "hosts": [{"host": ctx["labels"][g], "label": ctx["labels"][g], "colour": T1_HUES[i % len(T1_HUES)]}
                              for i, g in enumerate(ctx["groups"])],
                    "caption_source": "Built from S1 (patch 10e, without cell equivalents and the Kraken2 read share) "
                                      "by scripts/csc/post/table1_fig1_10e.py; the same table gives Table 1.",
                    # patch 46: Table 1 only (the figure keeps one panel column per host group)
                    "table_columns": P46_TABLE1_COLUMNS, "country_only": True, "sample_type_row": False,
                    "bin_columns": ["bacterial_bins_high_quality", "bacterial_bins_medium_quality",
                                    "bacterial_bins_low_quality"],
                    "table_caption": output.table_caption, "table_checks": output.checks,
                    "hand_counts": P46_TABLE1_HAND,
                    # patch 49: the analysis-set rows from the bacterial bins (S1 bins_analysis_set, archaeal bins
                    # included, stays as it is for Figure 1 and the other steps), rows per animal, the new caption
                    "analysis_set_columns": ["bacterial_bins_high_quality", "bacterial_bins_medium_quality"],
                    "row_unit": "animal", "table_caption_text": P49_TABLE1_CAPTION,
                    "table_s1_columns": output.s1_columns}
        os.makedirs(XEW, exist_ok=True)
        json.dump(settings, open(f"{XEW}/table1_settings.json", "w"))
        with open(f"{XEW}/no_blank_like.tsv", "w") as h:
            h.write("run_accession\n")
        shell("({POST_TOOLS}; treeplot_python -I {input.script} \"$(cat {XEW}/table1_settings.json)\" {input.s1} "
              "{XEW}/no_blank_like.tsv {output.table} {output.blanks} {output.png} {output.pdf} {output.caption}) "
              "> {log} 2>&1")


rule post_contigs_only_10e:
    """Patch 10e target: the read-free tables, copied to excluded_bins/contigs_only/ (acquired_tables/, paper/)."""
    input:
        lc=rules.post_xe_level_comparison_contigs.output,
        acq=[f"{XEACQ}/{n}" for n in XE_ACQ],
        zero=rules.post_xe_zero_call_animals.output,
        s1=rules.post_xe_s1.output,
        table1=rules.post_xe_table1.output,
    output:
        acq=[f"{XEOUT}/acquired_tables/{n}" for n in XE_ACQ],
        figure=[f"{XEOUT}/paper/Figure_1.{e}" for e in ("png", "pdf")],
        table1=f"{XEOUT}/paper/Table_1.tsv",
        s1=f"{XEOUT}/paper/Additional_file_1_Table_S1.tsv",
    run:
        import shutil
        for n in XE_ACQ:
            shutil.copyfile(f"{XEACQ}/{n}", f"{XEOUT}/acquired_tables/{n}")
        for e in ("png", "pdf"):
            shutil.copyfile(f"{XEW}/fig1_sequencing_bins.{e}", f"{XEOUT}/paper/Figure_1.{e}")
        shutil.copyfile(f"{XEW}/table1_display.tsv", output.table1)
        shutil.copyfile(f"{XEW}/S1_samples.tsv", output.s1)
