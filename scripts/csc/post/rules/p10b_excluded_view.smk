"""Patch 10b: the per-sample, per-group and per-gene tables without the bins patch 10 leaves out
(docs/csc/post/p10b_excluded_view.md).

Patch 10 filters tables that list bins or contigs row by row. The tables here count them (S1 / Table 1 / Figure 1,
S11a, the acquired-gene chain, the level comparison, CARD intrinsic genes, the virulence families by host group), so
they are rerun with the scripts that made them, unchanged, on a filtered VIEW of the set
(scripts/csc/post/excluded_view.py view): symlinks to the set's files, except the bin tables, the bin FASTA folders,
the contig labels and the contig hit tables, which are written without the left-out bins and contigs.

  post_excluded_view               excluded_bins/view/O (the set) and excluded_bins/view/stage3f (the contig hits of
                                   the virulence screens), view_filtered.tsv
  post_xv_*                        the reruns, written inside the view's own empty folders (never into the set)
  post_xv_s1, post_xv_table1       S1 from the recounted Stage 3m summary; Table 1 and Figure 1 from it
  post_xv_s11a                     S11a's bin columns recounted from patch 10's filtered S11b
  post_xv_changes                  every rerun table compared with the unfiltered one (rows, rows that differ)
  post_xv_table3 / _function_*     Table 3, Tables 4-5 and S5a-d with the view's context (patch 10's own reruns of
  / _s5                            them read the set's context and stop on the bin count; see below)
  post_excluded_bins_paper_10b     every numbered table of patches 6, 9 and 10 in excluded_bins/paper_10b/, now with
                                   Table 1, Figure 1, S1 and S11a filtered too

Same contract as patches 7 to 10: new files only; nothing is screened, binned or classified again and no existing
output is rewritten. Every unfiltered table stays where it is. The reruns read the set's read-level tables through
the view unchanged (they are not tied to bins). Like p10_*.smk, this file sorts before p1_*.smk, so it names the
other patches' outputs by path and reads their settings and functions only inside rules.

Target: post_excluded_bins_10b. It replaces patch 10's target post_excluded_bins (which stops at
post_excluded_bins_function_genera, see above): it runs patch 10's list and filtered tables itself.
"""
XBV = f"{XB}/view"
V = f"{XBV}/O"                  # the view of the set (plays {O})
VS3F = f"{XBV}/stage3f"         # the view of the virulence screens (plays {S3F})
VACQ = f"{V}/acquired_tables"
VW = f"{XB}/paper_10b/work"
FIRSTMS_V = f"python -I {POST}/firstms.py {V}/context.json"
CURATION = f"{O}/megares_curation/megares_curation.tsv"
XV_RC = ["hits.tsv", "samples.tsv", "hosts.tsv", "class_adequate.tsv", "class_adequate_350.tsv", "gene_changes.tsv",
         "single_database.tsv", "bacteria_only_changes.tsv"]


localrules: post_xv_s11a, post_xv_changes, post_excluded_bins_paper_10b, post_excluded_bins_10b


rule post_excluded_view:
    """The filtered view of the set (excluded_view.py view). Rebuilt from scratch every time."""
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
        reads_split=expand(f"{O}/stage3b_reads_{{g}}/hits_card_internal.tsv", g=GROUPS),
        bft=f"{O}/bin_function_table/bin_function_table.tsv",
        funcgen=f"{O}/funcgen/funcgen_bins.tsv",
        sheet=SHEET,
        done=expand(f"{S3F}/runs/{{s}}/.sample_done", s=SAMPLES),
        script=f"{POST}/excluded_view.py",
    output:
        filtered=f"{XBV}/view_filtered.tsv",
        context=f"{V}/context.json",
        summary=f"{V}/stage3m_binning/all/summary.tsv",
        labels=f"{V}/contig_domain/contig_domain_labels.tsv.gz",
        bft=f"{V}/bin_function_table/bin_function_table.tsv",
        split=expand(f"{V}/stage3c_assembly_{{g}}/hits_card_internal.tsv", g=GROUPS),
    log:
        f"{PLOGS}/excluded_view.log",
    shell:
        "python -I {input.script} view {O} {S3F} {XB} {input.sheet} {XBV} > {log} 2>&1"


rule post_xv_resistome_curated:
    input:
        view=rules.post_excluded_view.output.filtered,
        curation=CURATION,
        script=f"{FMS}/resistome_curated.py",
    output:
        **{n.replace(".", "_"): f"{V}/resistome_curated/{n}" for n in XV_RC},
    log:
        f"{PLOGS}/xv_resistome_curated.log",
    shell:
        "{FIRSTMS_V} {input.script} {V} {input.curation} {V}/contig_domain/contig_domain_labels.tsv.gz "
        "{V}/resistome_curated > {log} 2>&1"


rule post_xv_level_comparison:
    """level_comparison.py on the view, both layers and the merge, as patch 1 runs it."""
    input:
        view=rules.post_excluded_view.output.filtered,
        curation=CURATION,
        gutrel=lambda wc: f"{LENS_REFS}/phibase_vs_gut_relatives.tsv",
        species_lens=lambda wc: species_lens_table(),
        script=f"{FMS}/level_comparison.py",
        merge=f"{FMS}/bacteria_only_merge.py",
    output:
        genes=f"{V}/level_comparison/genes.tsv",
        samples=f"{V}/level_comparison/by_sample.tsv",
        groups=f"{V}/level_comparison/by_host_group.tsv",
        summary=f"{V}/level_comparison/summary.tsv",
        changes=f"{V}/level_comparison/bacteria_only_changes.tsv",
    params:
        runs=" ".join(SAMPLES),
        settings=lambda wc: lc_settings(),
        phi=lambda wc: f"{PHI_META} {PHI_FAA}",
        layers=f"{V}/level_comparison/.layers",
        specs="genes.tsv:run_accession,gene_set,gene by_sample.tsv:run_accession,gene_set "
              "by_host_group.tsv:host_group,gene_set summary.tsv:host_group,gene_set",
    log:
        f"{PLOGS}/xv_level_comparison.log",
    shell:
        "(set -e; L={params.layers}; mkdir -p $L/all $L/bacteria_only; "
        "printf '%s\\n' {params.runs} > {V}/level_comparison/level_comparison.runs; "
        "for layer in all bacteria_only; do "
        "  if [ $layer = all ]; then cd=none; else cd={V}/contig_domain/contig_domain_labels.tsv.gz; fi; "
        "  {FIRSTMS_V} {input.script} {V} {input.curation} {VS3F} {V}/stage3m_binning/analysis {S3C}/runs {params.phi} "
        "    {input.gutrel} '{params.settings}' {V}/level_comparison/level_comparison.runs $L/$layer $cd; "
        "done; "
        "for spec in {params.specs}; do name=${{spec%%:*}}; keys=${{spec#*:}}; "
        "  python -I {input.merge} $L/all/$name $L/bacteria_only/$name $keys {V}/level_comparison/$name $L/changes.$name; "
        "done; head -1 $L/changes.by_sample.tsv > {output.changes}; tail -q -n +2 $L/changes.*.tsv >> {output.changes}) "
        "> {log} 2>&1"


XV_ACQ_IN = dict(view=rules.post_excluded_view.output.filtered, curation=CURATION, aliases="config/card_aliases.tsv",
                 hits=rules.post_xv_resistome_curated.output.hits_tsv, level=rules.post_xv_level_comparison.output.genes,
                 bft=rules.post_excluded_view.output.bft)


rule post_xv_table4_v2:
    input:
        **XV_ACQ_IN,
        read_supported=f"{O}/read_supported_acquired/genes.tsv",
        script=f"{FMS}/make_table4_v2.py",
    output:
        f"{VACQ}/table4_v2.tsv",
    log:
        f"{PLOGS}/xv_table4_v2.log",
    shell:
        "{FIRSTMS_V} {input.script} {input.level} {input.read_supported} {input.hits} {input.bft} "
        "{V}/stage3m_binning/analysis {output} > {log} 2>&1"


rule post_xv_card_acquired:
    input:
        **XV_ACQ_IN,
        script=f"{FMS}/card_acquired.py",
    output:
        [f"{VACQ}/card_acquired_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/xv_card_acquired.log",
    shell:
        "{FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.bft} {VACQ} > {log} 2>&1"


rule post_xv_card_acquired_v2:
    input:
        **XV_ACQ_IN,
        card_json=lambda wc: CARD_JSON,
        script=f"{FMS}/card_acquired.py",
    output:
        [f"{VACQ}/card_acquired_v2_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences",
                                                      "selected_genes")],
    params:
        floor=first_ms_constant("card_acquired_v2.smk", "CARD_V2_FLOOR"),
        genes=",".join(first_ms_constant("card_acquired_v2.smk", "CARD_V2_GENES")),
    log:
        f"{PLOGS}/xv_card_acquired_v2.log",
    shell:
        "{FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.bft} {VACQ} --identity-floor "
        "{params.floor} --suffix _v2 --detail-genes {params.genes} --card-json {input.card_json} > {log} 2>&1"


rule post_xv_acquired_genes_v3:
    input:
        **XV_ACQ_IN,
        table4_v2=rules.post_xv_table4_v2.output[0],
        script=f"{FMS}/acquired_genes_v3.py",
    output:
        [f"{VACQ}/acquired_v3_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    log:
        f"{PLOGS}/xv_acquired_genes_v3.log",
    shell:
        "{FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {VACQ} "
        "--version v3 > {log} 2>&1"


rule post_xv_acquired_v3_calls:
    input:
        **XV_ACQ_IN,
        card_json=lambda wc: CARD_JSON,
        animal_genes=rules.post_xv_acquired_genes_v3.output[1],
        script=f"{FMS}/acquired_v3_calls.py",
    output:
        f"{VACQ}/acquired_v3_selected_calls.tsv",
    params:
        units=",".join(first_ms_constant("acquired_v3_calls.smk", "ACQ_V3_CALL_UNITS")),
    log:
        f"{PLOGS}/xv_acquired_v3_calls.log",
    shell:
        "(set -e; export PATH=$PATH:$PWD/{POST}/bin; blastp -version; "
        "u=$(python -I {POST}/excluded_view.py present {input.animal_genes} {params.units} {VACQ}/units_rerun_v3_calls.tsv v3_calls); "
        "if [ -z \"$u\" ]; then head -1 {O}/acquired_tables/acquired_v3_selected_calls.tsv > {output}; "
        "else {FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.bft} {input.card_json} "
        "{input.animal_genes} {output} --units $u; fi) > {log} 2>&1"


rule post_xv_acquired_genes_v5:
    input:
        **XV_ACQ_IN,
        table4_v2=rules.post_xv_table4_v2.output[0],
        v3_genes=rules.post_xv_acquired_genes_v3.output[1],
        script=f"{FMS}/acquired_genes_v3.py",
    output:
        [f"{VACQ}/acquired_v5_{n}.tsv" for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")],
    params:
        exclude=",".join(config["acquired_genes_v5"]["exclude"]),
    log:
        f"{PLOGS}/xv_acquired_genes_v5.log",
    shell:
        "(set -e; u=$(python -I {POST}/excluded_view.py present {input.v3_genes} {params.exclude} {VACQ}/units_rerun_v5.tsv v5); "
        "{FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.bft} {input.table4_v2} {VACQ} "
        "--version v5 $([ -n \"$u\" ] && echo --exclude $u)) > {log} 2>&1"


rule post_xv_intrinsic_genes_card:
    input:
        view=rules.post_excluded_view.output.filtered,
        curation=CURATION,
        aliases="config/card_aliases.tsv",
        card_json=lambda wc: CARD_JSON,
        contigs=rules.post_excluded_view.output.split,
        script=f"{FMS}/intrinsic_genes_card.py",
    output:
        table=f"{V}/intrinsic_genes_card/intrinsic_genes_card.tsv",
        plain=f"{V}/intrinsic_genes_card/card_plain_genes.tsv",
    log:
        f"{PLOGS}/xv_intrinsic_genes_card.log",
    shell:
        "{FIRSTMS_V} {input.script} {V} {input.curation} {input.aliases} {input.card_json} {output.table} {output.plain} "
        "{input.contigs} > {log} 2>&1"


rule post_xv_virulence_families_table:
    """virulence_families.py table on the view (contig hits of the virulence screens without the left-out contigs)."""
    input:
        view=rules.post_excluded_view.output.filtered,
        clusters=f"{O}/virulence_families/clusters.tsv",
        members=f"{O}/virulence_families/reference_members.tsv",
        plant=lambda wc: plant_contigs_table(),
        species_lens=lambda wc: f"{VLW_POST}/virulence_species_lens.tsv",
        sheet=f"{O}/sheet.tsv",
        script=f"{FMS}/virulence_families.py",
    output:
        table=f"{V}/virulence_families/.raw/virulence_families.tsv",
        host_group=f"{V}/virulence_families/.raw/virulence_families_by_host_group.tsv",
        bin_flags=f"{V}/virulence_families/.raw/virulence_families_bin_flags.tsv",
    params:
        settings=lambda wc: VFAM_SETTINGS_POST(),
        runs=" ".join(SAMPLES),
        phimeta=lambda wc: PHI_META,
    log:
        f"{PLOGS}/xv_virulence_families_table.log",
    shell:
        "(set -e; printf '%s\\n' {params.runs} > {V}/virulence_families/families.runs; "
        "{FIRSTMS_V} {input.script} table {VS3F} {V}/stage3m_binning/analysis {input.sheet} "
        "{V}/virulence_families/families.runs {input.clusters} {input.members} "
        "{V}/contig_domain/contig_domain_labels.tsv.gz {input.plant} {V}/bin_function_table/bin_function_table.tsv "
        "{params.phimeta} '{params.settings}' {output.table} {output.host_group} {output.bin_flags}) > {log} 2>&1"


rule post_xv_virulence_families_na:
    input:
        raw=f"{V}/virulence_families/.raw/{{name}}.tsv",
        script=f"{POST}/set_na.py",
    output:
        table=f"{V}/virulence_families/{{name}}.tsv",
        na=f"{V}/virulence_families/.raw/{{name}}.not_computed.tsv",
    wildcard_constraints:
        name="virulence_families|virulence_families_by_host_group|virulence_families_bin_flags",
    params:
        ready=lambda wc: int(bool(globals().get("POST_PLANT_TAXA_READY"))),
    log:
        f"{PLOGS}/xv_virulence_families_na.{{name}}.log",
    shell:
        "python -I {input.script} {params.ready} {input.raw} {output.table} {output.na} "
        "'needs plant_taxa_contigs (patch 4); the plant lens of a family needs its contig assigned to a plant-pathogen "
        "taxon' plant_lens family_list_plant_lens > {log} 2>&1"


# ---- S1, Table 1, Figure 1, S11a ----------------------------------------------------------------------------------
rule post_xv_s1:
    """S1 (paper_inputs.py s1) on the view: its bin columns come from the recounted Stage 3m summary."""
    input:
        context=rules.post_excluded_view.output.context,
        summary=rules.post_excluded_view.output.summary,
        samples=f"{R}/{P['tables_dir']}/{SET}/samples.tsv",
        asm=f"{O}/stage3c_assembly/assembly_stats.tsv",
        cells=expand(f"{CELLS}/{{s}}/cells.tsv", s=SAMPLES),
        script=f"{POST}/paper_inputs.py",
    output:
        f"{VW}/S1_samples.tsv",
    log:
        f"{PLOGS}/xv_s1.log",
    shell:
        "mkdir -p {VW}; python -I {input.script} s1 {V} {input.context} {input.samples} {CELLS} {output} > {log} 2>&1"


rule post_xv_table1:
    """Table 1 and Figure 1 (table1_fig1.py) on the filtered S1, with patch 6's settings."""
    input:
        s1=rules.post_xv_s1.output[0],
        context=f"{O}/context.json",
        script=f"{FMS}/table1_fig1.py",
    output:
        table=f"{VW}/table1_display.tsv",
        blanks=f"{VW}/table1_blanks.tsv",
        png=f"{VW}/fig1_sequencing_load_bins.png",
        pdf=f"{VW}/fig1_sequencing_load_bins.pdf",
        caption=f"{VW}/fig1_sequencing_load_bins_caption.txt",
    log:
        f"{PLOGS}/xv_table1.log",
    run:
        ctx = json.load(open(input.context))
        with open(input.s1) as h:
            s1 = list(csv.DictReader(h, delimiter="\t"))
        n = sum(1 for r in s1 if r["group"] == "sample")
        blanks = sorted(r["sample_id"].replace("_shotgun", "") for r in s1 if r["group"] == "control")
        settings = {"load_low": 80, "load_high": 350, "expected_animals": n, "expected_blanks": blanks, "jitter_seed": 1,
                    "hosts": [{"host": ctx["labels"][g], "label": ctx["labels"][g], "colour": T1_HUES[i % len(T1_HUES)]}
                              for i, g in enumerate(ctx["groups"])]}
        os.makedirs(VW, exist_ok=True)
        json.dump(settings, open(f"{VW}/table1_settings.json", "w"))
        with open(f"{VW}/no_blank_like.tsv", "w") as h:
            h.write("run_accession\n")
        shell("({POST_TOOLS}; treeplot_python -I {input.script} \"$(cat {VW}/table1_settings.json)\" {input.s1} "
              "{VW}/no_blank_like.tsv {output.table} {output.blanks} {output.png} {output.pdf} {output.caption}) "
              "> {log} 2>&1")


rule post_xv_s11a:
    """S11a's bin columns from patch 10's filtered S11b (excluded_view.py s11a, checked against the unfiltered)."""
    input:
        s11a=f"{O}/paper/work/S11a_public_bat_samples.tsv",
        s11b=f"{O}/paper/work/S11b_public_bat_bins.tsv",
        filtered=f"{XBF}/paper/work/S11b_public_bat_bins.tsv",
        script=f"{POST}/excluded_view.py",
    output:
        f"{VW}/S11a_public_bat_samples.tsv",
    log:
        f"{PLOGS}/xv_s11a.log",
    shell:
        "python -I {input.script} s11a {input.s11a} {input.s11b} {input.filtered} {output} > {log} 2>&1"


# ---- Table 3, Tables 4-5 and S5a-d again, with the view's context -------------------------------------------------
# Patch 10's post_excluded_bins_table3 / _function_summary / _function_genera / _s5 run firstms.py with the SET's
# context.json, whose bin_function_table is the unfiltered one: firstms.py then substitutes the unfiltered bacterial
# bin count (EXPECTED_BINS) and make_function_genera.py stops ("502 bins ..., expected 509" on the stand-in). Patch
# 10's files are not changed here; these rules run the same scripts with the VIEW's context (its bin function table
# is the filtered one), and paper_10b takes Table 3, Tables 4-5 and S5a-d from them.
rule post_xv_table3:
    input:
        context=rules.post_excluded_view.output.context,
        s4=f"{XBF}/paper/work/S4_bins.tsv",
        s3c=f"{XBF}/paper/work/S3c_bin_gtdb.tsv",
        script=f"{FMS}/make_table3.py",
    output:
        f"{VW}/table3_bin_taxonomy.tsv",
    log:
        f"{PLOGS}/xv_table3.log",
    shell:
        "({POST_TOOLS}; n=$(awk -F'\\t' 'NR==1{{for(i=1;i<=NF;i++){{if($i==\"analysis_set\")a=i; if($i==\"bacterial\")b=i}}}} "
        "NR>1 && $a==\"yes\" && $b==\"yes\"' {input.s4} | wc -l); "
        "treeplot_python -I {POST}/firstms.py {input.context} {input.script} {input.s4} {input.s3c} {output} $n) > {log} 2>&1"


rule post_xv_function_summary:
    input:
        context=rules.post_excluded_view.output.context,
        bft=rules.post_excluded_view.output.bft,
        script=f"{FMS}/make_function_summary.py",
    output:
        f"{VW}/function_summary.tsv",
    log:
        f"{PLOGS}/xv_function_summary.log",
    shell:
        "n=$(($(wc -l < {input.bft}) - 1)); {FIRSTMS_V} {input.script} {input.bft} {output} $n > {log} 2>&1"


rule post_xv_function_genera:
    input:
        context=rules.post_excluded_view.output.context,
        bft=rules.post_excluded_view.output.bft,
        script=f"{FMS}/make_function_genera.py",
    output:
        f"{VW}/function_genera.tsv",
    log:
        f"{PLOGS}/xv_function_genera.log",
    shell:
        "{FIRSTMS_V} {input.script} {input.bft} {output} > {log} 2>&1"


rule post_xv_s5:
    input:
        context=rules.post_excluded_view.output.context,
        bft=rules.post_excluded_view.output.bft,
        kos=f"{XBF}/funcgen/ko_counts.tsv",
        cazy=f"{XBF}/funcgen/cazy_families.tsv",
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        catalogue=config["bin_function_table"]["catalogue"],
        script=f"{FMS}/supplement_s5.py",
    output:
        s5a=f"{VW}/S5a_bin_function.tsv",
        s5b=f"{VW}/S5b_function_catalogue.tsv",
        s5c=f"{VW}/S5c_ko_matrix.tsv.gz",
        s5d=f"{VW}/S5d_cazy_matrix.tsv",
        columns=f"{VW}/S5_columns.tsv",
    log:
        f"{PLOGS}/xv_s5.log",
    run:
        with open(input.bft) as h:
            n = sum(1 for _ in h) - 1
        s = {**config["supplement_s5"], "expected_bins": n, "function_table": input.bft, "ko_counts": input.kos,
             "cazy_families": input.cazy, "eggnog": input.eggnog, "catalogue": input.catalogue,
             "starch_families": config["bin_roles"]["starch_families"]}
        os.makedirs(VW, exist_ok=True)
        json.dump(s, open(f"{VW}/s5_settings.json", "w"), separators=(",", ":"))
        shell("{FIRSTMS_V} {input.script} @{VW}/s5_settings.json {output.s5a} {output.s5b} {output.s5c} {output.s5d} "
              "{output.columns} > {log} 2>&1")


# ---- what moved, and the numbered folder ----------------------------------------------------------------------------
XV_COMPARE = (
    [f"resistome_curated/{n}" for n in XV_RC if n != "bacteria_only_changes.tsv"]
    + [f"level_comparison/{n}" for n in ("genes.tsv", "by_sample.tsv", "by_host_group.tsv", "summary.tsv")]
    + ["acquired_tables/table4_v2.tsv"]
    + [f"acquired_tables/card_acquired_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences")]
    + [f"acquired_tables/card_acquired_v2_{n}.tsv" for n in ("by_animal", "by_host_group", "genes", "differences",
                                                            "selected_genes")]
    + [f"acquired_tables/acquired_{v}_{n}.tsv" for v in ("v3", "v5")
       for n in ("by_animal", "animal_genes", "by_host_group", "genes", "differences")]
    + ["acquired_tables/acquired_v3_selected_calls.tsv", "intrinsic_genes_card/intrinsic_genes_card.tsv",
       "intrinsic_genes_card/card_plain_genes.tsv", "virulence_families/virulence_families.tsv",
       "virulence_families/virulence_families_by_host_group.tsv", "virulence_families/virulence_families_bin_flags.tsv"])


rule post_xv_changes:
    """Every rerun table against the unfiltered one: rows, rows only in either version (whole-line comparison)."""
    input:
        rerun=[f"{V}/{t}" for t in XV_COMPARE],
        papers=[rules.post_xv_s1.output[0], rules.post_xv_table1.output.table, rules.post_xv_s11a.output[0]],
    output:
        f"{XB}/view_changes.tsv",
    run:
        pairs = [(t, f"{O}/{t}", f"{V}/{t}") for t in XV_COMPARE] + [
            (f"paper/work/{os.path.basename(p)}", f"{O}/paper/work/{os.path.basename(p)}", p) for p in input.papers]
        with open(output[0], "w", newline="") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(["table", "rows_unfiltered", "rows_filtered", "rows_only_unfiltered", "rows_only_filtered",
                        "identical"])
            for t, a, b in pairs:
                la = open(a).read().splitlines() if os.path.exists(a) else []
                lb = open(b).read().splitlines()
                sa, sb = set(la[1:]), set(lb[1:])
                w.writerow([t, max(len(la) - 1, 0), len(lb) - 1, len(sa - sb), len(sb - sa),
                            "yes" if la == lb else "no"])


rule post_excluded_bins_paper_10b:
    """Every numbered table of patches 6, 9 and 10 (patch 10's xb_numbered), with Table 1, Figure 1, S1, S11a,
    Table 3, Tables 4-5 and S5a-d from patch 10b (paper_10b/). Does not need patch 10's own paper folder."""
    input:
        filtered=xb_filtered,
        p10_new=[rules.post_excluded_bins_list.output.bins, rules.post_excluded_bins_list.output.before_after,
                 rules.post_excluded_bins_list.output.taxa, rules.post_excluded_bins_list.output.duplicates,
                 rules.post_excluded_bins_list.output.unbinned],
        reruns=[rules.post_xv_table3.output[0], rules.post_xv_function_summary.output[0],
                rules.post_xv_function_genera.output[0], rules.post_xv_s5.output.s5a],
        table1=rules.post_xv_table1.output.table,
        s1=rules.post_xv_s1.output[0],
        s11a=rules.post_xv_s11a.output[0],
    output:
        captions=f"{XB}/paper_10b/captions.tsv",
    run:
        import shutil
        override = {"table1_display.tsv": input.table1, "S1_samples.tsv": input.s1,
                    "S11a_public_bat_samples.tsv": input.s11a,
                    **{n: f"{VW}/{n}" for n in ("table3_bin_taxonomy.tsv", "function_summary.tsv", "function_genera.tsv",
                                                "S5a_bin_function.tsv", "S5b_function_catalogue.tsv",
                                                "S5c_ko_matrix.tsv.gz", "S5d_cazy_matrix.tsv")}}
        caps = []
        for r, src, version in xb_numbered():
            if r["source"] in override:
                src, version = override[r["source"]], "rerun on the filtered view (patch 10b)"
            ext = ".tsv.gz" if src.endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}{ext}", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}{ext}"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            shutil.copyfile(src, f"{XB}/paper_10b/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src, "version": version})
        for ext in ("png", "pdf"):
            shutil.copyfile(f"{VW}/fig1_sequencing_load_bins.{ext}", f"{XB}/paper_10b/Figure_1.{ext}")
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)


rule post_excluded_bins_10b:
    """Patch 10b target: patch 10's outputs, the view, the reruns, what moved and the numbered folder."""
    input:
        rules.post_excluded_bins_list.output,
        rules.post_excluded_bins_coverage.output,
        rules.post_xv_changes.output,
        expand(f"{V}/virulence_families/{{name}}.tsv",
               name=["virulence_families", "virulence_families_by_host_group", "virulence_families_bin_flags"]),
        rules.post_xv_acquired_genes_v5.output,
        rules.post_xv_card_acquired.output,
        rules.post_xv_card_acquired_v2.output,
        rules.post_xv_acquired_v3_calls.output,
        rules.post_xv_intrinsic_genes_card.output,
        rules.post_excluded_bins_pathogen_bins.output,
        rules.post_excluded_bins_pathotype.output,
        rules.post_excluded_bins_paper_10b.output,
