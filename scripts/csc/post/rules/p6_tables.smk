"""Patch 6: the second paper's numbered tables and supplements from the set-level results (docs/csc/post/p6_tables.md).

The first manuscript's table scripts, unchanged in method (host groups of the set through firstms.py):
  table1_fig1.py (Table 1 + Figure 1), make_table2.py (Table 2), make_table3.py (Table 3), make_function_summary.py,
  make_function_genera.py, supplement_bins.py (S4), supplement_s5.py (S5a-d), supplement_s11.py (S11a-b)
on inputs in the first manuscript's supplement layouts built from the CSC results (scripts/csc/post/paper_inputs.py:
S1, S3b, S3c, S11 views). Then every table is copied to its numbered file name ("Additional file N: Table Sx" ->
paper/Additional_file_N_Table_Sx.tsv, main tables paper/Table_N.tsv) with config/csc/post/paper_numbering.tsv, and
paper/captions.tsv lists them. Needs patches 1 and 3 (S4 reads the tree selection); Table 1's Kraken2 row needs patch 5.
Target: post_paper_tables.
"""
PAPER = f"{O}/paper"
PW = f"{PAPER}/work"
NUMBERING = "config/csc/post/paper_numbering.tsv"
# Table 1 settings (workflow/rules/table1_fig1.smk T1F1_SETTINGS): the bacterial load thresholds of S1 load_tier
# (adequate_low >= 80, adequate_high >= 350; the same ADEQUATE / HIGH as resistome_curated.py), jitter seed 1. Colours:
# the six validated hues of bin_phylogeny_figure.py (the first manuscript's four host colours do not cover six groups).
T1_HUES = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#8a5a00", "#b03060"]


rule post_paper_s1:
    input:
        context=f"{O}/context.json",
        samples=f"{R}/{P['tables_dir']}/{SET}/samples.tsv",
        asm=rules.post_stage3c_tables.output.assembly_stats_tsv,
        bins=f"{O}/stage3m_binning/all/summary.tsv",
        cells=expand(f"{CELLS}/{{s}}/cells.tsv", s=SAMPLES),
        profile=lambda wc: [f"{O}/stage3d_reads_profile/summary.tsv"] if "rp_files_post" in globals() else [],  # patch 5
        script=f"{POST}/paper_inputs.py",
    output:
        f"{PW}/S1_samples.tsv",
    log:
        f"{PLOGS}/paper_s1.log",
    shell:
        "python -I {input.script} s1 {O} {input.context} {input.samples} {CELLS} {output} > {log} 2>&1"


rule post_paper_s3b:
    input:
        context=f"{O}/context.json",
        kraken=expand(f"{S3C}/runs/{{s}}/kraken2/contigs.tsv.gz", s=SAMPLES),
        script=f"{POST}/paper_inputs.py",
    output:
        f"{PW}/S3b_contig_domain.tsv",
    log:
        f"{PLOGS}/paper_s3b.log",
    shell:
        "python -I {input.script} s3b {O} {input.context} {S3C}/runs {output} > {log} 2>&1"


rule post_paper_s3c:
    input:
        gtdb=rules.post_bin_phylogeny_join.output.summary,
        script=f"{POST}/paper_inputs.py",
    output:
        f"{PW}/S3c_bin_gtdb.tsv",
    log:
        f"{PLOGS}/paper_s3c.log",
    shell:
        "python -I {input.script} s3c {input.gtdb} {output} > {log} 2>&1"


rule post_paper_table1:
    input:
        s1=rules.post_paper_s1.output[0],
        context=f"{O}/context.json",
        script=f"{FMS}/table1_fig1.py",
    output:
        table=f"{PW}/table1_display.tsv",
        blanks=f"{PW}/table1_blanks.tsv",
        png=f"{PW}/fig1_sequencing_load_bins.png",
        pdf=f"{PW}/fig1_sequencing_load_bins.pdf",
        caption=f"{PW}/fig1_sequencing_load_bins_caption.txt",
    log:
        f"{PLOGS}/paper_table1.log",
    run:
        ctx = json.load(open(input.context))
        with open(input.s1) as h:
            s1 = list(csv.DictReader(h, delimiter="\t"))
        n = sum(1 for r in s1 if r["group"] == "sample")
        blanks = sorted(r["sample_id"].replace("_shotgun", "") for r in s1 if r["group"] == "control")  # none on CSC
        settings = {"load_low": 80, "load_high": 350, "expected_animals": n, "expected_blanks": blanks, "jitter_seed": 1,
                    "hosts": [{"host": ctx["labels"][g], "label": ctx["labels"][g], "colour": T1_HUES[i % len(T1_HUES)]}
                              for i, g in enumerate(ctx["groups"])]}
        os.makedirs(PW, exist_ok=True)
        json.dump(settings, open(f"{PW}/table1_settings.json", "w"))
        with open(f"{PW}/no_blank_like.tsv", "w") as h:
            h.write("run_accession\n")
        shell("({POST_TOOLS}; treeplot_python -I {input.script} \"$(cat {PW}/table1_settings.json)\" {input.s1} "
              "{PW}/no_blank_like.tsv {output.table} {output.blanks} {output.png} {output.pdf} {output.caption}) "
              "> {log} 2>&1")


rule post_paper_table2:
    input:
        s3b=rules.post_paper_s3b.output[0],
        script=f"{FMS}/make_table2.py",
    output:
        table=f"{PW}/table2_domain_composition.tsv",
        blanks=f"{PW}/table2_blanks.tsv",
    log:
        f"{PLOGS}/paper_table2.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {POST}/firstms.py {O}/context.json {input.script} {input.s3b} {PW}) > {log} 2>&1"


rule post_paper_s4:
    """S4 (every refined bin) and the bin counts per host group (supplement_bins.py on the set's tables)."""
    input:
        bins=f"{O}/stage3m_binning/all/bins.tsv",
        analysis=f"{O}/stage3m_binning/analysis/all/bins.tsv",
        gtdb=rules.post_bin_phylogeny_join.output.summary,
        domain=rules.post_bin_domain_check.output[0],
        selected=rules.post_bin_phylogeny_select.output.selected,
        tips=rules.post_bin_phylogeny_cluster.output.tips,
        script=f"{FMS}/supplement_bins.py",
    output:
        s4=f"{PW}/S4_bins.tsv",
        columns=f"{PW}/S4_bins.columns.tsv",
        counts=f"{PW}/bin_counts.tsv",
    log:
        f"{PLOGS}/paper_s4.log",
    run:
        with open(input.bins) as h:
            n = sum(1 for _ in h) - 1
        settings = {"expected_bins": n, "min_completeness": config["bin_phylogeny"]["min_completeness"],
                    "bins": input.bins, "analysis_bins": input.analysis, "gtdbtk": input.gtdb,
                    "bin_domain_check": input.domain, "selected_bins": input.selected, "bin_tips": input.tips}
        os.makedirs(PW, exist_ok=True)
        json.dump(settings, open(f"{PW}/s4_settings.json", "w"), separators=(",", ":"))
        shell("{FIRSTMS} {input.script} \"$(cat {PW}/s4_settings.json)\" {output.s4} {output.columns} {output.counts} "
              "> {log} 2>&1")


rule post_paper_table3:
    input:
        s4=rules.post_paper_s4.output.s4,
        s3c=rules.post_paper_s3c.output[0],
        script=f"{FMS}/make_table3.py",
    output:
        f"{PW}/table3_bin_taxonomy.tsv",
    log:
        f"{PLOGS}/paper_table3.log",
    shell:
        "({POST_TOOLS}; n=$(awk -F'\\t' 'NR==1{{for(i=1;i<=NF;i++){{if($i==\"analysis_set\")a=i; if($i==\"bacterial\")b=i}}}} "
        "NR>1 && $a==\"yes\" && $b==\"yes\"' {input.s4} | wc -l); "
        "treeplot_python -I {POST}/firstms.py {O}/context.json {input.script} {input.s4} {input.s3c} {output} $n) > {log} 2>&1"


rule post_paper_function_summary:
    input:
        bft=rules.post_bins_na.output.bft,
        script=f"{FMS}/make_function_summary.py",
    output:
        f"{PW}/function_summary.tsv",
    log:
        f"{PLOGS}/paper_function_summary.log",
    shell:
        "n=$(($(wc -l < {input.bft}) - 1)); {FIRSTMS} {input.script} {input.bft} {output} $n > {log} 2>&1"


rule post_paper_function_genera:
    input:
        bft=rules.post_bins_na.output.bft,
        script=f"{FMS}/make_function_genera.py",
    output:
        f"{PW}/function_genera.tsv",
    log:
        f"{PLOGS}/paper_function_genera.log",
    shell:
        "{FIRSTMS} {input.script} {input.bft} {output} > {log} 2>&1"


rule post_paper_s5:
    input:
        bft=rules.post_bins_na.output.bft,
        kos=rules.post_funcgen_tables.output.kos,
        cazy=rules.post_funcgen_tables.output.cazy,
        eggnog=f"{FNS}/eggnog/eggnog.annotations.tsv",
        catalogue=config["bin_function_table"]["catalogue"],
        script=f"{FMS}/supplement_s5.py",
    output:
        s5a=f"{PW}/S5a_bin_function.tsv",
        s5b=f"{PW}/S5b_function_catalogue.tsv",
        s5c=f"{PW}/S5c_ko_matrix.tsv.gz",
        s5d=f"{PW}/S5d_cazy_matrix.tsv",
        columns=f"{PW}/S5_columns.tsv",
    log:
        f"{PLOGS}/paper_s5.log",
    run:
        with open(input.bft) as h:
            n = sum(1 for _ in h) - 1
        s = {**config["supplement_s5"], "expected_bins": n, "function_table": input.bft, "ko_counts": input.kos,
             "cazy_families": input.cazy, "eggnog": input.eggnog, "catalogue": input.catalogue,
             "starch_families": config["bin_roles"]["starch_families"]}
        os.makedirs(PW, exist_ok=True)
        json.dump(s, open(f"{PW}/s5_settings.json", "w"), separators=(",", ":"))
        shell("{FIRSTMS} {input.script} @{PW}/s5_settings.json {output.s5a} {output.s5b} {output.s5c} {output.s5d} "
              "{output.columns} > {log} 2>&1")


rule post_paper_s11:
    """S11a (samples) and S11b (bins) with supplement_s11.py on the set's samples (selection and project views)."""
    input:
        context=f"{O}/context.json",
        summary=expand(f"{PB}/{{s}}/summary.tsv", s=BIN_SAMPLES),
        gtdbtk=expand(f"{PB}/{{s}}/gtdbtk/gtdbtk.summary.tsv", s=BIN_SAMPLES),
        script=f"{FMS}/supplement_s11.py",
        views=f"{POST}/paper_inputs.py",
    output:
        s11a=f"{PW}/S11a_public_bat_samples.tsv",
        s11b=f"{PW}/S11b_public_bat_bins.tsv",
        columns=f"{PW}/S11_columns.tsv",
    log:
        f"{PLOGS}/paper_s11.log",
    run:
        rows = {r["sample"]: r for r in config["public_bats"]["samples"]}
        os.makedirs(f"{PW}/s11_views", exist_ok=True)
        json.dump([rows[s] for s in BIN_SAMPLES if s in rows], open(f"{PW}/s11_views/samples.json", "w"))
        shell("python -I {input.views} s11 {O} {input.context} {SHEET} {PW}/s11_views/samples.json {PW}/s11_views "
              "> {log} 2>&1")
        s = {"selection": f"{PW}/s11_views/selection.tsv", "bioprojects": f"{PW}/s11_views/bioprojects.tsv",
             "min_genus_pct": config["supplement_s11"]["min_genus_pct"], "samples": [s for s in BIN_SAMPLES if s in rows],
             "results": PB, "sample_sheet": {s: rows[s] for s in BIN_SAMPLES if s in rows},
             "quality": config["binning"]["quality"], "analysis_qualities": config["binning"]["analysis_qualities"]}
        json.dump(s, open(f"{PW}/s11_settings.json", "w"), separators=(",", ":"))
        shell("{FIRSTMS} {input.script} @{PW}/s11_settings.json {output.s11a} {output.s11b} {output.columns} >> {log} 2>&1")


rule post_paper_tables:
    """Every table under its numbered name (config/csc/post/paper_numbering.tsv) + captions.tsv."""
    input:
        numbering=NUMBERING,
        files=[rules.post_paper_table1.output.table, rules.post_paper_table2.output.table,
               rules.post_paper_table3.output[0], rules.post_paper_function_summary.output[0],
               rules.post_paper_function_genera.output[0], rules.post_paper_s1.output[0],
               rules.post_paper_s3b.output[0], rules.post_paper_s3c.output[0], rules.post_paper_s4.output.s4,
               rules.post_paper_s5.output, rules.post_paper_s11.output],
    output:
        captions=f"{PAPER}/captions.tsv",
    log:
        f"{PLOGS}/paper_tables.log",
    run:
        import shutil
        caps = []
        with open(input.numbering) as h:
            rows = list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))
        for r in rows:
            src = f"{PW}/{r['source']}"
            ext = ".tsv.gz" if src.endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}{ext}", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}{ext}"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            shutil.copyfile(src, f"{PAPER}/{name}")
            col = src.replace(".tsv.gz", ".columns.tsv") if ext == ".tsv.gz" else src[:-4] + ".columns.tsv"
            if os.path.exists(col):
                shutil.copyfile(col, f"{PAPER}/{name.replace(ext, '.columns.tsv')}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": r["source"]})
        # the shared column dictionaries of S5 and S11 go with their additional file
        by_item = {r["item"]: r for r in rows}
        for dict_src, item in (("S5_columns.tsv", "S5a"), ("S11_columns.tsv", "S11a")):
            if item in by_item and os.path.exists(f"{PW}/{dict_src}"):
                shutil.copyfile(f"{PW}/{dict_src}", f"{PAPER}/Additional_file_{by_item[item]['additional_file']}_columns.tsv")
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
        shutil.copyfile(rules.post_paper_table1.output.png, f"{PAPER}/Figure_1.png")
        shutil.copyfile(rules.post_paper_table1.output.pdf, f"{PAPER}/Figure_1.pdf")
        print(f"{len(caps)} numbered tables -> {PAPER}", file=open(log[0], "w"))
