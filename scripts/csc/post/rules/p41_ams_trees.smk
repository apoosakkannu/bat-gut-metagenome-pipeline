"""Patch 41: the amsH and amsI protein trees with the bat sequences of the main rule AND of the 60 % tier, and how
specific every marker and marker family is at those two settings (Anbu, 17 December;
docs/csc/post/p41_ams_trees.md).

Check only. Every output is a new file in a folder of its own, post/<set>/ams_trees_41/. Nothing of patch 10i is
rebuilt or renumbered: its trees, Table S17b (one row per tree) and Tables S17a, S17c-S17e keep their contents,
and the Figure 3 of patch 16 in post/<set>/figures_16/ is not touched. The new drawing is a supplementary figure
beside it.

  post_ams_trees_41_collect   the bat protein of amsH and amsI for the bins of the two settings, by patch 10i's
                              machinery and with patch 10i's filters; the readability sample (every bin of the
                              main rule, every 60 % bin of Erwinia, Pantoea, Lonsdalea, Gibbsiella and Rahnella,
                              and the five highest-identity bins of every other genus) -> tips.tsv (S17s),
                              sampling.tsv (S17t), markers.tsv, figure_labels.tsv
  post_ams_trees_41_genera    bins per genus at the two settings, for amsH and amsI separately and for every
                              marker family of the panel (S17u, S17v), with the hand counts of
                              config/csc/post/ams_expected_41.tsv beside the observed ones in ams_checks.tsv
  post_ams_trees_41_tree      per marker: MAFFT --auto, then IQ-TREE -m MFP -B 1000, exactly patch 10i's shell
                              line, on the patch 41 sequence set. Two jobs, amsH and amsI
  post_ams_trees_41_build     the build record of the two trees (model, aligned columns, rooting). A working
                              file; Table S17b stays as it is
  post_ams_trees_41_figures   one drawing per marker and both in one PDF, with plant_tree_figure_10i.py UNCHANGED
  post_ams_trees_41_figure3   the supplementary figure: figure3_16.py UNCHANGED on the patch 41 amsH tree, so the
                              variant is Figure 3's layout with the larger tree. Panel A's four tables are read
                              by path, so no rule of patch 9, 10h or 16b is planned by asking for patch 41
  post_ams_trees_41           target: the four tables numbered and captioned with
                              config/csc/post/paper_numbering_patch41.tsv, and the supplementary figure with its
                              own caption

The references are patch 10i's, taken as they are: post_ams_trees_41_tree reads refs/<key>.faa of
post_plant_trees_10i_refs and the figures read its reference_copies.tsv. That rule and the three before it
(query, reffaa, refhits) are in this DAG; patch 10i's own collect, tree and figure rules are NOT, so no tree of
patch 10i is built or rebuilt by asking for patch 41.

Neither drawing script is edited. Both read the bat table out of their settings, so patch 41 points them at
figure_labels.tsv, which is tips.tsv in patch 10i's bat_hits layout with the display string
"<genus>, <main rule|60 %>, <diet>" in the gtdb_name column. That is the column both scripts print after the
animal and the bin, so every bat tip reads "<animal> <bin> — <genus>, <setting>, <diet>".

Read by PATH, not declared as rule inputs, each with an instruction in the shell when the file is not there:
  - the per-animal markers_by_contig_plant_pathogen_<tier>.tsv.gz of the screens, for patch 40's reason (they are
    outputs of the screens job, which this DAG must not plan). They are opened only for the animals that have a
    bin GTDB-Tk did not name;
  - patch 10's excluded_bins.tsv, as patch 10i reads it;
  - patch 10i's refs/<key>.faa, which post_plant_trees_10i_refs writes without declaring.

Sorts after p40_ and after p10i_ and p16b_ (PT, PT_SETTINGS, PT_TREES, P16B_FIG3 and the patch 10h inputs of
Figure 3 panel A are used), and before p4_ to p9_.
"""
P41 = f"{O}/ams_trees_41"
P41_TREES = f"{P41}/trees"
P41_FIG = f"{P41}/figure"
P41_PAPER = f"{P41}/paper_41"
NUMBERING_P41 = "config/csc/post/paper_numbering_patch41.tsv"
P41_EXPECTED = "config/csc/post/ams_expected_41.tsv"

# Anbu, 17 December: the two amylovoran markers, the two settings, and the readability sample. `main_tier` is the
# tier patch 10i builds the paper's trees on (PT_SETTINGS["tier"], the primary tier), so a change there reaches
# both. The genera of `full_genera` go on the tree whole; every other genus contributes `sample_per_genus` bins,
# the ones of the highest identity, ties broken by bin name. A bin of the main rule is always on the tree.
P41_MARKERS = ["amsH", "amsI"]
P41_MAIN_TIER = PT_SETTINGS["tier"]
P41_SENS_TIER = "sens60"
P41_FULL_GENERA = ["Erwinia", "Pantoea", "Lonsdalea", "Gibbsiella", "Rahnella"]
P41_SAMPLE_PER_GENUS = 5
# The reference strain the supplementary figure marks with an open circle, and the expected tip counts, are
# Figure 3's (P16B_FIG3); the counts are recomputed from tips.tsv when the job runs, so the variant does not warn
# about a tree it is supposed to have made larger.
P41_FIG3 = {k: v for k, v in P16B_FIG3.items() if k not in ("tree_key", "expect_bat", "expect_ref")}
P41_PANEL = "plant_pathogen"
P41_KEYS = [f"{P41_PANEL}__{m}" for m in P41_MARKERS]
P41_FIG3_KEY = f"{P41_PANEL}__amsH"

P41_SETTINGS = {
    "markers": P41_MARKERS,
    "main_tier": P41_MAIN_TIER,
    "sens_tier": P41_SENS_TIER,
    "full_genera": P41_FULL_GENERA,
    "sample_per_genus": P41_SAMPLE_PER_GENUS,
    "min_sequences": PT_SETTINGS["min_sequences"],
    "bootstrap": PT_SETTINGS["bootstrap"],
    "outgroup_genera": PT_SETTINGS["outgroup_genera"],
    "excluded_bins": PT_SETTINGS["excluded_bins"],
    "markers_by_bin": PT_SETTINGS["markers_by_bin"],
    "samples_tsv": PT_SETTINGS["samples_tsv"],
    "runs_dir": PT_SETTINGS["runs_dir"],
    "reference_copies": f"{PT}/reference_copies.tsv",
    "panel_tsv": "docs/plant_markers_loose_tier/loose_tier_panel.tsv",
    "expected_tsv": P41_EXPECTED,
}
P41_JSON = json.dumps(P41_SETTINGS, separators=(",", ":"))


def p41_rows(path=NUMBERING_P41):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def p41_count(path, where=None):
    """Rows of a finished table, for the tip counts figure3_16.py warns against.

    -1 while the table is not there yet (the first build, and every dry run): the counts are only used for that
    warning, and the real ones are in markers.tsv, tree_build_41.tsv and figure_3.tsv.
    """
    if not os.path.exists(path):
        return -1
    with open(path, newline="") as h:
        rows = list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))
    return sum(1 for r in rows if where is None or where(r))


localrules: post_ams_trees_41_collect, post_ams_trees_41_genera, post_ams_trees_41_build, post_ams_trees_41


rule post_ams_trees_41_collect:
    """The bat sequences of the two settings and the readability sample (S17s, S17t)."""
    input:
        markers=PT_SETTINGS["markers_by_bin"],
        samples=PT_SETTINGS["samples_tsv"],
        copies=rules.post_plant_trees_10i_refs.output.copies,
        done=expand(f"{PT_RUNS}/{{s}}/.sample_done", s=SAMPLES),
        panel="docs/plant_markers_loose_tier/loose_tier_panel.tsv",
        script=f"{POST}/ams_trees_41.py",
    output:
        tips=f"{P41}/tips.tsv",
        sampling=f"{P41}/sampling.tsv",
        markers=f"{P41}/markers.tsv",
        labels=f"{P41}/figure_labels.tsv",
        missing=f"{P41}/bat_hits_without_protein.tsv",
        checks=f"{P41}/collect_checks.tsv",
        bat=expand(f"{P41}/bat/{{key}}.faa", key=P41_KEYS),
    log:
        f"{PLOGS}/ams_trees_41.collect.log",
    shell:
        "(set -e; mkdir -p {P41}; python -I {input.script} collect '{P41_JSON}' {P41}) > {log} 2>&1"


rule post_ams_trees_41_genera:
    """Bins per genus at the two settings, per marker and per family, with the hand counts (S17u, S17v)."""
    input:
        markers=PT_SETTINGS["markers_by_bin"],
        samples=PT_SETTINGS["samples_tsv"],
        panel="docs/plant_markers_loose_tier/loose_tier_panel.tsv",
        expected=P41_EXPECTED,
        script=f"{POST}/ams_trees_41.py",
    output:
        genus=f"{P41}/genus_by_marker.tsv",
        summary=f"{P41}/genus_summary.tsv",
        checks=f"{P41}/ams_checks.tsv",
    log:
        f"{PLOGS}/ams_trees_41.genera.log",
    shell:
        "(set -e; mkdir -p {P41}; python -I {input.script} genera '{P41_JSON}' {P41}) > {log} 2>&1"


rule post_ams_trees_41_tree:
    """One marker: patch 10i's shell line, on the patch 41 sequence set and patch 10i's reference copies."""
    input:
        bat=f"{P41}/bat/{{key}}.faa",
        copies=rules.post_plant_trees_10i_refs.output.copies,
    output:
        full=f"{P41_TREES}/{{key}}.faa",
        aln=f"{P41_TREES}/{{key}}.aln.faa",
        treefile=f"{P41_TREES}/{{key}}.treefile",
        contree=f"{P41_TREES}/{{key}}.contree",
        iqtree=f"{P41_TREES}/{{key}}.iqtree",
    wildcard_constraints:
        key=r"[A-Za-z0-9_.\-]+",
    params:
        prefix=f"{P41_TREES}/{{key}}",
        # patch 10i's reference FASTA, read by path: post_plant_trees_10i_refs writes refs/<key>.faa without
        # declaring it as an output, and patch 41 must not rebuild it.
        refs=f"{PT}/refs/{{key}}.faa",
        bootstrap=PT_SETTINGS["bootstrap"],
        seed=PT_SETTINGS["seed"],
    threads: 4
    resources:
        mem_mb=16000,
    log:
        f"{PLOGS}/ams_trees_41.tree.{{key}}.log",
    shell:
        "(set -e; test -s {params.refs} || {{ echo 'no {params.refs}: run post_plant_trees_10i_refs first'; "
        "exit 1; }}; mkdir -p {P41_TREES}; cat {input.bat} {params.refs} > {output.full}; "
        "mafft --auto --anysymbol --thread {threads} {output.full} > {output.aln}; "
        # -keep-ident so every selected bin is a tip, as in patch 10i
        "iqtree3 -s {output.aln} -m MFP -B {params.bootstrap} -T {threads} -seed {params.seed} -keep-ident "
        "--prefix {params.prefix} -redo) > {log} 2>&1"


rule post_ams_trees_41_build:
    """The build record of the two trees: sequences, aligned columns, model, rooting (a working file)."""
    input:
        trees=expand(f"{P41_TREES}/{{key}}.contree", key=P41_KEYS),
        iqtree=expand(f"{P41_TREES}/{{key}}.iqtree", key=P41_KEYS),
        tips=rules.post_ams_trees_41_collect.output.tips,
        markers=rules.post_ams_trees_41_collect.output.markers,
        script=f"{POST}/ams_trees_41.py",
    output:
        build=f"{P41}/tree_build_41.tsv",
    log:
        f"{PLOGS}/ams_trees_41.build.log",
    shell:
        "(set -e; python -I {input.script} build '{P41_JSON}' {P41_TREES} {P41}) > {log} 2>&1"


rule post_ams_trees_41_figures:
    """One drawing per marker and both in one PDF, with plant_tree_figure_10i.py unchanged."""
    input:
        trees=expand(f"{P41_TREES}/{{key}}.contree", key=P41_KEYS),
        markers=rules.post_ams_trees_41_collect.output.markers,
        labels=rules.post_ams_trees_41_collect.output.labels,
        copies=rules.post_plant_trees_10i_refs.output.copies,
        script=f"{POST}/plant_tree_figure_10i.py",
    output:
        pdf=f"{P41}/figures/ams_trees_41.pdf",
        listing=f"{P41}/figures/figures.tsv",
    params:
        settings=lambda w, input, output: json.dumps(
            {"markers": input.markers, "bat_hits": input.labels, "reference_copies": input.copies,
             "outgroup_genera": PT_SETTINGS["outgroup_genera"], "highlight": PT_SETTINGS["highlight"],
             "pdf": output.pdf, "dpi": 170, "show_support": True}, separators=(",", ":")),
    log:
        f"{PLOGS}/ams_trees_41.figures.log",
    shell:
        "({POST_TOOLS}; mkdir -p {P41}/figures; treeplot_python -I {input.script} '{params.settings}' "
        "{P41_TREES} {P41}/figures) > {log} 2>&1"


rule post_ams_trees_41_figure3:
    """The supplementary figure: figure3_16.py unchanged on the patch 41 amsH tree."""
    input:
        tree=f"{P41_TREES}/{P41_FIG3_KEY}.contree",
        markers=rules.post_ams_trees_41_collect.output.markers,
        labels=rules.post_ams_trees_41_collect.output.labels,
        copies=rules.post_plant_trees_10i_refs.output.copies,
        script=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
    output:
        [f"{P41_FIG}/figure_3{s}.{e}" for s in ("", "b") for e in ("pdf", "png")],
        legend=f"{P41_FIG}/figure_3_legend.txt",
        listing=f"{P41_FIG}/figure_3.tsv",
    params:
        # The expected tip counts are read from the finished tables when the job runs, so the only warning left
        # is a real mismatch between the tables and the tree.
        # Figure 3 panel A's four tables, read by PATH for patch 40's reason: as inputs they pull patch 10h's
        # diet rules and patch 9's two_groups rules into this DAG, and patch 41 rebuilds neither. The shell stops
        # with an instruction when Figure 3's own inputs are not built in this set.
        s16a=f"{PD}/by_diet.tsv",
        s16b=f"{PD}/tests.tsv",
        bins_by_diet=f"{P16B_TWO_GROUPS}/plant_bins_by_diet.tsv",
        bins_test=f"{P16B_TWO_GROUPS}/plant_bins_diet_test.tsv",
        settings=lambda w, input: json.dumps(
            {**P41_FIG3, "tree_key": P41_FIG3_KEY,
             "expect_bat": p41_count(input.labels, lambda r: r["tree_key"] == P41_FIG3_KEY),
             "expect_ref": p41_count(input.copies, lambda r: r["tree_key"] == P41_FIG3_KEY),
             "s16a": f"{PD}/by_diet.tsv", "s16b": f"{PD}/tests.tsv",
             "plant_bins_by_diet": f"{P16B_TWO_GROUPS}/plant_bins_by_diet.tsv",
             "plant_bins_diet_test": f"{P16B_TWO_GROUPS}/plant_bins_diet_test.tsv", "markers": input.markers,
             "bat_hits": input.labels, "reference_copies": input.copies,
             "outgroup_genera": PT_SETTINGS["outgroup_genera"], "bootstrap": PT_SETTINGS["bootstrap"],
             "software": {k: p16b_versions().get(k, "NA") for k in ("mafft", "iqtree3")}},
            separators=(",", ":")),
    log:
        f"{PLOGS}/ams_trees_41.figure3.log",
    shell:
        "(set -e; for f in {params.s16a} {params.s16b} {params.bins_by_diet} {params.bins_test}; do "
        "test -s $f || {{ echo \"no $f: Figure 3 panel A is not built in this set; run post_figure3_16 first\"; "
        "exit 1; }}; done; {POST_TOOLS}; mkdir -p {P41_FIG}; treeplot_python -I {input.script} "
        "'{params.settings}' {P41_TREES} {P41_FIG}) > {log} 2>&1"


rule post_ams_trees_41:
    """Target: the four tables numbered and captioned, and the supplementary figure with its own caption."""
    input:
        tips=rules.post_ams_trees_41_collect.output,
        genera=rules.post_ams_trees_41_genera.output,
        build=rules.post_ams_trees_41_build.output,
        figures=rules.post_ams_trees_41_figures.output,
        figure3=rules.post_ams_trees_41_figure3.output,
        numbering=NUMBERING_P41,
    output:
        captions=f"{P41_PAPER}/captions.tsv",
        caption=f"{P41_FIG}/supplementary_figure_s2_caption.txt",
        png=f"{P41_FIG}/supplementary_figure_s2.png",
        pdf=f"{P41_FIG}/supplementary_figure_s2.pdf",
    run:
        import glob as _glob
        import shutil
        rows = [r for r in p41_rows() if r["target"] == "post_ams_trees_41"]
        mine = {(r["additional_file"], r["number"]) for r in p41_rows()}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P41):
                continue
            taken = {(r.get("additional_file"), r.get("number")) for r in p41_rows(other)}
            if mine & taken:
                raise ValueError(f"number {sorted(mine & taken)} is also used in {other}")
        os.makedirs(P41_PAPER, exist_ok=True)
        have = {os.path.abspath(p) for v in input.items() for p in (v[1] if isinstance(v[1], list) else [v[1]])}
        seen, caps = set(), []
        for r in rows:
            src = f"{P41}/{r['source']}"
            if os.path.abspath(src) not in have:
                raise ValueError(f"{r['number']}: {r['source']} is not an output of patch 41")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P41}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{P41_PAPER}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 41 (amsH and amsI trees at the two settings)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)

        # the supplementary figure: figure3_16.py's output under its own name, with a caption of its own, because
        # the legend figure3_16.py writes names Figure 3's tables (S17a-c), not patch 41's
        for ext in ("pdf", "png"):
            shutil.copyfile(f"{P41_FIG}/figure_3.{ext}", f"{P41_FIG}/supplementary_figure_s2.{ext}")
        built = {r["tree_key"]: r for r in p41_rows(rules.post_ams_trees_41_collect.output.markers)}
        n_bat = built.get(P41_FIG3_KEY, {}).get("bat_sequences", "NA")
        n_ref = built.get(P41_FIG3_KEY, {}).get("reference_sequences", "NA")
        with open(output.caption, "w") as h:
            h.write(
                "Supplementary Figure S2. Figure 3 with the amsH tree built on the bat sequences of both "
                "settings.\n"
                "Panel A is Figure 3A unchanged. Panel B is the amsH protein tree of patch 41: "
                f"{n_bat} sequences from bat bins and {n_ref} reference sequences, against the "
                "15 bat sequences of Figure 3. A bat bin is a tip when it carries amsH under the main rule "
                "(primary tier of the screens, identity >= 80 % over >= 80 % of the reference, with the filters "
                "of Additional file 17, Table S17e), or at the 60 % tier when its genus is Erwinia, Pantoea, "
                "Lonsdalea, Gibbsiella or Rahnella, or, for any other genus, when it is one of the five bins of "
                "that genus with the highest identity (ties broken by bin name). Each bat label gives the "
                "animal, the bin, the genus, the setting the bin came in under and the animal's diet. "
                "The alignment, the model, the rooting and the bootstrap are Figure 3's. Sources: Additional "
                "file 17, Table S17s (every tip), Table S17t (the bins the sample leaves out, per genus), and "
                "Tables S17u and S17v (bins per genus at the two settings). Figure 3 and Table S17b are "
                "unchanged.\n")
