"""Patch 16 (second part): Methods tables and Figure 3 of the second paper (Anbu, 2026-12-14;
docs/csc/post/p16b_methods_figures.md).

  post_contig_size_16          S18i / S18j: Mb of screened contigs (bacterial and unclassified >= 500 bp) and of the
                               whole assembly per animal and diet, Kruskal-Wallis between the diets in the three
                               animal sets (methods_16.py sizes)
  post_statistical_tests_16    S18h: the tests behind each numbered table, counted from the tables
                               (methods_16.py tests, config/csc/post/statistical_tests_16.tsv)
  post_figure3_16              Figure 3 in black and grey: A = figure4_plant.py's panel, B = patch 10i's amsH tree
                               drawn again (figure3_16.py)
  post_methods_figures_16      target: S18h-j numbered with config/csc/post/paper_numbering_patch16b.tsv and copied to
                               post/<set>/methods_16/paper_16b/ with captions.tsv, and Figure 3

Sorts after p16_ (P16 is used) and p10h_ / p10i_ / p12_ / p14_; before p1_ to p9_, so the CSC tables of
p9_pathogen_extension.smk are named by path. Inputs are read only. New files only.
"""
P16B = f"{O}/methods_16"
P16B_PAPER = f"{P16B}/paper_16b"
P16B_FIG = f"{O}/figures_16"
NUMBERING_P16B = "config/csc/post/paper_numbering_patch16b.tsv"
P16B_TESTS = "config/csc/post/statistical_tests_16.tsv"
P16B_TWO_GROUPS = f"{O}/pathogens_extended/two_groups"


def p16b_rows(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def p16b_versions(path="config/csc/tool_modules.tsv"):
    v = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 3:
            continue
        v[f[0]] = f[2]
    return v


# Figure 3 (Anbu, 14 Dec): the tree of panel B is figure4_plant.py's (amsH); 15 bat and 35 reference sequences are
# what the text says (a different count is printed as a warning). Overridable in the runtime configuration.
P16B_FIG3 = {
    "tree_key": "plant_pathogen__amsH",
    "expect_bat": 15,
    "expect_ref": 35,
    "reference_strain": "GCF_054780415.1",
    "bins_set": "all animals with analysed bins",
    "width_in": 7.09,
    "dpi": 600,
}
P16B_FIG3.update(config.get("figure3_16") or {})

localrules: post_contig_size_16, post_statistical_tests_16, post_figure3_16, post_methods_figures_16


rule post_contig_size_16:
    """Mb of screened contigs and of the assembly per animal and diet, with the diet tests."""
    input:
        by_animal=f"{P12}/by_animal.tsv",
        samples=P12_SAMPLES_TABLE,
        summaries=expand(f"{PB}/{{s}}/summary.tsv", s=SAMPLES),
        script=f"{POST}/methods_16.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/relative_14.py"],
    output:
        [f"{P16B}/contig_size_{n}.tsv" for n in ("by_animal", "by_diet", "tests")],
    params:
        settings=P12_SETTINGS,
    log:
        f"{PLOGS}/contig_size_16.log",
    shell:
        "python -I {input.script} sizes {input.by_animal} {input.samples} {PB} '{params.settings}' {P16B} > {log} 2>&1"


rule post_statistical_tests_16:
    """One row per numbered table and animal set: test, measure, number of tests, correction family, diets."""
    input:
        conf=P16B_TESTS,
        sources=[f"{O}/{r['source']}" for r in p16b_rows(P16B_TESTS)],
        script=f"{POST}/methods_16.py",
        helpers=[f"{POST}/pathogen_contigs_12.py", f"{POST}/relative_14.py"],
    output:
        f"{P16B}/statistical_tests.tsv",
    log:
        f"{PLOGS}/statistical_tests_16.log",
    shell:
        "python -I {input.script} tests {input.conf} {O} {output} > {log} 2>&1"


rule post_figure3_16:
    """Figure 3, black and grey: panel A of figure4_plant.py and patch 10i's tree, with its legend text."""
    input:
        s16a=f"{PD}/by_diet.tsv",
        s16b=f"{PD}/tests.tsv",
        plant_bins_by_diet=f"{P16B_TWO_GROUPS}/plant_bins_by_diet.tsv",
        plant_bins_diet_test=f"{P16B_TWO_GROUPS}/plant_bins_diet_test.tsv",
        trees=rules.post_plant_trees_10i_figures.output.listing,
        markers=f"{PT}/markers.tsv",
        hits=f"{PT}/bat_hits.tsv",
        copies=f"{PT}/reference_copies.tsv",
        script=f"{POST}/figure3_16.py",
        helper=f"{POST}/plant_tree_figure_10i.py",
    output:
        [f"{P16B_FIG}/figure_3{s}.{e}" for s in ("", "b") for e in ("pdf", "png")],
        legend=f"{P16B_FIG}/figure_3_legend.txt",
        listing=f"{P16B_FIG}/figure_3.tsv",
    params:
        settings=lambda w, input: json.dumps(
            {**P16B_FIG3, "s16a": input.s16a, "s16b": input.s16b, "plant_bins_by_diet": input.plant_bins_by_diet,
             "plant_bins_diet_test": input.plant_bins_diet_test, "markers": input.markers, "bat_hits": input.hits,
             "reference_copies": input.copies, "outgroup_genera": PT_SETTINGS["outgroup_genera"],
             "bootstrap": PT_SETTINGS["bootstrap"],
             "software": {k: p16b_versions().get(k, "NA") for k in ("mafft", "iqtree3")}}, separators=(",", ":")),
    log:
        f"{PLOGS}/figure3_16.log",
    shell:
        "({POST_TOOLS}; mkdir -p {P16B_FIG}; treeplot_python -I {input.script} '{params.settings}' {PT_TREES} "
        "{P16B_FIG}) > {log} 2>&1"


rule post_methods_figures_16:
    """S18h-j numbered and captioned, in the numbering file's order, and Figure 3."""
    input:
        tables=[f"{P16B}/statistical_tests.tsv"] + [f"{P16B}/contig_size_{n}.tsv" for n in ("by_animal", "by_diet",
                                                                                          "tests")],
        figure=rules.post_figure3_16.output,
        numbering=NUMBERING_P16B,
    output:
        captions=f"{P16B_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p16b_rows(NUMBERING_P16B)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P16B):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in p16b_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P16B_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P16B}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of this step")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P16B_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 16 (Methods tables)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
