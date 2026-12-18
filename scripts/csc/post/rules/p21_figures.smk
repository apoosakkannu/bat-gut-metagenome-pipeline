"""Patch 21: the bin-against-bin ANI of the Gibbsiella quercinecans bins (S12am) and Figures 2, 4, 5 and
Supplementary Figure S1 of the second paper drawn to the legends of 14 Dec (Anbu, 2026-12-14;
docs/csc/post/p21_figures.md). scripts/csc/post/figures_21.py and figure_s1_21.py hold the steps.

  post_gibbsiella_pairs_21  skani triangle on the bins of S12ah (low quality included): ANI and the aligned fraction
                            of both bins of every pair -> figures_21/gibbsiella_quercinecans_bin_pairs.tsv (S12am)
  post_figure2_21           Figure 2 (S12x, S12ae/S12af, S14m with the lens table of S14k/S14l)
  post_figure4_21           Figure 4 (S15n/S15o per animal and per Mb; S15k/S15m drug classes, multidrug and
                            biocide merged)
  post_figure5_21           Figure 5 (S5e-S5g, per Mb of screened contigs, n per diet on the axis)
  post_figure_s1_21         Supplementary Figure S1: patch 10e's script, unchanged, with tick labels that do not overlap;
                            patch 22: by diet (fruit and nectar = plant-eating) and a paper-ready caption
  post_figures_21           target: S12am numbered with config/csc/post/paper_numbering_patch21.tsv (paper_21/ with
                            captions.tsv) and the figures with their legend texts and check tables

Everything is written under post/<set>/figures_21/. Inputs are read only; no earlier output is rewritten. Sorts after
p10_ to p18_ (P12, P14, P16, XB, XEW are used) and before p2_ to p9_ (named by path). The legend texts take the table
numbers from the numbering files (P21_NUMBERS), so a renumbering reaches them.
"""
P21 = f"{O}/figures_21"
P21_PAPER = f"{P21}/paper_21"
NUMBERING_P21 = "config/csc/post/paper_numbering_patch21.tsv"
P21_TG = f"{O}/pathogens_extended/two_groups"
P21_PAIRS = "gibbsiella_quercinecans_bin_pairs"
# skani 0.4 defaults (no preset) with every pair kept (--min-af 0: the default 15 % cut would drop a pair silently).
P21_SKANI_ARGS = "--min-af 0"
# Diet order (plant, insect, meat, fish, blood: the legends' order), labels and colours of Figure 1 (patch 18).
P21_DIETS = [[h["host"], h["label"], h["colour"]] for h in FIGURE1_18["hosts"]]
# Figure 4 B: classes drawn as one row (they must have the same carriers; the step stops otherwise).
P21_MERGE = [[["multidrug", "biocide"], "multidrug and biocide"]]
P21_ABBREV = {"macrolide-lincosamide-streptogramin": "MLS"}


def p21_rows(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def p21_number(numbering, source):
    """The table number of `source` in a numbering file (the legends name tables by these)."""
    hits = [r["number"] for r in p21_rows(f"config/csc/post/{numbering}") if r["source"] == source]
    if len(hits) != 1:
        raise ValueError(f"{numbering}: {len(hits)} rows with source {source}")
    return hits[0]


P21_NUMBERS = {
    "S12x": ("paper_numbering_patch12.tsv", "taxa_contigs.tsv"),
    "S12ae": ("paper_numbering_patch12.tsv", "taxa_per_animal_by_diet.tsv"),
    "S12af": ("paper_numbering_patch12.tsv", "taxa_per_animal_tests.tsv"),
    "S14k": ("paper_numbering_patch14.tsv", "lens_relative_by_diet.tsv"),
    "S14l": ("paper_numbering_patch14.tsv", "lens_diet_tests.tsv"),
    "S14m": ("paper_numbering_patch14.tsv", "vfdb_contigs_by_diet.tsv"),
    "S15k": ("paper_numbering_patch9.tsv", "two_groups/resistance_v3_by_animal_gene.tsv"),
    "S15m": ("paper_numbering_patch9.tsv", "two_groups/resistance_v3_drug_classes.tsv"),
    "S15n": ("paper_numbering_patch9.tsv", "two_groups/resistance_v3_by_diet.tsv"),
    "S15o": ("paper_numbering_patch9.tsv", "two_groups/resistance_v3_diet_test.tsv"),
    "S5e": ("paper_numbering_patch9.tsv", "two_groups/substrate_by_animal.tsv"),
    "S5g": ("paper_numbering_patch9.tsv", "two_groups/substrate_diet_test.tsv"),
}


def p21_settings(*keys, **extra):
    nums = {k: p21_number(*P21_NUMBERS[k]) for k in keys}
    return json.dumps({"diets": P21_DIETS, "numbers": nums, **extra}, separators=(",", ":"))


localrules: post_gibbsiella_pairs_21, post_figure2_21, post_figure4_21, post_figure5_21, post_figure_s1_21, post_figures_21


rule post_gibbsiella_pairs_21:
    """skani ANI and aligned fractions of every pair of the S12ah bins."""
    input:
        s12ah=f"{P16}/{P16_ANI_NAME}.tsv",
        script=f"{POST}/figures_21.py",
    output:
        table=f"{P21}/{P21_PAIRS}.tsv",
        raw=f"{P21}/{P21_PAIRS}.tsv.skani.tsv",
    params:
        args=P21_SKANI_ARGS,
        bins=f"{O}/stage3m_binning/analysis",
    log:
        f"{PLOGS}/gibbsiella_pairs_21.log",
    shell:
        "({POST_TOOLS}; python -I {input.script} pairs {input.s12ah} {PB} {params.bins} '{params.args}' "
        "{output.table}) > {log} 2>&1"


rule post_figure2_21:
    input:
        s12x=f"{P12}/taxa_contigs.tsv",
        by_animal=f"{P12}/by_animal.tsv",
        s12ae=f"{P12}/taxa_per_animal_by_diet.tsv",
        s12af=f"{P12}/taxa_per_animal_tests.tsv",
        contigs=f"{O}/stage3f_virulence_lens/virulence_lens_contigs.tsv",
        samples=P12_SAMPLES_TABLE,
        s14k=f"{P14}/lens_relative_by_diet.tsv",
        s14l=f"{P14}/lens_diet_tests.tsv",
        s14m=f"{P14}/vfdb_contigs_by_diet.tsv",
        script=f"{POST}/figures_21.py",
    output:
        [f"{P21}/figure_2{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv")],
    params:
        settings=lambda wc: p21_settings("S12x", "S12ae", "S12af", "S14k", "S14l", "S14m"),
    log:
        f"{PLOGS}/figure2_21.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} figure2 {input.s12x} {input.by_animal} {input.s12ae} "
        "{input.s12af} {input.contigs} {input.samples} {input.s14k} {input.s14l} {input.s14m} '{params.settings}' "
        "{P21}) > {log} 2>&1"


rule post_figure4_21:
    input:
        per_animal=f"{P21_TG}/resistance_v3_per_mb_by_animal.tsv",
        s15k=f"{P21_TG}/resistance_v3_by_animal_gene.tsv",
        s15m=f"{P21_TG}/resistance_v3_drug_classes.tsv",
        s15n=f"{P21_TG}/resistance_v3_by_diet.tsv",
        s15o=f"{P21_TG}/resistance_v3_diet_test.tsv",
        script=f"{POST}/figures_21.py",
    output:
        [f"{P21}/figure_4{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv")],
    params:
        settings=lambda wc: p21_settings("S15k", "S15m", "S15n", "S15o", merge=P21_MERGE, abbreviations=P21_ABBREV),
    log:
        f"{PLOGS}/figure4_21.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} figure4 {input.per_animal} {input.s15k} {input.s15m} "
        "{input.s15n} {input.s15o} '{params.settings}' {P21}) > {log} 2>&1"


rule post_figure5_21:
    input:
        s5e=f"{P21_TG}/substrate_by_animal.tsv",
        s5g=f"{P21_TG}/substrate_diet_test.tsv",
        script=f"{POST}/figures_21.py",
    output:
        [f"{P21}/figure_5{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv")],
    params:
        settings=lambda wc: p21_settings("S5e", "S5g"),
    log:
        f"{PLOGS}/figure5_21.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} figure5 {input.s5e} {input.s5g} '{params.settings}' "
        "{P21}) > {log} 2>&1"


rule post_figure_s1_21:
    """Patch 10e's Figure 1 (Supplementary Figure S1) redrawn by its own script with the same settings file, by diet."""
    input:
        settings=f"{XEW}/table1_settings.json",
        s1=f"{XEW}/S1_samples.tsv",
        blank_like=f"{XEW}/no_blank_like.tsv",
        figure=f"{XEW}/fig1_sequencing_bins.png",
        script=f"{POST}/figure_s1_21.py",
        drawer=f"{POST}/table1_fig1_10e.py",
        helper=f"{POST}/figures_21.py",
    output:
        png=f"{P21}/supplementary_figure_s1.png",
        pdf=f"{P21}/supplementary_figure_s1.pdf",
        caption=f"{P21}/supplementary_figure_s1_caption.txt",
        check=f"{P21}/supplementary_figure_s1_check.tsv",
    params:
        diets=lambda wc: json.dumps(P21_DIETS, separators=(",", ":")),  # patch 22: by diet, as Figures 2 to 5
    log:
        f"{PLOGS}/figure_s1_21.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.settings} {input.s1} {input.blank_like} "
        "'{params.diets}' {output.png} {output.pdf} {output.caption} {output.check}) > {log} 2>&1"


rule post_figures_21:
    """Patch 21 target: S12am numbered and captioned, and the figures."""
    input:
        table=rules.post_gibbsiella_pairs_21.output.table,
        figures=[rules.post_figure2_21.output, rules.post_figure4_21.output, rules.post_figure5_21.output,
                 rules.post_figure_s1_21.output],
        numbering=NUMBERING_P21,
    output:
        captions=f"{P21_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = p21_rows(NUMBERING_P21)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P21):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in p21_rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P21_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P21}/{r['source']}"
            if src != input.table:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 21")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P21_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src, "version": "patch 21 (Gibbsiella bin pairs)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
