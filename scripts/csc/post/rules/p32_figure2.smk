"""Patch 32: Figure 2 of the second paper redrawn for the new human-pathogen screen of patches 27 and 28 (Anbu,
2026-12-16; docs/csc/post/p32_figure2.md). scripts/csc/post/figure2_32.py draws it.

Patch 34 (17 December) passes the settings as {params.settings:q} here too: the title of patch 33's figure holds an
apostrophe (2022's), and these settings share P32_SETTINGS_D with it.

  post_figure2_32_draw   Figure 2 (A: the most widespread species called established human pathogens in S12au, as
                         the share of the animals of each diet, with Helicobacter mustelae and H. himalayensis below;
                         B: established and emerging human-pathogen species per animal by diet as box plots, q from
                         S12av), figure_2_data.tsv with every plotted value, figure_2_check.tsv and a draft legend
  post_figure2_32        target: figure_2_data.tsv numbered S12be (config/csc/post/paper_numbering_patch32.tsv) in
                         figures_32/paper_32/ with captions.tsv

Everything is written under post/<set>/figures_32/. Figure 2 of patch 21 (figures_21/figure_2.*) is left where it is;
make_manuscript_folder.sh now takes Figure 2 from figures_32/. Sorts after p12_, p17_, p18_ (Figure 1's diet colours),
p21_ (p21_number) and p27_. Inputs are read only.
"""
P32 = f"{O}/figures_32"
P32_PAPER = f"{P32}/paper_32"
NUMBERING_P32 = "config/csc/post/paper_numbering_patch32.tsv"
P32_NUMBERS = {
    "S12at": ("paper_numbering_patch27.tsv", "pathogen_calls.tsv"),
    "S12au": ("paper_numbering_patch27.tsv", "pathogen_calls_species_diet.tsv"),
    "S12av": ("paper_numbering_patch27.tsv", "pathogen_calls_per_animal.tsv"),
    "S12be": ("paper_numbering_patch32.tsv", "figure_2_data.tsv"),
}
# Panel A: the 10 most widespread established human pathogens, then the two Helicobacter species (animal calls) for
# comparison. Panel B: established and emerging human pathogens per animal, all animals, q_bh_asymptotic of S12av.
# The presence settings are patch 27's (P27_SETTINGS), so the recomputed per-animal values are S12av's.
P32_SETTINGS_D = {"top_species": 10, "highlight": ["Helicobacter mustelae", "Helicobacter himalayensis"],
                  "panel_a": {"host_group": "human", "call": "established"},
                  "panel_b": {"host_group": "human", "calls": ["established", "emerging"]},
                  "animal_set": "all", "q_column": "q_bh_asymptotic"}
P32_SETTINGS_D.update(config.get("figure2_32") or {})


def p32_settings(_wildcards=None):
    p27 = json.loads(P27_SETTINGS)
    return json.dumps({"diets": P21_DIETS, "numbers": {k: p21_number(*v) for k, v in P32_NUMBERS.items()},
                       "min_bp": p27["min_bp"], "main_rule": p27["main_rule"], **P32_SETTINGS_D},
                      separators=(",", ":"))


localrules: post_figure2_32_draw, post_figure2_32


rule post_figure2_32_draw:
    """Figure 2 on the human-pathogen screen, every plotted value in figure_2_data.tsv (S12be)."""
    input:
        s12at=f"{P27}/pathogen_calls.tsv",
        s12au=f"{P27}/pathogen_calls_species_diet.tsv",
        s12av=f"{P27}/pathogen_calls_per_animal.tsv",
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        numbering=NUMBERING_P32,
        script=f"{POST}/figure2_32.py",
        f21=f"{POST}/figures_21.py",
        helper=f"{POST}/pathogen_contigs_12.py",
        p26=f"{POST}/human_pathogen_screen_26.py",
    output:
        [f"{P32}/figure_2{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv", "_data.tsv")],
    params:
        settings=p32_settings,
    log:
        f"{PLOGS}/figure2_32.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.s12at} {input.s12au} {input.s12av} {input.p12} "
        "{input.p17} {PB} {params.settings:q} {P32}) > {log} 2>&1"


rule post_figure2_32:
    """S12be numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P32}/figure_2_data.tsv"],
        figure=f"{P32}/figure_2.png",
        numbering=NUMBERING_P32,
    output:
        captions=f"{P32_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P32)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P32):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P32_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P32}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 32")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P32_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 32 (Figure 2 on the human-pathogen screen)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
