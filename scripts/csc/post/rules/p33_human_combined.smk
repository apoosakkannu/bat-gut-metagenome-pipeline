"""Patch 33: one human-pathogen list, combined from Bartlett et al. 2022's list (patch 26) and the human rows of the
PubMed literature screen (patches 27 and 28), and the whole human-pathogen analysis run on it (Anbu, 2026-12-16;
docs/csc/post/p33_human_combined.md). scripts/csc/post/human_combined_33.py writes the tables; Figure 2 is drawn by
patch 32's figure2_32.py, from the tables of this patch.

Patch 34 (17 December) made two fixes here. The settings reach the shell as {params.settings:q}, not inside single
quotes: the figure title holds an apostrophe (2022's) and the single-quoted line was broken shell. And panel B
printed the exact Kruskal-Wallis q (`exact_q`) instead of "q < 0.001". Patch 43 (17 December, Anbu) drops panel B
from the figure: Figure 2 is panel A alone with a single-panel legend, so `exact_q` is gone with the q it printed;
panel B's values are still written to the figure table (S12bk), and S12bg and S12bk stay supplementary tables.

  post_human_combined_33_tables  the combined species table (S12bf), established and emerging species per animal on
                                 the combined list (S12bg), and S12at, S12au and S12av without their human rows
                                 (S12bh-S12bj, the animal and plant rows unchanged but for the BH q of S12bi and S12bj)
  post_human_combined_33_figure  Figure 2 (one panel, patch 43: the 10 most widespread established species of the
                                 combined list, with Helicobacter mustelae and H. himalayensis below the dashed line)
                                 and its figure table (S12bk, which still holds the per-animal values by diet and the
                                 q from S12bg of the dropped panel B) and check table
  post_human_combined_33         target: S12bf-S12bk numbered (config/csc/post/paper_numbering_patch33.tsv) in
                                 human_combined_33/paper_33/ with captions.tsv

The tables these replace (S12ao, S12ap, S12at, S12au, S12av and S12be; config/csc/post/replaced_tables_patch33.tsv)
are still written by patches 26, 27 and 32, which the steps here read and check against, but make_manuscript_folder.sh
no longer copies them, so the paper holds one human classification. Sorts after p12_, p17_, p21_, p26_, p27_ and
p32_ (P12, P17, P21_DIETS, p21_number, P26, P26_K2DB, P27, P27_SETTINGS, P27_LISTS_*, p27_list_files and
P32_SETTINGS_D are used). Inputs are read only. New files only.
"""
P33 = f"{O}/human_combined_33"
P33_FIG = f"{P33}/figure"
P33_PAPER = f"{P33}/paper_33"
NUMBERING_P33 = "config/csc/post/paper_numbering_patch33.tsv"
P33_TABLES = ["human_pathogens_combined", "human_combined_per_animal", "pathogen_calls_animal_plant",
              "pathogen_calls_species_diet_animal_plant", "pathogen_calls_per_animal_animal_plant"]
P33_SIDE = ["combined_counts", "combined_crosstab", "animal_plant_q_changes", "figure2_species",
            "external_lists_status"]
# Anbu's trial on S12at (16 December 2026) over the 917 human-searched species found on contigs. combined_counts.tsv
# puts the counts of the run beside these; a difference is printed and written, and does not stop the step.
P33_EXPECTED = {"all/all": 917, "established/all": 439, "established/both": 423, "established/list": 15,
                "established/screen": 1, "emerging/all": 132, "emerging/both": 53, "emerging/screen": 45,
                "emerging/list": 34, "counted/all": 571,
                "list-only established with a human row (flagged, screen call differs)": 15}
P33_SETTINGS = json.dumps({**json.loads(P27_SETTINGS), "screen_min_animals": 5,
                           "count_listed_without_screen_row": True, "animal_plant": ["animal", "plant"],
                           "expected_counts": P33_EXPECTED}, separators=(",", ":"))
P33_NUMBERS = {
    "S12at": ("paper_numbering_patch33.tsv", "human_pathogens_combined.tsv"),
    "S12au": ("paper_numbering_patch33.tsv", "pathogen_calls_species_diet_animal_plant.tsv"),
    "S12av": ("paper_numbering_patch33.tsv", "human_combined_per_animal.tsv"),
    "S12be": ("paper_numbering_patch33.tsv", "figure/figure_2_data.tsv"),
}


def p33_figure_settings(_wildcards=None):
    """patch 32's figure settings with this patch's tables: panel A and B on the combined list (host group `human`
    in figure2_species.tsv and S12bg), the two Helicobacter species from the animal and plant rows."""
    p27 = json.loads(P27_SETTINGS)
    num = {k: p21_number(*v) for k, v in P33_NUMBERS.items()}
    return json.dumps({"diets": P21_DIETS, "numbers": num, "min_bp": p27["min_bp"], "main_rule": p27["main_rule"],
                       **P32_SETTINGS_D,
                       "title": "Human-pathogen species of the combined list (established or putative on Bartlett "
                                "et al. 2022's list, or established or emerging in the PubMed literature screen).",
                       "source_labels": {"combined": f"combined list ({num['S12at']})",
                                         "animal_plant": f"animal and plant calls ({num['S12au']})",
                                         "per_animal": f"combined list per animal ({num['S12av']})"}},
                      separators=(",", ":"))


localrules: post_human_combined_33_tables, post_human_combined_33_figure, post_human_combined_33


rule post_human_combined_33_tables:
    """The combined human-pathogen list and its tests, and S12at/S12au/S12av without their human rows."""
    input:
        s12an=f"{P26}/taxa_found.tsv",
        s12at=f"{P27}/pathogen_calls.tsv",
        s12au=f"{P27}/pathogen_calls_species_diet.tsv",
        s12av=f"{P27}/pathogen_calls_per_animal.tsv",
        names=f"{P26_K2DB}/names.dmp",
        nodes=f"{P26_K2DB}/nodes.dmp",
        lists_cfg=P27_LISTS_CFG,
        lists=p27_list_files,
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        script=f"{POST}/human_combined_33.py",
        p27=f"{POST}/pubmed_tables_27.py",
        helper=f"{POST}/pathogen_contigs_12.py",
        p26=f"{POST}/human_pathogen_screen_26.py",
    output:
        [f"{P33}/{n}.tsv" for n in P33_TABLES + P33_SIDE],
    params:
        settings=P33_SETTINGS,
    log:
        f"{PLOGS}/human_combined_33.log",
    shell:
        "python -I {input.script} {input.s12an} {input.s12at} {input.s12au} {input.s12av} {input.names} "
        "{input.nodes} {input.lists_cfg} {P27_LISTS_DIR} {input.p12} {input.p17} {PB} {params.settings:q} "
        "{P33} > {log} 2>&1"


rule post_human_combined_33_figure:
    """Figure 2 on the combined list, every plotted value in figure_2_data.tsv (S12bk) and the check table."""
    input:
        species=f"{P33}/figure2_species.tsv",
        per_animal=f"{P33}/human_combined_per_animal.tsv",
        p12=f"{P12}/by_animal.tsv",
        p17=f"{P17}/taxa_richness_by_animal.tsv",
        labels=expand(f"{PB}/{{s}}/contig_labels.tsv.gz", s=SAMPLES),
        reports=expand(f"{PB}/{{s}}/kraken2/report.txt", s=SAMPLES),
        numbering=NUMBERING_P33,
        script=f"{POST}/figure2_32.py",
        f21=f"{POST}/figures_21.py",
        helper=f"{POST}/pathogen_contigs_12.py",
        p26=f"{POST}/human_pathogen_screen_26.py",
    output:
        [f"{P33_FIG}/figure_2{s}" for s in (".png", ".pdf", "_legend.txt", "_check.tsv", "_data.tsv")],
    params:
        settings=p33_figure_settings,
    log:
        f"{PLOGS}/human_combined_33_figure.log",
    shell:
        "({POST_TOOLS}; treeplot_python -I {input.script} {input.species} {input.species} {input.per_animal} "
        "{input.p12} {input.p17} {PB} {params.settings:q} {P33_FIG}) > {log} 2>&1"


rule post_human_combined_33:
    """S12bf-S12bk numbered and captioned, in the numbering file's order."""
    input:
        tables=[f"{P33}/{n}.tsv" for n in P33_TABLES] + [f"{P33_FIG}/figure_2_data.tsv"],
        figure=f"{P33_FIG}/figure_2.png",
        numbering=NUMBERING_P33,
    output:
        captions=f"{P33_PAPER}/captions.tsv",
    run:
        import glob as _glob
        import shutil

        def _rows(path):
            with open(path, newline="") as h:
                return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))

        rows = _rows(NUMBERING_P33)
        mine = {(r["additional_file"], r["number"]) for r in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P33):
                continue
            dup = mine & {(r.get("additional_file"), r.get("number")) for r in _rows(other)}
            if dup:
                raise ValueError(f"{sorted(dup)} is also numbered in {other}")
        os.makedirs(P33_PAPER, exist_ok=True)
        caps = []
        for r in rows:
            src = f"{P33}/{r['source']}"
            if src not in input.tables:
                raise ValueError(f"{r['number']}: {r['source']} is not a table of patch 33")
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            name = f"Additional_file_{r['additional_file']}_Table_{r['number']}.tsv"
            shutil.copyfile(src, f"{P33_PAPER}/{name}")
            caps.append({"file": name, "label": f"Additional file {r['additional_file']}: Table {r['number']}",
                         "title": r["title"], "source": src,
                         "version": "patch 33 (combined human-pathogen list)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
