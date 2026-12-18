"""Patch 53 (scripts/csc/post/rules/p53_figure2_legend.smk; Anbu, 2026-12-18): patch 52's three-panel Figure 2 with
its legend, drawn from the S12bk that is already there.

figure2_52.py draws the figure unchanged (same inputs, same checks against S12bk and the old Figure 3), with one
difference in panel A: a highlighted species' host group is written `veterinary` instead of `animal` beside its name,
as in the legend. This script then writes figure_2_legend.txt, the caption renumber_53.py puts into the manuscript
folder. The legend describes what is drawn and nothing else: (A) the bar chart of the most widespread species (the
per-animal box plots of the old Figure 2B are not drawn since patch 43), (B) the marker bars coloured by diet (the
bin bars of the old Figure 3A are not drawn), (C) the tree. It names numbered tables only, never a column, setting or
file name, and every count and q in it is read from the same inputs the figure is drawn from.

usage: treeplot_python -I figure2_53.py S12BK SETTINGS_A SETTINGS_3 TREE_DIR OLD_FIGURE3_TSV OUT_DIR
       (the arguments of figure2_52.py)

Writes figure_2.png / .pdf / .tsv, figure_2_check.tsv (figure2_52.py) and figure_2_legend.txt. matplotlib only.
"""
import importlib.util
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("figure2_52", os.path.join(HERE, "figure2_52.py"))
F52 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F52)
F3 = F52.F3

HOST_WORD = {"animal": "veterinary"}
TITLE = "Figure 2. Pathogens and plant-pathogen markers by diet."
# words that must never reach the legend (internal column, setting and file names)
INTERNAL = re.compile(r"q_bh|animals_with_marker_pct|animal set|tier primary|marker set|\bpanel\b|\.contree|"
                      r"plant_pathogen|amsH\.|asymptotic")


def die(msg):
    sys.exit(f"figure2_53: {msg}")


_rows = F52.panel_a_rows


def panel_a_rows(s12bk, st, checks):
    """figure2_52.py's rows, a highlighted species' host group in the legend's word (after its checks)."""
    top, extra, adiets, animals = _rows(s12bk, st, checks)
    for r in extra:
        r["host_group"] = HOST_WORD.get(r["host_group"], r["host_group"])
    return top, extra, adiets, animals


F52.panel_a_rows = panel_a_rows


def and_list(xs):
    return xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]


def legend(s12bk, settings_a, settings_3, tree_dir):
    sa, s3 = json.loads(settings_a), json.loads(settings_3)
    st = {"top_species": 10, "highlight": [], "panel_a": {"host_group": "human", "call": "established"}, **sa}
    label = {d[0]: d[1] for d in st["diets"]}
    top, extra, adiets, animals = panel_a_rows(s12bk, st, [])
    b = F3.panel_a_data(s3)
    t = F3.tree_data(s3, tree_dir)
    pa = st["panel_a"]
    hl = and_list([f"{r['species']} ({r['host_group']}, {r['call']})" for r in extra]) if extra else ""
    diets_a = and_list([f"{label[d].lower()} {animals[d]}" for d in adiets])
    diets_b = and_list([f"{label.get(d, d).lower()} {b['n_markers'].get(d, 0)}" for d in b["diets"]])
    strain = sorted(t["strain_tips"])
    strain_org = t["ref_by"][strain[0]]["organism"] if strain else "NA"
    sw = s3.get("software", {})
    a_text = (f"Share of the animals of each diet carrying each of the {len(top)} species called {pa['call']} "
              f"{pa['host_group']} pathogens on the combined list that are found in the most animals"
              + (f"; below the dashed line, for comparison, {hl}" if extra else "") + ". "
              f"Bars are coloured by diet ({sum(animals[d] for d in adiets)} animals: {diets_a}). Species and calls: "
              f"Additional file 12, Table S12bf (human) and Table S12bh (veterinary); carrier animals of the veterinary "
              f"species per diet: Table S12bi; every plotted value: Table S12bk.")
    b_text = (f"Share of the animals of each diet with at least one plant-pathogen marker (identity >= 80 % over "
              f">= 80 % of the reference) on bacterial and unclassified contigs of at least 500 bp; bars coloured by "
              f"diet ({b['animals_markers']} animals: {diets_b}). q: Kruskal-Wallis test of the markers per animal "
              f"between the diets, Benjamini-Hochberg corrected ({b['q_markers']:.2g}). Sources: Additional file 16, "
              f"Table S16a (shares) and Table S16b (test).")
    c_text = (f"Maximum-likelihood protein tree of {t['row']['marker']}: {t['n_bat']} sequences from bat bins (bold "
              f"type, filled black circle) and {t['n_ref']} reference sequences (grey type); the open circle marks the "
              f"reference strain {strain_org} ({s3['reference_strain']}). Bat labels give the animal, the bin and its "
              f"GTDB-Tk species; reference labels the organism and genome accession. Proteins were aligned with MAFFT "
              f"{sw.get('mafft', 'NA')} and the tree was inferred with IQ-TREE {sw.get('iqtree3', 'NA')}; ModelFinder "
              f"chose {t['model']} ({t['criterion']}). Node labels are support from {int(s3['bootstrap']):,} "
              f"ultrafast bootstrap replicates (a value that would overlap another is not drawn). The tree is "
              f"{F3.root_text(s3, t)}. Scale bar: substitutions per site. Sources: Additional file 17, Table S17b (the "
              f"tree), Table S17a (nearest reference of each bat sequence) and Table S17c (reference genomes).")
    text = (f"{TITLE}\n(A) {a_text}\n(B) {b_text}\n(C) {c_text}\n"
            "Fruit- and nectar-eating bats are counted as plant-eating.\n")
    bad = sorted({m.group(0) for m in INTERNAL.finditer(text)})
    if bad:
        die(f"the legend holds internal names {bad}")
    letters = re.findall(r"\(([A-Z])\)", text)
    if letters != ["A", "B", "C"]:
        die(f"the legend's panel letters are {letters}, not A, B, C")
    return text


def main(s12bk, settings_a, settings_3, tree_dir, old3_path, out_dir):
    text = legend(s12bk, settings_a, settings_3, tree_dir)
    F52.main(s12bk, settings_a, settings_3, tree_dir, old3_path, out_dir)
    with open(f"{out_dir}/figure_2_legend.txt", "w", encoding="utf-8") as h:
        h.write(text)
    print(f"legend -> {out_dir}/figure_2_legend.txt")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
