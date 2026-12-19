"""Patch 55 (Anbu, 2026-12-19): the three-panel Figure 2 of patches 52/53 split in two for the journal's page size.

  Figure 2  panels a and b of patch 53's Figure 2 (human-pathogen species by diet; animals with a plant-pathogen
            marker by diet), panel letters in lower case
  Figure 3  panel c of patch 53's Figure 2 alone: the amsH protein tree (no panel letter, one panel)

Nothing is recomputed. The drawing functions, inputs, settings and checks are those of figure2_52.py / figure2_53.py
(the same checks against S12bk and the old Figure 3 stop the step when a value differs). Sizes: both 180 mm
(7.09 in) wide; Figure 2 about 135 mm tall, Figure 3 as tall as its tips need.

usage: treeplot_python -I figure2_55.py S12BK SETTINGS_A SETTINGS_3 TREE_DIR OLD_FIGURE3_TSV OUT_DIR
       (the arguments of figure2_53.py)

Writes OUT_DIR/figure_2.png / .pdf / .tsv / _check.tsv / _legend.txt and OUT_DIR/figure_3.png / .pdf / .tsv /
_check.tsv / _legend.txt. Panel letters are bold lower case (a, b). matplotlib only.
"""
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("figure2_53", os.path.join(HERE, "figure2_53.py"))
F53 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F53)
F52 = F53.F52
F3, F21, plt = F52.F3, F52.F21, F52.plt
LETTER_PT = 10


def die(msg):
    sys.exit(f"figure2_55: {msg}")


def legends(s12bk, settings_a, settings_3, tree_dir, marker):
    """Figure 2's and Figure 3's legend text from patch 53's legend (same numbers, same checks)."""
    lines = F53.legend(s12bk, settings_a, settings_3, tree_dir).splitlines()
    if len(lines) != 5 or [x[:4] for x in lines[1:4]] != ["(A) ", "(B) ", "(C) "]:
        die(f"patch 53's legend has an unexpected shape ({len(lines)} lines)")
    fig2 = ("Figure 2. Pathogens and plant-pathogen markers by diet.\n"
            f"a) {lines[1][4:]}\nb) {lines[2][4:]}\n{lines[4]}\n")
    fig3 = f"Figure 3. Protein tree of the plant-pathogen marker {marker}.\n{lines[3][4:]}\n"
    return fig2, fig3


def main(s12bk, settings_a, settings_3, tree_dir, old3_path, out_dir):
    sa, s3 = json.loads(settings_a), json.loads(settings_3)
    st = {"top_species": 10, "highlight": [], "panel_a": {"host_group": "human", "call": "established"}, **sa}
    label = {d[0]: d[1] for d in st["diets"]}
    colour = {d[0]: d[2] for d in st["diets"]}
    checks2, checks3 = [], []
    top, extra, adiets, animals = F52.panel_a_rows(s12bk, st, checks2)  # patch 53's wording of the host group
    b = F3.panel_a_data(s3)
    t = F3.tree_data(s3, tree_dir)

    old = F52.old_figure3(old3_path)
    for d, m, x in zip(b["diets"], b["markers_pct"], b["bins_pct"]):
        now, was = f"{m:.1f} / {x:.1f}", old.get(("A", f"{d} markers_pct / bins_pct"), "not in the old Figure 3")
        checks2.append((f"b: {d} markers_pct / bins_pct (now vs old Figure 3A)", now, was, now == was))
    now = f"{b['q_markers']:.3g} / {b['q_bins']:.3g}"
    was = old.get(("A", "q markers / q bins"), "not in the old Figure 3")
    checks2.append(("b: q markers / q bins (now vs old Figure 3A)", now, was, now == was))
    for k in ("key", "n_bat", "n_ref", "rooting", "model", "criterion"):
        now, was = str(t[k]), old.get(("B", k), "not in the old Figure 3")
        checks3.append((f"tree: {k} (now vs old Figure 3B)", now, was, now == was))
    now, was = str(len(t["strain_tips"])), old.get(("B", "reference_strain_tips"), "not in the old Figure 3")
    checks3.append(("tree: reference_strain_tips (now vs old Figure 3B)", now, was, now == was))

    width = float(s3.get("width_in", 7.09))
    dpi = int(s3.get("dpi", 600))
    os.makedirs(out_dir, exist_ok=True)

    # ---- Figure 2: a over b (inches, top to bottom: a's diet legend, a, its axis label, b title, b, b tick labels)
    n_a = len(top) + len(extra) + (0.8 if extra else 0)
    top_in, h_a, a_ticks, gap = 0.34, (4 + 4.6 * n_a) / 25.4, 0.42, 0.16
    b_title, h_b, b_ticks = 0.34, 1.55, 0.42
    H = top_in + h_a + a_ticks + gap + b_title + h_b + b_ticks + 0.05
    y_a = H - top_in - h_a
    y_b = y_a - a_ticks - gap - b_title - h_b
    fig = plt.figure(figsize=(width, H))
    ax_a = fig.add_axes([0.30, y_a / H, 0.68, h_a / H])
    ax_b = fig.add_axes([0.55 / width, y_b / H, 0.56, h_b / H])
    F52.draw_a(ax_a, top, extra, adiets, animals, label, colour)
    F3.draw_a(ax_b, b)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    names = max(x.get_window_extent(r).width for x in ax_a.get_yticklabels())
    left = min(0.45, (names + 14) / fig.bbox.width)
    ax_a.set_position([left, y_a / H, 0.985 - left, h_a / H])
    fig.text(0.005, 1 - 0.05 / H, "a", fontsize=LETTER_PT, fontweight="bold", va="top")
    fig.text(0.005, (y_b + h_b + b_title) / H, "b", fontsize=LETTER_PT, fontweight="bold", va="top")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    lb = ax_a.get_legend().get_window_extent(r)
    checks2.append(("a: the diet legend lies inside the figure", f"{lb.x0:.0f}-{lb.x1:.0f} px, top {lb.y1:.0f}",
                    f"0-{fig.bbox.width:.0f} px, top {fig.bbox.height:.0f}",
                    lb.x0 >= 0 and lb.x1 <= fig.bbox.width and lb.y1 <= fig.bbox.height))
    a_low = min(x.get_window_extent(r).y0 for x in [ax_a.xaxis.label] + ax_a.get_xticklabels() if x.get_text())
    b_high = ax_b.title.get_window_extent(r).y1
    checks2.append(("a's axis label lies above b's title", f"{a_low:.0f} px", f"{b_high:.0f} px", a_low > b_high))
    b_low = min(x.get_window_extent(r).y0 for x in ax_b.get_xticklabels() if x.get_text())
    checks2.append(("b's tick labels lie inside the figure", f"{b_low:.0f} px", "0 px", b_low >= 0))
    rows2 = [{"check": c, "figure": f, "table": tb, "agree": "yes" if ok else "NO"} for c, f, tb, ok in checks2]
    bad2 = [x["check"] for x in rows2 if x["agree"] != "yes"]

    # ---- Figure 3: the tree alone (inches: tree title, tree)
    c_title = 0.36
    h_c = F3.TIP_STEP_IN * (len(t["order"]) + 2.6)
    H3 = 0.05 + h_c + c_title + 0.05
    fig3 = plt.figure(figsize=(width, H3))
    ax_c = fig3.add_axes([0.01, 0.05 / H3, 0.98, h_c / H3])
    F3.draw_b(ax_c, s3, t)
    fig3.canvas.draw()
    r3 = fig3.canvas.get_renderer()
    th = ax_c.title.get_window_extent(r3).y1
    checks3.append(("tree: the title lies inside the figure", f"{th:.0f} px", f"{fig3.bbox.height:.0f} px",
                    th <= fig3.bbox.height))
    rows3 = [{"check": c, "figure": f, "table": tb, "agree": "yes" if ok else "NO"} for c, f, tb, ok in checks3]
    bad3 = [x["check"] for x in rows3 if x["agree"] != "yes"]

    F21.write(f"{out_dir}/figure_2_check.tsv", ["check", "figure", "table", "agree"], rows2)
    F21.write(f"{out_dir}/figure_3_check.tsv", ["check", "figure", "table", "agree"], rows3)
    if bad2 or bad3:
        plt.close("all")
        die(f"checks failed: {bad2 + bad3} (see {out_dir}/figure_2_check.tsv and figure_3_check.tsv); no figure written")
    fig.savefig(f"{out_dir}/figure_2.png", dpi=dpi)
    fig.savefig(f"{out_dir}/figure_2.pdf", metadata={"CreationDate": None, "Producer": None})
    fig3.savefig(f"{out_dir}/figure_3.png", dpi=dpi)
    fig3.savefig(f"{out_dir}/figure_3.pdf", metadata={"CreationDate": None, "Producer": None})
    plt.close("all")

    drawn2, drawn3 = [], []
    for x in top + extra:
        for d in adiets:
            c, n = x["diet"][d]
            drawn2.append({"panel": "a", "item": f"{x['species']} {d} carriers / animals", "value": f"{c} / {n}"})
    for d, m, x in zip(b["diets"], b["markers_pct"], b["bins_pct"]):
        drawn2.append({"panel": "b", "item": f"{d} markers_pct (bins_pct, not drawn)", "value": f"{m:.1f} ({x:.1f})"})
    drawn2.append({"panel": "b", "item": "q markers / q bins", "value": f"{b['q_markers']:.3g} / {b['q_bins']:.3g}"})
    for k in ("key", "n_bat", "n_ref", "rooting", "model", "criterion"):
        drawn3.append({"panel": "tree", "item": k, "value": t[k]})
    F21.write(f"{out_dir}/figure_2.tsv", ["panel", "item", "value"], drawn2)
    F21.write(f"{out_dir}/figure_3.tsv", ["panel", "item", "value"], drawn3)
    leg2, leg3 = legends(s12bk, settings_a, settings_3, tree_dir, t["row"]["marker"])
    with open(f"{out_dir}/figure_2_legend.txt", "w", encoding="utf-8") as h:
        h.write(leg2)
    with open(f"{out_dir}/figure_3_legend.txt", "w", encoding="utf-8") as h:
        h.write(leg3)
    print(f"figure 2 (a: {len(top)} + {len(extra)} species, b: {len(b['diets'])} diets) and figure 3 ({t['key']} "
          f"{t['n_bat']} bat + {t['n_ref']} reference tips); {len(rows2) + len(rows3)} checks -> {out_dir}")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
