"""Patch 52 (scripts/csc/post/rules/p52_figure2_merged.smk; Anbu, 2026-12-18): one Figure 2 of three panels for the
journal limit of six figures and tables. Nothing is recomputed:

  A  human-pathogen species by diet (the Figure 2 of patches 32/33/43), drawn again from its figure table S12bk
     (human_combined_33/figure/figure_2_data.tsv, the panel A rows: carriers and animals per species and diet), with
     the drawing code of figure2_32.py: the same species order, the dashed line above the highlighted species, the
     diet colours and the diet legend above the panel;
  B  the share of animals with a plant-pathogen marker by diet (panel A of patch 16's Figure 3) and
  C  the amsH protein tree (panel B of patch 16's Figure 3), both drawn by figure3_16.py's own functions
     (panel_a_data, draw_a, tree_data, draw_b) from the same inputs and settings as rule post_figure3_16.

usage: treeplot_python -I figure2_52.py S12BK SETTINGS_A SETTINGS_3 TREE_DIR OLD_FIGURE3_TSV OUT_DIR

  S12BK            human_combined_33/figure/figure_2_data.tsv
  SETTINGS_A       rule post_human_combined_33_figure's settings (diets [[key, label, colour]], top_species,
                   highlight, panel_a)
  SETTINGS_3       rule post_figure3_16's settings (JSON)
  TREE_DIR         patch 10i's tree folder (PT_TREES)
  OLD_FIGURE3_TSV  figures_16/figure_3.tsv, what the old Figure 3 drew: panels B and C must give the same values

Writes figure_2.png (600 dpi) / .pdf, 180 mm (7.09 in) wide like the old Figure 3, figure_2.tsv (what was drawn) and
figure_2_check.tsv. The step stops when a check fails: a drawn share of panel A that is not S12bk's share_pct, a
highlighted species out of place, or a value of panel B or C that differs from the old Figure 3. The caption is not
written here: renumber_52.py composes it from the captions in the manuscript folder. matplotlib only.
"""
import csv
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


F21 = load("figures_21", "figures_21.py")
F3 = load("figure3_16", "figure3_16.py")
plt = F21.plt_setup()
BLACK = "#000000"


def die(msg):
    sys.exit(f"figure2_52: {msg}")


def label_tex(name):
    """A species name in italics for a tick label (as figure2_32.py)."""
    return "$\\it{" + name.replace(" ", "\\ ") + "}$"


def panel_a_rows(s12bk, st, checks):
    """The species of the old Figure 2 in drawing order, top species first, then the highlighted ones."""
    keys = [d[0] for d in st["diets"]]
    rows = [r for r in F21.read(s12bk) if r["panel"] == "A" and r["row_type"] == "share"]
    if not rows:
        die(f"{s12bk} has no panel A share rows")
    order, by = [], {}
    for r in rows:
        if r["item"] not in by:
            order.append(r["item"])
            by[r["item"]] = {"species": r["item"], "host_group": r["host_group"], "call": r["call"], "diet": {}}
        if r["diet"] not in keys:
            die(f"{s12bk}: diet {r['diet']} is not in the settings diets {keys}")
        carriers, animals = int(r["carriers"]), int(r["animals"])
        share = 100 * carriers / animals if animals else 0.0
        checks.append((f"A: {r['item']} share, {r['diet']} (drawn vs S12bk share_pct)", f"{share:.4g}",
                       r["share_pct"], F21.same(share, r["share_pct"])))
        by[r["item"]]["diet"][r["diet"]] = (carriers, animals)
    n_top = min(int(st["top_species"]), len(order))
    top, extra = order[:n_top], order[n_top:]
    stray = [s for s in extra if s not in st["highlight"]]
    if stray:
        die(f"{s12bk}: species {stray} come after the top {n_top} but are not highlight species {st['highlight']}")
    pa = st["panel_a"]
    off = [s for s in top if (by[s]["host_group"], by[s]["call"]) != (pa["host_group"], pa["call"])
           and s not in st["highlight"]]
    if off:
        die(f"{s12bk}: top species {off} are not {pa['call']} {pa['host_group']} pathogens")
    animals = {}
    for s in order:
        for d, (_c, n) in by[s]["diet"].items():
            if animals.setdefault(d, n) != n:
                die(f"{s12bk}: diet {d} has {animals[d]} and {n} animals in different rows")
    adiets = [d for d in keys if animals.get(d)]
    for s in order:
        miss = [d for d in adiets if d not in by[s]["diet"]]
        if miss:
            die(f"{s12bk}: {s} has no row for diet(s) {miss}")
    return [by[s] for s in top], [by[s] for s in extra], adiets, animals


def draw_a(ax, top, extra, adiets, animals, label, colour):
    """figure2_32.py's panel A, unchanged but for the axes it is drawn on."""
    from matplotlib.patches import Patch
    a_rows, gap = top + extra, (0.8 if extra else 0)
    bh = 0.8 / max(1, len(adiets))
    ypos = []
    for i, r in enumerate(a_rows):
        y = i + (gap if i >= len(top) else 0)
        ypos.append(y)
        for j, d in enumerate(adiets):
            c, n = r["diet"][d]
            ax.barh(y - 0.4 + bh * (j + 0.5), 100 * c / n, height=bh, color=colour[d], edgecolor=BLACK, linewidth=0.3)
    ax.set_yticks(ypos)
    ax.set_yticklabels([label_tex(r["species"]) + ("" if i < len(top) else f" ({r['host_group']}, {r['call']})")
                        for i, r in enumerate(a_rows)])
    ax.set_ylim(max(ypos) + 0.6, -0.6)
    ax.set_xlabel("Animals of the diet carrying the species (%)")
    ax.set_xlim(0, None)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    if extra:
        ax.axhline(len(top) - 0.5 + gap / 2, color="#bdbdbd", lw=0.6, ls=(0, (3, 2)))
    ax.legend(handles=[Patch(facecolor=colour[d], edgecolor=BLACK, linewidth=0.3, label=f"{label[d]} ({animals[d]})")
                       for d in adiets], frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.0),
              ncol=len(adiets), fontsize=6.5, handlelength=1, columnspacing=0.9, borderaxespad=0.3)
    return len(a_rows) + gap


def old_figure3(path):
    return {(r["panel"], r["item"]): r["value"] for r in F21.read(path)}


def main(s12bk, settings_a, settings_3, tree_dir, old3_path, out_dir):
    sa, s3 = json.loads(settings_a), json.loads(settings_3)
    st = {"top_species": 10, "highlight": [], "panel_a": {"host_group": "human", "call": "established"}, **sa}
    label = {d[0]: d[1] for d in st["diets"]}
    colour = {d[0]: d[2] for d in st["diets"]}
    checks, drawn = [], []
    top, extra, adiets, animals = panel_a_rows(s12bk, st, checks)
    b = F3.panel_a_data(s3)
    t = F3.tree_data(s3, tree_dir)

    # panels B and C against what the old Figure 3 drew (figures_16/figure_3.tsv)
    old = old_figure3(old3_path)
    for d, m, x in zip(b["diets"], b["markers_pct"], b["bins_pct"]):
        now, was = f"{m:.1f} / {x:.1f}", old.get(("A", f"{d} markers_pct / bins_pct"), "not in the old Figure 3")
        checks.append((f"B: {d} markers_pct / bins_pct (now vs old Figure 3A)", now, was, now == was))
    now = f"{b['q_markers']:.3g} / {b['q_bins']:.3g}"
    was = old.get(("A", "q markers / q bins"), "not in the old Figure 3")
    checks.append(("B: q markers / q bins (now vs old Figure 3A)", now, was, now == was))
    for k in ("key", "n_bat", "n_ref", "rooting", "model", "criterion"):
        now, was = str(t[k]), old.get(("B", k), "not in the old Figure 3")
        checks.append((f"C: {k} (now vs old Figure 3B)", now, was, now == was))
    now, was = str(len(t["strain_tips"])), old.get(("B", "reference_strain_tips"), "not in the old Figure 3")
    checks.append(("C: reference_strain_tips (now vs old Figure 3B)", now, was, now == was))

    # layout in inches, top to bottom: A (diet legend above it), its axis label, B title + B + its tick labels,
    # C title + C (figure3_16.py's sizes for B and C)
    width = float(s3.get("width_in", 7.09))
    dpi = int(s3.get("dpi", 600))
    n_a = len(top) + len(extra) + (0.8 if extra else 0)
    top_in, h_a, a_ticks, gap = 0.34, (4 + 4.6 * n_a) / 25.4, 0.42, 0.16
    b_title, h_b, b_ticks = 0.34, 1.55, 0.42
    c_title = 0.36
    h_c = F3.TIP_STEP_IN * (len(t["order"]) + 2.6)
    H = top_in + h_a + a_ticks + gap + b_title + h_b + b_ticks + gap + c_title + h_c + 0.05
    y_a = H - top_in - h_a
    y_b = y_a - a_ticks - gap - b_title - h_b
    y_c = 0.05
    fig = plt.figure(figsize=(width, H))
    ax_a = fig.add_axes([0.30, y_a / H, 0.68, h_a / H])
    ax_b = fig.add_axes([0.55 / width, y_b / H, 0.56, h_b / H])
    ax_c = fig.add_axes([0.01, y_c / H, 0.98, h_c / H])
    draw_a(ax_a, top, extra, adiets, animals, label, colour)
    F3.draw_a(ax_b, b)
    F3.draw_b(ax_c, s3, t)
    # panel A's left edge from its species names (as figure2_32.py's layout)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    names = max(x.get_window_extent(r).width for x in ax_a.get_yticklabels())
    left = min(0.45, (names + 14) / fig.bbox.width)
    ax_a.set_position([left, y_a / H, 0.985 - left, h_a / H])
    fig.text(0.005, 1 - 0.05 / H, "A", fontsize=11, fontweight="bold", va="top")
    fig.text(0.005, (y_b + h_b + b_title) / H, "B", fontsize=11, fontweight="bold", va="top")
    fig.text(0.005, (y_c + h_c + c_title) / H, "C", fontsize=11, fontweight="bold", va="top")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    lb = ax_a.get_legend().get_window_extent(r)
    checks.append(("A: the diet legend lies inside the figure", f"{lb.x0:.0f}-{lb.x1:.0f} px, top {lb.y1:.0f}",
                   f"0-{fig.bbox.width:.0f} px, top {fig.bbox.height:.0f}",
                   lb.x0 >= 0 and lb.x1 <= fig.bbox.width and lb.y1 <= fig.bbox.height))
    a_low = min(x.get_window_extent(r).y0 for x in [ax_a.xaxis.label] + ax_a.get_xticklabels() if x.get_text())
    b_high = ax_b.title.get_window_extent(r).y1
    checks.append(("A's axis label lies above B's title", f"{a_low:.0f} px", f"{b_high:.0f} px", a_low > b_high))
    b_low = min(x.get_window_extent(r).y0 for x in ax_b.get_xticklabels() if x.get_text())
    c_high = ax_c.title.get_window_extent(r).y1
    checks.append(("B's tick labels lie above C's title", f"{b_low:.0f} px", f"{c_high:.0f} px", b_low > c_high))

    os.makedirs(out_dir, exist_ok=True)
    rows = [{"check": c, "figure": f, "table": tb, "agree": "yes" if ok else "NO"} for c, f, tb, ok in checks]
    F21.write(f"{out_dir}/figure_2_check.tsv", ["check", "figure", "table", "agree"], rows)
    bad = [x["check"] for x in rows if x["agree"] != "yes"]
    if bad:
        plt.close(fig)
        die(f"checks failed: {bad} (see {out_dir}/figure_2_check.tsv); no figure written")
    fig.savefig(f"{out_dir}/figure_2.png", dpi=dpi)
    fig.savefig(f"{out_dir}/figure_2.pdf", metadata={"CreationDate": None, "Producer": None})
    plt.close(fig)
    for x in top + extra:
        for d in adiets:
            c, n = x["diet"][d]
            drawn.append({"panel": "A", "item": f"{x['species']} {d} carriers / animals", "value": f"{c} / {n}"})
    for d, m, x in zip(b["diets"], b["markers_pct"], b["bins_pct"]):
        drawn.append({"panel": "B", "item": f"{d} markers_pct (bins_pct, not drawn)", "value": f"{m:.1f} ({x:.1f})"})
    drawn.append({"panel": "B", "item": "q markers / q bins", "value": f"{b['q_markers']:.3g} / {b['q_bins']:.3g}"})
    for k in ("key", "n_bat", "n_ref", "rooting", "model", "criterion"):
        drawn.append({"panel": "C", "item": k, "value": t[k]})
    F21.write(f"{out_dir}/figure_2.tsv", ["panel", "item", "value"], drawn)
    print(f"figure 2 (patch 52): A {len(top)} + {len(extra)} species, B {len(b['diets'])} diets, C {t['key']} "
          f"{t['n_bat']} bat + {t['n_ref']} reference tips; {len(rows)} checks -> {out_dir}/figure_2.png / .pdf")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    main(*sys.argv[1:])
