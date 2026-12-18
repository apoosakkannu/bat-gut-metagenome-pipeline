"""Patch 36 (scripts/csc/post/rules/p36_figure5.smk; Anbu, 2026-12-17): Figure 5 of the second paper (diet-related
function) with its 13 substrate-family panels grouped by four categories, one heading per category, in the Methods
order. No new analysis: the same tables (S5e per animal, S5g q), the same diets, colours, points (each panel keeps its
patch 21 jitter seed), median bars, q and y axis (marker genes per Mb of screened contigs) as patch 21's Figure 5.

usage:
  figure5_36.py S5E S5G SETTINGS OUT_DIR

SETTINGS (JSON): diets [[key, label, colour], ...] in axis order; numbers {S5e, S5g}; categories
[[heading, [[family_id, panel name], ...]], ...] in drawing order. Every family of S5e must be in exactly one category
and every family of a category must be in S5e (the step stops otherwise); the check table holds one row per family
(drawn once) besides patch 21's checks (same animals in every family, an S5g all_animals row for every family) and the
tick label overlap rows. Writes figure_5.png (600 dpi), .pdf (170 mm wide), figure_5_legend.txt and
figure_5_check.tsv. The helpers (strip, save, qtext, tick) are figures_21.py's, unchanged.
"""
import importlib.util
import json
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))

_spec = importlib.util.spec_from_file_location("figures_21", os.path.join(HERE, "figures_21.py"))
F21 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F21)
read, die, qtext, tick, strip, save, MM, WIDTH, INK = (F21.read, F21.die, F21.qtext, F21.tick, F21.strip, F21.save,
                                                     F21.MM, F21.WIDTH, F21.INK)
COLS = 4
WORDS = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six"}
SEED = 51  # patch 21: panel k of S5e's order drew its points with seed 51 + k


def die36(msg):
    sys.exit(f"figure5_36: {msg}")


def figure5(s5e, s5g, settings, out_dir):
    st = json.loads(settings)
    keys, label, colour = F21.diet_settings(st)
    num = st["numbers"]
    cats = st["categories"]
    rows = read(s5e)
    q = {r["family_id"]: r for r in read(s5g) if r["scope"] == "all_animals"}
    s5e_order = list(dict.fromkeys(r["family_id"] for r in rows))
    other = sorted({r["diet"] for r in rows} - set(keys))
    if other:
        die36(f"diets {other} of {s5e} are not in settings diets")

    # every S5e family in exactly one category, every category family in S5e
    listed = [f for _, fams in cats for f, _ in fams]
    twice = sorted({f for f in listed if listed.count(f) > 1})
    missing = [f for f in s5e_order if f not in listed]
    unknown = [f for f in listed if f not in s5e_order]
    if twice or missing or unknown:
        die36(f"categories do not cover the families of {s5e} once each: in two categories {twice}, "
              f"in no category {missing}, not in S5e {unknown}")
    name = {f: n for _, fams in cats for f, n in fams}
    order = listed

    animals = {f: {r["sample"]: r["diet"] for r in rows if r["family_id"] == f} for f in order}
    first = animals[order[0]] if order else {}
    checks = [(f"same animals as {order[0]}: {f}", len(animals[f]), len(first), animals[f] == first) for f in order[1:]]
    checks += [(f"S5g row (all_animals) for {f}", "", "", f in q) for f in order]
    n = {d: sum(1 for s in first if first[s] == d) for d in keys}
    shown = [d for d in keys if n[d]]

    plt = F21.plt_setup()
    nrow = [max(1, -(-len(fams) // COLS)) for _, fams in cats]  # panel rows per category
    heights = []
    for k in nrow:
        heights += [0.13] + [1] * k  # a heading row, then the panel rows
    fig = plt.figure(figsize=(WIDTH, (48 * sum(nrow) + 7 * len(cats)) * MM))
    gs = fig.add_gridspec(len(heights), COLS, height_ratios=heights)
    drawn, spare, r0 = [], [], 0
    for (heading, fams), k in zip(cats, nrow):
        hx = fig.add_subplot(gs[r0, :])
        hx.axis("off")
        hx.set_label(f"heading {heading}")
        hx.text(0, 0, heading, transform=hx.transAxes, ha="left", va="bottom", fontsize=7.5, fontweight="bold",
                color=INK)
        hx.plot([0, 1], [-0.05, -0.05], transform=hx.transAxes, color=INK, lw=0.5, clip_on=False)
        for i in range(k * COLS):
            ax = fig.add_subplot(gs[r0 + 1 + i // COLS, i % COLS])
            if i < len(fams):
                f = fams[i][0]
                ax.set_label(f)
                g = [(tick(label[d].split("-")[0], n[d]),
                      [float(r["genes_per_mb"]) for r in rows if r["family_id"] == f and r["diet"] == d])
                     for d in shown]
                strip(ax, g, [colour[d] for d in shown], seed=SEED + s5e_order.index(f), size=5)
                title = "\n".join(textwrap.wrap(name[f], 24))
                ax.set_title(f"{title}\n{qtext(q.get(f, {}).get('q_BH'))}", fontsize=6.5)
                ax.tick_params(axis="x", labelsize=5.5)
                ax.tick_params(axis="y", labelsize=6)
                ax.set_ylim(bottom=0)
                drawn.append(f)
            else:
                ax.axis("off")
                ax.set_label("empty")
                spare.append(ax)
        r0 += 1 + k
    checks += [(f"family drawn once: {f}", drawn.count(f), 1, drawn.count(f) == 1) for f in s5e_order]
    checks.append(("panels drawn = families of S5e", len(drawn), len(s5e_order), len(drawn) == len(s5e_order)))
    if spare:  # the diet key in the first free panel slot
        key = spare[0]
        key.set_label("key")
        for d in shown:
            key.scatter([], [], color=colour[d], s=14, label=f"{label[d]} ({n[d]})")
        key.plot([], [], color=INK, lw=1.4, label="median")
        key.legend(frameon=False, loc="center", fontsize=6.5)
    fig.supylabel("Marker genes per Mb of screened contigs", fontsize=7)

    groups = " ".join(f"{h}: {', '.join(n[0].lower() + n[1:] for _, n in fams)}." for h, fams in cats)
    legend = f"""Figure 5. Diet-related function. Marker genes of the {len(order)} substrate families per Mb of \
screened contigs in the five diets (points are animals, the bar is the median; q from the Kruskal-Wallis test between \
the five diets with Benjamini-Hochberg correction; Supplementary Tables {num['S5e']} to {num['S5g']}); the diets hold \
{F21.n_text(shown, label, n)} animals ({sum(n.values())}). The panels are grouped in {WORDS.get(len(cats), len(cats))} categories. {groups}"""
    save(fig, out_dir, "figure_5", legend, checks, lambda: fig.tight_layout(h_pad=0.9, w_pad=0.8))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    figure5(*sys.argv[1:5])
