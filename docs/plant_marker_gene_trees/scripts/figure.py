"""One figure of the amsH tree and the five hrc core trees.

Six maximum-likelihood gene trees in one panel grid: amsH, the amylovoran export protein with by
far the most sequences, down the left, and the five hrc core trees hrcJ, hrcN, hrcR, hrcS and hrcV
beside it. Every tip is coloured by what it is - a marker gene of our 60 animals, of a plant-eating
public bat, of an insect-eating public bat, a plant reference protein, or a decoy outgroup.

Colours are the six validated hues of bin_phylogeny_figure.py, assigned in their fixed order and
never cycled; the outgroup wears the muted "other" ink, not a hue.

Each tree is rooted on its outgroup clade when it has one and at its midpoint when it has none, and
only reference and outgroup tips are labelled - the hit tips are the coloured markers, with their
names in nearest_reference.tsv.

usage: figure.py <settings json> <out dir> <output png> [output pdf]
"""
import collections
import csv
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from Bio import Phylo  # noqa: E402

MM = 1 / 25.4
INK = "#1a1a19"
INK_SOFT = "#52514e"
GRID = "#d8d7d2"
SURFACE = "#fcfcfb"
OTHER = "#9b9a94"
# The six hues of bin_phylogeny_figure.py, cleared by validate_palette.js in light mode.
HUES = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#8a5a00", "#b03060"]

CATEGORIES = [
    ("animals", "marker gene, our 60 animals", HUES[0]),
    ("plant_eating", "marker gene, plant-eating public bat", HUES[1]),
    ("insect_eating", "marker gene, insect-eating public bat", HUES[2]),
    ("reference", "plant reference protein", HUES[3]),
    ("outgroup", "decoy outgroup", OTHER),
]
COLOUR = {k: c for k, _l, c in CATEGORIES}

PANELS = ["amsH", "hrcJ", "hrcN", "hrcR", "hrcS", "hrcV"]


def rd(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def shorten(organism):
    """`Erwinia amylovora CFBP1430` -> `Erwinia amylovora`; strain suffixes crowd the tips out."""
    words = organism.replace("(strain ", "").split()
    return " ".join(words[:2]) if len(words) > 2 else organism


def categorise(outdir):
    """tree label -> category, and tree label -> the text to print beside a reference tip."""
    cats = collections.defaultdict(dict)
    names = collections.defaultdict(dict)
    for r in rd(f"{outdir}/tree_sequences.tsv"):
        cats[r["marker"]][r["tree_label"]] = (
            "animals" if r["cohort"] == "animals" else r["diet_group"])
    for r in rd(f"{outdir}/tree_members.tsv"):
        out = r["role"] == "outgroup"
        cats[r["marker"]][r["tree_label"]] = "outgroup" if out else "reference"
        names[r["marker"]][r["tree_label"]] = (
            f"{r['tree_label'].split('|')[1]} ({r['source'].replace('decoy_', '')})" if out
            else shorten(r["organism"]))
    return cats, names


def root_tree(tree, cats):
    """Root on the outgroup clade when the marker has one, at the midpoint when it has none."""
    outs = [t for t in tree.get_terminals() if cats.get(t.name) == "outgroup"]
    if outs:
        try:
            tree.root_with_outgroup(*[t.name for t in outs])
            return "outgroup"
        except Exception:
            pass
    tree.root_at_midpoint()
    return "midpoint"


def depths(tree):
    d = tree.depths()
    if not any(d.values()):
        d = tree.depths(unit_branch_lengths=True)
    return d


LABEL_PT = 6.0
# A shape per tip category as well as a colour (in CATEGORIES order: animals, plant- and insect-eating bats,
# references, outgroups).
SHAPE = {}
LABEL_LINE_MM = LABEL_PT / 72 * 25.4 * 1.15  # a label needs this much height to stay clear of the next


def tip_text(name, cat):
    """Reference organisms: the binomial in italics (mathtext), strain and the rest upright; outgroups upright."""
    words = name.split()
    if cat == "outgroup" or len(words) < 2 or not words[0][:1].isupper() or not words[1][:1].islower():
        return name
    esc = lambda w: w.replace("_", r"\_").replace("$", r"\$")
    head = r"$\it{" + esc(words[0]) + r"\ " + esc(words[1]) + "}$"
    return " ".join([head] + words[2:])


def draw(ax, tree, cats, names, title, rooting, label_refs=True, tip_mm=None):
    tree.ladderize(reverse=True)
    terms = tree.get_terminals()
    y_of = {t: i for i, t in enumerate(terms)}

    def place(clade):
        if clade in y_of:
            return y_of[clade]
        y = sum(place(c) for c in clade.clades) / len(clade.clades)
        y_of[clade] = y
        return y

    place(tree.root)
    x_of = depths(tree)
    xmax = max(x_of.values()) or 1.0

    for clade in tree.find_clades(order="level"):
        x1 = x_of[clade]
        for child in clade.clades:
            ax.plot([x1, x_of[child]], [y_of[child]] * 2, color=INK_SOFT, lw=0.5,
                    solid_capstyle="butt", zorder=2)
        if clade.clades:
            ys = [y_of[c] for c in clade.clades]
            ax.plot([x1, x1], [min(ys), max(ys)], color=INK_SOFT, lw=0.5,
                    solid_capstyle="butt", zorder=2)

    for t in terms:
        cat = cats.get(t.name, "reference")
        ax.plot([x_of[t]], [y_of[t]], marker=SHAPE.get(cat, "o"), ms=2.6, color=COLOUR[cat],
                markeredgecolor=SURFACE, markeredgewidth=0.25, zorder=4)
    # Labels at 6 pt where they fit: a label is drawn only if it clears the one drawn above it.
    gap = max(1, int(-(-LABEL_LINE_MM // tip_mm))) if tip_mm else 1
    last, shown, wanted = None, 0, 0
    for t in terms:
        cat = cats.get(t.name, "reference")
        if not (label_refs and cat in ("reference", "outgroup")):
            continue
        wanted += 1
        if last is not None and y_of[t] - last < gap:
            continue
        ax.text(x_of[t] + xmax * 0.02, y_of[t], tip_text(names.get(t.name, "")[:30], cat), fontsize=LABEL_PT,
                color=INK_SOFT if cat == "outgroup" else INK, va="center", ha="left", zorder=5)
        last, shown = y_of[t], shown + 1
    LABEL_COUNTS.append((title.split()[0], wanted, shown))

    ax.set_title(f"{title}\n{len(terms)} sequences, {rooting} root", fontsize=6.5,
                 color=INK, loc="left", pad=2, linespacing=1.4)
    ax.set_xlim(-xmax * 0.02, xmax * (1.10 if not label_refs else 1.62))
    ax.set_ylim(len(terms), -1)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.set_yticks([])
    ax.tick_params(axis="x", labelsize=6, colors=INK_SOFT, length=2, width=0.4)
    ax.set_xlabel("substitutions per site", fontsize=6, color=INK_SOFT, labelpad=1)
    ax.set_facecolor(SURFACE)


LABEL_COUNTS = []


def main():
    SHAPE.update(zip([k for k, _l, _c in CATEGORIES], ["o", "s", "^", "D", "v", "P"]))
    settings, outdir, png = sys.argv[1], sys.argv[2], sys.argv[3]
    json.load(open(settings))
    cats, names = categorise(outdir)
    build = {r["marker"]: r for r in rd(f"{outdir}/tree_build.tsv")}

    FIG_H_MM = 225
    fig = plt.figure(figsize=(170 * MM, FIG_H_MM * MM), facecolor=SURFACE)
    gs = fig.add_gridspec(3, 3, width_ratios=[1.0, 1.1, 1.1], hspace=0.24, wspace=0.10,
                          left=0.03, right=0.975, top=0.965, bottom=0.04)
    slots = [gs[:, 0], gs[0, 1], gs[0, 2], gs[1, 1], gs[1, 2], gs[2, 1]]

    for letter, (marker, slot) in zip("ABCDEF", zip(PANELS, slots)):
        ax = fig.add_subplot(slot)
        ax.text(-0.02, 1.0, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", ha="right", va="bottom")
        tree = Phylo.read(f"{outdir}/trees/{marker}.treefile", "newick")
        rooting = root_tree(tree, cats[marker])
        n_tips = len(tree.get_terminals())
        tip_mm = ax.get_position().height * FIG_H_MM / (n_tips + 1)
        draw(ax, tree, cats[marker], names[marker], f"{marker}  {build[marker]['model']}",
             rooting, label_refs=(marker != "amsH"), tip_mm=tip_mm)

    legend_ax = fig.add_subplot(gs[2, 2])
    legend_ax.axis("off")
    handles = [mlines.Line2D([], [], marker=SHAPE.get(k, "o"), ms=4, lw=0, color=c, label=l)
               for k, l, c in CATEGORIES]
    legend_ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=6,
                     labelcolor=INK, handletextpad=0.6, borderpad=0.2)
    # The method note is in the figure legend, not in the image (author, 27 Nov).


    for marker, wanted, shown in LABEL_COUNTS:
        print(f"labels {marker}: {shown} of {wanted} reference/outgroup tips labelled")
    fig.savefig(png, dpi=600, facecolor=SURFACE)
    print(f"wrote {png}")
    if len(sys.argv) > 4:
        fig.savefig(sys.argv[4], facecolor=SURFACE)
        print(f"wrote {sys.argv[4]}")


if __name__ == "__main__":
    main()
