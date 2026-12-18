"""Bin phylogeny, step 6: draw the rooted tree with its annotation strips.

Layout: the rooted, ladderised tree on the left, then one column of colour strips per annotation, then the labels of
the key tips. Colour carries the two genuinely categorical annotations, host group and phylum; everything else is a
presence mark in text ink, so the right-hand block stays readable in print, in greyscale and for colour-blind
readers. Phyla past the sixth most common fold into one neutral "other" slot rather than taking a generated hue.

Palette: the data-visualisation reference categorical order, re-stepped to the six hues that clear the all-pairs
colour-blindness and normal-vision separation gates (validate_palette.js, light mode, --pairs all: worst CVD
ΔE 8.5, worst normal-vision ΔE 16.3). Aqua sits below 3:1 against the surface, so the relief rule applies: every
strip has a labelled legend and the same values are in bin_phylogeny_annotation.tsv.

usage: bin_phylogeny_figure.py <rooted.nwk> <annotation.tsv> <settings json> <out.pdf> <out.png>
"""
import csv
import json
import os
import sys
from collections import Counter

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from Bio import Phylo  # noqa: E402

tree_path, ann_path, settings_json, out_pdf, out_png = sys.argv[1:6]
S = json.loads(settings_json)
F = S["figure"]

MM = 1 / 25.4
INK = "#1a1a19"
INK_SOFT = "#52514e"
GRID = "#d8d7d2"
SURFACE = "#fcfcfb"
OTHER = "#9b9a94"
BLANK = "#eeedea"

# Six hues clearing the all-pairs gates in light mode; assigned in this fixed order, never cycled.
HUES = ["#2a78d6", "#eb6834", "#1baf7a", "#4a3aa7", "#8a5a00", "#b03060"]


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


rows = {r["tip"]: r for r in rd(ann_path)}
tree = Phylo.read(tree_path, "newick")
tips = [t.name for t in tree.get_terminals()]
if set(tips) != set(rows):
    sys.exit("the tree tips and the annotation table disagree")

# --- colour assignment --------------------------------------------------------------
hosts = [h for h, _ in Counter(r["host_group"] for r in rows.values() if r["host_group"]).most_common()]
if len(hosts) > len(HUES):
    sys.exit(f"{len(hosts)} host groups but only {len(HUES)} validated hues")
host_colour = dict(zip(sorted(hosts), HUES))

phyla_counts = Counter(r["gtdb_phylum"] for r in rows.values() if r["gtdb_phylum"])
top_phyla = [p for p, _ in phyla_counts.most_common(len(HUES))]
phylum_colour = {p: HUES[i] for i, p in enumerate(top_phyla)}


def phylum_of(row):
    p = row["gtdb_phylum"]
    return p if p in phylum_colour else ("other" if p else "")


# --- the presence columns -----------------------------------------------------------
SPECIALISTS = [("plant_polymer", "plant polymer"), ("chitinase", "chitinase"), ("mucin", "mucin")]
LENSES = [("human", "human"), ("animal", "animal"), ("plant", "plant")]


def presence(row):
    calls = set(x for x in row["specialist_calls"].split(";") if x)
    flags = set(x for x in row["lens_flag"].split(";") if x)
    out = [1 if key in calls else 0 for key, _ in SPECIALISTS]
    out.append(1 if row["acquired_resistance"] == "1" else 0)
    out += [1 if key in flags else 0 for key, _ in LENSES]
    out.append(1 if row.get("plant_associated", "") == "1" else 0)
    return out


PRESENCE_LABELS = ([f"specialist: {lab}" for _, lab in SPECIALISTS]
                   + ["acquired resistance"]
                   + [f"lens: {lab}" for _, lab in LENSES]
                   + ["plant-associated bin"])

# --- tree geometry ------------------------------------------------------------------
depths = tree.depths()
if max(depths.values()) == 0:
    depths = tree.depths(unit_branch_lengths=True)
y_of = {}
for n, tip in enumerate(tips):
    y_of[tree.find_any(name=tip)] = len(tips) - n


def place(clade):
    if clade.is_terminal():
        return y_of[clade]
    ys = [place(c) for c in clade.clades]
    y_of[clade] = (min(ys) + max(ys)) / 2
    return y_of[clade]


place(tree.root)
max_depth = max(depths.values()) or 1.0

# --- canvas -------------------------------------------------------------------------
tip_mm = float(F["tip_mm"])
tree_mm = float(F["tree_width_mm"])
strip_mm = float(F["strip_mm"])
label_mm = float(F["label_width_mm"])
pad_mm = 8.0
n_strips = 2 + len(PRESENCE_LABELS)
# The top band is split: the legends sit above, the rotated strip headers below them, so neither overlaps the
# other or the first tips.
header_mm = float(F["header_band_mm"])
legend_mm = float(F["legend_band_mm"])
width_mm = pad_mm * 2 + tree_mm + 3 + n_strips * strip_mm + 3 + label_mm
height_mm = pad_mm * 2 + max(120.0, len(tips) * tip_mm) + header_mm + legend_mm

fig = plt.figure(figsize=(width_mm * MM, height_mm * MM), facecolor=SURFACE)
ax = fig.add_axes([pad_mm / width_mm, pad_mm / height_mm,
                   1 - 2 * pad_mm / width_mm,
                   1 - (2 * pad_mm + header_mm + legend_mm) / height_mm])
ax.set_facecolor(SURFACE)
for side in ax.spines.values():
    side.set_visible(False)
ax.set_xticks([])
ax.set_yticks([])

x_tree = tree_mm / (width_mm - 2 * pad_mm)
x_strip0 = (tree_mm + 3) / (width_mm - 2 * pad_mm)
x_strip_w = strip_mm / (width_mm - 2 * pad_mm)
x_label = x_strip0 + n_strips * x_strip_w + 3 / (width_mm - 2 * pad_mm)
ax.set_xlim(0, 1)
ax.set_ylim(0.0, len(tips) + 1)

scale = x_tree / max_depth
lw = float(F["branch_width_pt"])

# --- branches -------------------------------------------------------------------------
support_min = float(F["support_min"])
for clade in tree.find_clades(order="level"):
    x1 = depths[clade] * scale
    if clade is not tree.root:
        pass
    for child in clade.clades:
        x2 = depths[child] * scale
        ax.plot([x1, x2], [y_of[child], y_of[child]], color=INK_SOFT, lw=lw, solid_capstyle="butt", zorder=2)
    if clade.clades:
        ys = [y_of[c] for c in clade.clades]
        ax.plot([x1, x1], [min(ys), max(ys)], color=INK_SOFT, lw=lw, solid_capstyle="butt", zorder=2)
        support = clade.confidence
        if support is not None and float(support) >= support_min:
            ax.plot([x1], [y_of[clade]], marker="o", ms=float(F["support_marker_pt"]), color=INK,
                    markeredgecolor=SURFACE, markeredgewidth=0.3, zorder=3)

# --- strips ---------------------------------------------------------------------------
cell_h = float(F["cell_height_frac"])
for n, tip in enumerate(tips):
    y = len(tips) - n
    row = rows[tip]
    cells = [host_colour.get(row["host_group"], BLANK),
             phylum_colour.get(row["gtdb_phylum"], OTHER if row["gtdb_phylum"] else BLANK)]
    cells += [INK if v else BLANK for v in presence(row)]
    # a dotted leader from the branch tip to the first strip
    x_end = depths[tree.find_any(name=tip)] * scale
    ax.plot([x_end, x_strip0 - 0.002], [y, y], color=GRID, lw=0.25, ls=(0, (1, 2)), zorder=1)
    for i, colour in enumerate(cells):
        ax.add_patch(mpatches.Rectangle((x_strip0 + i * x_strip_w, y - cell_h / 2),
                                        x_strip_w * 0.86, cell_h, facecolor=colour,
                                        edgecolor="none", zorder=4))

# --- labels ----------------------------------------------------------------------------
label_kinds = set(F["label_tip_kinds"])
label_size = float(F["label_pt"])
for n, tip in enumerate(tips):
    row = rows[tip]
    key = (row["tip_kind"] in label_kinds
           or row["acquired_resistance"] == "1"
           or row["lens_flag"]
           or int(row["cluster_size"] or 0) >= int(F["label_min_cluster_size"]))
    if not key:
        continue
    size = row["cluster_size"]
    suffix = f"  [{size} bins]" if size and int(size) > 1 else ""
    ax.text(x_label, len(tips) - n, row["label"] + suffix, ha="left", va="center",
            fontsize=label_size, color=INK if row["tip_kind"] == "bin" else INK_SOFT,
            fontstyle="italic" if row["tip_kind"] != "bin" else "normal")

# --- strip headers ----------------------------------------------------------------------
headers = ["host", "phylum"] + PRESENCE_LABELS
for i, head in enumerate(headers):
    ax.text(x_strip0 + i * x_strip_w + x_strip_w * 0.43, len(tips) + 1.0, head, rotation=90,
            ha="center", va="bottom", fontsize=float(F["header_pt"]), color=INK_SOFT)

# --- scale bar ---------------------------------------------------------------------------
bar = float(F["scale_bar"])
ax.plot([0, bar * scale], [-0.2, -0.2], color=INK, lw=1.0, solid_capstyle="butt")
ax.text(bar * scale / 2, -0.9, f"{bar:g} substitutions / site", ha="center", va="top",
        fontsize=float(F["header_pt"]), color=INK_SOFT)

# --- legends -------------------------------------------------------------------------------
def patch(colour, label):
    return mpatches.Patch(facecolor=colour, edgecolor="none", label=label)


host_handles = [patch(host_colour[h], h.replace("_", " ")) for h in sorted(host_colour)]
phylum_handles = ([patch(phylum_colour[p], p.removeprefix("p__")) for p in top_phyla]
                  + [patch(OTHER, f"other ({len(phyla_counts) - len(top_phyla)} phyla)")])
mark_handles = [patch(INK, "present"), patch(BLANK, "absent"),
                plt.Line2D([], [], marker="o", ls="none", ms=float(F["support_marker_pt"]), color=INK,
                           label=f"support >= {support_min:g}")]

# The legends live in the top band, left to right in a fixed order, clear of the strip headers below them.
legend_top = 1 - (pad_mm + 6) / height_mm
for n, (title, handles) in enumerate([("host group", host_handles), ("phylum", phylum_handles),
                                      ("strip marks", mark_handles)]):
    leg = fig.legend(handles=handles, title=title, loc="upper left",
                     bbox_to_anchor=(pad_mm / width_mm + n * (46 / width_mm), legend_top),
                     frameon=False, fontsize=float(F["legend_pt"]),
                     title_fontproperties={"size": float(F["legend_pt"]), "weight": "bold"},
                     handlelength=1.1, handleheight=1.0, labelspacing=0.35, ncols=1)
    leg.get_title().set_color(INK)
    leg.get_title().set_ha("left")
    for text in leg.get_texts():
        text.set_color(INK_SOFT)

fig.text(pad_mm / width_mm, 1 - pad_mm / height_mm * 0.35, F["title"], ha="left", va="top",
         fontsize=float(F["title_pt"]), color=INK, weight="bold")

os.makedirs(os.path.dirname(out_pdf) or ".", exist_ok=True)
fig.savefig(out_pdf, format="pdf", facecolor=SURFACE)
fig.savefig(out_png, format="png", dpi=int(F["png_dpi"]), facecolor=SURFACE)
plt.close(fig)

print(f"tips drawn: {len(tips)}")
print(f"host groups: {len(host_colour)}; phyla coloured: {len(top_phyla)} of {len(phyla_counts)}")
print(f"figure: {width_mm:.0f} x {height_mm:.0f} mm")
