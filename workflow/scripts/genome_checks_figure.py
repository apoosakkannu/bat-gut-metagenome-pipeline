"""Multi-panel figure of the genome-level checks.

Panel A  Escherichia bins x 62 panel genomes, ANI heat map grouped by pathotype + a marker-presence strip.
Panel B  Campylobacter core-gene tree, 55 tips, reference host group as tip colour, the 12 bins in Figure 1 colours.
Panel C  the Vibrio cholerae bin's best ANI per panel group with the pandemic expectation marked.
Panel D  Bartonella core-gene tree rooted on the Rhizobiaceae outgroup, the two bins and LJL80 highlighted.

Everything plotted is read from the check result tables; this script computes no new biology. The only derived
numbers are the per-group maxima of Panel C and the present/total marker counts of Panel A, both plain reductions
of the tables, and both written to the values TSV beside the figure so the figure can be checked against them.

usage: genome_checks_figure.py <settings json> <out.png> <out.pdf> <out values.tsv> <out caption.txt>
"""
import csv
import json
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from Bio import Phylo  # noqa: E402

settings_json, out_png, out_pdf, out_values, out_caption = sys.argv[1:6]
S = json.loads(settings_json)
FILES = S["files"]
HOST_COLOUR = S["host_colours"]
TIP_MARKERS = ["o", "^", "v", "D", "P", "X", "h", "*", "<", ">"]


def tax_it(text):
    """Mathtext: abbreviated binomials (V. mimicus) and the listed genus words in italics, the rest upright."""
    def m(t):
        return r"$\it{" + t.replace(" ", r"\ ").replace("_", r"\_") + "}$"
    text = re.sub(r"\b([A-Z]\. [a-z]{3,})", lambda g: m(g.group(1)), text)
    return re.sub(r"\b(Escherichia|Shigella|Campylobacter|Vibrio cholerae|Bartonella)\b", lambda g: m(g.group(1)), text)
HOST_LABEL = S["host_labels"]
F = S["figure"]

MM = 1 / 25.4
INK = "#1a1a19"
INK_SOFT = "#52514e"
GRID = "#d8d7d2"
SURFACE = "#ffffff"
BLANK = "#eeedea"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": F["base_pt"], "axes.titlesize": F["base_pt"],
    "axes.labelsize": F["base_pt"], "xtick.labelsize": F["small_pt"], "ytick.labelsize": F["small_pt"],
    "legend.fontsize": F["small_pt"], "axes.linewidth": 0.5, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "pdf.fonttype": 42, "svg.fonttype": "none",
})

values = []  # rows of the values TSV: panel, item, field, value


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def record(panel, item, field, value):
    values.append({"panel": panel, "item": item, "field": field, "value": value})


def letter(ax, text, x=-0.06, y=1.0):
    ax.text(x, y, text, transform=ax.transAxes, fontsize=F["letter_pt"], fontweight="bold",
            va="bottom", ha="left", color=INK)


# ---------------------------------------------------------------- tree helpers
def load_tree(path, tips_by_name, outgroup_names=None):
    """Read the FastTree Newick, root it, ladderise it and return (tree, depths, y_of, max_depth, ordered tips).

    FastTree writes support as an internal node label, which Bio.Phylo reads into `confidence`; nothing else here
    depends on it. Rooting is on the named outgroup when one is given and midpoint otherwise.
    """
    tree = Phylo.read(path, "newick")
    names = {t.name for t in tree.get_terminals()}
    if names != set(tips_by_name):
        missing = sorted(names ^ set(tips_by_name))[:5]
        sys.exit(f"{path}: tree tips and the tip table disagree, e.g. {missing}")
    if outgroup_names:
        present = [n for n in outgroup_names if n in names]
        if not present:
            sys.exit(f"{path}: none of the outgroup tips is in the tree")
        target = tree.common_ancestor(present) if len(present) > 1 else tree.find_any(name=present[0])
        tree.root_with_outgroup(target)
    else:
        tree.root_at_midpoint()
    tree.ladderize(reverse=True)
    order = [t.name for t in tree.get_terminals()]
    depths = tree.depths()
    if max(depths.values()) == 0:
        depths = tree.depths(unit_branch_lengths=True)
    y_of = {}
    for n, name in enumerate(order):
        y_of[tree.find_any(name=name)] = len(order) - n

    def place(clade):
        if clade.is_terminal():
            return y_of[clade]
        ys = [place(c) for c in clade.clades]
        y_of[clade] = (min(ys) + max(ys)) / 2
        return y_of[clade]

    place(tree.root)
    return tree, depths, y_of, max(depths.values()) or 1.0, order


def draw_branches(ax, tree, depths, y_of, scale, support_min, lw=0.5):
    for clade in tree.find_clades(order="level"):
        x1 = depths[clade] * scale
        for child in clade.clades:
            ax.plot([x1, depths[child] * scale], [y_of[child]] * 2, color=INK_SOFT, lw=lw,
                    solid_capstyle="butt", zorder=2)
        if clade.clades:
            ys = [y_of[c] for c in clade.clades]
            ax.plot([x1, x1], [min(ys), max(ys)], color=INK_SOFT, lw=lw, solid_capstyle="butt", zorder=2)
            sup = clade.confidence
            if sup is not None and float(sup) >= support_min:
                ax.plot([x1], [y_of[clade]], marker="o", ms=1.6, color=INK_SOFT,
                        markeredgecolor=SURFACE, markeredgewidth=0.2, zorder=3)


def short_sample(text):
    """Sample ids as they read in the manuscript: the `_shotgun` suffix carries no information here."""
    return text.replace("_shotgun", "")


def ref_label(species, strain):
    """`Campylobacter jejuni` + `81-176` -> `C. jejuni 81-176`; a strain already in the species name is dropped."""
    species = (species or "").strip()
    strain = (strain or "").strip()
    parts = species.split(" ", 1)
    if len(parts) == 2 and parts[0][:1].isupper():
        species = f"{parts[0][0]}. {parts[1]}"
    if strain and strain.lower() not in {"na", "-", ""} and strain not in species:
        species = f"{species} {strain}"
    for cut in (" type strain", "; ATCC", " = ", "; NCTC"):
        if cut in species:
            species = species.split(cut)[0]
    return species  # in full (author, 27 Nov): no "…" cut; the longest panel-D label fits in 170 mm


def bare(ax):
    for side in ax.spines.values():
        side.set_visible(False)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_facecolor(SURFACE)


# ---------------------------------------------------------------- canvas
# Panel D needs a 6 pt line per tip (about 2.45 mm); the page grows by what its 58 mm axes lack, at the bottom,
# so every other panel keeps its place relative to the top.
D_ROW_MM, D_H0, D_DROP = 2.35, 58.0, 10.0   # panel D also starts D_DROP mm lower than before
D_EXTRA = max(0.0, S["panel_d"]["expected_tips"] * D_ROW_MM - D_H0 - D_DROP)
fig = plt.figure(figsize=(F["width_mm"] * MM, (F["height_mm"] + D_EXTRA) * MM), facecolor=SURFACE)
W, H = F["width_mm"], F["height_mm"] + D_EXTRA


def axes_mm(x, y, w, h, grow=False, top=False):
    """Axes placed in millimetres from the bottom-left of the page (shifted up by D_EXTRA unless it is panel D,
    which keeps its bottom and grows by D_EXTRA)."""
    if grow:
        return fig.add_axes([x / W, (y - D_DROP) / H, w / W, (h + D_DROP + D_EXTRA) / H])
    if top:  # already placed from the top of the page (y computed from H)
        return fig.add_axes([x / W, y / H, w / W, h / H])
    return fig.add_axes([x / W, (y + D_EXTRA) / H, w / W, h / H])


# ================================================================= Panel A
PA = S["panel_a"]
ani_rows = rd(FILES["ecoli_ani"])
genomes = rd(FILES["ecoli_genomes"])
markers = rd(FILES["ecoli_markers"])
bin_meta = {r["bin_id"]: r for r in rd(FILES["ecoli_bins"])}

refs = [g for g in genomes if g["kind"] != "bin"]
bins_a = [g["genome_id"] for g in genomes if g["kind"] == "bin"]
if len(refs) != PA["expected_panel"] or len(bins_a) != PA["expected_bins"]:
    sys.exit(f"panel A expects {PA['expected_panel']} references and {PA['expected_bins']} bins, "
             f"found {len(refs)} and {len(bins_a)}")
unknown = sorted({g["panel_group"] for g in refs} - set(PA["group_order"]))
if unknown:
    sys.exit(f"panel A: reference groups not in group_order: {unknown}")

# References in the fixed group order, each group keeping the panel's own row order.
ref_order, group_span = [], []
for grp in PA["group_order"]:
    members = [g["genome_id"] for g in refs if g["panel_group"] == grp]
    if not members:
        continue
    group_span.append((grp, len(ref_order), len(ref_order) + len(members)))
    ref_order += members

# Bins ordered by host group, so the three bat bins sit together.
host_rank = {"nathusius_bat": 0, "mallard": 1, "blackbird": 2, "wood_pigeon": 3}
bins_a.sort(key=lambda b: (host_rank.get(bin_meta[b]["host_group"], 9), b))

ani = {(r["bin_id"], r["refseq_accession"]): float(r["ani"]) for r in ani_rows}
acc_of = {g["genome_id"]: g["genome_id"] for g in refs}
missing = [(b, a) for b in bins_a for a in ref_order if (b, acc_of[a]) not in ani]
if missing:
    sys.exit(f"panel A: {len(missing)} bin x reference ANI values are missing, e.g. {missing[:3]}")

mk = {}
for r in markers:
    if r["kind"] != "bin":
        continue
    key = (r["genome_id"], r["gene_group"])
    total, present = mk.get(key, (0, 0))
    mk[key] = (total + 1, present + (1 if r["present"] == "yes" else 0))

a_h = 36.0
a_x, a_w = 41.0, 79.0
a_y = H - 23.0 - a_h
ax_a = axes_mm(a_x, a_y, a_w, a_h, top=True)
bare(ax_a)
ax_a.set_xlim(0, len(ref_order))
ax_a.set_ylim(0, len(bins_a))
norm = Normalize(vmin=PA["ani_vmin"], vmax=PA["ani_vmax"])
cmap = plt.get_cmap("viridis")
for row, b in enumerate(bins_a):
    y = len(bins_a) - 1 - row
    for col, acc in enumerate(ref_order):
        v = ani[(b, acc)]
        ax_a.add_patch(mpatches.Rectangle((col, y), 1, 1, facecolor=cmap(norm(v)), edgecolor="none", zorder=2))
        record("A", f"{b}|{acc}", "ani", f"{v:.2f}")

# group dividers and headers
for grp, lo, hi in group_span:
    if lo:
        ax_a.plot([lo, lo], [0, len(bins_a)], color=SURFACE, lw=0.8, zorder=4)
    ax_a.text((lo + hi) / 2, len(bins_a) + 0.35, tax_it(PA["group_labels"][grp]), rotation=90, ha="center",
              va="bottom", fontsize=F["small_pt"], color=INK_SOFT)

# bin labels, each in its Figure 1 host colour
for row, b in enumerate(bins_a):
    y = len(bins_a) - 1 - row + 0.5
    hg = bin_meta[b]["host_group"]
    name = short_sample(bin_meta[b]["sample_id"]) + " " + bin_meta[b]["bin"]
    ax_a.text(-0.5, y, name, ha="right", va="center",
              fontsize=F["small_pt"], color=HOST_COLOUR.get(hg, INK))

# marker strip
mg = PA["marker_groups"]
strip_w = 15.0
ax_am = axes_mm(a_x + a_w + 2.0, a_y, strip_w, a_h, top=True)
bare(ax_am)
ax_am.set_xlim(0, len(mg))
ax_am.set_ylim(0, len(bins_a))
for row, b in enumerate(bins_a):
    y = len(bins_a) - 1 - row
    for col, (key, label) in enumerate(mg):
        total, present = mk.get((b, key), (0, 0))
        frac = present / total if total else 0.0
        shade = INK if frac > 0.5 else (INK_SOFT if frac > 0 else BLANK)
        ax_am.add_patch(mpatches.Rectangle((col + 0.08, y + 0.08), 0.84, 0.84, facecolor=shade,
                                           edgecolor=GRID, lw=0.3, zorder=2))
        ax_am.text(col + 0.5, y + 0.5, str(present), ha="center", va="center",
                   fontsize=F["small_pt"], color=SURFACE if frac > 0 else INK_SOFT, zorder=3)
        record("A", f"{b}|{key}", "markers_present_of_total", f"{present}/{total}")
for col, (key, label) in enumerate(mg):
    totals = {t for (b, k), (t, _) in mk.items() if k == key}
    ax_am.text(col + 0.5, len(bins_a) + 0.35, f"{label} ({totals.pop() if len(totals) == 1 else '?'})",
               rotation=90, ha="center", va="bottom", fontsize=F["small_pt"], color=INK_SOFT)

# colour bar, upright to the right of the marker strip
ax_cb = axes_mm(a_x + a_w + 2.0 + strip_w + 7.0, a_y + 4.0, 2.6, a_h - 8.0, top=True)
cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=ax_cb, orientation="vertical")
cb.outline.set_linewidth(0.4)
cb.set_ticks([PA["ani_vmin"], PA["ani_vmax"]])
cb.set_ticklabels([f"{PA['ani_vmin']:g}", f"{PA['ani_vmax']:g}"])
cb.ax.yaxis.set_ticks_position("left")
cb.ax.tick_params(labelsize=F["small_pt"], width=0.4, length=1.8, pad=1)
cb.ax.set_title("ANI (%)", fontsize=F["small_pt"], color=INK_SOFT, pad=7)
cb.ax.axhline(PA["species_boundary"], color=SURFACE, lw=0.9)
ax_cb.text(1.5, PA["species_boundary"], "95 % species\nboundary", transform=cb.ax.get_yaxis_transform(),
           ha="left", va="center", fontsize=F["small_pt"], color=INK_SOFT)
letter(ax_a, "A", x=-0.42, y=1.46)
ax_a.text(-0.385, 1.46, tax_it("Escherichia") + " bins against the 62 pinned panel genomes, grouped by pathotype",
          transform=ax_a.transAxes, ha="left", va="bottom", fontsize=F["base_pt"], color=INK)

# ================================================================= Panel B
PB = S["panel_b"]
b_tips = rd(FILES["campy_tips"])
b_by = {r["tip"]: r for r in b_tips}
if len(b_tips) != PB["expected_tips"]:
    sys.exit(f"panel B expects {PB['expected_tips']} tips, the tip table has {len(b_tips)}")
n_bins_b = sum(1 for r in b_tips if r["kind"] == "bin")
if n_bins_b != PB["expected_bins"]:
    sys.exit(f"panel B expects {PB['expected_bins']} bins, the tip table has {n_bins_b}")
unknown = sorted({r["origin"] for r in b_tips if r["kind"] == "reference"} - set(PB["origin_order"]))
if unknown:
    sys.exit(f"panel B: reference origins not in origin_order: {unknown}")
origin_colour = dict(zip(PB["origin_order"], PB["origin_colours"]))
# A shape per reference host group as well as a colour.
origin_marker = dict(zip(PB["origin_order"], TIP_MARKERS))
_group_markers = {}


def group_marker(label):
    """Panel D: a shape per reference group, in order of first appearance."""
    return _group_markers.setdefault(label, TIP_MARKERS[len(_group_markers) % len(TIP_MARKERS)])



tree_b, dep_b, y_b, md_b, order_b = load_tree(FILES["campy_tree"], b_by)

b_h, b_w = 118.0, 70.0
b_x, b_y = 14.0, 30.0
ax_b = axes_mm(b_x, b_y, b_w, b_h)
bare(ax_b)
ax_b.set_xlim(0, 1)
ax_b.set_ylim(0.2, len(order_b) + 0.8)
tree_frac = 0.26
scale_b = tree_frac / md_b
draw_branches(ax_b, tree_b, dep_b, y_b, scale_b, PB["support_min"])

# the MLST call of the C. jejuni bin, read from the check, not recomputed
mlst = {r["genome_id"]: r for r in rd(FILES["campy_mlst"])}
jb = PB["jejuni_bin"]
if jb not in mlst or jb not in b_by:
    sys.exit(f"panel B: the C. jejuni bin {jb} is not in the MLST table or the tree")
jrow = mlst[jb]
st = jrow["sequence_type"].strip()
st_text = f"ST {st}" if st else f"no complete ST ({jrow['loci_called']}/7 loci)"
record("B", jb, "mlst_sequence_type", st or "none")
record("B", jb, "mlst_loci_called", jrow["loci_called"])
record("B", jb, "mlst_alleles", jrow["alleles"])
# Version 2: the bin alone misses a locus, so the label carries the ST of the bin + read-pileup row of the same
# sample (`jejuni_combined`), naming the loci the reads supplied.
cb = PB.get("jejuni_combined")
if cb:
    if cb not in mlst:
        sys.exit(f"panel B: the combined MLST row {cb} is not in the MLST table")
    crow = mlst[cb]
    c_st = crow["sequence_type"].strip()
    bin_al = dict(re.findall(r"(\w+)\(([^)]*)\)", jrow["alleles"]))
    comb_al = dict(re.findall(r"(\w+)\(([^)]*)\)", crow["alleles"]))
    from_reads = [loc for loc, a in bin_al.items() if a == "-"]
    if not c_st or any(comb_al.get(loc, "-") == "-" for loc in from_reads) or \
            any(comb_al[loc] != a for loc, a in bin_al.items() if a != "-"):
        sys.exit(f"panel B: {cb} does not complete the bin's profile: {crow['alleles']} vs {jrow['alleles']}")
    st_label = (f"ST-{c_st} (bin {jrow['loci_called']} of {len(bin_al)} loci, "
                f"{', '.join(from_reads)} from reads)")
    record("B", cb, "mlst_sequence_type", c_st)
    record("B", cb, "mlst_alleles", crow["alleles"])
    record("B", jb, "mlst_loci_from_reads", ",".join(from_reads))
else:
    st_label = st_text

for name in order_b:
    r = b_by[name]
    y = y_b[tree_b.find_any(name=name)]
    x = dep_b[tree_b.find_any(name=name)] * scale_b
    ax_b.plot([x, tree_frac + 0.015], [y, y], color=GRID, lw=0.25, ls=(0, (1, 2)), zorder=1)
    if r["kind"] == "bin":
        colour = HOST_COLOUR.get(r["host"], INK)
        ax_b.plot([tree_frac + 0.03], [y], marker="s", ms=2.6, color=colour, markeredgecolor=INK,
                  markeredgewidth=0.3, zorder=4)
        text = short_sample(r["label"])
        if name == PB["jejuni_bin"]:
            text += f"  {st_label}"
        ax_b.text(tree_frac + 0.055, y, text, ha="left", va="center", fontsize=F["small_pt"],
                  color=colour, fontweight="bold")
        record("B", name, "bin_host", r["host"])
    else:
        ax_b.plot([tree_frac + 0.03], [y], marker=origin_marker[r["origin"]], ms=2.0,
                  color=origin_colour[r["origin"]], markeredgecolor="none", zorder=4)
        label = ref_label(r["species"], r["strain"])
        if (r["strain"] or "").strip().lower() in {"", "na", "-"}:
            label = f"{label} {name}"
        ax_b.text(tree_frac + 0.055, y, label, ha="left", va="center", fontsize=F["small_pt"],
                  color=INK_SOFT, fontstyle="italic")
        record("B", name, "reference_host_group", r["origin"])

handles = [plt.Line2D([], [], marker=origin_marker[o], ls="", ms=2.4, color=origin_colour[o],
                      label=PB["origin_labels"][o]) for o in PB["origin_order"]]
handles += [plt.Line2D([], [], marker="s", ls="", ms=2.8, color=HOST_COLOUR[h], markeredgecolor=INK,
                       markeredgewidth=0.3, label=f"bin, {HOST_LABEL[h]}")
            for h in ["Mallard", "Black bird"]]
leg = ax_b.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.02, -0.035), ncol=3,
                  frameon=False, handletextpad=0.3, columnspacing=0.8, labelspacing=0.25,
                  title="reference host group / bin host", title_fontsize=F["small_pt"])
leg._legend_box.align = "left"
letter(ax_b, "B", x=-0.085, y=1.020)
ax_b.text(-0.045, 1.020, tax_it("Campylobacter") + f" core-gene tree, {len(order_b)} tips, midpoint-rooted",
          transform=ax_b.transAxes, ha="left", va="bottom", fontsize=F["base_pt"], color=INK)

# ================================================================= Panel C
PC = S["panel_c"]
v_rows = [r for r in rd(FILES["vibrio_ani"]) if r["bin_id"] == PC["bin_id"]]
if not v_rows:
    sys.exit(f"panel C: no ANI rows for {PC['bin_id']}")
best = {}
for r in v_rows:
    g = r["group"]
    v = float(r["ani"])
    if g not in best or v > best[g][0]:
        best[g] = (v, r["strain"] or r["subject_id"])
unknown = sorted(set(best) - set(PC["group_order"]))
if unknown:
    sys.exit(f"panel C: panel groups not in group_order: {unknown}")

c_w, c_h = 43.0, 30.0
c_x = 105.0
ax_c = axes_mm(c_x, b_y + b_h - c_h - 4.0, c_w, c_h)
ax_c.set_facecolor(SURFACE)
for side in ("top", "right"):
    ax_c.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax_c.spines[side].set_color(INK_SOFT)

groups = [g for g in PC["group_order"] if g in best]
ys = list(range(len(groups)))[::-1]
lo = min(v for v, _ in best.values())
for y, g in zip(ys, groups):
    v, strain = best[g]
    is_pandemic = g == PC["pandemic_group"]
    ax_c.barh(y, v - 86.0, left=86.0, height=0.6, color="#4477AA" if is_pandemic else "#BBBBBB",
              edgecolor="none", zorder=2)
    ax_c.text(v + 0.15, y, f"{v:.2f}  {strain}", ha="left", va="center", fontsize=F["small_pt"],
              color=INK)
    record("C", g, "best_ani", f"{v:.2f}")
    record("C", g, "best_ani_subject", strain)
ax_c.set_yticks(ys)
ax_c.set_yticklabels([tax_it(PC["group_labels"][g]) for g in groups], fontsize=F["small_pt"])
ax_c.set_xlim(86.0, 103.0)
ax_c.set_xticks([88, 90, 92, 94, 96, 98, 100])
ax_c.set_ylim(-0.7, len(groups) - 0.3)
ax_c.axvline(PC["species_boundary"], color=INK_SOFT, lw=0.5, ls=(0, (3, 2)), zorder=3)
ax_c.text(PC["species_boundary"], len(groups) - 0.42, "95 % species boundary", ha="center", va="bottom",
          fontsize=F["small_pt"], color=INK_SOFT)
ax_c.set_xlabel("best ANI to the group (%)", fontsize=F["small_pt"])
ax_c.tick_params(width=0.5, length=1.8, pad=1.5, colors=INK_SOFT)

# the pandemic expectation: the defining markers and the serogroup, as the check called them
vm = {r["marker"]: r for r in rd(FILES["vibrio_markers"]) if r["bin_id"] == PC["bin_id"]}
typ = [r for r in rd(FILES["vibrio_typing"]) if r["bin_id"] == PC["bin_id"]]
if not typ:
    sys.exit(f"panel C: no typing row for {PC['bin_id']}")
typ = typ[0]
calls = []
for m in PC["pandemic_markers"]:
    if m not in vm:
        sys.exit(f"panel C: marker {m} is not in the marker summary")
    calls.append((m, vm[m]["call"]))
    record("C", m, "marker_call", vm[m]["call"])
record("C", PC["bin_id"], "serogroup_call", typ["serogroup_call"])
record("C", PC["bin_id"], "mlst_call", typ["mlst_call"])

met = sum(1 for _, c in calls if c == "present")
# Version 2: wrapped and moved right to x = 0 of the bar axes, so the longer ST label of the C. jejuni bin in
# panel B is not covered by the box.
exp_lines = ["Pandemic expectation: all six markers present", "  and O1 or O139.",
             "  " + "   ".join(f"{m} {'+' if c == 'present' else '–'}" for m, c in calls),
             f"  serogroup: {typ['serogroup_call'].split(',')[0]},\n    {typ['serogroup_call'].split(',')[1].strip()}"
             if "," in typ["serogroup_call"] else f"  serogroup: {typ['serogroup_call']}",
             f"  MLST: {typ['mlst_call']}",
             f"Met by {met} of {len(calls)} markers — expectation not met."
             if met < len(calls) else f"Met by all {len(calls)} markers."]
ax_c.text(0.0, -0.27, "\n".join(exp_lines), transform=ax_c.transAxes, ha="left", va="top",
          fontsize=F["small_pt"], color=INK,
          bbox=dict(boxstyle="round,pad=0.3", facecolor="#fdf6e3", edgecolor=GRID, lw=0.4))
letter(ax_c, "C", x=-0.33, y=1.22)
ax_c.text(-0.285, 1.22, tax_it("Vibrio cholerae") + " bin, best ANI per panel group", transform=ax_c.transAxes,
          ha="left", va="bottom", fontsize=F["base_pt"], color=INK)

# ================================================================= Panel D
PD = S["panel_d"]
d_tips = rd(FILES["bart_tips"])
d_by = {r["tip"]: r for r in d_tips}
if len(d_tips) != PD["expected_tips"]:
    sys.exit(f"panel D expects {PD['expected_tips']} tips, the tip table has {len(d_tips)}")
outgroup = [r["tip"] for r in d_tips if r["group"] == PD["outgroup_group"]]
if not outgroup:
    sys.exit(f"panel D: no tip in the rooting group {PD['outgroup_group']}")
tree_d, dep_d, y_d, md_d, order_d = load_tree(FILES["bart_tree"], d_by, outgroup_names=outgroup)

d_h, d_w = 58.0, 64.0
ax_d = axes_mm(c_x, 24.0, d_w, d_h, grow=True)
bare(ax_d)
ax_d.set_xlim(0, 1)
ax_d.set_ylim(0.2, len(order_d) + 0.8)
tree_frac_d = 0.21
scale_d = tree_frac_d / md_d
draw_branches(ax_d, tree_d, dep_d, y_d, scale_d, PD["support_min"])

for name in order_d:
    r = d_by[name]
    node = tree_d.find_any(name=name)
    y, x = y_d[node], dep_d[node] * scale_d
    ax_d.plot([x, tree_frac_d + 0.015], [y, y], color=GRID, lw=0.25, ls=(0, (1, 2)), zorder=1)
    glabel = PD["group_labels"].get(r["group"], r["group"])
    if r["kind"] == "bin":
        colour = HOST_COLOUR.get(r["host"], INK)
        ax_d.plot([tree_frac_d + 0.03], [y], marker="s", ms=2.6, color=colour, markeredgecolor=INK,
                  markeredgewidth=0.3, zorder=4)
        ax_d.text(tree_frac_d + 0.055, y, short_sample(r["label"]), ha="left", va="center", fontsize=F["small_pt"],
                  color=colour, fontweight="bold")
        record("D", name, "bin_host", r["host"])
    else:
        hl = name == PD["highlight_tip"]
        ax_d.plot([tree_frac_d + 0.03], [y], marker=group_marker(glabel), ms=2.4 if hl else 1.8,
                  color=PD["group_colours"].get(glabel, "#BBBBBB"),
                  markeredgecolor=INK if hl else "none", markeredgewidth=0.4, zorder=4)
        text = ref_label(r["species"], r["strain"])
        ax_d.text(tree_frac_d + 0.055, y, text, ha="left", va="center", fontsize=F["small_pt"],
                  color=INK if hl else INK_SOFT, fontstyle="italic",
                  fontweight="bold" if hl else "normal")
        if hl:
            record("D", name, "highlighted_reference", text)

# the distance the check reports from each bin to LJL80
for r in rd(FILES["bart_summary"]):
    record("D", r["bin_id"], "patristic_to_nearest_reference", r["patristic_to_nearest"])
    record("D", r["bin_id"], "nearest_reference", r["nearest_reference_species"])

seen, dhandles = set(), []
for r in d_tips:
    if r["kind"] == "bin":
        continue
    glabel = PD["group_labels"].get(r["group"], r["group"])
    if glabel in seen:
        continue
    seen.add(glabel)
    dhandles.append(plt.Line2D([], [], marker=group_marker(glabel), ls="", ms=2.2,
                               color=PD["group_colours"].get(glabel, "#BBBBBB"), label=glabel))
dhandles.append(plt.Line2D([], [], marker="s", ls="", ms=2.6, color=HOST_COLOUR["Nathusius bat"],
                           markeredgecolor=INK, markeredgewidth=0.3, label="bin, Nathusius’ bat"))
legd = ax_d.legend(handles=dhandles, loc="upper left", bbox_to_anchor=(-0.02, -0.02), ncol=2,
                   frameon=False, handletextpad=0.3, columnspacing=0.8, labelspacing=0.25)
legd._legend_box.align = "left"
letter(ax_d, "D", x=-0.27, y=1.045)
ax_d.text(-0.228, 1.045, tax_it("Bartonella") + " core-gene tree, Rhizobiaceae-rooted",
          transform=ax_d.transAxes, ha="left", va="bottom", fontsize=F["base_pt"], color=INK)

# ================================================================= write
fig.savefig(out_png, dpi=600, facecolor=SURFACE)
fig.savefig(out_pdf, facecolor=SURFACE)

with open(out_values, "w", newline="") as handle:
    w = csv.DictWriter(handle, fieldnames=["panel", "item", "field", "value"], delimiter="\t",
                       lineterminator="\n")
    w.writeheader()
    w.writerows(values)

caption = (
    "Genome-level checks of the binned pathogen groups. "
    f"(A) Average nucleotide identity of the {len(bins_a)} Escherichia bins against the {len(ref_order)} pinned "
    "panel genomes of the pathotype comparison, references grouped by pathotype; the strip on the right gives how "
    "many LEE, toxin, invasion and ColV marker genes are present, out of the number searched in each group "
    "(in brackets in the column header). Bin labels are in the host colours of Figure 1. "
    f"(B) Core-gene maximum-likelihood tree of the Campylobacter panel, {len(order_b)} tips, midpoint-rooted and "
    f"ladderised; dots mark the host group the reference was isolated from, squares the {n_bins_b} bins in their Figure 1 "
    + (f"host colour, and the label of the C. jejuni bin {jb} carries the sequence type of its sample, "
       f"ST-{c_st}{'' if crow['clonal_complex'].strip() else ' (no clonal complex assigned)'}. The bin alone "
       f"calls {jrow['loci_called']} of the {len(bin_al)} loci ({jrow['alleles']}) and lacks "
       f"{' and '.join(from_reads)}, so it has no complete ST of its own; "
       f"{' and '.join(f'{loc} ({comb_al[loc]})' for loc in from_reads)} "
       f"{'is' if len(from_reads) == 1 else 'are'} taken from the read pileup of the same sample, row {cb} of "
       f"the Campylobacter check's MLST table ({crow['note'].split('. ')[0]}). "
       if cb else
       f"host colour, and the label of the C. jejuni bin carries its MLST call ({st_text}; "
       f"{jrow['alleles']}). ")
    + "Nodes with support "
    f"≥ {PB['support_min']:g} carry a dot. "
    f"(C) Best ANI of the Vibrio cholerae bin to each panel group, with the 95 % species boundary and the "
    "seventh-pandemic expectation — all six pandemic-defining loci present and an O1 or O139 serogroup — "
    f"marked; {met} of {len(calls)} loci are present. "
    f"(D) Core-gene tree of the Bartonella panel, {len(order_d)} tips, rooted on the Rhizobiaceae outgroup; the two "
    "Nathusius' bat bins are squares and Bartonella sp. LJL80, the nearest reference of both, is in bold. "
    f"Drawn by the rule genome_checks_figure from the check result tables; plotted values in "
    "genome_checks_figure.tsv."
)
with open(out_caption, "w") as handle:
    handle.write(caption + "\n")

print(f"panel A {len(bins_a)} bins x {len(ref_order)} references")
print(f"panel B {len(order_b)} tips, {n_bins_b} bins, C. jejuni bin {st_text}, label {st_label}")
print(f"panel C {len(groups)} groups, pandemic markers present {met}/{len(calls)}")
print(f"panel D {len(order_d)} tips, rooted on {len(outgroup)} outgroup tips")
print(f"{len(values)} plotted values written to {out_values}")
