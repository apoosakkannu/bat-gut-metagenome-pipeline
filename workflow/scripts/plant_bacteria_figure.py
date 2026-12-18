"""Figure 7, "Plant-associated bacteria in bats", from committed tables; nothing is recomputed.

Panel A  the 34 bat bins of the plant- and insect-surface genera: T1a of the Erwiniaceae cross-check (e785f7f),
         the two low-quality bins left out; one stacked bar per bat, coloured and hatched by GTDB genus.
Panel B  the hrp and hrc markers of the bat bins with at least `min_secretion_genes` distinct hrp/hrc markers after
         the final blank cleaning (S7p, columns *_final; contig rule B_clean_density).
Panel C  bat samples by diet: the public bats of S11a (plant-eating = fruit and nectar diets) and our 18 Nathusius'
         bats (insect-eating), with how many samples carry a bin of the same genera (public: S11b; ours: T1a),
         low-quality bins left out of both, as in panel A.

170 mm wide, at most 225 mm high, every font at least 6 pt, colour-blind-safe palette, a shape or hatch as well as a
colour wherever a mark carries meaning.

usage: plant_bacteria_figure.py <@settings json> <out.png> <out.pdf> <out.tsv>
"""
import csv
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.lines as mlines  # noqa: E402
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

MM = 1 / 25.4
arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
OUT_PNG, OUT_PDF, OUT_TSV = sys.argv[2], sys.argv[3], sys.argv[4]
INK, INK_SOFT, GRID, SURFACE = "#222222", "#6b6b6b", "#e6e6e6", "#fbfaf8"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 6.5, "axes.labelsize": 6.5, "xtick.labelsize": 6,
    "ytick.labelsize": 6, "legend.fontsize": 6, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
    "ytick.major.width": 0.5, "pdf.fonttype": 42, "svg.fonttype": "none",
})


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def it(text):
    return r"$\it{" + text.replace("_", r"\_").replace(" ", r"\ ") + "}$"


GENERA = S["genus_order"]
# ----------------------------------------------------------------- data
t1a = [r for r in rd(S["t1a"]) if r["quality"] != S["drop_quality"]]
if len(t1a) != S["expected_bins"]:
    sys.exit(f"panel A expects {S['expected_bins']} bins, T1a gives {len(t1a)}")
if {r["gtdb_genus"] for r in t1a} - set(GENERA):
    sys.exit(f"T1a genera outside genus_order: {sorted({r['gtdb_genus'] for r in t1a} - set(GENERA))}")
sample_of = {}
for r in t1a:
    sample_of.setdefault(r["sample_id"].replace("_shotgun", ""), []).append(r["gtdb_genus"])
bats = sorted(sample_of, key=lambda s: (-len(sample_of[s]), s))

s7p = rd(S["s7p"])
sec = [r for r in s7p if r["host"] == S["our_bat_host"] and r["bin"] != "unbinned"
       and int(r["hrp_hrc_markers_final"]) >= S["min_secretion_genes"]]
sec.sort(key=lambda r: -int(r["hrp_hrc_markers_final"]))
if len(sec) != S["expected_secretion_bins"]:
    sys.exit(f"panel B expects {S['expected_secretion_bins']} bins, S7p gives {len(sec)}")
# Species names of the panel-B bins from S4 (508 bins); T1a covers only the Erwiniaceae-related genera.
s4_species = {(r["sample_id"].replace("_shotgun", ""), r["bin"]): r["gtdb_species"] for r in rd(S["s4"])}

diet_of = S["diet_groups"]
s11a = rd(S["s11a"])
s11b = [r for r in rd(S["s11b"]) if r["gtdb_genus"] in GENERA and r["quality"] != S["drop_quality"]]
if len(s11b) != S["expected_public_bins"]:
    sys.exit(f"panel C expects {S['expected_public_bins']} public-bat bins, S11b gives {len(s11b)}")
pub_with = {r["sample"] for r in s11b}
ours = [r["sample_id"].replace("_shotgun", "") for r in rd(S["s1"]) if r.get("host") == S["our_bat_host"]]
cohort = [(r["sample"], diet_of.get(r["diet"], "other"), "public", r["sample"] in pub_with) for r in s11a]
cohort += [(s, "insect", "ours", s in sample_of) for s in ours]

out = []
for b in bats:
    for g in GENERA:
        if sample_of[b].count(g):
            out.append({"panel": "A", "key": b, "item": g, "value": sample_of[b].count(g)})
for r in sec:
    for m in r["hrp_hrc_markers_final_list"].split(";"):
        out.append({"panel": "B", "key": f"{r['sample_id']} {r['bin']}", "item": m, "value": 1})
for d in ("plant", "insect"):
    for src in ("public", "ours"):
        grp = [c for c in cohort if c[1] == d and c[2] == src]
        if grp:
            out.append({"panel": "C", "key": f"{d}-eating", "item": f"{src} samples", "value": len(grp)})
            out.append({"panel": "C", "key": f"{d}-eating", "item": f"{src} samples with a bin of these genera",
                        "value": sum(c[3] for c in grp)})
with open(OUT_TSV, "w", newline="") as fh:
    w = csv.DictWriter(fh, ["panel", "key", "item", "value"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)

# ----------------------------------------------------------------- figure
W, H = S["width_mm"], S["height_mm"]
fig = plt.figure(figsize=(W * MM, H * MM), facecolor=SURFACE)


def axes_mm(x, y, w, h):
    return fig.add_axes([x / W, y / H, w / W, h / H])


def finish(ax, letter, title, dy=1.08):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_facecolor(SURFACE)
    ax.text(-S["left_mm"] / (W - S["left_mm"] - S["legend_w_mm"]) + 0.01, dy, letter, transform=ax.transAxes,
            fontsize=8, fontweight="bold", va="top")
    ax.text(0.0, dy, title, transform=ax.transAxes, fontsize=6.5, va="top", color=INK)


COL = dict(zip(GENERA, S["genus_colours"]))
HATCH = dict(zip(GENERA, S["genus_hatches"]))
AX_W = W - S["left_mm"] - S["legend_w_mm"]

# A
a_y = H - S["top_mm"] - S["panel_a_mm"]
ax = axes_mm(S["left_mm"], a_y, AX_W, S["panel_a_mm"])
for i, b in enumerate(bats):
    bottom = 0
    for g in GENERA:
        n = sample_of[b].count(g)
        if n:
            ax.bar(i, n, bottom=bottom, color=COL[g], edgecolor=INK, linewidth=0.4, hatch=HATCH[g], width=0.74)
            bottom += n
ax.set_xticks(range(len(bats)), bats, rotation=40, ha="right", rotation_mode="anchor")
ax.set_ylabel("Bins")
ax.set_xlim(-0.7, len(bats) - 0.3)
ax.yaxis.grid(True, color=GRID, lw=0.5)
ax.set_axisbelow(True)
finish(ax, "A", f"{len(t1a)} bins of plant- and insect-surface genera in {len(bats)} Nathusius’ bats")
present = [g for g in GENERA if any(g in v for v in sample_of.values())]
leg = ax.legend(handles=[mpatches.Patch(facecolor=COL[g], edgecolor=INK, linewidth=0.4, hatch=HATCH[g], label=g)
                         for g in present], loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False,
                handlelength=1.1, handleheight=1.0, labelspacing=0.35, borderaxespad=0)
for t, g in zip(leg.get_texts(), present):
    t.set_text(it(g))

# B
b_y = a_y - S["gap_mm"] - S["panel_b_mm"]
ax = axes_mm(S["left_mm"], b_y, AX_W, S["panel_b_mm"])
KIND_COL = dict(zip(["hrp", "hrc"], S["kind_colours"]))
KIND_MARK = dict(zip(["hrp", "hrc"], S["kind_markers"]))
labels = []
for yi, r in enumerate(sec):
    sp = s4_species.get((r["sample_id"], r["bin"]), "") or r["bin_gtdb_genus"]
    labels.append(f"{it(sp)}\nbat {r['sample_id']}")
    markers = sorted(r["hrp_hrc_markers_final_list"].split(";"), key=lambda m: (m[:3], m))
    for xi, m in enumerate(markers):
        k = m[:3].lower()
        ax.plot([xi], [yi], marker=KIND_MARK[k], ms=3.8, color=KIND_COL[k], markeredgecolor=INK,
                markeredgewidth=0.3, linestyle="none")
        ax.text(xi, yi - 0.3, it(m), ha="center", va="bottom", fontsize=6, rotation=90)
ax.set_yticks(range(len(sec)), labels)
ax.set_ylim(len(sec) - 0.45, -1.15)
ax.set_xlim(-0.6, max(len(r["hrp_hrc_markers_final_list"].split(";")) for r in sec) - 0.4)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
finish(ax, "B", f"hrp and hrc genes of the {len(sec)} bat bins with at least {S['min_secretion_genes']} "
                "after blank cleaning")
ax.legend(handles=[mlines.Line2D([], [], marker=KIND_MARK[k], ls="", ms=4, color=KIND_COL[k], markeredgecolor=INK,
                                 markeredgewidth=0.3, label=lab) for k, lab in S["kind_labels"].items()],
          loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, handlelength=1.0, borderaxespad=0)

# C
c_y = b_y - S["gap_mm"] - S["panel_c_mm"]
ax = axes_mm(S["left_mm"], c_y, AX_W, S["panel_c_mm"])
src_col = dict(zip(["public", "ours"], S["cohort_colours"]))
src_hatch = dict(zip(["public", "ours"], S["cohort_hatches"]))
for gi, d in enumerate(("plant", "insect")):
    left = 0
    for src in ("public", "ours"):
        grp = [c for c in cohort if c[1] == d and c[2] == src]
        if not grp:
            continue
        ax.barh(gi, len(grp), left=left, color=src_col[src], edgecolor=INK, linewidth=0.4, hatch=src_hatch[src],
                height=0.55)
        ax.text(left + len(grp) / 2, gi, f"{sum(c[3] for c in grp)} of {len(grp)}", ha="center", va="center",
                fontsize=6, color="white" if src == "ours" else INK,
                bbox=None if src != "ours" else {"boxstyle": "round,pad=0.15", "fc": src_col[src], "ec": "none"})
        left += len(grp)
ax.set_yticks([0, 1], ["Plant-eating", "Insect-eating"])
ax.set_ylim(1.5, -0.5)
ax.set_xlabel("Bat samples (in each bar: samples with a bin of these genera, of all)")
ax.xaxis.grid(True, color=GRID, lw=0.5)
ax.set_axisbelow(True)
finish(ax, "C", f"Bat samples by diet: public bats (S11, {len(s11b)} bins of these genera) and our 18 "
                "Nathusius’ bats", dy=1.25)
ax.legend(handles=[mpatches.Patch(facecolor=src_col[s], edgecolor=INK, linewidth=0.4, hatch=src_hatch[s], label=lab)
                   for s, lab in S["cohort_labels"].items()], loc="upper left", bbox_to_anchor=(1.02, 1.0),
          frameon=False, handlelength=1.1, handleheight=1.0, borderaxespad=0)

fig.savefig(OUT_PNG, dpi=S["png_dpi"], facecolor=SURFACE)
fig.savefig(OUT_PDF, facecolor=SURFACE)
print(f"A: {len(t1a)} bins in {len(bats)} bats; B: " + ", ".join(f"{r['sample_id']} {r['bin']} "
      f"{r['hrp_hrc_markers_final']}" for r in sec) + f"; C: {len(s11b)} public-bat bins; "
      + "; ".join(f"{d}: {sum(c[3] for c in cohort if c[1] == d)} of {sum(1 for c in cohort if c[1] == d)}"
                  for d in ("plant", "insect")))
