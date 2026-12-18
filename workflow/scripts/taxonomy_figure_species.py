"""Figure of the bacterial composition of each sample, from S1 and S3a; species-level blank-like flag.

Copy of taxonomy_figure.py with one change: the blank-like animals are those of the species-level rule
(blank_like_species.py), read from its table and recomputed here from the S3a species rows, instead of the seven-genus
rule. Bars, order, colours and the low-load circles are those of taxonomy_figure.py.

One column per sample: the 60 animals grouped by host (settings order) and ordered within a group by bacterial cell
equivalents (highest first), then the two extraction blanks.
  top     bacterial cell equivalents (S1 `cell_equivalents`, log axis, lines at `load_low` and `load_high`);
  main    share of bacterial reads by genus (S3a, rank `genus`, `share_of_bacterial_reads`): the `top_genera` genera
          with the highest mean share over the 60 animals in colour, stacked commonest first from the bottom, all
          other genera summed in grey;
  strip   host group (Figure 1 colours), blanks in `blank_colour`;
  symbols filled triangle = blank-like animal (species flagged against Blank2 or Blank3, share in the blank >
          `flag_fraction` of the share in the animal, together >= `blank_like_share` of the bacterial reads, the
          definition of blank_like_species.py; the set must equal that table), open circle = animal below `load_low`.
The TSV holds the plotted values, one row per column of the figure.

usage: taxonomy_figure.py <settings json> <S1_samples.tsv> <S3a_read_profiles.tsv>
                          <blank_like_animals_species_flag.tsv> <out tsv> <out png> <out pdf>
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

if len(sys.argv) != 8:
    sys.exit(__doc__)
settings_json, s1_path, s3a_path, bl_path, out_tsv, out_png, out_pdf = sys.argv[1:8]
S = json.loads(settings_json)
LOW, HIGH = float(S["load_low"]), float(S["load_high"])
HOSTS = S["hosts"]
N_TOP = int(S["top_genera"])
COLOURS = S["genus_colours"]
if len(COLOURS) != N_TOP:
    sys.exit(f"{len(COLOURS)} genus colours for {N_TOP} genera")

# ---------------------------------------------------------------- data
s1 = pd.read_csv(s1_path, sep="\t")
animals = s1[s1["group"] == "sample"].copy()
blanks = s1[s1["group"] == "control"].copy()
if len(animals) != int(S["expected_animals"]):
    sys.exit(f"expected {S['expected_animals']} animals, found {len(animals)}")
if set(animals["host"]) != {h["host"] for h in HOSTS}:
    sys.exit(f"host groups in S1 {sorted(set(animals['host']))} differ from settings")
blanks["label"] = blanks["sample_id"].str.replace("_shotgun", "", regex=False)
if sorted(blanks["label"]) != sorted(S["expected_blanks"]):
    sys.exit(f"expected blanks {S['expected_blanks']}, found {sorted(blanks['label'])}")
blanks = blanks.set_index("label").loc[S["expected_blanks"]].reset_index()

s3a = pd.read_csv(s3a_path, sep="\t", dtype={"taxid": str})
gen = s3a[s3a["rank"] == "genus"]
shares = gen.pivot_table(index="run_accession", columns="taxon", values="share_of_bacterial_reads",
                         aggfunc="sum", fill_value=0.0)
runs = list(animals["run_accession"]) + list(blanks["run_accession"])
missing = [r for r in runs if r not in shares.index]
if missing:
    sys.exit(f"no genus rows in S3a for {missing}")
total = shares.loc[runs].sum(axis=1)
if (abs(total - 1) > 1e-4).any():
    sys.exit(f"genus shares do not sum to 1: {total[abs(total - 1) > 1e-4].to_dict()}")
mean_animals = shares.loc[animals["run_accession"]].mean().sort_values(ascending=False, kind="stable")
TOP = list(mean_animals.index[:N_TOP])

# Blank-like animals (species rule), checked against blank_like_species.
sp = s3a[(s3a["rank"] == "species") & s3a["run_accession"].isin(animals["run_accession"])]
flagged = sp[(sp["Blank2_share"] > float(S["flag_fraction"]) * sp["share_of_bacterial_reads"])
             | (sp["Blank3_share"] > float(S["flag_fraction"]) * sp["share_of_bacterial_reads"])]
bl_share = flagged.groupby("run_accession")["share_of_bacterial_reads"].sum()
animals["blank_like"] = animals["run_accession"].map(lambda r: bl_share.get(r, 0.0) >= float(S["blank_like_share"]))
ref = set(pd.read_csv(bl_path, sep="\t")["run_accession"])
mine = set(animals.loc[animals["blank_like"], "run_accession"])
if mine != ref:
    sys.exit(f"blank-like animals differ from blank_like_species: only here {sorted(mine - ref)}, "
             f"only there {sorted(ref - mine)}")
animals["low_load"] = animals["cell_equivalents"] < LOW

# Column order and x positions: one empty slot between host groups and before the blanks.
cols, x, pos = [], [], 0.0
for h in HOSTS:
    d = animals[animals["host"] == h["host"]].sort_values(["cell_equivalents", "run_accession"],
                                                           ascending=[False, True])
    for _, r in d.iterrows():
        cols.append({"run": r["run_accession"], "label": r["sample_id"].replace("_shotgun", ""),
                     "host": h["label"], "colour": h["colour"], "cells": r["cell_equivalents"],
                     "blank_like": bool(r["blank_like"]), "low_load": bool(r["low_load"])})
        x.append(pos)
        pos += 1
    pos += 1
for _, r in blanks.iterrows():
    cols.append({"run": r["run_accession"], "label": r["label"], "host": "extraction blank",
                 "colour": S["blank_colour"], "cells": r["cell_equivalents"], "blank_like": False, "low_load": False})
    x.append(pos)
    pos += 1
x = np.array(x)
mat = np.array([[shares.at[c["run"], g] for g in TOP] for c in cols])
other = 1 - mat.sum(axis=1)

tsv = pd.DataFrame({
    "position": range(1, len(cols) + 1),
    "run_accession": [c["run"] for c in cols],
    "sample": [c["label"] for c in cols],
    "host_group": [c["host"] for c in cols],
    "cell_equivalents": [c["cells"] for c in cols],
    "below_load_low": ["yes" if c["low_load"] else "no" for c in cols],
    "blank_like": ["yes" if c["blank_like"] else "no" for c in cols],
})
for j, g in enumerate(TOP):
    tsv[f"share_{g}"] = np.round(mat[:, j], 6)
tsv["share_other_genera"] = np.round(other, 6)
tsv.to_csv(out_tsv, sep="\t", index=False)

# ---------------------------------------------------------------- figure
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6.5,
    "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
INK, MUTED = "#222222", "#6b6b6b"
W, H = float(S["width_mm"]), float(S["height_mm"])
fig = plt.figure(figsize=(W * MM, H * MM))


def axes_mm(left, bottom, width, height):
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


L, R = 17.0, 3.0
PW = W - L - R
xlim = (x[0] - 0.7, x[-1] + 0.7)
# Vertical layout from the bottom, in mm.
Y_LEG, H_LEG = 1.0, 8.0
Y_SYM, H_SYM = 37.0, 5.6
Y_STRIP, H_STRIP = Y_SYM + H_SYM + 0.4, 2.6
Y_MAIN = Y_STRIP + H_STRIP + 0.6
Y_TOP, H_TOP = H - 6.0 - 27.0, 27.0
H_MAIN = Y_TOP - 4.0 - Y_MAIN

# top: cell equivalents
top = axes_mm(L, Y_TOP, PW, H_TOP)
cells = np.array([c["cells"] for c in cols], float)
top.scatter(x, cells, s=9, c=[c["colour"] for c in cols], linewidths=0, zorder=3)
top.set_yscale("log")
top.set_ylim(cells.min() / 2, cells.max() * 2)
for y in (LOW, HIGH):
    top.axhline(y, color=MUTED, lw=0.6, ls=(0, (3, 2)), zorder=1)
    top.text(xlim[1], y, f"{y:g}", ha="right", va="bottom", fontsize=6, color=MUTED)
top.set_xlim(*xlim)
top.set_xticks([])
top.set_ylabel("Bacterial cell\nequivalents")
top.spines[["top", "right", "bottom"]].set_visible(False)
# host group names above the top panel
groups = [(h["label"], [i for i, c in enumerate(cols) if c["host"] == h["label"]]) for h in HOSTS]
groups.append(("Blanks", [i for i, c in enumerate(cols) if c["host"] == "extraction blank"]))
for name, idx in groups:
    top.text((x[idx[0]] + x[idx[-1]]) / 2, 1.06, name, transform=top.get_xaxis_transform(), ha="center",
             va="bottom", fontsize=7, color=INK)

# main: stacked genus shares
main = axes_mm(L, Y_MAIN, PW, H_MAIN)
bottom = np.zeros(len(cols))
handles = []
for j, g in enumerate(TOP):
    handles.append(main.bar(x, mat[:, j], bottom=bottom, width=0.82, color=COLOURS[j], linewidth=0, label=g))
    bottom += mat[:, j]
handles.append(main.bar(x, other, bottom=bottom, width=0.82, color=S["other_colour"], linewidth=0,
                        label="Other genera"))
main.set_xlim(*xlim)
main.set_ylim(0, 1)
main.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "25", "50", "75", "100"])
main.set_ylabel("Share of bacterial reads (%)")
main.set_xticks([])
main.spines[["top", "right", "bottom"]].set_visible(False)

# host strip
strip = axes_mm(L, Y_STRIP, PW, H_STRIP)
strip.bar(x, 1, width=1.0, color=[c["colour"] for c in cols], linewidth=0)
strip.set_xlim(*xlim)
strip.set_ylim(0, 1)
strip.axis("off")
strip.text(-0.01, 0.5, "Host", transform=strip.transAxes, ha="right", va="center", fontsize=6)

# symbol rows and sample labels
sym = axes_mm(L, Y_SYM, PW, H_SYM)
sym.set_xlim(*xlim)
sym.set_ylim(-0.5, 1.5)
bl = [xi for xi, c in zip(x, cols) if c["blank_like"]]
lo = [xi for xi, c in zip(x, cols) if c["low_load"]]
sym.scatter(bl, [1] * len(bl), marker="^", s=9, color=INK, linewidths=0)
sym.scatter(lo, [0] * len(lo), marker="o", s=8, facecolors="white", edgecolors=INK, linewidths=0.6)
sym.text(-0.01, 0.75, "Blank-like", transform=sym.transAxes, ha="right", va="center", fontsize=6)
sym.text(-0.01, 0.25, f"<{LOW:g} cells", transform=sym.transAxes, ha="right", va="center", fontsize=6)
sym.set_yticks([])
sym.set_xticks(x, [c["label"] for c in cols], rotation=90, fontsize=6)
sym.tick_params(axis="x", length=0, pad=1.5)
for s in sym.spines.values():
    s.set_visible(False)

# legend
leg = axes_mm(L, Y_LEG, PW, H_LEG)
leg.axis("off")
lg = leg.legend(handles=handles, loc="center", ncol=7, frameon=False, handlelength=1.0, handleheight=0.9,
           handletextpad=0.4, columnspacing=1.0, borderaxespad=0,
           prop={"style": "italic", "size": 6.5})
lg.get_texts()[-1].set_fontstyle("normal")

fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})
print(f"columns {len(cols)}; top genera {', '.join(TOP)}; blank-like {len(mine)} "
      f"({animals.loc[animals['blank_like'], 'host'].value_counts().to_dict()}); below {LOW:g}: "
      f"{int(animals['low_load'].sum())}")
