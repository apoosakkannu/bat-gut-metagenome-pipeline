"""Resistome figure on contig set B, 1.5 kb floor: Figure 5 rebuilt on the final contig rules.

Same three panels, layout, host colours and marks as resistome_figure.py (Figure 5, a8f9ea5); only the contig and bin
layer changes. It now comes from the resistome results of 02a2e88 (docs/resistome_b_clean_density/animal_genes.tsv):
version `version` of the settings (B_clean_density: set B = Kraken2 bacteria + unclassified contigs, the contigs
graded strong_by_density and the contigs of the bins dropped by the bin rule removed), primary tier = contigs of at
least 1,500 bp. No search is rerun and the public bat run is not read.

Panel A  heat map, one row per animal and one column per acquired gene unit: the primary-tier units of the acquired
         set, every unit that is read-supported in the three-level table (S8a), and the units whose only contig call in
         an animal lies on the short tier (500-1,499 bp, partial genes). The cell colour is the highest level at which
         the unit is seen: reads only, contigs (primary-tier contig call, no bin), bins (unit in an analysis-set bin,
         `bins_509`). A short-tier-only call is never coloured as a contig call: its cell keeps the read colour (or
         none) and carries a small marker. Left of the map: host strip, filled triangle = blank-like animal, open
         circle = below `load_low` cell equivalents.
Panel B  distinct acquired gene units per host group at the read-supported, contig and bin level (primary tier).
Panel C  unchanged from Figure 5: identity to the closest reference gene of the bat native resistance calls against
         the Kraken2 genus of the contig.

Checks (the script exits on failure): the acquired calls are identical in B and in the plotted version in both tiers
(blank cleaning changes no acquired call); the contig-level carriers equal `carrier_v5_<version>` of the primary tier
in by_animal.tsv; the panel B counts equal settings `expected_counts`; the short-tier-only cells equal settings
`expected_short_only`.

usage: resistome_figure_set_b.py <settings json> <02a2e88 animal_genes.tsv> <02a2e88 by_animal.tsv>
                                 <S8a three levels.tsv> <S1_samples.tsv> <blank_like_animals.tsv>
                                 <bat_panel_origin.tsv> <card selected_genes.tsv> <out panel A tsv> <out panel B tsv>
                                 <out panel C tsv> <out png> <out pdf> <out caption txt>
"""
import json
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

if len(sys.argv) != 15:
    sys.exit(__doc__)
(settings_json, ag_path, by_animal_path, s8a_path, s1_path, bl_path, bpo_path, card_path,
 out_a, out_b, out_c, out_png, out_pdf, out_caption) = sys.argv[1:15]
S = json.loads(settings_json)
HOSTS = S["hosts"]
LOW = float(S["load_low"])
LEVELS = ["reads", "contigs", "bins"]
LEVEL_LABEL = {"reads": "Reads only", "contigs": "Contigs", "bins": "Bins"}
LEVEL_COLOUR = {k: S["level_colours"][k] for k in LEVELS}

# ---------------------------------------------------------------- animals
s1 = pd.read_csv(s1_path, sep="\t")
animals = s1[s1["group"] == "sample"].copy()
if len(animals) != int(S["expected_animals"]):
    sys.exit(f"expected {S['expected_animals']} animals, found {len(animals)}")
if set(animals["host"]) != {h["host"] for h in HOSTS}:
    sys.exit(f"host groups in S1 {sorted(set(animals['host']))} differ from settings")
blank_like = set(pd.read_csv(bl_path, sep="\t")["run_accession"])
if not blank_like <= set(animals["run_accession"]):
    sys.exit("blank-like table has runs that are not animals of S1")

rows = []
for h in HOSTS:
    d = animals[animals["host"] == h["host"]].sort_values(["cell_equivalents", "run_accession"],
                                                          ascending=[False, True])
    for _, r in d.iterrows():
        rows.append({"run": r["run_accession"], "sample_id": r["sample_id"],
                     "label": r["sample_id"].replace("_shotgun", ""), "host": h["label"], "colour": h["colour"],
                     "cells": float(r["cell_equivalents"]), "blank_like": r["run_accession"] in blank_like,
                     "low_load": float(r["cell_equivalents"]) < LOW})

# ---------------------------------------------------------------- calls
VERSION = S["version"]
PRIMARY, SHORT = S["primary_tier"], S["short_tier"]
ag_all = pd.read_csv(ag_path, sep="\t", dtype=str).fillna("")
for col in ("in_acquired_set", "bins_509", "contigs"):
    for tier in (PRIMARY, SHORT):
        d = ag_all[ag_all["length_tier"] == tier]
        if not (d[f"{col}_B"] == d[f"{col}_{VERSION}"]).all():
            sys.exit(f"{col} differs between B and {VERSION} in the {tier} tier: blank cleaning changes an acquired call")
ag_all = ag_all[ag_all[f"in_acquired_set_{VERSION}"] == "1"]
ag = ag_all[ag_all["length_tier"] == PRIMARY]
short = ag_all[ag_all["length_tier"] == SHORT]
s8 = pd.read_csv(s8a_path, sep="\t", dtype=str).fillna("")
runs = {r["run"] for r in rows}
for name, df in (("acquired table", ag_all), ("three-level table", s8)):
    extra = set(df["run_accession"]) - runs
    if extra:
        sys.exit(f"{name} has runs that are not animals: {sorted(extra)}")

# unit -> class string, from the acquired table and (for read-only units) the curated class of the three-level table.
cls = {}
for _, r in ag_all.iterrows():
    cls[r["gene_unit"]] = r["class"]
for unit, cl in S["read_only_classes"].items():
    cls.setdefault(unit, cl)

level = defaultdict(dict)  # run -> unit -> level (primary-tier contigs and bins, then reads)
for _, r in ag.iterrows():
    level[r["run_accession"]][r["gene_unit"]] = "bins" if r[f"bins_509_{VERSION}"] else "contigs"
for _, r in s8.iterrows():
    if r["read_supported"] != "1":
        continue
    if level[r["run_accession"]].get(r["gene"]) is None:
        level[r["run_accession"]][r["gene"]] = "reads"
# short tier: a unit with a short-tier call in an animal where it has no primary-tier call
short_only = defaultdict(set)  # run -> units
for _, r in short.iterrows():
    if level[r["run_accession"]].get(r["gene_unit"]) not in ("contigs", "bins"):
        short_only[r["run_accession"]].add(r["gene_unit"])
sample_of = {r["run"]: r["sample_id"] for r in rows}
got = sorted(f"{sample_of[run]}:{u}" for run, us in short_only.items() for u in us)
if got != sorted(S["expected_short_only"]):
    sys.exit(f"short-tier-only calls {got} differ from expected_short_only {sorted(S['expected_short_only'])}")
units = sorted({u for d in level.values() for u in d} | {u for us in short_only.values() for u in us})
missing = [u for u in units if u not in cls]
if missing:
    sys.exit(f"no antibiotic class for {missing}; add them to read_only_classes")


def class_group(unit):
    parts = [p for p in cls[unit].split(";") if p]
    return parts[0] if len(parts) == 1 else "multidrug"


GROUPS = S["class_groups"]
unknown = {class_group(u) for u in units} - {g["key"] for g in GROUPS}
if unknown:
    sys.exit(f"class groups {sorted(unknown)} are not in settings")
columns = []
for g in GROUPS:
    for u in sorted(u for u in units if class_group(u) == g["key"]):
        columns.append({"unit": u, "group": g["key"], "group_label": g["label"], "label": S["gene_labels"].get(u, u)})

a_rows = []
for r in rows:
    for c in columns:
        lv = level[r["run"]].get(c["unit"], "")
        so = c["unit"] in short_only.get(r["run"], set())
        if lv or so:
            a_rows.append({"run_accession": r["run"], "sample_id": r["sample_id"], "host_group": r["host"],
                           "cell_equivalents": r["cells"], "blank_like": "yes" if r["blank_like"] else "no",
                           "below_load_low": "yes" if r["low_load"] else "no", "gene_unit": c["unit"],
                           "gene_label": c["label"], "class_group": c["group_label"], "highest_level": lv or "none",
                           "short_tier_only": "yes" if so else "no"})
pd.DataFrame(a_rows).to_csv(out_a, sep="\t", index=False)

# ---------------------------------------------------------------- panel B
host_of = {r["run"]: r["host"] for r in rows}
counts = {h["label"]: {lv: set() for lv in LEVELS} for h in HOSTS}
for run, d in level.items():
    c = counts[host_of[run]]
    for unit, lv in d.items():
        c["reads"].add(unit) if lv == "reads" else None
        if lv in ("contigs", "bins"):
            c["contigs"].add(unit)
        if lv == "bins":
            c["bins"].add(unit)
# read-supported units are counted at the read level whatever their contig/bin status
for _, r in s8.iterrows():
    if r["read_supported"] == "1":
        counts[host_of[r["run_accession"]]]["reads"].add(r["gene"])

b_rows = [{"host_group": h["label"], "animals": sum(1 for r in rows if r["host"] == h["label"]),
           **{f"genes_{lv}": len(counts[h["label"]][lv]) for lv in LEVELS},
           **{f"gene_list_{lv}": ";".join(sorted(counts[h["label"]][lv])) for lv in LEVELS}}
          for h in HOSTS]
pd.DataFrame(b_rows).to_csv(out_b, sep="\t", index=False)

# the counts must be the expected ones, and the contig carriers those of the 02a2e88 by-animal table
for h in HOSTS:
    got = [len(counts[h["label"]][lv]) for lv in LEVELS]
    if got != S["expected_counts"][h["host"]]:
        sys.exit(f"{h['label']} reads/contigs/bins {got}, expected {S['expected_counts'][h['host']]}")
by_animal = pd.read_csv(by_animal_path, sep="\t")
by_animal = by_animal[by_animal["length_tier"] == PRIMARY]
carriers = set(by_animal.loc[by_animal[f"carrier_v5_{VERSION}"] == 1, "run_accession"])
mine = {run for run, d in level.items() if any(lv in ("contigs", "bins") for lv in d.values())}
if mine != carriers:
    sys.exit(f"contig-level carriers differ from the acquired table: {sorted(mine ^ carriers)}")

# ---------------------------------------------------------------- panel C
NATIVE = S["native_genes"]
bpo = pd.read_csv(bpo_path, sep="\t", dtype=str).fillna("")
card = pd.read_csv(card_path, sep="\t", dtype=str).fillna("")
c_rows = []
for _, r in bpo.iterrows():
    spec = next((n for n in NATIVE if n["source"] == "panel" and n["key"] == r["panel_gene"]), None)
    if spec is None:
        continue
    allele = r["closest_reference_gene"] or r["closest_reference"].split("_")[0]
    c_rows.append({"gene": spec["label"], "sample": r["sample_id"].replace("_shotgun", ""),
                   "closest_reference_gene": allele,
                   "reference_species": r["closest_reference_species"], "identity": float(r["identity"]),
                   "coverage": float(r["coverage"]), "contig_taxon": r["contig_genus"],
                   "contig_rank": "G" if r["contig_genus"] else "", "origin_call": r["origin_call"]})
for _, r in card.iterrows():
    spec = next((n for n in NATIVE if n["source"] == "card" and n["key"] == r["card_model_name"]), None)
    if spec is None or not r["host_group"].startswith(S["bat_prefix"]):
        continue
    taxon, rank = r["contig_taxon"], r["contig_taxon_rank"]
    c_rows.append({"gene": spec["label"], "sample": r["sample_id"].replace("_shotgun", ""),
                   "closest_reference_gene": r["closest_reference_allele"],
                   "reference_species": r["reference_species"], "identity": float(r["identity"]),
                   "coverage": float(r["coverage"]), "contig_taxon": taxon.split()[0] if rank == "S" else taxon,
                   "contig_rank": rank, "origin_call": r["call"]})
if not c_rows:
    sys.exit("no native-gene calls found")
for row in c_rows:
    if row["contig_rank"] == "G" or (row["contig_rank"] == "S" and row["contig_taxon"]):
        row["category"] = row["contig_taxon"]
    elif row["contig_rank"] == "U" or row["contig_taxon"] == "unclassified":
        row["category"] = S["category_unclassified"]
    elif row["contig_rank"]:
        row["category"] = f"{row['contig_taxon']}{S['category_above_genus']}"
    else:
        row["category"] = S["category_no_contig"]
c = pd.DataFrame(c_rows)
tail = [S["category_unclassified"], S["category_no_contig"]]
named = sorted({x for x in c["category"] if x not in tail})
cats = named + [t for t in tail if t in set(c["category"])]
gene_order = [n["label"] for n in NATIVE if n["label"] in set(c["gene"])]
c["gene"] = pd.Categorical(c["gene"], gene_order)
c = c.sort_values(["gene", "category", "sample"]).reset_index(drop=True)
c.drop(columns=["contig_rank"]).to_csv(out_c, sep="\t", index=False)

# ---------------------------------------------------------------- figure
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
    "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})
INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"
W = float(S["width_mm"])
ROW = float(S["row_mm"])
COL = float(S["col_mm"])
H_A = len(rows) * ROW
H_BC = float(S["bc_height_mm"])
TOP_LABELS = float(S["gene_label_mm"])
BOTTOM = float(S["bottom_mm"])        # room for the panel c category labels
GAP_BC = 11.0                          # between the heat-map legend and the panel b/c axes
LEG_H = 6.0
H = BOTTOM + H_BC + GAP_BC + LEG_H + H_A + TOP_LABELS + 4.0
fig = plt.figure(figsize=(W * MM, H * MM))


def axes_mm(left, bottom, width, height):
    return fig.add_axes([left / W, bottom / H, width / W, height / H])


# --- panel A
L_LAB = 34.0          # host bracket and sample labels
L_SYM = 7.0           # host strip + two symbol columns
x_map = []
pos = 0.0
for i, col in enumerate(columns):
    if i and col["group"] != columns[i - 1]["group"]:
        pos += 0.6
    x_map.append(pos)
    pos += 1
n_slots = pos
MAP_W = min(n_slots * COL, W - L_LAB - L_SYM - 3.0)
Y_A = H - TOP_LABELS - H_A - 4.0
hm = axes_mm(L_LAB + L_SYM, Y_A, MAP_W, H_A)
hm.set_xlim(-0.5, n_slots - 0.5)
hm.set_ylim(len(rows) - 0.5, -0.5)
for j, x in enumerate(x_map):
    for i, r in enumerate(rows):
        lv = level[r["run"]].get(columns[j]["unit"], "")
        hm.add_patch(plt.Rectangle((x - 0.5, i - 0.5), 1, 1, linewidth=0,
                                   facecolor=LEVEL_COLOUR[lv] if lv else "#f7f7f7"))
for j, x in enumerate(x_map):
    for i, r in enumerate(rows):
        if columns[j]["unit"] in short_only.get(r["run"], set()):
            hm.plot([x], [i], marker="D", ms=2.0, color=INK, markeredgewidth=0, linestyle="none", zorder=4)
for i in range(len(rows) + 1):
    hm.axhline(i - 0.5, color="white", lw=0.4, zorder=3)
for j, x in enumerate(x_map):
    hm.axvline(x - 0.5, color="white", lw=0.4, zorder=3)
    hm.axvline(x + 0.5, color="white", lw=0.4, zorder=3)
hm.set_xticks(x_map, [c["label"] for c in columns], rotation=90, fontsize=6, style="italic")
hm.xaxis.set_ticks_position("top")
hm.tick_params(axis="x", length=0, pad=2)
hm.set_yticks([])
for s in hm.spines.values():
    s.set_visible(False)
# class bands above the gene labels
shown = [g for g in GROUPS if any(c["group"] == g["key"] for c in columns)]
for k, g in enumerate(shown):
    idx = [j for j, c in enumerate(columns) if c["group"] == g["key"]]
    # the narrow groups would collide on one line, so the labels alternate between two heights
    band_y = 1 + (TOP_LABELS - 3.2 - (k % 2) * 3.2) / H_A
    x0, x1 = x_map[idx[0]] - 0.5, x_map[idx[-1]] + 0.5
    hm.plot([x0, x1], [band_y, band_y], transform=hm.get_xaxis_transform(), color=MUTED, lw=0.8,
            clip_on=False, solid_capstyle="butt")
    hm.text((x0 + x1) / 2, band_y + 0.003, g["label"], transform=hm.get_xaxis_transform(), ha="center", va="bottom",
            fontsize=6, color=INK, clip_on=False)

# host strip, symbols and sample labels
sym = axes_mm(L_LAB, Y_A, L_SYM - 1.0, H_A)
sym.set_xlim(0, 3)
sym.set_ylim(len(rows) - 0.5, -0.5)
sym.axis("off")
for i, r in enumerate(rows):
    sym.add_patch(plt.Rectangle((0.05, i - 0.5), 0.9, 1, linewidth=0, facecolor=r["colour"]))
    if r["blank_like"] and S.get("show_blank_like", False):  # category dropped (author, 27 Nov)
        sym.plot([1.5], [i], marker="^", ms=2.6, color=INK, linestyle="none")
    if r["low_load"]:
        sym.plot([2.5], [i], marker="o", ms=2.4, markerfacecolor="white", markeredgecolor=INK,
                 markeredgewidth=0.5, linestyle="none")
lab = axes_mm(0, Y_A, L_LAB, H_A)
lab.set_xlim(0, 1)  # 0 - 0.18 host bracket and name, 0.2 - 1 sample labels
lab.set_ylim(len(rows) - 0.5, -0.5)
lab.axis("off")
for i, r in enumerate(rows):
    lab.text(1.0, i, r["label"], ha="right", va="center", fontsize=6, color=INK)
# host group brackets at the far left
for h in HOSTS:
    idx = [i for i, r in enumerate(rows) if r["host"] == h["label"]]
    lab.plot([0.03, 0.03], [idx[0] - 0.4, idx[-1] + 0.4], color=h["colour"], lw=1.4, solid_capstyle="butt")
    lab.text(0.07, (idx[0] + idx[-1]) / 2, h["label"], rotation=90, ha="left", va="center", fontsize=6, color=INK)
hm.text(-(L_LAB + L_SYM) / MAP_W, 1 + (TOP_LABELS - 1.0) / H_A, "A", transform=hm.transAxes, ha="left", va="top",
        fontsize=9, fontweight="bold", clip_on=False)

# --- heat-map legend, directly under panel a
leg = axes_mm(L_LAB, Y_A - LEG_H - 3.0, W - L_LAB - 4.0, LEG_H)
leg.axis("off")
handles = [plt.Line2D([], [], marker="s", ms=4.6, linestyle="none", markerfacecolor=LEVEL_COLOUR[lv],
                      markeredgecolor="none", label=LEVEL_LABEL[lv]) for lv in LEVELS]
handles += ([plt.Line2D([], [], marker="^", ms=3.2, linestyle="none", color=INK, label="Blank-like animal")]
            if S.get("show_blank_like", False) else [])
handles += [plt.Line2D([], [], marker="o", ms=3.0, linestyle="none", markerfacecolor="white", markeredgecolor=INK,
                       markeredgewidth=0.5, label=f"< {LOW:g} cell equivalents"),
            plt.Line2D([], [], marker="D", ms=2.4, linestyle="none", color=INK, markeredgewidth=0,
                       label=S["short_label"])]
leg.legend(handles=handles, loc="center", ncol=6, frameon=False, handlelength=1.0, handletextpad=0.4,
           columnspacing=1.1, borderaxespad=0)

# --- panel B
Y_BC = BOTTOM
bw = 52.0
bax = axes_mm(14.0, Y_BC, bw, H_BC)
width = 0.26
xs = np.arange(len(HOSTS))
for k, lv in enumerate(LEVELS):
    vals = [len(counts[h["label"]][lv]) for h in HOSTS]
    bax.bar(xs + (k - 1) * width, vals, width=width * 0.92, color=LEVEL_COLOUR[lv], linewidth=0,
            label=LEVEL_LABEL[lv] if lv != "reads" else "Read-supported")
    for xi, v in zip(xs + (k - 1) * width, vals):
        bax.text(xi, v + 0.3, str(v), ha="center", va="bottom", fontsize=6, color=MUTED)
bax.set_xticks(xs, [h["label"].replace(" ", "\n") for h in HOSTS], fontsize=6)
bax.tick_params(axis="x", length=0)
bax.set_ylabel("Acquired gene units")
bax.set_ylim(0, max(len(counts[h["label"]][lv]) for h in HOSTS for lv in LEVELS) * 1.22)
bax.yaxis.grid(True, color=GRID, lw=0.5)
bax.set_axisbelow(True)
bax.spines[["top", "right"]].set_visible(False)
bax.legend(loc="upper right", frameon=False, handlelength=0.9, handleheight=0.9, handletextpad=0.4,
           borderaxespad=0.1, labelspacing=0.3)
bax.text(-0.24, 1.16, "B", transform=bax.transAxes, ha="left", va="top", fontsize=9, fontweight="bold")

# --- panel C
cax = axes_mm(14.0 + bw + 22.0, Y_BC, W - (14.0 + bw + 22.0) - 4.0, H_BC)
gcol = dict(zip(gene_order, S["native_colours"]))
# A shape per gene as well as a colour, so panel C does not rely on colour alone.
gmark = dict(zip(gene_order, ["o", "s", "^", "D", "v", "P", "X", "h"]))
for g in gene_order:
    d = c[c["gene"] == g]
    jitter = {}
    xs_, ys_ = [], []
    for _, r in d.iterrows():
        k = cats.index(r["category"])
        n = jitter.get(k, 0)
        jitter[k] = n + 1
        xs_.append(k + (n % 3 - 1) * 0.12)
        ys_.append(r["identity"])
    cax.plot(xs_, ys_, marker=gmark[g], ms=3.4, linestyle="none", markerfacecolor=gcol[g], markeredgecolor="white",
             markeredgewidth=0.4, label=g)
cax.set_xlim(-0.6, len(cats) - 0.4)
cax.set_xticks(range(len(cats)), cats, rotation=35, ha="right", rotation_mode="anchor", fontsize=6)
cax.tick_params(axis="x", length=0, pad=1)
for t, cat in zip(cax.get_xticklabels(), cats):
    if cat not in tail and not cat.endswith(S["category_above_genus"]):
        t.set_fontstyle("italic")
cax.set_ylabel("Identity to reference gene (%)")
cax.set_ylim(min(60, c["identity"].min() - 4), 102)
cax.yaxis.grid(True, color=GRID, lw=0.5)
cax.set_axisbelow(True)
cax.spines[["top", "right"]].set_visible(False)
leg_c = cax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.02), frameon=False, handlelength=0.6, handletextpad=0.3, borderaxespad=0.1,
           labelspacing=0.25, ncol=3, columnspacing=0.8)
# Gene names in italics; the protein-family words (AmpC, OXA-54, CGB-1) stay roman.
for t in leg_c.get_texts():
    lab = t.get_text()
    if "(" in lab:
        fam, gene = lab.split("(", 1)
        t.set_text(fam + "($\\it{" + gene.rstrip(")") + "}$)")
    elif lab[:1].islower():
        t.set_fontstyle("italic")
cax.text(-0.17, 1.16, "C", transform=cax.transAxes, ha="left", va="top", fontsize=9, fontweight="bold")

fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})
print(f"panel A {len(rows)} animals x {len(columns)} units ({len(a_rows)} filled cells); "
      f"levels {', '.join(f'{lv} {sum(1 for r in a_rows if r['highest_level'] == lv)}' for lv in LEVELS)}; "
      f"panel B " + "; ".join(f"{h['label']} " + "/".join(str(len(counts[h['label']][lv])) for lv in LEVELS)
                              for h in HOSTS) +
      f"; panel C {len(c)} calls, {len(gene_order)} genes, categories {cats}")

# ---------------------------------------------------------------- caption
n_level = {lv: sum(1 for r in a_rows if r["highest_level"] == lv) for lv in LEVELS}
n_short = sum(1 for r in a_rows if r["short_tier_only"] == "yes")
short_text = "; ".join(
    f"{S['gene_labels'].get(u, u)} in " + ", ".join(sorted(
        f"{host_of[run].split()[-1].lower()} {sample_of[run].replace('_shotgun', '').replace('_Mallard', '')}"
        for run, us in short_only.items() if u in us))
    for u in sorted({u for us in short_only.values() for u in us}, key=lambda u: S["gene_labels"].get(u, u).lower()))
bvals = "; ".join(f"{h['label']} " + ", ".join(str(len(counts[h["label"]][lv])) for lv in LEVELS) for h in HOSTS)
n_bl = sum(r["blank_like"] for r in rows)
caption = (
    f"Figure 5. Acquired resistance genes at three levels and the native resistance genes of the bats, on contig set B "
    f"with a 1.5 kb contig floor. Contig and bin calls come from contig set B (Kraken2 bacteria and unclassified "
    f"contigs), blank-cleaned version (contigs graded strong by blank-read density and the contigs of the one bin "
    f"removed by the bin rule left out), restricted to contigs of at least 1,500 bp; no search was rerun. Blank "
    f"cleaning changes no acquired call: every acquired gene unit, contig and bin is the same in the unfiltered set B. "
    f"(a) Acquired gene units (columns, grouped by antibiotic class; units with more than one class grouped as "
    f"multidrug) in each of the {len(rows)} animals (rows, grouped by host, ordered by bacterial cell equivalents). Cell "
    f"colour is the highest level at which the unit is seen: read-supported only ({n_level['reads']} cells), on a contig "
    f"of at least 1.5 kb ({n_level['contigs']}), or in a metagenome-assembled genome bin ({n_level['bins']}). Calls "
    f"found only on short contigs (the short tier, 500-1,499 bp, partial genes; {n_short} calls: {short_text}) are not "
    f"counted as contig calls; they are shown by a small black diamond on the cell's read-level colour (or on an "
    f"empty cell). Filled triangles mark the {n_bl} blank-like "
    f"animals, open circles the animals below {LOW:g} bacterial cell equivalents. (b) Distinct acquired gene units per "
    f"host group at the read, contig and bin level (reads, contigs, bins: {bvals}). (c) Identity to the closest "
    f"reference gene of the native resistance gene calls of Nathusius' bats ({len(c)} calls) against the Kraken2 genus "
    f"of the contig carrying the call; contigs classified only above genus are labelled by phylum, and unclassified "
    f"contigs and calls without a contig call are shown at the right. "
    f"Panel c is unchanged from the previous version.\n")
with open(out_caption, "w") as fh:
    fh.write(caption)
print(caption)
