"""Table 1 (samples, sequencing, bacterial load, assembly and bins per host group) and Figure 1.

Table 1 reads supplement/S1_samples.tsv and nothing else: the 60 animal samples (`group` = sample); the two
extraction blanks (`group` = control) go in their own small table and appear in Figure 1C as dashed lines.

Figure 1 (180 mm wide, 2 x 2): one point per sample and a median bar per host group.
  A raw yield (Gbp); B host and human share (%); C cell equivalents (log axis, lines at the two load thresholds,
  dashed lines for the blanks); D analysis-set bins per sample (symmetric log axis).

Version 2: the number of animals is in every x label, and two sample flags carry a marker shape in all four
panels — a filled triangle for the blank-like animals of blank_audit_part2_blank_like_animals.tsv, an open circle
for an animal below the lower load threshold. The flags overlap, so blank-like wins; the caption says how many
animals that hides. The point positions, the host colours, the panel layout and the panel C lines are unchanged
from version 1.

Version 3: the overlap gets its own mark. An animal that is both blank-like and below the lower load threshold is
an open triangle, so the filled triangle is left for blank-like animals at or above it and the open circle for
low-load animals that are not blank-like. Positions are unchanged from version 2.

Optional settings (version for the 508-bin set): `panel_d` = {column, ylabel, caption_term} replaces the S1 column,
y label and caption wording of panel D (default `bins_analysis_set`, "Analysis-set bins per sample",
"analysis-set bins"); every other panel reads the same columns as before. An output path `-` for the Table 1
files skips writing them.

usage: table1_fig1.py <settings json> <S1_samples.tsv> <blank_like_animals.tsv> <out table1_display.tsv>
                      <out table1_blanks.tsv> <out fig1.png> <out fig1.pdf> <out caption.txt>
"""
import json
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

(settings_json, s1_path, blank_like_path, out_table, out_blanks, out_png, out_pdf,
 out_caption) = sys.argv[1:9]
S = json.loads(settings_json)
LOW, HIGH = float(S["load_low"]), float(S["load_high"])
HOSTS = S["hosts"]  # [{host (as in S1), label, colour}], in column order
EXPECTED_ANIMALS = int(S["expected_animals"])
EXPECTED_BLANKS = S["expected_blanks"]
PANEL_D = {"column": "bins_analysis_set", "ylabel": "Analysis-set bins per sample",
           "caption_term": "analysis-set bins", **S.get("panel_d", {})}

s1 = pd.read_csv(s1_path, sep="\t")
animals = s1[s1["group"] == "sample"].copy()
blanks = s1[s1["group"] == "control"].copy()
known = {h["host"] for h in HOSTS}
if len(animals) != EXPECTED_ANIMALS:
    sys.exit(f"expected {EXPECTED_ANIMALS} animal samples, found {len(animals)}")
if set(animals["host"]) != known:
    sys.exit(f"host groups in S1 {sorted(set(animals['host']))} differ from settings {sorted(known)}")
blanks["blank"] = blanks["sample_id"].str.replace("_shotgun", "", regex=False)
if sorted(blanks["blank"]) != sorted(EXPECTED_BLANKS):
    sys.exit(f"expected blanks {EXPECTED_BLANKS}, found {sorted(blanks['blank'])}")
blank_like = pd.read_csv(blank_like_path, sep="\t")
missing = set(blank_like["run_accession"]) - set(animals["run_accession"])
if missing:
    sys.exit(f"blank-like animals not in the S1 animal set: {sorted(missing)}")
animals["blank_like"] = animals["run_accession"].isin(set(blank_like["run_accession"]))
animals["low_load"] = animals["cell_equivalents"] < LOW
EXPECTED_FLAGS = S.get("expected_flags")
if EXPECTED_FLAGS:
    got = {"blank_like": int(animals["blank_like"].sum()), "low_load": int(animals["low_load"].sum()),
           "both": int((animals["blank_like"] & animals["low_load"]).sum())}
    got = {k: v for k, v in got.items() if k in EXPECTED_FLAGS}
    if got != EXPECTED_FLAGS:
        sys.exit(f"expected flag counts {EXPECTED_FLAGS}, found {got}")

for col in dict.fromkeys(("bins_high_quality", "bins_medium_quality", "bins_low_quality", "bins_analysis_set",
                          PANEL_D["column"])):
    if animals[col].isna().any():
        sys.exit(f"animal sample without {col}")
    animals[col] = animals[col].astype(int)


# ---------------------------------------------------------------- formatting
def num(x, dec=0):
    return f"{x:,.{dec}f}"


def med_range(v, dec=0):
    """Median (min–max); dec=None gives one decimal below 10 and none above (cell equivalents)."""
    v = pd.Series(v, dtype=float)
    f = (lambda x: num(x, 1 if x < 10 else 0)) if dec is None else (lambda x: num(x, dec))
    return f"{f(v.median())} ({f(v.min())}–{f(v.max())})"


def count_pct(mask):
    return f"{int(mask.sum())} ({100 * mask.mean():.0f}%)"


def countries(d):
    c = d["country"].value_counts()
    c = c.sort_index().sort_values(ascending=False, kind="stable")
    return ", ".join(f"{k} {v}" for k, v in c.items())


def sample_types(d):
    labels = {"bat feces": "faeces", "bird cloacal swab": "cloacal swab"}
    c = d["sample_type"].map(lambda t: labels.get(t, t)).value_counts()
    return ", ".join(f"{k} {v}" for k, v in c.items()) if len(c) > 1 else c.index[0]


ROWS = [
    ("Samples", lambda d: str(len(d))),
    ("Countries (samples)", countries),
    ("Sample type", sample_types),
    ("Raw yield, total (Gbp)", lambda d: num(d["raw_bases_gbp"].sum(), 1)),
    ("Raw yield per sample, median (range) (Gbp)", lambda d: med_range(d["raw_bases_gbp"], 2)),
    ("Host share, median (range) (%)", lambda d: med_range(100 * d["host_share"], 1)),
    ("Host-free read pairs, total (millions)", lambda d: num(d["host_free_pairs"].sum() / 1e6, 1)),
    ("Cell equivalents, median (range)", lambda d: med_range(d["cell_equivalents"], None)),
    (f"Samples with ≥{LOW:g} cell equivalents, n (%)", lambda d: count_pct(d["cell_equivalents"] >= LOW)),
    (f"Samples with ≥{HIGH:g} cell equivalents, n (%)", lambda d: count_pct(d["cell_equivalents"] >= HIGH)),
    ("Kraken2 bacterial share, median (range) (%)", lambda d: med_range(100 * d["kraken2_bacterial_share"], 1)),
    ("Assembly size, median (range) (Mb)", lambda d: med_range(d["assembly_size_mb"], 1)),
    ("N50, median (range) (bp)", lambda d: med_range(d["n50_bp"], 0)),
    ("Contigs ≥1.5 kb, median (range)", lambda d: med_range(d["contigs_ge_1500bp"], 0)),
    ("Bins high / medium / low quality, total",
     lambda d: " / ".join(str(d[c].sum()) for c in ("bins_high_quality", "bins_medium_quality", "bins_low_quality"))),
    ("Analysis-set bins per sample, median (range)", lambda d: med_range(d["bins_analysis_set"], 0)),
    ("Samples with no analysis-set bin, n (%)", lambda d: count_pct(d["bins_analysis_set"] == 0)),
]

groups = [(h["label"], animals[animals["host"] == h["host"]]) for h in HOSTS] + [("All animals", animals)]
table = pd.DataFrame({"characteristic": [r[0] for r in ROWS]})
for label, d in groups:
    table[label] = [f(d) for _, f in ROWS]
if out_table != "-":
    os.makedirs(os.path.dirname(out_table) or ".", exist_ok=True)
    table.to_csv(out_table, sep="\t", index=False)

# ---------------------------------------------------------------- blanks table
blanks = blanks.set_index("blank").loc[EXPECTED_BLANKS]
BLANK_ROWS = [
    ("Run accession", lambda b: b["run_accession"]),
    ("Raw read pairs", lambda b: num(b["raw_read_pairs"])),
    ("Raw yield (Gbp)", lambda b: num(b["raw_bases_gbp"], 3)),
    ("Host share (%)", lambda b: num(100 * b["host_share"], 1)),
    ("Human share (%)", lambda b: num(100 * b["human_share"], 1)),
    ("Host-free read pairs", lambda b: num(b["host_free_pairs"])),
    ("Cell equivalents", lambda b: num(b["cell_equivalents"], 2)),
    ("Kraken2 bacterial share (%)", lambda b: num(100 * b["kraken2_bacterial_share"], 1)),
    ("Assembly size (Mb)", lambda b: num(b["assembly_size_mb"], 3)),
    ("N50 (bp)", lambda b: num(b["n50_bp"])),
    ("Contigs ≥1.5 kb", lambda b: num(b["contigs_ge_1500bp"])),
    ("Binned", lambda b: b["binned"]),
]
bt = pd.DataFrame({"characteristic": [r[0] for r in BLANK_ROWS]})
for name, b in blanks.iterrows():
    bt[name] = [f(b) for _, f in BLANK_ROWS]
if out_blanks != "-":
    bt.to_csv(out_blanks, sep="\t", index=False)

# ---------------------------------------------------------------- figure
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
})
INK, MUTED = "#222222", "#6b6b6b"
rng = np.random.default_rng(int(S["jitter_seed"]))
x_labels = []
for h in HOSTS:
    lab = h["label"].replace(" ", "\n", 1) if len(h["label"]) > 10 else h["label"]
    x_labels.append(f"{lab}\n(n = {int((animals['host'] == h['host']).sum())})")


# The two flags overlap, so every animal falls in exactly one of four classes: both flags, blank-like only, low
# load only, neither. Every point keeps the position it had in version 1, because the jitter is still drawn once
# per host group in S1 order and only then split by class.
def classes(d):
    """(both, blank-like only, low load only, neither) as disjoint boolean masks over the rows of `d`."""
    # show_blank_like: false (author, 27 Nov) drops the blank-like category from the figure; the flag stays in
    # the tables and the checks above.
    bl = d["blank_like"].to_numpy() & bool(S.get("show_blank_like", False))
    lo = d["low_load"].to_numpy()
    return [("both", bl & lo), ("blank_like", bl & ~lo), ("low_load", lo & ~bl), ("plain", ~bl & ~lo)]


STYLE = {  # marker, filled, size scale; `plain` is the version 1 point
    "both": ("^", False, 1.25),
    "blank_like": ("^", True, 1.25),
    "low_load": ("o", False, 1.0),
    "plain": ("o", True, 1.0),
}


def strip(ax, col, scale=1.0, offset=0.0, width=0.32, marker="o", filled=True, size=11, flags=True):
    for i, h in enumerate(HOSTS):
        d = animals[animals["host"] == h["host"]]
        v = d[col].to_numpy(float) * scale
        x = i + offset + rng.uniform(-width / 2, width / 2, len(v))
        parts = classes(d) if flags else [("plain", np.ones(len(v), bool))]
        for key, mask in parts:
            if not mask.any():
                continue
            mk, fill, rel = STYLE[key] if flags else (marker, filled, 1.0)
            ax.scatter(x[mask], v[mask], s=size * rel, marker=mk, linewidths=0.6, zorder=3,
                       facecolors=h["colour"] if fill else "white",
                       edgecolors=h["colour"] if not fill else "white")
        m = np.median(v)
        ax.plot([i + offset - width * 0.75, i + offset + width * 0.75], [m, m], color=INK, lw=1.2, zorder=4,
                solid_capstyle="round")


def finish(ax, letter, ylabel):
    ax.set_xticks(range(len(HOSTS)), x_labels)
    ax.set_xlim(-0.6, len(HOSTS) - 0.4)
    ax.set_ylabel(ylabel)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", length=0)
    ax.text(-0.2, 1.04, letter, transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")


fig, axes = plt.subplots(2, 2, figsize=(170 * MM, 125 * MM))
(a, b), (c, d) = axes

strip(a, "raw_bases_gbp")
a.set_ylim(bottom=0)
finish(a, "A", "Raw yield (Gbp)")
# The flag key, in panel A because panel B already carries the host/human key. Same marker shapes as the data.
n_bl = int(animals["blank_like"].sum())
n_low = int(animals["low_load"].sum())
n_both = int((animals["blank_like"] & animals["low_load"]).sum())
a.scatter([], [], s=11, color=MUTED, label="Animal")
if S.get("show_blank_like", False):
    a.scatter([], [], s=13.75, marker="^", color=MUTED, label=f"Blank-like ({n_bl - n_both})")
    a.scatter([], [], s=11, marker="o", facecolors="white", edgecolors=MUTED, linewidths=0.6,
              label=f"< {LOW:g} cells ({n_low - n_both})")
    a.scatter([], [], s=13.75, marker="^", facecolors="white", edgecolors=MUTED, linewidths=0.6,
              label=f"Both ({n_both})")
else:
    a.scatter([], [], s=11, marker="o", facecolors="white", edgecolors=MUTED, linewidths=0.6,
              label=f"< {LOW:g} cells ({n_low})")
a.legend(loc="upper center", bbox_to_anchor=(0.56, 1.15), ncol=4, frameon=False, handletextpad=0.2,
         columnspacing=0.8)

strip(b, "host_share", scale=100, offset=-0.19, width=0.28)
strip(b, "human_share", scale=100, offset=0.19, width=0.28, marker="D", filled=False, size=9, flags=False)
b.set_ylim(-3, 103)
finish(b, "B", "Share of QC-passed reads (%)")
b.scatter([], [], s=11, color=MUTED, label="Host (incl. human)")
b.scatter([], [], s=9, marker="D", facecolors="white", edgecolors=MUTED, label="Human")
b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.15), ncol=2, frameon=False, handletextpad=0.2)

strip(c, "cell_equivalents")
c.set_yscale("log")
for y, lab in ((LOW, f"{LOW:g}"), (HIGH, f"{HIGH:g}")):
    c.axhline(y, color=MUTED, lw=0.7, zorder=1)
    c.text(len(HOSTS) - 0.42, y, lab, ha="right", va="bottom", fontsize=6, color=MUTED)
for name, row in blanks.iterrows():
    y = row["cell_equivalents"]
    c.axhline(y, color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
    c.text(-0.55, y, f"{name} ({y:g})", ha="left", va="bottom", fontsize=6, color=MUTED)
finish(c, "C", "Bacterial cell equivalents")

strip(d, PANEL_D["column"])
d.set_yscale("symlog", linthresh=1, linscale=0.6)
d.set_ylim(-0.3, max(100, animals[PANEL_D["column"]].max() * 1.3))
d.set_yticks([0, 1, 10, 100], ["0", "1", "10", "100"])
d.yaxis.set_minor_locator(matplotlib.ticker.SymmetricalLogLocator(base=10, linthresh=1, subs=range(2, 10)))
finish(d, "D", PANEL_D["ylabel"])

fig.tight_layout(h_pad=1.6, w_pad=2.0)
fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})

# ---------------------------------------------------------------- caption
per_host = ", ".join(f"{h['label'].replace(chr(10), ' ')} {int((animals['host'] == h['host']).sum())}"
                     for h in HOSTS)
label_of = {h["host"]: h["label"] for h in HOSTS}
bl_counts = animals.loc[animals["blank_like"], "host"].value_counts()
n_bl_by_host = ", ".join(f"{int(v)} {label_of[k].lower()}{'s' if v > 1 else ''}" for k, v in bl_counts.items())
blank_text = "; ".join(f"{name} {row['cell_equivalents']:g}" for name, row in blanks.iterrows())
DEFAULT_SOURCE = ("Built from supplement/S1_samples.tsv and results/manuscript/blank_audit_part2_blank_like_animals.tsv "
                  "by the rule table1_fig1; the same table gives Table 1.")
caption = f"""Figure 1. Sequencing yield, host and human read share, bacterial load and {PANEL_D['caption_term']} of the \
{len(animals)} animal samples, by host group ({per_host}).

One point per animal, jittered within its host group, with the median of the group as a horizontal bar. Host \
colours are used throughout the manuscript: mallard orange, Nathusius’ bat green, blackbird blue, wood pigeon \
purple. Two sample flags carry a marker shape in all four panels: the {n_bl} blank-like animals of the blank \
audit ({n_bl_by_host}) and the {n_low} animals below {LOW:g} bacterial cell equivalents. The flags overlap, \
so each animal has one mark: an open triangle for the {n_both} animals that are both blank-like and below \
{LOW:g} cell equivalents, a filled triangle for the {n_bl - n_both} blank-like \
{'animal' if n_bl - n_both == 1 else 'animals'} at or above {LOW:g}, and an open circle for the {n_low - n_both} \
animals below {LOW:g} that are not blank-like. In panel B the flags are on the host-share series; the human-share series keeps its own open diamond.

(A) Raw yield per sample in Gbp. (B) Share of QC-passed reads assigned to the host genome (filled, human reads \
included) and to the human genome (open diamonds), in per cent. (C) Bacterial cell equivalents on a log axis; \
the two solid grey lines are the lower and upper load thresholds ({LOW:g} and {HIGH:g}) and the dashed grey \
lines the two extraction blanks ({blank_text}). (D) {PANEL_D['caption_term'].capitalize()} per sample on a symmetric log axis, so \
that samples with no bin are on the axis. Panel D is descriptive: the number of bins recovered from a sample \
depends on its sequencing depth, its bacterial load and the complexity of its community, so bin counts are not \
compared between host groups and no test is reported for them.

{S.get("caption_source", DEFAULT_SOURCE)}
"""
with open(out_caption, "w") as handle:
    handle.write(caption)

print(f"table 1: {len(animals)} animals in {len(HOSTS)} host groups; blanks: {', '.join(blanks.index)}")
print(f"figure 1 v3: {n_bl} blank-like, {n_low} below {LOW:g} cell equivalents, {n_both} both")
