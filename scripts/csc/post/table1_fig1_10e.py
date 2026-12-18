"""Patch 10e copy of workflow/scripts/table1_fig1.py (docs/csc/post/p10e_contigs_only.md): Table 1 and Figure 1
without anything read-level. Changes, nothing else:
  - Table 1 loses the rows `Cell equivalents, median (range)`, `Samples with >=<low> cell equivalents, n (%)`,
    `Samples with >=<high> cell equivalents, n (%)` and `Kraken2 bacterial share, median (range) (%)`; the blanks
    table loses `Cell equivalents` and `Kraken2 bacterial share (%)`. S1 needs neither column (readfree_view.py s1
    writes S1 without them);
  - Figure 1 loses panel C (cell equivalents, the load lines and the blank lines) and the open-circle marker
    "< <low> cells" (the low-load flag is gone, so `load_low` / `load_high` are not read and `expected_flags` can
    only hold blank_like). The bins panel (version 1-3 panel D) is now panel C, drawn full width under A and B; the
    figure keeps its width, colours, jitter draw order and medians;
  - the caption describes three panels and no load.
Rows, panels A and B and the bins panel read the same S1 columns as before. The original docstring follows.

Patch 46, Table 1 only (Figure 1 and the blanks table are unchanged), each through an optional setting the 10e rule
gives:
  - `table_columns` = [{label, groups}]: the columns of Table 1, each the animals whose S1 host_group is one of
    `groups` (Plant-eating = fruit + nectar), then All animals; every animal must fall in exactly one column;
  - `country_only`: the Countries row counts animals per country, the part of S1 `country` before the first colon or
    opening bracket (`China: Heilongjiang` -> China, `China (Guangdong, from lat_lon)` -> China; patch 46b);
  - `sample_type_row: false` drops the Sample type row;
  - `bin_columns` = [high, medium, low S1 columns]: the bin row sums these (the bacterial bins of S1) and gives the total;
  - `table_caption` (a path): Table 1's caption, naming the S1 column of every row; `table_checks` (a path) with
    `hand_counts`: the hand counts beside the table's own (reported, never stops the step).

Patch 49, Table 1 only (Figure 1, the blanks table and S1 are unchanged), through optional settings:
  - `analysis_set_columns` = [S1 columns]: the two analysis-set rows count, per animal, the sum of these columns
    (the bacterial high- and medium-quality bins of S1, so archaeal bins are not counted) instead of S1
    bins_analysis_set, which Figure 1 and other steps still read; table1_checks.tsv gets the sum over all animals
    (hand count `analysis_set_bins`) and, per column, whether each analysis-set row differs from bins_analysis_set's;
  - `row_unit: animal`: the rows say animal where they said sample (Animals, Raw yield per animal, ...);
  - `table_caption_text`: the caption, `{animals}` replaced by the number of animals; without it the patch 46 caption;
  - `table_s1_columns` (a path): Table 1's rows and the S1 column(s) each is counted from, for the S1 column
    descriptions of the manuscript folder (s1_table1_rows_49.py).

Table 1 (samples, sequencing, bacterial load, assembly and bins per host group) and Figure 1.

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
animals["low_load"] = False  # 10e: no load flag (cell equivalents are read-level)
EXPECTED_FLAGS = S.get("expected_flags")
if EXPECTED_FLAGS:
    got = {"blank_like": int(animals["blank_like"].sum())}  # 10e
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


def country_name(c):
    """Patch 46b: the S1 country without the site, the text before the first colon or opening bracket."""
    return c.fillna("").astype(str).str.split(r"[:(]", n=1, regex=True).str[0].str.strip()


def countries(d):
    c = d["country"]
    if S.get("country_only"):  # patch 46: the country without the site
        c = country_name(c)
    c = c.value_counts()
    c = c.sort_index().sort_values(ascending=False, kind="stable")
    return ", ".join(f"{k} {v}" for k, v in c.items())


def sample_types(d):
    labels = {"bat feces": "faeces", "bird cloacal swab": "cloacal swab"}
    c = d["sample_type"].map(lambda t: labels.get(t, t)).value_counts()
    return ", ".join(f"{k} {v}" for k, v in c.items()) if len(c) > 1 else c.index[0]


BIN_COLUMNS = S.get("bin_columns", ["bins_high_quality", "bins_medium_quality", "bins_low_quality"])
for col in BIN_COLUMNS:
    if col not in animals or animals[col].isna().any():
        sys.exit(f"animal sample without {col}")
    animals[col] = animals[col].astype(int)


def bins_row(d):
    v = [int(d[c].sum()) for c in BIN_COLUMNS]
    if "bin_columns" not in S:
        return " / ".join(str(x) for x in v)
    return " / ".join(num(x) for x in v) + f" ({num(sum(v))})"  # patch 46: thousands separator and the total


ANALYSIS_COLUMNS = S.get("analysis_set_columns", ["bins_analysis_set"])  # patch 49
for col in ANALYSIS_COLUMNS:
    if col not in animals or animals[col].isna().any():
        sys.exit(f"animal sample without {col}")
    animals[col] = animals[col].astype(int)
animals["_analysis_set"] = animals[ANALYSIS_COLUMNS].sum(axis=1)
UNIT = S.get("row_unit", "sample")  # patch 49: "animal"
UNITS = "Animals" if UNIT == "animal" else "Samples"
ANALYSIS_ROWS = (f"Analysis-set bins per {UNIT}, median (range)", f"{UNITS} with no analysis-set bin, n (%)")

BIN_LABEL = ("Bacterial bins high / medium / low quality (total)" if "bin_columns" in S
             else "Bins high / medium / low quality, total")
ROWS = [
    (UNITS, lambda d: str(len(d))),
    ("Countries (animals)" if S.get("country_only") else "Countries (samples)", countries),
    *([("Sample type", sample_types)] if S.get("sample_type_row", True) else []),
    ("Raw yield, total (Gbp)", lambda d: num(d["raw_bases_gbp"].sum(), 1)),
    (f"Raw yield per {UNIT}, median (range) (Gbp)", lambda d: med_range(d["raw_bases_gbp"], 2)),
    ("Host share, median (range) (%)", lambda d: med_range(100 * d["host_share"], 1)),
    ("Host-free read pairs, total (millions)", lambda d: num(d["host_free_pairs"].sum() / 1e6, 1)),
    ("Assembly size, median (range) (Mb)", lambda d: med_range(d["assembly_size_mb"], 1)),
    ("N50, median (range) (bp)", lambda d: med_range(d["n50_bp"], 0)),
    ("Contigs ≥1.5 kb, median (range)", lambda d: med_range(d["contigs_ge_1500bp"], 0)),
    (BIN_LABEL, bins_row),
    (ANALYSIS_ROWS[0], lambda d: med_range(d["_analysis_set"], 0)),
    (ANALYSIS_ROWS[1], lambda d: count_pct(d["_analysis_set"] == 0)),
]

if S.get("table_columns"):  # patch 46: columns by S1 host_group, several groups to a column
    listed = [g for c in S["table_columns"] for g in c["groups"]]
    if len(listed) != len(set(listed)):
        sys.exit(f"a host group is in two Table 1 columns: {listed}")
    if set(listed) != set(animals["host_group"]):
        sys.exit(f"Table 1 columns list host groups {sorted(listed)}, S1 animals have {sorted(set(animals['host_group']))}")
    groups = [(c["label"], animals[animals["host_group"].isin(c["groups"])]) for c in S["table_columns"]]
else:
    groups = [(h["label"], animals[animals["host"] == h["host"]]) for h in HOSTS]
groups += [("All animals", animals)]
table = pd.DataFrame({"characteristic": [r[0] for r in ROWS]})
for label, d in groups:
    table[label] = [f(d) for _, f in ROWS]
if out_table != "-":
    os.makedirs(os.path.dirname(out_table) or ".", exist_ok=True)
    table.to_csv(out_table, sep="\t", index=False)

# ---------------------------------------------------------------- patch 46: Table 1 caption and hand counts
S1_COLUMN = {UNITS: "group (sample)", "Countries (animals)": "country, the text before the first colon or opening bracket",
             "Countries (samples)": "country", "Sample type": "sample_type",
             "Raw yield, total (Gbp)": "raw_bases_gbp", f"Raw yield per {UNIT}, median (range) (Gbp)": "raw_bases_gbp",
             "Host share, median (range) (%)": "host_share", "Host-free read pairs, total (millions)": "host_free_pairs",
             "Assembly size, median (range) (Mb)": "assembly_size_mb", "N50, median (range) (bp)": "n50_bp",
             "Contigs ≥1.5 kb, median (range)": "contigs_ge_1500bp", BIN_LABEL: ", ".join(BIN_COLUMNS),
             **{r: " + ".join(ANALYSIS_COLUMNS) for r in ANALYSIS_ROWS}}
# Only with a Table 1 output: figure_s1_21.py reruns this script with the same settings file and "-" for the table,
# and must not rewrite post_xe_table1's caption or checks.
if S.get("table_caption") and S.get("table_caption_text") and out_table != "-":  # patch 49
    with open(S["table_caption"], "w") as h:
        h.write(S["table_caption_text"].replace("{animals}", str(len(animals))).rstrip("\n") + "\n")
elif S.get("table_caption") and out_table != "-":
    cols_text = "; ".join(f"{lab} {len(d)}" for lab, d in groups[:-1])
    merged = [c for c in S.get("table_columns", []) if len(c["groups"]) > 1]
    merged_text = "".join(f" {c['label']} combines the {' and '.join(g for g in c['groups'])} groups." for c in merged)
    rows_text = "; ".join(f"{r[0]}: {S1_COLUMN[r[0]]}" for r in ROWS)
    countries_text = ("" if not S.get("country_only") else
                      f" The countries ({country_name(animals['country']).nunique()}) are taken from the S1 country "
                      f"column, without the site or region that follows a colon or opening bracket.")
    with open(S["table_caption"], "w") as h:
        h.write(f"Table 1. Animals, sequencing, assembly and bacterial bins by diet group.\n\n"
                f"One column per diet group of the {len(animals)} animals ({cols_text}), then all animals.{merged_text} "
                f"Every value is counted from Supplementary Table S1, one row per animal; the S1 column of each row: "
                f"{rows_text}.{countries_text} The bin row counts the bacterial bins of Supplementary Table S4 by CheckM2 quality "
                f"(bins with bacterial = yes: archaeal bins and bins flagged as not bacterial are not counted, and "
                f"bins left out of the analysis are not in Table S4); the analysis-set rows count all high- and "
                f"medium-quality bins of each animal (S1 bins_analysis_set, archaeal bins included).\n")
if S.get("table_checks") and out_table != "-":
    got = {"columns": " | ".join(lab for lab, _ in groups),
           "bacterial_bins": " / ".join(str(int(animals[c].sum())) for c in BIN_COLUMNS),
           "countries": str(country_name(animals["country"]).nunique()),
           "analysis_set_bins": str(int(animals["_analysis_set"].sum()))}  # patch 49
    got.update({f"animals {lab}": str(len(d)) for lab, d in groups})
    with open(S["table_checks"], "w") as h:
        h.write("item\thand\ttable\tagrees\n")
        for k, v in S.get("hand_counts", {}).items():
            t = got.get(k, "not in the table")
            h.write(f"{k}\t{v}\t{t}\t{'yes' if str(v) == t else 'NO'}\n")
            if str(v) != t:
                print(f"Table 1 check: {k} hand {v}, table {t}")
        if "analysis_set_columns" in S:  # patch 49: the analysis-set rows before (S1 bins_analysis_set) and now
            for lab, d in groups:
                for r, before in zip(ANALYSIS_ROWS, (med_range(d["bins_analysis_set"], 0),
                                                     count_pct(d["bins_analysis_set"] == 0))):
                    now = table.loc[table["characteristic"] == r, lab].iloc[0]
                    h.write(f"{r} {lab}: from bins_analysis_set, as before\t{before}\t{now}\t"
                            f"{'yes' if before == now else 'changed'}\n")
if S.get("table_s1_columns") and out_table != "-":  # patch 49: rows and S1 columns, for S1's column descriptions
    with open(S["table_s1_columns"], "w") as h:
        h.write("table_1_row\ts1_columns\n")
        for r in ROWS:
            h.write(f"{r[0]}\t{S1_COLUMN[r[0]]}\n")

# ---------------------------------------------------------------- blanks table
blanks = blanks.set_index("blank").loc[EXPECTED_BLANKS]
BLANK_ROWS = [
    ("Run accession", lambda b: b["run_accession"]),
    ("Raw read pairs", lambda b: num(b["raw_read_pairs"])),
    ("Raw yield (Gbp)", lambda b: num(b["raw_bases_gbp"], 3)),
    ("Host share (%)", lambda b: num(100 * b["host_share"], 1)),
    ("Human share (%)", lambda b: num(100 * b["human_share"], 1)),
    ("Host-free read pairs", lambda b: num(b["host_free_pairs"])),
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


fig = plt.figure(figsize=(170 * MM, 125 * MM))  # 10e: A and B on top, the bins panel (C) full width below
grid = fig.add_gridspec(2, 2)
a, b, d = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, :])

strip(a, "raw_bases_gbp")
a.set_ylim(bottom=0)
finish(a, "A", "Raw yield (Gbp)")
# The flag key, in panel A because panel B already carries the host/human key. Same marker shapes as the data.
n_bl = int(animals["blank_like"].sum())
n_low = int(animals["low_load"].sum())
n_both = int((animals["blank_like"] & animals["low_load"]).sum())
if S.get("show_blank_like", False):  # 10e: the only flag left; no key without it
    a.scatter([], [], s=11, color=MUTED, label="Animal")
    a.scatter([], [], s=13.75, marker="^", color=MUTED, label=f"Blank-like ({n_bl})")
    a.legend(loc="upper center", bbox_to_anchor=(0.56, 1.15), ncol=4, frameon=False, handletextpad=0.2,
             columnspacing=0.8)

strip(b, "host_share", scale=100, offset=-0.19, width=0.28)
strip(b, "human_share", scale=100, offset=0.19, width=0.28, marker="D", filled=False, size=9, flags=False)
b.set_ylim(-3, 103)
finish(b, "B", "Share of QC-passed reads (%)")
b.scatter([], [], s=11, color=MUTED, label="Host (incl. human)")
b.scatter([], [], s=9, marker="D", facecolors="white", edgecolors=MUTED, label="Human")
b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.15), ncol=2, frameon=False, handletextpad=0.2)

strip(d, PANEL_D["column"])
d.set_yscale("symlog", linthresh=1, linscale=0.6)
d.set_ylim(-0.3, max(100, animals[PANEL_D["column"]].max() * 1.3))
d.set_yticks([0, 1, 10, 100], ["0", "1", "10", "100"])
d.yaxis.set_minor_locator(matplotlib.ticker.SymmetricalLogLocator(base=10, linthresh=1, subs=range(2, 10)))
finish(d, "C", PANEL_D["ylabel"])  # 10e: the bins panel is C

fig.tight_layout(h_pad=1.6, w_pad=2.0)
fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})

# ---------------------------------------------------------------- caption
per_host = ", ".join(f"{h['label'].replace(chr(10), ' ')} {int((animals['host'] == h['host']).sum())}"
                     for h in HOSTS)
label_of = {h["host"]: h["label"] for h in HOSTS}
bl_counts = animals.loc[animals["blank_like"], "host"].value_counts()
n_bl_by_host = ", ".join(f"{int(v)} {label_of[k].lower()}{'s' if v > 1 else ''}" for k, v in bl_counts.items())
DEFAULT_SOURCE = ("Built from supplement/S1_samples.tsv and results/manuscript/blank_audit_part2_blank_like_animals.tsv "
                  "by the rule table1_fig1; the same table gives Table 1.")
caption = f"""Figure 1. Sequencing yield, host and human read share and {PANEL_D['caption_term']} of the \
{len(animals)} animal samples, by host group ({per_host}).

One point per animal, jittered within its host group, with the median of the group as a horizontal bar.{
    f" A filled triangle marks the {n_bl} blank-like animals of the blank audit ({n_bl_by_host})." if S.get("show_blank_like", False) and n_bl else ""}

(A) Raw yield per sample in Gbp. (B) Share of QC-passed reads assigned to the host genome (filled, human reads \
included) and to the human genome (open diamonds), in per cent. (C) {PANEL_D['caption_term'].capitalize()} per sample on a symmetric log axis, so \
that samples with no bin are on the axis. Panel C is descriptive: the number of bins recovered from a sample \
depends on its sequencing depth and the complexity of its community, so bin counts are not \
compared between host groups and no test is reported for them.

{S.get("caption_source", DEFAULT_SOURCE)}
"""
with open(out_caption, "w") as handle:
    handle.write(caption)

print(f"table 1: {len(animals)} animals in {len(HOSTS)} host groups; blanks: {', '.join(blanks.index)}")
print(f"figure 1 (patch 10e, three panels): {n_bl} blank-like")
