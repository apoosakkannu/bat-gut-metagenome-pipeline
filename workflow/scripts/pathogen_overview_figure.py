"""Overview figure of the listed human and animal pathogen taxa, target `pathogen_overview_figure`.

Rows (v2): one row per final species call of Supplementary Table S14 (supplement/S14_pathogen_species_bins_draft.tsv,
one row per checked bin), in the category S14 gives it, plus the read-only rows of v1: master-list groups of
config/pathogen_taxa.tsv with no bin that reach `min_read_share` in at least one animal (pathogen_profile.tsv),
in their config/pathogen_categories.tsv category. Bin marks never come from the GTDB names; a master-list group
whose bins are not in S14 (Helicobacter, Fusobacterium) and that has no species call gets no row.
Each species call is tied to one master-list group for its read shares: the group pathogen_profile.py gave its
bins, otherwise the group whose name equals the call's leading binomial. Calls with no group have no read measure.
A group carried by more than one call (E. coli, Rickettsia) cannot place its reads on one call, so its calls get no
open circles and the group keeps a separate "reads only" row for host groups without a bin of any of its calls.
Columns: the four host groups (order and colours of Figure 1).

Marks, per row and host group:
  filled circle  at least one S14 bin in that host group; area grows with the number of bins;
  hatched circle the same for a call without a read measure;
  open circle    no bin, but at least one animal of the host group at or above `min_read_share`;
  nothing        neither;
  colour         the highest read share of the row's group in any animal of the host group (log scale; a filled
                 circle whose host group stays below `min_read_share` gets the lowest colour).
A small grey square right of the four columns marks a row whose group reaches `min_read_share` in an extraction
blank. A dagger marks a species call whose read share is at genus rank.

Read shares are of classified bacterial reads at the group's rank (genus groups from Bracken genus tables, species
groups from species tables), exactly as pathogen_profile.py computes them; genus and species rows are not
comparable with each other, so genus rows are labelled.

Usage: pathogen_overview_figure.py SETTINGS_JSON TAXA CATEGORIES S14 PROFILE BINS READS OUT_TSV OUT_PNG OUT_PDF
"""

import csv
import json
import math
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

S = json.loads(sys.argv[1])
TAXA, CATS, S14, PROFILE, BINS, READS, OUT_TSV, OUT_PNG, OUT_PDF = sys.argv[2:11]
HOSTS = S["hosts"]
HOST_NAMES = [h["host"] for h in HOSTS]
THR = float(S["min_read_share"]) * 100  # the profile setting is a fraction; shares are in percent
CATEGORY_ORDER = [c["key"] for c in S["categories"]]
CATEGORY_LABEL = {c["key"]: c["label"] for c in S["categories"]}


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


taxa = read_tsv(TAXA)
order = {r["label"]: i for i, r in enumerate(taxa)}
rank = {r["label"]: r["rank"] for r in taxa}
cats = {r["label"]: r["category"] for r in read_tsv(CATS)}
missing = sorted(set(order) - set(cats))
extra = sorted(set(cats) - set(order))
if missing or extra:
    sys.exit(f"categories do not match the master list: missing {missing}, not on the list {extra}")
bad = sorted({c for c in cats.values()} - set(CATEGORY_ORDER))
if bad:
    sys.exit(f"unknown categories {bad}")

profile = {r["label"]: r for r in read_tsv(PROFILE)}
if set(profile) != set(order):
    sys.exit("pathogen_profile.tsv groups differ from the master list")

profile_bins = {r["bin_id"]: r for r in read_tsv(BINS)}
for r in profile_bins.values():
    if r["host"] not in HOST_NAMES:
        sys.exit(f"bin {r['bin_id']} has host {r['host']!r}, not one of the four host groups")

share_max = {}  # (group, host) -> (max share, animal)
n_ge = {}  # (group, host) -> animals at or above the threshold
for r in read_tsv(READS):
    if r["group"] != "sample":
        continue
    if r["host"] not in HOST_NAMES:
        sys.exit(f"read row {r['sample_id']} has host {r['host']!r}")
    key = (r["label"], r["host"])
    v = float(r["share_of_bacterial_reads_pct"])
    if key not in share_max or v > share_max[key][0]:
        share_max[key] = (v, r["sample_id"])
    if r["at_or_above_threshold"] == "1":
        n_ge[key] = n_ge.get(key, 0) + 1

# Cross-checks against the profile table: bins and threshold animals must add up.
for lab, p in profile.items():
    if sum(r["label"] == lab for r in profile_bins.values()) != int(p["bins"]):
        sys.exit(f"{lab}: profile bins do not match the profile's {p['bins']}")
    if sum(n_ge.get((lab, h), 0) for h in HOST_NAMES) != int(p["animals_ge_threshold"]):
        sys.exit(f"{lab}: threshold animals per host do not sum to the profile's {p['animals_ge_threshold']}")

# ---- S14: final species call and category per bin ----------------------------------------------------------------
S14_HOST = {h["s14"]: h["host"] for h in HOSTS}
S14_CATEGORY = {c["s14"]: c["key"] for c in S["categories"]}
s14 = read_tsv(S14)
if len({r["bin_id"] for r in s14}) != len(s14):
    sys.exit("S14 lists a bin more than once")
call_bins = {}  # (call, host) -> count
call_cat, call_group, call_order = {}, {}, {}
for r in s14:
    call, h = r["final_species_call"].strip(), S14_HOST.get(r["host_group"])
    if not call or h is None:
        sys.exit(f"S14 bin {r['bin_id']}: empty call or unknown host group {r['host_group']!r}")
    cat = S14_CATEGORY.get(r["category"])
    if cat is None:
        sys.exit(f"S14 bin {r['bin_id']}: unknown category {r['category']!r}")
    if call_cat.setdefault(call, cat) != cat:
        sys.exit(f"S14 gives {call!r} two categories")
    pb = profile_bins.get(r["bin_id"])
    if pb is not None and pb["host"] != h:
        sys.exit(f"S14 bin {r['bin_id']}: host {h!r} but the profile has {pb['host']!r}")
    words = re.sub(r"\(.*", "", call).split()
    binomial = " ".join(words[:2])
    group = pb["label"] if pb is not None else (binomial if binomial in order else "")
    if call_group.setdefault(call, group) != group:
        sys.exit(f"S14 call {call!r} is tied to two list groups ({call_group[call]!r}, {group!r})")
    call_bins[(call, h)] = call_bins.get((call, h), 0) + 1
    # Position within the category: the list group, else after the last list group of the same genus (GTDB suffix
    # removed), else after every list group.
    genus = re.sub(r"_[A-Z]+$", "", words[0])
    pos = order.get(group, max((i + 0.5 for lab, i in order.items() if lab.split()[0] == genus), default=len(order)))
    call_order[call] = (pos, call)

calls_of = {}
for call, g in call_group.items():
    if g:
        calls_of.setdefault(g, []).append(call)

# Rows: (row id, label, category, group, kind, sort key). kind: call | shared_reads | reads.
rows = []
for call in call_cat:
    rows.append((call, call, call_cat[call], call_group[call], "call", call_order[call]))
for g, cl in calls_of.items():
    if len(cl) > 1 and any(n_ge.get((g, h), 0) and not any(call_bins.get((c, h), 0) for c in cl) for h in HOST_NAMES):
        if len({call_cat[c] for c in cl}) > 1:
            sys.exit(f"{g}: its calls have different categories, so its reads-only row has none")
        rows.append((f"{g} (reads)", g, call_cat[cl[0]], g, "shared_reads", (order[g], "~")))
for lab, p in profile.items():  # the read-only rows of v1, unless a species call now carries the group
    if int(p["bins"]) == 0 and int(p["animals_ge_threshold"]) > 0 and lab not in calls_of:
        rows.append((lab, lab, cats[lab], lab, "reads", (order[lab], "")))
rows.sort(key=lambda r: (CATEGORY_ORDER.index(r[2]), r[5]))


def cell(row, h):
    """bins, threshold animals shown, highest share, its animal for one row and host group."""
    rid, lab, cat, g, kind, _ = row
    b = call_bins.get((rid, h), 0) if kind == "call" else 0
    sm, sa = share_max.get((g, h), (0.0, "")) if g else (0.0, "")
    ge = n_ge.get((g, h), 0) if g else 0
    if kind == "call" and len(calls_of.get(g, [])) > 1:
        ge = 0  # the group's reads stay on its own reads-only row
    if kind == "shared_reads" and any(call_bins.get((c, h), 0) for c in calls_of[g]):
        ge = 0
    return b, ge, sm, sa


def blank_share(g):
    if not g:
        return 0.0
    v = profile[g]["max_share_in_blank_pct"]
    return float(v) if v not in ("", None) else 0.0


assert sum(call_bins.values()) == len(s14)

# ---- table -------------------------------------------------------------------------------------------------------
with open(OUT_TSV, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["category", "row", "row_kind", "read_group", "read_rank", "host", "bins", "animals_ge_threshold",
                "share_max_pct", "share_max_animal", "mark", "max_share_in_blank_pct", "blank_ge_threshold"])
    for row in rows:
        rid, lab, cat, g, kind, _ = row
        for h in HOST_NAMES:
            b, ge, sm, sa = cell(row, h)
            mark = ("filled" if g else "hatched") if b else ("open" if ge else "none")
            w.writerow([cat, rid, kind, g, rank.get(g, ""), h, b, ge, f"{sm:.4g}" if g else "", sa, mark,
                        f"{blank_share(g):.4g}" if g else "", int(blank_share(g) >= THR)])

# ---- figure ------------------------------------------------------------------------------------------------------
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.labelsize": 7, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 6.5, "axes.linewidth": 0.6, "pdf.fonttype": 42,
    "svg.fonttype": "none", "hatch.linewidth": 0.5,
})
INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"
cmap = LinearSegmentedColormap.from_list("share", S["share_colours"])
norm = LogNorm(vmin=THR, vmax=100)


def colour(v):
    return cmap(norm(min(max(v, THR), 100)))


def area(n):  # points^2; area proportional to the number of bins
    return S["size_one_bin"] * n


def it(text):
    return r"$\it{" + text.replace("_", r"\_").replace(" ", r"\ ") + "}$"


SHORT_LABEL = S.get("short_labels", {})


def italic_label(row):
    """Mathtext label: names in italics, placeholders (sp., GTDB species codes) and parentheses upright.
    `short_labels` shortens the printed qualifier only; S14 and the legend keep the full species call."""
    rid, lab, cat, g, kind, _ = row
    lab = SHORT_LABEL.get(lab, lab)
    if kind != "call":
        out = it(lab) + (" (genus)" if rank[lab] == "genus" else "")
        return out + (", reads" if kind == "shared_reads" else "")
    m = re.match(r"([^(]*?)\s*(\(.*)?$", lab)
    name, paren = m.group(1), m.group(2) or ""
    parts = []
    for word in name.split():
        upright = word == "sp." or re.fullmatch(r"sp\d+", word)
        parts.append(word if upright else it(word))
    # Abbreviated binomials inside the parentheses ("S. faecavium", "E. columbae") are names too.
    paren = re.sub(r"\b([A-Z]\.) ([a-z]{3,})\b", lambda m: it(m.group(1) + " " + m.group(2)), paren)
    out = " ".join(parts) + (" " + paren if paren else "")
    return out + (r"$^{\dagger}$" if g and rank[g] == "genus" else "")


# Two panels side by side; categories are never split across panels.
present = [k for k in CATEGORY_ORDER if any(r[2] == k for r in rows)]
sizes = {k: sum(r[2] == k for r in rows) + 1 for k in present}  # +1 line for the category heading
best, split = None, 1
for i in range(1, len(present)):
    left = sum(sizes[k] for k in present[:i])
    right = sum(sizes[k] for k in present[i:])
    if best is None or max(left, right) < best:
        best, split = max(left, right), i
panels = [present[:split], present[split:]]
n_lines = max(sum(sizes[k] for k in p) for p in panels)

row_mm = S["row_mm"]
top_mm, bottom_mm = 22, 29
height_mm = top_mm + n_lines * row_mm + bottom_mm
fig = plt.figure(figsize=(S["width_mm"] * MM, height_mm * MM))
label_w = S["label_w"]  # fraction of figure width taken by the row labels of each panel
col_w = S["col_w"]
ncol = len(HOSTS) + 1  # four host columns + the blank column
panel_x = [label_w, 1 - S["right_margin"] - ncol * col_w]  # right margin leaves room for the slanted headings
ax_h = n_lines * row_mm / height_mm
ax_y = bottom_mm / height_mm

for pi, cats_in_panel in enumerate(panels):
    ax = fig.add_axes([panel_x[pi], ax_y, col_w * ncol, ax_h])
    ax.set_xlim(-0.5, ncol - 0.5)
    ax.set_ylim(n_lines - 0.5, -0.5)
    ax.axis("off")
    y = 0
    for k in cats_in_panel:
        ax.text(-0.5 - (label_w - 0.012) / col_w, y, CATEGORY_LABEL[k], ha="left",
                va="center", fontsize=7, fontweight="bold", color=INK, clip_on=False)
        ax.plot([-0.5 - (label_w - 0.012) / col_w, ncol - 0.5], [y + 0.5, y + 0.5], color=MUTED, lw=0.5, clip_on=False)
        y += 1
        for row in [r for r in rows if r[2] == k]:
            g = row[3]
            ax.text(-0.75, y, italic_label(row), ha="right", va="center", fontsize=S["label_pt"], color=INK,
                    clip_on=False)
            ax.plot([-0.5, len(HOSTS) - 0.5], [y, y], color=GRID, lw=0.5, zorder=0)
            for ci, h in enumerate(HOST_NAMES):
                b, ge, sm, _ = cell(row, h)
                if b and g:
                    ax.scatter(ci, y, s=area(b), color=colour(sm), edgecolors=INK, linewidths=0.4, zorder=3)
                elif b:
                    ax.scatter(ci, y, s=area(b), facecolors="white", edgecolors=INK, linewidths=0.4, hatch="//////",
                               zorder=3)
                elif ge:
                    ax.scatter(ci, y, s=S["size_open"], facecolors="white", edgecolors=colour(sm),
                               linewidths=1.4, zorder=3)
            if blank_share(g) >= THR:
                ax.scatter(len(HOSTS), y, s=10, marker="s", color=MUTED, linewidths=0, zorder=3)
            y += 1
    # Column headings: host names in the host colours of Figure 1, the blank column in grey.
    for ci, h in enumerate(HOSTS):
        ax.text(ci, -0.9, h["label"], rotation=45, ha="left", va="bottom", fontsize=6.5, color=h["colour"],
                fontweight="bold", clip_on=False, rotation_mode="anchor")
        ax.plot([ci - 0.35, ci + 0.35], [-0.65, -0.65], color=h["colour"], lw=2, clip_on=False,
                solid_capstyle="butt")
    ax.text(len(HOSTS), -0.9, "Blank", rotation=45, ha="left", va="bottom", fontsize=6.5, color=MUTED,
            clip_on=False, rotation_mode="anchor")

# ---- legends -----------------------------------------------------------------------------------------------------
leg_y = 0.55 * bottom_mm / height_mm
counts = sorted(set(call_bins.values()))
size_keys = [n for n in S["legend_bins"] if n <= max(counts)]
handles = [Line2D([], [], ls="", marker="o", markersize=math.sqrt(area(n)), markerfacecolor="#9a9a9a",
                  markeredgecolor=INK, markeredgewidth=0.4, label=f"{n} bin" + ("s" if n > 1 else ""))
           for n in size_keys]
handles.append(Line2D([], [], ls="", marker="o", markersize=math.sqrt(S["size_open"]), markerfacecolor="white",
                      markeredgecolor="#9a9a9a", markeredgewidth=1.4, label=f"Reads only (≥ {THR:g}%)"))
handles.append(Line2D([], [], ls="", marker="s", markersize=math.sqrt(10), color=MUTED,
                      label=f"≥ {THR:g}% in an extraction blank"))
fig.legend(handles=handles, loc="center left", bbox_to_anchor=(0.02, leg_y), ncol=len(handles), frameon=False,
           handletextpad=0.3, columnspacing=1.0, borderaxespad=0)
# The hatched key is drawn as a scatter so it carries the same hatch as the figure.
kax = fig.add_axes([0.02, 0.30 * bottom_mm / height_mm - 1.5 / height_mm, 0.02, 3 / height_mm])
kax.axis("off")
kax.set_xlim(-1, 1)
kax.set_ylim(-1, 1)
kax.scatter(0, 0, s=area(1) * 1.5, facecolors="white", edgecolors=INK, linewidths=0.4, hatch="//////")
fig.text(0.045, 0.30 * bottom_mm / height_mm,
         "Bins of a species call without a read measure (no list group)   "
         r"$^{\dagger}$ read share at genus rank (the call's list group)", fontsize=6, color=INK, ha="left",
         va="center")
cax = fig.add_axes([0.68, leg_y + 3.5 / height_mm, 0.25, 2.2 / height_mm])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
cb.set_ticks([0.1, 1, 10, 100], labels=["0.1", "1", "10", "100"])
cb.ax.tick_params(labelsize=6.5, width=0.5, length=2)
cb.outline.set_linewidth(0.4)
cb.ax.set_title("Highest share of bacterial reads in the host group (%)", fontsize=6.5, pad=2, color=INK)
fig.text(0.02, 0.11 * bottom_mm / height_mm,
         "Bin rows and categories: final species calls of Supplementary Table S14.\nShares are of classified bacterial "
         "reads at the group's rank (genus or species); genus and species rows are not comparable.",
         fontsize=6, color=MUTED, ha="left", va="center")

fig.savefig(OUT_PNG, dpi=600)
fig.savefig(OUT_PDF)
print(f"{len(rows)} rows ({sum(r[4] == 'call' for r in rows)} species calls); panels {panels}; "
      f"height {height_mm:.0f} mm")
