"""Figure of the contig-level marker families (rule `contig_marker_figure`): genes per megabase of the
Kraken2-Bacteria contigs, one panel per family in function groups, one dot per animal grouped by host, animals below
the low load threshold drawn open, blank-like animals as triangles, the extraction blanks as dashed lines, and the
Holm-adjusted mallard-versus-bat result of S10c above each panel.

usage: contig_marker_figure.py SETTINGS_JSON S1 COUNTS_SCRIPT ANIMAL_GENES ANIMAL_SUMMARY ANIMAL_COUNTS
                               BLANK_GENES BLANK_SUMMARY S10C BLANK_LIKE
                               OUT_TSV OUT_PNG OUT_PDF OUT_TESTS OUT_CAPTION

Genes are counted on the gene tables of contig_function_annotation (animals) and contig_function_blanks (blanks)
with the matcher of contig_function_counts.py, so a panel may join several families of contig_function_counts
(propionate = propanediol + succinate routes) and a gene matching both still counts once. Denominators are the
`contig_bp_bacteria` bases of the summary tables (gene-less contigs included). Every animal value of a panel that
equals one family of contig_function_counts is checked against its `genes_per_mb_bacteria` before plotting.
Stars are read from S10c (rows of the configured unit and subset), never recomputed; a panel joining several
families shows one result per family. Blank-like animals are the rows of blank_like_animals' table.
"""
import collections
import csv
import gzip
import importlib.util
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

(settings_json, s1_path, counts_script, a_genes, a_summary, a_counts, b_genes, b_summary, s10c_path,
 blank_like_path, out_tsv, out_png, out_pdf, out_tests, out_caption) = sys.argv[1:16]
S = json.loads(settings_json)
spec = importlib.util.spec_from_file_location("cfc", counts_script)
cfc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cfc)

FAMILIES = {f["family_id"]: f for f in S["families"]}
GROUPS = S["groups"]  # [{label, panels: [{label, families: [family_id, ...], short?}]}]
PANELS = [dict(p, group=g["label"]) for g in GROUPS for p in g["panels"]]
CELLS = [tuple(c) for c in S["cells"]]
if len(CELLS) != len(PANELS) or len(set(CELLS)) != len(CELLS):
    sys.exit(f"{len(CELLS)} grid cells for {len(PANELS)} panels")
HOSTS = S["hosts"]  # [{host (as in S1), label, colour}], in column order
LOW = float(S["load_low"])
BACT = S["bacteria_domain"]

with open(s1_path) as fh:
    s1 = list(csv.DictReader(fh, delimiter="\t"))
animals = {r["run_accession"]: r for r in s1 if r["group"] == "sample"}
blanks = {r["run_accession"]: r for r in s1 if r["group"] == "control"}
if len(animals) != int(S["expected_animals"]):
    sys.exit(f"expected {S['expected_animals']} animals in S1, found {len(animals)}")
blank_names = {run: r["sample_id"].replace("_shotgun", "") for run, r in blanks.items()}
if sorted(blank_names.values()) != sorted(S["expected_blanks"]):
    sys.exit(f"expected blanks {S['expected_blanks']}, found {sorted(blank_names.values())}")
if {r["host"] for r in animals.values()} != {h["host"] for h in HOSTS}:
    sys.exit("host groups in S1 differ from the settings")
N_HOST = collections.Counter(r["host"] for r in animals.values())

# ---------- blank-like animals (blank_like_animals), matched to S1 by sample_id
by_sample = {r["sample_id"]: run for run, r in animals.items()}
blank_like = set()
with open(blank_like_path) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        run = by_sample.get(r["sample_id"])
        if run is None or animals[run]["host"] != S["blank_like_hosts"].get(r["host_group"]):
            sys.exit(f"blank-like animal {r['sample_id']} ({r['host_group']}) not found in S1 with that host")
        blank_like.add(run)
n_like = collections.Counter(animals[run]["host"] for run in blank_like)
if dict(n_like) != S["expected_blank_like"]:
    sys.exit(f"blank-like animals per host {dict(n_like)} differ from {S['expected_blank_like']}")

# ---------- mallard vs bat results of S10c
s10c = {}
with open(s10c_path) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["unit"] == S["test_unit"] and r["subset"] == S["test_subset"]:
            if r["family_id"] in s10c:
                sys.exit(f"S10c has two {S['test_unit']} / {S['test_subset']} rows for {r['family_id']}")
            s10c[r["family_id"]] = r
for fam, r in s10c.items():
    if (int(r["mallard_n"]), int(r["bat_n"])) != (N_HOST["Mallard"], N_HOST["Nathusius bat"]):
        sys.exit(f"S10c {fam}: n {r['mallard_n']}/{r['bat_n']} differ from S1")


def stars(p):
    for cut, mark in S["star_levels"]:
        if p < cut:
            return mark
    return "ns"


def panel_result(p):
    """[(family_id, short name or '', S10c row, mark)] in the panel's family order."""
    out = []
    for fam in p["families"]:
        if fam not in s10c:
            sys.exit(f"S10c has no {S['test_unit']} / {S['test_subset']} row for {fam}")
        out.append((fam, p.get("short", {}).get(fam, ""), s10c[fam], stars(float(s10c[fam]["p_holm"]))))
    return out


RESULTS = {p["label"]: panel_result(p) for p in PANELS}


def panel_tests():
    out = []
    for p in PANELS:
        fams = [FAMILIES[f] for f in p["families"]]
        out.append((p["label"], [(f["evidence"], cfc.matcher(f["evidence"], f["identifiers"])) for f in fams]))
    return out


TESTS = panel_tests()


def count(genes_path, summary_path, runs):
    """Bacteria-scope genes per panel and bacterial contig bases, per run."""
    genes = collections.defaultdict(collections.Counter)
    for r in cfc.read_tsv(genes_path):
        run = r["run_accession"]
        if run not in runs or r["domain"] != BACT or not r["gene"]:
            continue
        toks = {"ko": cfc.split_ids(r["kegg_ko"]), "cazy_family": cfc.split_ids(r["cazy_families"])}
        for label, tests in TESTS:
            if any(t(toks[ev]) for ev, t in tests):
                genes[run][label] += 1
    bp = {r["run_accession"]: int(r["contig_bp_bacteria"]) for r in cfc.read_tsv(summary_path)
          if r["run_accession"] in runs}
    if set(bp) != set(runs):
        sys.exit(f"{summary_path} covers {len(bp)} of {len(runs)} runs")
    return genes, bp


a_n, a_bp = count(a_genes, a_summary, set(animals))
b_n, b_bp = count(b_genes, b_summary, set(blanks))


def per_mb(n, bp):
    return n / bp * 1e6 if bp else float("nan")


# ---------- check single-family panels against contig_function_counts (3 decimals as written there)
ref = {(r["run_accession"], r["family_id"]): r for r in cfc.read_tsv(a_counts)}
checked = 0
for p in PANELS:
    if len(p["families"]) != 1:
        continue
    for run in animals:
        r = ref[(run, p["families"][0])]
        n = a_n[run][p["label"]]
        if n != int(r["genes_bacteria"]) or f"{per_mb(n, a_bp[run]):.3f}" != r["genes_per_mb_bacteria"]:
            sys.exit(f"{run} {p['label']}: {n} genes here vs {r['genes_bacteria']} in contig_function_counts")
        checked += 1

# ---------- long table behind the figure
rows = []
for run, r in animals.items():
    cells = float(r["cell_equivalents"])
    for p in PANELS:
        n = a_n[run][p["label"]]
        rows.append([run, r["sample_id"], r["host"], "animal", f"{cells:g}", "yes" if cells < LOW else "no",
                     "yes" if run in blank_like else "no", p["group"], p["label"], ";".join(p["families"]), n, a_bp[run], f"{per_mb(n, a_bp[run]):.4f}"])
for run, r in blanks.items():
    for p in PANELS:
        n = b_n[run][p["label"]]
        v = per_mb(n, b_bp[run])
        rows.append([run, blank_names[run], "", "blank", r["cell_equivalents"], "", "",
                     p["group"], p["label"], ";".join(p["families"]), n, b_bp[run], "NA" if np.isnan(v) else f"{v:.4f}"])
with open(out_tsv, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["run_accession", "sample_id", "host", "unit", "cell_equivalents", "below_load_low", "blank_like",
                "group", "panel",
                "family_ids", "genes_bacteria", "contig_bp_bacteria", "genes_per_mb_bacteria"])
    w.writerows(rows)

with open(out_tests, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["group", "panel", "family_id", "s10c_comparison_id", "unit", "subset", "mallard_n", "bat_n",
                "mallard_summary", "bat_summary", "effect", "p_value", "p_holm", "mark", "source_rule"])
    for p in PANELS:
        for fam, _, r, mark in RESULTS[p["label"]]:
            w.writerow([p["group"], p["label"], fam, r["comparison_id"], r["unit"], r["subset"], r["mallard_n"],
                        r["bat_n"], r["mallard_summary"], r["bat_summary"], r["effect"], r["p_value"], r["p_holm"],
                        mark, S["test_rule"]])

# ---------- figure
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 6.5,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
})
INK, MUTED = "#222222", "#6b6b6b"
rng = np.random.default_rng(int(S["jitter_seed"]))
BLANK_DASH = {name: d for name, d in zip(sorted(blank_names.values()), [(0, (3, 2)), (0, (1, 1.5))])}
nrow, ncol = max(r for r, _ in CELLS) + 1, max(c for _, c in CELLS) + 1
fig = plt.figure(figsize=(180 * MM, float(S["height_mm"]) * MM))
gs = fig.add_gridspec(nrow, ncol, left=0.075, right=0.995, top=0.95, bottom=0.085, hspace=0.95, wspace=0.42)
x_labels = [f"{h['label']} (n = {N_HOST[h['host']]})" for h in HOSTS]
order = sorted(animals)  # fixed jitter order
MALLARD, BAT = (next(i for i, h in enumerate(HOSTS) if h["host"] == k) for k in ("Mallard", "Nathusius bat"))
axes = {}
for k, (p, (row, col)) in enumerate(zip(PANELS, CELLS)):
    ax = fig.add_subplot(gs[row, col])
    axes[p["label"]] = ax
    top = 0.0
    for i, h in enumerate(HOSTS):
        runs = [run for run in order if animals[run]["host"] == h["host"]]
        v = np.array([per_mb(a_n[run][p["label"]], a_bp[run]) for run in runs])
        low = np.array([float(animals[run]["cell_equivalents"]) < LOW for run in runs])
        like = np.array([run in blank_like for run in runs])
        x = i + rng.uniform(-0.17, 0.17, len(v))
        for sel, marker, size in ((~like, "o", 10), (like, "^", 13)):
            ax.scatter(x[sel & ~low], v[sel & ~low], s=size, marker=marker, linewidths=0.6, zorder=3,
                       facecolors=h["colour"], edgecolors="white")
            ax.scatter(x[sel & low], v[sel & low], s=size, marker=marker, linewidths=0.7, zorder=3,
                       facecolors="white", edgecolors=h["colour"])
        m = np.median(v)
        ax.plot([i - 0.25, i + 0.25], [m, m], color=INK, lw=1.0, zorder=4, solid_capstyle="round")
        top = max(top, v.max())
    for run, name in blank_names.items():
        y = per_mb(b_n[run][p["label"]], b_bp[run])
        if not np.isnan(y):
            ax.axhline(y, color=MUTED, lw=0.7, ls=BLANK_DASH[name], zorder=1)
            top = max(top, y)
    top = top if top > 0 else 1.0
    # mallard-versus-bat bracket with the S10c result(s) above the data
    yb = top * 1.1
    ax.plot([MALLARD, MALLARD, BAT, BAT], [yb - top * 0.03, yb, yb, yb - top * 0.03], color=INK, lw=0.6,
            clip_on=False)
    res = RESULTS[p["label"]]
    text = ", ".join(f"{short} {mark}" if short else mark for _, short, _, mark in res)
    multi = len(res) > 1
    ax.text(MALLARD - 0.3 if multi else (MALLARD + BAT) / 2, yb + top * 0.02, text,
            ha="left" if multi else "center", va="bottom",
            fontsize=6 if all(m == "ns" or s for _, s, _, m in res) else 7.5, color=INK, clip_on=False)
    ax.set_ylim(0, top * 1.28)
    ax.set_xlim(-0.6, len(HOSTS) - 0.4)
    ax.set_title(p["label"], loc="left", pad=3)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", length=0)
    ax.set_xticks(range(len(HOSTS)), x_labels, rotation=40, ha="right", rotation_mode="anchor", fontsize=6)
    if col == 0:
        ax.set_ylabel("Genes per Mb of\nbacterial contigs")
    ax.text(-0.3, 1.04, chr(65 + k), transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

# function group headings: bold label and a rule over each group's panels
fig.canvas.draw()
for g in GROUPS:
    boxes = [axes[p["label"]].get_position() for p in g["panels"]]
    x0, x1 = min(b.x0 for b in boxes), max(b.x1 for b in boxes)
    y = max(b.y1 for b in boxes) + 0.032
    fig.add_artist(plt.Line2D([x0, x1], [y, y], transform=fig.transFigure, color=INK, lw=0.6))
    fig.text(x0, y + 0.004, g["label"], fontsize=7.5, fontweight="bold", va="bottom", ha="left")

handles = [plt.Line2D([], [], ls="", marker="o", ms=3.6, mfc=h["colour"], mec="white", label=h["label"])
           for h in HOSTS]
handles.append(plt.Line2D([], [], ls="", marker="o", ms=3.6, mfc="white", mec=MUTED,
                          label=f"< {LOW:g} cell equivalents"))
like_text = " and ".join(f"{n_like[h['host']]} {h['label'].lower()}s" for h in HOSTS if n_like[h["host"]])
handles.append(plt.Line2D([], [], ls="", marker="^", ms=4.4, mfc=MUTED, mec="white",
                          label="Blank-like animal"))
for name in sorted(blank_names.values()):
    run = next(r for r, n in blank_names.items() if n == name)
    lab = f"{name} (extraction blank)" if b_bp[run] else f"{name} (no contig)"
    handles.append(plt.Line2D([], [], color=MUTED, lw=0.7, ls=BLANK_DASH[name], label=lab))
handles.append(plt.Line2D([], [], color=INK, lw=1.0, label="Median"))
cuts = ", ".join(f"{m} < {c:g}" for c, m in S["star_levels"])
handles.append(plt.Line2D([], [], color=INK, lw=0.6,
                          label=f"Mallard vs bat, Holm\n({S['test_rule']})\n"
                                + "\n".join(f"{m} < {c:g}" for c, m in S["star_levels"])
                                + f"\nns >= {S['star_levels'][-1][0]:g}"))
# legend in the grid column that is empty below the first row (the gap between groups)
gap = next(c for c in range(ncol) if all((r, c) not in CELLS for r in range(1, nrow)))
box = gs[1:, gap].get_position(fig)
fig.legend(handles=handles, loc="upper left", ncol=1, frameon=False, handletextpad=0.5, labelspacing=0.9,
           bbox_to_anchor=(box.x0 - 0.02, box.y1 + 0.01), fontsize=6)
fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})

# ---------- caption
sig = [f"{p['label'].lower()}{' (' + s + ')' if s else ''} {m}" for p in PANELS for _, s, _, m in RESULTS[p["label"]]
       if m != "ns"]
caption = (
    "Contig-level marker genes by host group. Genes per megabase of Kraken2-Bacteria contigs (>= 1.5 kb) for "
    f"{len(PANELS)} marker families in {len(GROUPS)} function groups ("
    + "; ".join(f"{g['label'].lower()}: {', '.join(p['label'].lower() for p in g['panels'])}" for g in GROUPS)
    + "). One symbol per animal, coloured by host as in Figure 1; x labels give the number of animals per host "
    f"group. Open symbols: animals below {LOW:g} bacterial cell equivalents. Triangles: the {sum(n_like.values())} "
    f"blank-like animals ({like_text}) of rule `blank_like_animals`. Black bars: host medians. Dashed lines: "
    + "extraction blanks; " + "; ".join(
        f"{n} has no bacterial contig >= 1.5 kb and no line" for r, n in sorted(blank_names.items()) if not b_bp[r])
    + ". Above each panel: mallard versus Nathusius' bat, two-sided Mann-Whitney U on genes/Mb over all animals "
    f"(n = {N_HOST['Mallard']} and {N_HOST['Nathusius bat']}), Holm-adjusted over all rows of Supplementary Table "
    f"S10c (rule `{S['test_rule']}`); {cuts}; ns, Holm p >= {S['star_levels'][-1][0]:g}. The propionate panel joins "
    "the propanediol (pdu) and succinate (succ.) routes, which S10c tests separately; both results are shown. "
    f"Significant: {'; '.join(sig) if sig else 'none'}. Figure produced by rule `contig_marker_figure`.\n"
)
with open(out_caption, "w") as fh:
    fh.write(caption)
print(f"{len(PANELS)} panels, {len(animals)} animals, blanks {sorted(blank_names.values())}; "
      f"{checked} animal values checked against contig_function_counts; blank-like {dict(n_like)}; "
      f"blank bacterial bp {dict((blank_names[r], b) for r, b in b_bp.items())}")
