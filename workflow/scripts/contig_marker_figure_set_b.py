"""The contig marker figure on contig set B (rule `contig_marker_figure_set_b`): the panels, groups, hosts and symbols
of `contig_marker_figure`, with the values and mallard-versus-bat results of `function_b_clean_density` (06ec7e0).

usage: contig_marker_figure_set_b.py SETTINGS_JSON S1 GENES BY_ANIMAL BY_GROUP BLANK S10C_SET_B COMPARE BLANK_LIKE
                                     OUT_TSV OUT_PNG OUT_PDF OUT_TESTS OUT_CAPTION OUT_MEDIANS

Per animal and version, genes and kept megabases are read from s5e_marker_counts_by_animal.tsv; genes per megabase
is genes / kept_mb, checked against the table's own genes_per_mb. A panel joining several families (propionate)
sums their genes; the script checks on the gene table that no gene matches two families of one panel, so the sum
counts every gene once. Stars are read from s10c_set_b.tsv (rows of the plotted version, configured unit and
subset), never recomputed; the caption names every mark that differs from the bacteria-only S10c, with both Holm p.
The Blank2 line comes from blank2_marker_counts.tsv (identical in both versions). The medians table gives, per
version, family and host group, the median and interquartile range (numpy linear percentiles) of genes per
megabase and the number of animals with at least one gene; its medians are checked against
s5e_marker_counts_by_host_group.tsv.
"""
import collections
import csv
import gzip
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

(settings_json, s1_path, genes_path, by_animal_path, by_group_path, blank_path, s10c_path, compare_path,
 blank_like_path, out_tsv, out_png, out_pdf, out_tests, out_caption, out_medians) = sys.argv[1:16]
S = json.loads(settings_json)
VERSION, VLABEL = S["version"], S["version_label"]
VERSIONS = [tuple(v) for v in S["versions"]]
if VERSION not in {v for v, _ in VERSIONS}:
    sys.exit(f"plotted version {VERSION} not among {VERSIONS}")


def rd(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


GROUPS = S["groups"]
PANELS = [dict(p, group=g["label"]) for g in GROUPS for p in g["panels"]]
CELLS = [tuple(c) for c in S["cells"]]
if len(CELLS) != len(PANELS) or len(set(CELLS)) != len(CELLS):
    sys.exit(f"{len(CELLS)} grid cells for {len(PANELS)} panels")
HOSTS = S["hosts"]
LOW = float(S["load_low"])

s1 = rd(s1_path)
animals = {r["run_accession"]: r for r in s1 if r["group"] == "sample"}
if len(animals) != int(S["expected_animals"]):
    sys.exit(f"expected {S['expected_animals']} animals in S1, found {len(animals)}")
if {r["host"] for r in animals.values()} != {h["host"] for h in HOSTS}:
    sys.exit("host groups in S1 differ from the settings")
N_HOST = collections.Counter(r["host"] for r in animals.values())

# ---------- blank-like animals, matched to S1 by sample_id
by_sample = {r["sample_id"]: run for run, r in animals.items()}
blank_like = set()
for r in rd(blank_like_path):
    run = by_sample.get(r["sample_id"])
    if run is None or animals[run]["host"] != S["blank_like_hosts"].get(r["host_group"]):
        sys.exit(f"blank-like animal {r['sample_id']} ({r['host_group']}) not found in S1 with that host")
    blank_like.add(run)
n_like = collections.Counter(animals[run]["host"] for run in blank_like)
if dict(n_like) != S["expected_blank_like"]:
    sys.exit(f"blank-like animals per host {dict(n_like)} differ from {S['expected_blank_like']}")

# ---------- per-animal genes and megabases of function_b_clean_density
fam_info, genes, mb = {}, {}, {}
for r in rd(by_animal_path):
    run, fam = r["run_accession"], r["family_id"]
    if run not in animals or animals[run]["host"] != r["host"]:
        sys.exit(f"{run} of {by_animal_path} not an S1 animal of host {r['host']}")
    if r["contig_set"] != "set B" or r["length_tier"] != "primary":
        sys.exit(f"{run} {fam}: contig set {r['contig_set']} / tier {r['length_tier']}, expected set B / primary")
    fam_info[fam] = (r["family"], r["evidence"], r["identifiers"])
    for v, _ in VERSIONS:
        n, m = int(r[f"genes_{v}"]), float(r[f"kept_mb_{v}"])
        if abs(n / m - float(r[f"genes_per_mb_{v}"])) > 0.0015:
            sys.exit(f"{run} {fam} {v}: {n} / {m} Mb differs from genes_per_mb {r[f'genes_per_mb_{v}']}")
        genes[(run, fam, v)] = n
        mb[(run, v)] = m
for p in PANELS:
    for fam in p["families"]:
        if fam not in fam_info:
            sys.exit(f"family {fam} of panel {p['label']} missing from {by_animal_path}")
for run in animals:
    for fam in fam_info:
        for v, _ in VERSIONS:
            if (run, fam, v) not in genes:
                sys.exit(f"{run} {fam} {v} missing from {by_animal_path}")

# ---------- joined panels: no gene may match two of the panel's families
def tokens(field):
    return {t.removeprefix("ko:") for t in field.replace(",", ";").split(";") if t and t != "-"}


joined = [p for p in PANELS if len(p["families"]) > 1]
col = {"ko": "kegg_ko", "cazy_family": "cazy_families"}
sets = {f: (fam_info[f][1], set(fam_info[f][2].split(";"))) for p in joined for f in p["families"]}
overlap = collections.Counter()
for r in rd(genes_path):
    for p in joined:
        hit = [f for f in p["families"] if tokens(r[col[sets[f][0]]]) & sets[f][1]]
        if len(hit) > 1:
            overlap[p["label"]] += 1
if overlap:
    sys.exit(f"genes matching two families of one panel: {dict(overlap)}; a sum would count them twice")


def panel_genes(run, p, v):
    return sum(genes[(run, f, v)] for f in p["families"])


def panel_value(run, p, v):
    return panel_genes(run, p, v) / mb[(run, v)]


# ---------- Blank2 (same scope; never blank-cleaned)
blank_rows = rd(blank_path)
blank_mb = {float(r["kept_mb"]) for r in blank_rows}
if len(blank_mb) != 1 or {r["sample_id"].replace("_shotgun", "") for r in blank_rows} != {S["blank"]}:
    sys.exit(f"{blank_path}: expected one {S['blank']} denominator")
BLANK_MB = blank_mb.pop()
BLANK_RUN = blank_rows[0]["run_accession"]
blank_genes = {r["family_id"]: int(r["genes"]) for r in blank_rows}
blank_value = {p["label"]: sum(blank_genes[f] for f in p["families"]) / BLANK_MB for p in PANELS}

# ---------- S10c on set B, and the bacteria-only S10c beside it
s10c = collections.defaultdict(dict)
for r in rd(s10c_path):
    if r["unit"] == S["test_unit"] and r["subset"] == S["test_subset"]:
        if r["family_id"] in s10c[r["version"]]:
            sys.exit(f"two {r['version']} {S['test_unit']} / {S['test_subset']} rows for {r['family_id']}")
        s10c[r["version"]][r["family_id"]] = r
for v, rows in s10c.items():
    for fam, r in rows.items():
        if (int(r["mallard_n"]), int(r["bat_n"])) != (N_HOST["Mallard"], N_HOST["Nathusius bat"]):
            sys.exit(f"S10c set B {v} {fam}: n {r['mallard_n']}/{r['bat_n']} differ from S1")
compare = {r["family_id"]: r for r in rd(compare_path)
           if r["unit"] == S["test_unit"] and r["subset"] == S["test_subset"]}


def stars(p):
    for cut, mark in S["star_levels"]:
        if p < cut:
            return mark
    return "ns"


RESULTS = {}
for p in PANELS:
    res = []
    for fam in p["families"]:
        r = s10c[VERSION].get(fam)
        if r is None:
            sys.exit(f"S10c set B has no {VERSION} row for {fam}")
        mark = stars(float(r["p_holm"]))
        if mark != r["mark"]:
            sys.exit(f"{fam}: Holm p {r['p_holm']} gives {mark}, the table says {r['mark']}")
        res.append((fam, p.get("short", {}).get(fam, ""), r, mark))
    RESULTS[p["label"]] = res
marks_by_version = {v: {f: r["mark"] for f, r in s10c[v].items()} for v, _ in VERSIONS}
same_marks = all(marks_by_version[v] == marks_by_version[VERSION] for v, _ in VERSIONS)

# ---------- long table behind the figure
rows = []
for run, r in animals.items():
    cells = float(r["cell_equivalents"])
    for p in PANELS:
        rows.append([run, r["sample_id"], r["host"], "animal", f"{cells:g}", "yes" if cells < LOW else "no",
                     "yes" if run in blank_like else "no", p["group"], p["label"], ";".join(p["families"]),
                     VERSION, panel_genes(run, p, VERSION), f"{mb[(run, VERSION)]:.3f}",
                     f"{panel_value(run, p, VERSION):.4f}"])
for p in PANELS:
    rows.append([BLANK_RUN, S["blank"], "", "blank", "", "", "", p["group"], p["label"], ";".join(p["families"]),
                 "same in all versions", sum(blank_genes[f] for f in p["families"]), f"{BLANK_MB:.3f}",
                 f"{blank_value[p['label']]:.4f}"])
with open(out_tsv, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["run_accession", "sample_id", "host", "unit", "cell_equivalents", "below_load_low", "blank_like",
                "group", "panel", "family_ids", "version", "genes_set_b", "kept_mb_set_b", "genes_per_mb_set_b"])
    w.writerows(rows)

with open(out_tests, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["group", "panel", "family_id", "version", "s10c_comparison_id", "unit", "subset", "mallard_n",
                "bat_n", "mallard_summary", "bat_summary", "effect", "p_value", "p_holm", "mark",
                "bacteria_only_p_holm", "bacteria_only_mark", "source"])
    for p in PANELS:
        for fam, _, r, mark in RESULTS[p["label"]]:
            c = compare[fam]
            w.writerow([p["group"], p["label"], fam, VERSION, r["comparison_id"], r["unit"], r["subset"],
                        r["mallard_n"], r["bat_n"], r["mallard_summary"], r["bat_summary"], r["effect"],
                        r["p_value"], r["p_holm"], mark, c["bacteria_only_p_holm"], c["bacteria_only_star"],
                        f"docs/function_b_clean_density/s10c_set_b.tsv ({S['source_commit']})"])

# ---------- group medians per marker family, both versions
group_ref = {}
for r in rd(by_group_path):
    group_ref[(r["host_group"], r["family_id"])] = r
host_group_name = {r["host"]: r["host_group"] for r in rd(by_animal_path)}
med_rows = []
table_units = [(f, fam_info[f][0], [f]) for p in PANELS for f in p["families"]]
table_units += [("+".join(p["families"]), f"{p['label']} (both routes, as plotted)", p["families"]) for p in joined]
for fid, fname, fams in table_units:
    for host in S["median_table_hosts"]:
        runs = sorted(run for run in animals if animals[run]["host"] == host)
        label = next(h["label"] for h in HOSTS if h["host"] == host)
        row = [fid, fname, label, len(runs)]
        for v, _ in VERSIONS:
            vals = np.array([sum(genes[(run, f, v)] for f in fams) / mb[(run, v)] for run in runs])
            q1, med, q3 = np.percentile(vals, [25, 50, 75])
            if len(fams) == 1:
                ref = float(group_ref[(host_group_name[host], fid)][f"median_genes_per_mb_{v}"])
                if abs(med - ref) > 0.0015:
                    sys.exit(f"{host} {fid} {v}: median {med:.4f} vs {ref} in {by_group_path}")
            n_with = sum(1 for run in runs if sum(genes[(run, f, v)] for f in fams) > 0)
            row += [f"{med:.3f}", f"{q1:.3f}", f"{q3:.3f}", f"{med:.3f} ({q1:.3f}-{q3:.3f})", n_with,
                    sum(genes[(run, f, v)] for run in runs for f in fams)]
        med_rows.append(row)
with open(out_medians, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    head = ["family_id", "family", "host_group", "animals"]
    for _, vl in VERSIONS:
        head += [f"median_{vl}", f"q1_{vl}", f"q3_{vl}", f"median_iqr_{vl}", f"animals_with_gene_{vl}",
                 f"genes_{vl}"]
    w.writerow(head)
    w.writerows(med_rows)

# ---------- figure
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 6.5,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
})
INK, MUTED = "#222222", "#6b6b6b"
rng = np.random.default_rng(int(S["jitter_seed"]))
nrow, ncol = max(r for r, _ in CELLS) + 1, max(c for _, c in CELLS) + 1
fig = plt.figure(figsize=(170 * MM, float(S["height_mm"]) * MM))
gs = fig.add_gridspec(nrow, ncol, left=0.075, right=0.995, top=0.95, bottom=0.11, hspace=1.0, wspace=0.42)
x_labels = [f"{h['label']} (n = {N_HOST[h['host']]})" for h in HOSTS]
order = sorted(animals)  # fixed jitter order
MALLARD, BAT = (next(i for i, h in enumerate(HOSTS) if h["host"] == k) for k in ("Mallard", "Nathusius bat"))
MEDIAN_HOSTS = set(S["median_hosts"])
axes = {}
for k, (p, (row, col_)) in enumerate(zip(PANELS, CELLS)):
    ax = fig.add_subplot(gs[row, col_])
    axes[p["label"]] = ax
    top = 0.0
    for i, h in enumerate(HOSTS):
        runs = [run for run in order if animals[run]["host"] == h["host"]]
        v = np.array([panel_value(run, p, VERSION) for run in runs])
        low = np.array([float(animals[run]["cell_equivalents"]) < LOW for run in runs])
        # show_blank_like: false (author, 27 Nov): blank-like animals are drawn like every other animal
        like = np.array([run in blank_like for run in runs]) & bool(S.get("show_blank_like", False))
        x = i + rng.uniform(-0.17, 0.17, len(v))
        # circles: filled, or open below the load threshold; blank-like animals: filled triangles at any load
        ax.scatter(x[~like & ~low], v[~like & ~low], s=10, marker="o", linewidths=0.6, zorder=3,
                   facecolors=h["colour"], edgecolors="white")
        ax.scatter(x[~like & low], v[~like & low], s=10, marker="o", linewidths=0.7, zorder=3,
                   facecolors="white", edgecolors=h["colour"])
        ax.scatter(x[like], v[like], s=14, marker="^", linewidths=0.5, zorder=3.5,
                   facecolors=h["colour"], edgecolors="white")
        if h["host"] in MEDIAN_HOSTS:
            m = np.median(v)
            ax.plot([i - 0.25, i + 0.25], [m, m], color=INK, lw=1.0, zorder=4, solid_capstyle="round")
        top = max(top, v.max())
    y = blank_value[p["label"]]
    ax.axhline(y, color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
    top = max(top, y)
    top = top if top > 0 else 1.0
    yb = top * 1.1
    ax.plot([MALLARD, MALLARD, BAT, BAT], [yb - top * 0.03, yb, yb, yb - top * 0.03], color=INK, lw=0.6,
            clip_on=False)
    res = RESULTS[p["label"]]
    # Route abbreviations written in full (author, 27 Nov), one route per line.
    full = {"pdu": "propanediol route", "succ.": "succinate route", **S.get("route_names", {})}
    text = "\n".join(f"{full.get(short, short)} {mark}" if short else mark for _, short, _, mark in res)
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
    if col_ == 0:
        ax.set_ylabel("Genes per Mb of\ncontigs of at least 1.5 kb")
    ax.text(-0.3, 1.04, chr(65 + k), transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom")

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
if S.get("show_blank_like", False):
    handles.append(plt.Line2D([], [], ls="", marker="^", ms=4.4, mfc=MUTED, mec="white",
                              label="Blank-like animal\n(any load)"))
handles.append(plt.Line2D([], [], color=MUTED, lw=0.7, ls=(0, (3, 2)), label=f"{S['blank']} (blank)"))
handles.append(plt.Line2D([], [], color=INK, lw=1.0, label="Median (mallard, bat)"))
handles.append(plt.Line2D([], [], color=INK, lw=0.6,
                          label="Mallard vs bat, Holm-\nadjusted (S10c)\n"
                                + "\n".join(f"{m} < {c:g}" for c, m in S["star_levels"])
                                + f"\nns >= {S['star_levels'][-1][0]:g}"))
gap = next(c for c in range(ncol) if all((r, c) not in CELLS for r in range(1, nrow)))
box = gs[1:, gap].get_position(fig)
fig.legend(handles=handles, loc="upper left", ncol=1, frameon=False, handletextpad=0.5, labelspacing=0.9,
           bbox_to_anchor=(box.x0 - 0.02, box.y1 + 0.01), fontsize=6,
           title=S.get("legend_title", "Contigs ≥ 1.5 kb\n(bacterial and\nunclassified),\nblank contigs\nremoved"), title_fontproperties={"size": 6.5, "weight": "bold"},
           alignment="left")
fig.savefig(out_png, dpi=600)
fig.savefig(out_pdf, metadata={"CreationDate": None, "Producer": None})

# ---------- caption
def holm(x):
    return f"{float(x):.3f}" if float(x) >= 0.001 else f"{float(x):.1e}"


like_low = sum(1 for run in blank_like if float(animals[run]["cell_equivalents"]) < LOW)
panel_letter = {p["label"]: chr(65 + k) for k, p in enumerate(PANELS)}
sig = [f"{p['label'].lower()}{' (' + s + ' route)' if s else ''} {m}" for p in PANELS
       for _, s, _, m in RESULTS[p["label"]] if m != "ns"]
changed = []
for p in PANELS:
    for fam, short, r, mark in RESULTS[p["label"]]:
        c = compare[fam]
        if mark != c["bacteria_only_star"]:
            changed.append(
                f"{p['label'].lower()}{' (' + short + ')' if short else ''} is {'significant' if mark != 'ns' else 'not significant'} "
                f"on set B (Holm p = {holm(r['p_holm'])}, {mark}) but "
                f"{'not ' if c['bacteria_only_star'] == 'ns' else ''}on {S['compare_scope']} "
                f"(Holm p = {holm(c['bacteria_only_p_holm'])}, {c['bacteria_only_star']})")
other_versions = [vl for v, vl in VERSIONS if v != VERSION]
pdu = [(p, s, m) for p in joined for f, s, _, m in RESULTS[p["label"]] if s == "pdu"]
caption = (
    f"Contig-level marker genes by host group on contig set B, version {VLABEL}. Genes per megabase of set B "
    "contigs (Kraken2 bacteria plus unclassified, >= 1.5 kb, contig rules v5), in the blank-cleaned version "
    f"{VLABEL} (contigs graded strong by blank-read density and the one bin dropped by the bin rule removed), for "
    f"{len(PANELS)} marker families in {len(GROUPS)} function groups ("
    + "; ".join(f"{g['label'].lower()}: {', '.join(p['label'].lower() for p in g['panels'])}" for g in GROUPS)
    + "). One symbol per animal, coloured by host as in Figure 1; x labels give the number of animals per host "
    f"group. Open circles: animals below {LOW:g} bacterial cell equivalents. Filled triangles: the "
    f"{sum(n_like.values())} blank-like animals ("
    + " and ".join(f"{n_like[h['host']]} {h['label'].lower()}s" for h in HOSTS if n_like[h["host"]])
    + f"; {like_low} of them below {LOW:g} cell equivalents, drawn filled at any load). Black bars: medians of the mallards and the Nathusius' bats. Dashed line: the extraction blank "
    f"{S['blank']} on the same contig scope (never blank-cleaned, so identical in "
    f"{' and '.join(vl for _, vl in VERSIONS)}). Above each panel: mallard versus Nathusius' bat, two-sided "
    f"Mann-Whitney U on genes per megabase over all animals (n = {N_HOST['Mallard']} and "
    f"{N_HOST['Nathusius bat']}), Holm-adjusted over the 78 rows of Supplementary Table S10c recomputed on set B "
    f"({VLABEL}); "
    + ", ".join(f"{m} < {c:g}" for c, m in S["star_levels"])
    + f"; ns, Holm p >= {S['star_levels'][-1][0]:g}. "
    + (f"Every mark is the same in {' and '.join(other_versions)}. " if same_marks else "")
    + "Panel "
    + ", ".join(f"{panel_letter[p['label']]} ({p['label'].lower()})" for p in joined)
    + " joins the propanediol (pdu) and succinate (succ.) routes, which S10c tests separately; both results are "
    "shown"
    + (" (" + "; ".join(f"pdu {m}" for _, _, m in pdu) + ")" if pdu else "")
    + f". Significant: {'; '.join(sig) if sig else 'none'}. "
    + ("Against S10c on " + S["compare_scope"] + ": " + "; ".join(changed) + "; every other mark is unchanged. "
       if changed else f"Every mark equals S10c on {S['compare_scope']}. ")
    + "Figure produced by rule `contig_marker_figure_set_b` from the function results of "
    f"`function_b_clean_density` ({S['source_commit']}).\n"
)
with open(out_caption, "w") as fh:
    fh.write(caption)
print(f"{len(PANELS)} panels, {len(animals)} animals, version {VERSION}; blank-like {dict(n_like)}; "
      f"marks same in all versions: {same_marks}; changed vs bacteria-only: {changed}")
