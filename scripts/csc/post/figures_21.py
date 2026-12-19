"""Patch 21 (scripts/csc/post/rules/p21_figures.smk; Anbu, 2026-12-14): the bin-against-bin ANI of the Gibbsiella
quercinecans bins (S12am) and Figures 2, 4 and 5 of the second paper drawn to the legends of 14 Dec, each with its
legend text and a check table (the figure's per-animal values against the numbered tables they come from).

usage:
  figures_21.py pairs S12AH SAMPLES_DIR BINS_DIR SKANI_ARGS OUT_TSV
  figures_21.py figure2 S12X BY_ANIMAL S12AE S12AF LENS_CONTIGS SAMPLES S14K S14L S14M SETTINGS OUT_DIR
  figures_21.py figure4 PER_ANIMAL S15K S15M S15N S15O SETTINGS OUT_DIR
  figures_21.py figure5 S5E S5G SETTINGS OUT_DIR

pairs (S12am)
  Every pair of the bins of S12ah (patch 16: every S4 bin of the species, low quality included), skani triangle
  (sparse output, SKANI_ARGS) on the bin FASTA files (SAMPLES_DIR/<run>/bins/refined_bins/<bin>.fa, else
  BINS_DIR/runs/<run>/refined_bins/<bin>.fa). One row per pair in S12ah's order: ANI, the aligned fraction of each bin
  (af_a = share of bin_a aligned, af_b = share of bin_b aligned), the quality of both bins and low_quality_pair = yes
  when either bin is low quality; a pair skani does not report (ANI under about 80 % or too little aligned) is NA
  with a note.

figure2  A: the nine list taxa present in the most animals (S12x contig_animals, the main presence rule), the animals
         per diet from patch 12's by_animal.tsv (taxa_present_0.05pct; the per-diet sum must equal S12x).
         B: human-list and animal-list taxa present per animal by diet (by_animal.tsv human_list_taxa_n_0.05pct /
         animal_list_taxa_n_0.05pct, all animals), q = S12af q_bh_asymptotic (the BH q of the asymptotic p, the one
         the Results cite; S12af's q_bh is the permutation q; presence 0.05pct, animal set all, level list); the
         medians must equal S12ae's and the check table holds the drawn q against S12af q_bh_asymptotic (patch 24).
         C: VFDB gene hits per Mb of screened contigs on all screened contigs per animal (patch 19's count:
         vfdb_genes_bacteria_only of virulence_lens_contigs.tsv, each gene name one hit, / set_b_mb), q_bh of S14m
         (animal set all, per_mb); the medians must equal S14m's. Second row: a table of the human-lens and
         animal-lens diagnostic hits per Mb in the analysed bins (S14k per_mb median with per_mb_q1-per_mb_q3, the
         interquartile range, bacteria_only layer; q_bh of S14l, animal set all); S14k's medians must equal S14l's.
         Every cell of that table holds the same number of decimals (settings table_decimals, else chosen from the
         largest value) with the quartiles on a second line, and must fit inside its cell (table_fits).
figure4  A: acquired resistance genes (version 3) per animal and per Mb of screened contigs (patch 14c's
         resistance_v3_per_mb_by_animal.tsv), q_bh of S15o (all animals); medians must equal S15n's (all animals).
         B: share of animals per diet with a gene of each drug class (S15k), classes in S15m's order (unclassified last), the classes of
         SETTINGS merge drawn as one row (they must have the same carriers); carriers per class must equal S15m's.
figure5  The 13 substrate families of S5e, marker genes per Mb of screened contigs per animal by diet, q_BH of S5g
         (scope all_animals); every family must hold the same animals.

SETTINGS (JSON): diets [[key, label, colour], ...] in axis order; numbers {name: table number} for the legends;
figure4 also merge [[class, ...], label]. Each figure writes <name>.png (600 dpi) and .pdf at 170 mm width,
<name>_legend.txt and <name>_check.tsv; tick labels that would overlap are compacted (fix_overlaps, logged in the
check table). matplotlib and numpy only.
"""
import csv
import importlib.util
import json
import math
import os
import random
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MM = 1 / 25.4
WIDTH = 170 * MM
INK, MUTED = "#222222", "#6b6b6b"


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = load("pathogen_contigs_12", "pathogen_contigs_12.py")
read, write, fmt, median, quantile = P12.read, P12.write, P12.fmt, P12.median, P12.quantile


def die(msg):
    sys.exit(f"figures_21: {msg}")


def same(a, b, rel=2e-3):
    """Two table values agree (a table may round to 4 significant digits)."""
    if a in (None, "", "NA") or b in (None, "", "NA"):
        return a in (None, "", "NA") and b in (None, "", "NA")
    a, b = float(a), float(b)
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-9)


def qtext(q):
    if q in (None, "", "NA"):
        return "q = NA"
    q = float(q)
    return "q < 0.001" if q < 0.001 else f"q = {q:.2g}" if q < 0.01 else f"q = {q:.2f}"


# ---- S12am: bin against bin ANI -------------------------------------------------------------------------------------
PAIR_COLS = ["bin_a", "bin_b", "ani", "af_a", "af_b", "quality_a", "quality_b", "low_quality_pair", "diet_a", "diet_b",
             "study_a", "study_b", "gtdb_closest_ani_a", "gtdb_closest_ani_b", "skani_args", "skani_version", "note"]


def bin_fasta(samples_dir, bins_dir, bin_id):
    run, b = bin_id.split("__", 1)
    for p in (f"{samples_dir}/{run}/bins/refined_bins/{b}.fa", f"{bins_dir}/runs/{run}/refined_bins/{b}.fa"):
        if os.path.exists(p):
            return p
    die(f"no FASTA for {bin_id} ({samples_dir}/{run}/bins/refined_bins/{b}.fa or {bins_dir}/runs/{run}/...)")


def pairs(s12ah, samples_dir, bins_dir, skani_args, out):
    bins = read(s12ah)
    if len(bins) < 2:
        die(f"{s12ah} has {len(bins)} bin(s): no pair")
    fa = {b["bin_id"]: bin_fasta(samples_dir, bins_dir, b["bin_id"]) for b in bins}
    raw = out + ".skani.tsv"
    cmd = ["skani", "triangle", "-E", *skani_args.split(), "-o", raw, *fa.values()]
    print("run:", " ".join(cmd))
    subprocess.run(cmd, check=True)
    version = subprocess.run(["skani", "--version"], capture_output=True, text=True).stdout.strip()
    of = {os.path.abspath(p): b for b, p in fa.items()}
    got = {}
    for r in read(raw):
        ref, qry = of[os.path.abspath(r["Ref_file"])], of[os.path.abspath(r["Query_file"])]
        got[(ref, qry)] = (r["ANI"], r["Align_fraction_ref"], r["Align_fraction_query"])
        got[(qry, ref)] = (r["ANI"], r["Align_fraction_query"], r["Align_fraction_ref"])
    rows = []
    for i, a in enumerate(bins):
        for b in bins[i + 1:]:
            ani, af_a, af_b = got.get((a["bin_id"], b["bin_id"]), ("NA", "NA", "NA"))
            rows.append({"bin_a": a["bin_id"], "bin_b": b["bin_id"], "ani": ani, "af_a": af_a, "af_b": af_b,
                         "quality_a": a["quality"], "quality_b": b["quality"],
                         "low_quality_pair": "yes" if "low" in (a["quality"], b["quality"]) else "no",
                         "diet_a": a.get("diet", ""), "diet_b": b.get("diet", ""),
                         "study_a": a.get("study", ""), "study_b": b.get("study", ""),
                         "gtdb_closest_ani_a": a.get("gtdb_closest_ani", ""),
                         "gtdb_closest_ani_b": b.get("gtdb_closest_ani", ""),
                         "skani_args": f"triangle -E {skani_args}", "skani_version": version,
                         "note": "" if ani != "NA" else "no skani output (ANI under about 80 % or too little aligned)"})
    write(out, PAIR_COLS, rows)
    for r in rows:
        print(f"{r['bin_a']} x {r['bin_b']}: ANI {r['ani']} AF {r['af_a']} / {r['af_b']}"
              f"{' (low-quality bin)' if r['low_quality_pair'] == 'yes' else ''}")
    print(f"{len(rows)} pairs of {len(bins)} bins -> {out}")


# ---- drawing helpers ------------------------------------------------------------------------------------------------
def plt_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    fdir = os.environ.get("FIGURE_FONT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "fonts")
    for f in ("Regular", "Bold", "Italic", "BoldItalic"):
        p = os.path.join(fdir, f"LiberationSans-{f}.ttf")
        if not os.path.exists(p):
            sys.exit(f"figures_21: font file {p} is missing (put the four LiberationSans-*.ttf files in {fdir})")
        font_manager.fontManager.addfont(p)
    plt.rcParams.update({
        "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold", "mathtext.cal": "Liberation Sans", "mathtext.sf": "Liberation Sans",
        "mathtext.tt": "Liberation Sans",
        "font.family": "Liberation Sans", "font.size": 7, "axes.titlesize": 7, "axes.labelsize": 7,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none"})
    return plt


def overlaps(ax, renderer, axis="x"):
    """Pairs of visible tick labels of one axis closer than 4 px (2 px padding around each box)."""
    labels = [t for t in (ax.get_xticklabels() if axis == "x" else ax.get_yticklabels())
              if t.get_visible() and t.get_text()]
    boxes = [t.get_window_extent(renderer).padded(2.0) for t in labels]
    n = 0
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i].overlaps(boxes[j]):
                n += 1
    return n


def table_fits(fig, table, pad=1.0):
    """One check row per table cell whose text is wider or taller than the cell (it would run into the next one)."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    wide = []
    for (i, j), cell in sorted(table.get_celld().items()):
        box, text = cell.get_window_extent(r), cell.get_text().get_window_extent(r)
        if text.width > box.width - pad or text.height > box.height - pad:
            wide.append((f"table cell row {i} column {j} ({cell.get_text().get_text()!r}) fits its cell",
                         f"{text.width:.0f} x {text.height:.0f} px",
                         f"{box.width:.0f} x {box.height:.0f} px", False))
    return wide or [("every cell of the table fits (text smaller than the cell)", len(table.get_celld()),
                     len(table.get_celld()), True)]


def fix_overlaps(fig, layout=None):
    """Make overlapping x tick labels fit: "(n = 137)" written as "n=137" on every panel, then, on a panel that still
    overlaps, the font down to 5.5 pt, then every second label lower down.
    Returns [(axes label, overlaps before, after)]."""
    if layout:
        layout()
    fig.canvas.draw()
    before = [overlaps(ax, fig.canvas.get_renderer(), "x") for ax in fig.axes]

    def relabel(ax, f):
        labels = [t.get_text() for t in ax.get_xticklabels()]
        ax.set_xticks(ax.get_xticks(), [f(i, x) for i, x in enumerate(labels)])

    steps = [lambda ax: relabel(ax, lambda i, x: re.sub(r"\(n = (\d+)\)", r"n=\1", x))]
    steps += [lambda ax, z=z: ax.tick_params(axis="x", labelsize=z) for z in (6, 5.5)]

    def stagger(ax):  # every second label down by one label height and 4 pt
        h = max(t.get_window_extent(fig.canvas.get_renderer()).height for t in ax.get_xticklabels())
        for t in ax.xaxis.get_major_ticks()[1::2]:
            t.set_pad(t.get_pad() + h * 72 / fig.dpi + 4)

    steps.append(stagger)
    # each step on the panels that still overlap (the first on every panel, so the panels keep one label style),
    # then the layout again, since it changes the panel widths
    for k, step in enumerate(steps if any(before) else []):
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        todo = fig.axes if k == 0 else [ax for ax in fig.axes if overlaps(ax, r, "x")]
        if not todo:
            break
        for ax in todo:
            step(ax)
        if layout:
            layout()
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    return [(ax.get_label() or f"axes{k}", b, overlaps(ax, r, "x")) for k, (ax, b) in enumerate(zip(fig.axes, before))]


def strip(ax, groups, colours, seed, size=9):
    """groups: [(label, values)] in axis order; points jittered, median as a black bar."""
    rng = random.Random(seed)
    for i, ((_, v), c) in enumerate(zip(groups, colours)):
        ax.scatter([i + rng.uniform(-0.28, 0.28) for _ in v], v, s=size, color=c, alpha=0.75, linewidths=0, zorder=3)
        if v:
            m = median(v)
            ax.plot([i - 0.36, i + 0.36], [m, m], color=INK, lw=1.4, zorder=4, solid_capstyle="round")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g for g, _ in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="x", length=0)


def letter(ax, s, x=-0.16):
    ax.text(x, 1.04, s.lower(), transform=ax.transAxes, fontsize=8, fontweight="bold", va="bottom", ha="left")


def tick(label, n):
    return f"{label}\nn={n}"


def save(fig, out_dir, name, legend, checks, layout, table=None):
    log = fix_overlaps(fig, layout)
    if table is not None:
        checks = checks + table_fits(fig, table)
    os.makedirs(out_dir, exist_ok=True)
    fig.savefig(f"{out_dir}/{name}.png", dpi=600)
    fig.savefig(f"{out_dir}/{name}.pdf", metadata={"CreationDate": None, "Producer": None})
    with open(f"{out_dir}/{name}_legend.txt", "w") as h:
        h.write(legend.strip() + "\n")
    rows = [{"check": c, "figure": f, "table": t, "agree": "yes" if ok else "NO"} for c, f, t, ok in checks]
    rows += [{"check": f"overlapping tick labels in {a} (before / after the fix)", "figure": str(b), "table": str(af),
              "agree": "yes" if af == 0 else "NO"} for a, b, af in log]
    write(f"{out_dir}/{name}_check.tsv", ["check", "figure", "table", "agree"], rows)
    bad = [r["check"] for r in rows if r["agree"] != "yes"]
    print(f"{name}: {len(rows)} checks, {len(bad)} failed -> {out_dir}/{name}.png / .pdf")
    if bad:
        die(f"{name}: checks failed: {bad} (see {out_dir}/{name}_check.tsv)")


def diet_settings(st):
    keys = [d[0] for d in st["diets"]]
    return keys, {d[0]: d[1] for d in st["diets"]}, {d[0]: d[2] for d in st["diets"]}


def n_text(keys, label, n):
    return ", ".join(f"{n[d]} {label[d].lower()}" for d in keys)


# ---- Figure 2 -------------------------------------------------------------------------------------------------------
def figure2(s12x, by_animal, s12ae, s12af, lens_contigs, samples, s14k, s14l, s14m, settings, out_dir):
    st = json.loads(settings)
    keys, label, colour = diet_settings(st)
    num = st["numbers"]
    rule = st.get("presence_rule", "0.05pct")
    animals = [r for r in read(by_animal) if r.get("in_all", "yes") == "yes"]
    diet = {r["sample"]: r["diet"] for r in animals}
    n = {d: sum(1 for r in animals if r["diet"] == d) for d in keys}
    other = sorted({r["diet"] for r in animals} - set(keys))
    if other:
        die(f"diets {other} of {by_animal} are not in settings diets")
    shown = [d for d in keys if n[d]]
    checks = []

    # A: nine most widespread taxa
    taxa = read(s12x)
    col = "contig_animals"
    top = sorted(taxa, key=lambda r: (-int(r[col]), r["label"]))[:st.get("top_taxa", 9)]
    rest = [r for r in taxa if r not in top]
    if rest and max(int(r[col]) for r in rest) == int(top[-1][col]):
        print(f"note: a tie at the last place ({top[-1][col]} animals); alphabetical order decides")
    present = {r["sample"]: {x for x in r[f"taxa_present_{rule}"].split(";") if x} for r in animals}
    per = {t["label"]: {d: sum(1 for s in present if diet[s] == d and t["label"] in present[s]) for d in keys}
           for t in top}
    for t in top:
        checks.append((f"A: animals with {t['label']} (sum over diets vs S12x {col})", sum(per[t["label"]].values()),
                       t[col], sum(per[t["label"]].values()) == int(t[col])))

    # B: list taxa per animal
    ae = [r for r in read(s12ae) if r["presence_rule"] == rule and r["animal_set"] == "all" and r["level"] == "list"]
    af = {r["name"]: r for r in read(s12af)
          if r["presence_rule"] == rule and r["animal_set"] == "all" and r["level"] == "list"}
    lists = [("human_list", "Human-pathogen taxa"), ("animal_list", "Animal-pathogen taxa")]  # B, left to right
    bvals = {}
    for key, _ in lists:
        if key not in af:
            die(f"{s12af} has no row presence_rule={rule} animal_set=all level=list name={key}")
        bvals[key] = {d: [float(r[f"{key}_taxa_n_{rule}"]) for r in animals if r["diet"] == d] for d in shown}
        for d in shown:
            t = [r for r in ae if r["name"] == key and r["diet"] == d]
            tv = t[0]["median"] if t else "NA"
            checks.append((f"B: {key} median per animal, {d} (vs S12ae)", fmt(median(bvals[key][d])), tv,
                           same(median(bvals[key][d]), tv)))
    # B q: the asymptotic BH q (q_bh_asymptotic), as the Results; S12af's q_bh is the permutation q (patch 24).
    b_qcol = "q_bh_asymptotic"
    if any(b_qcol not in af[key] for key, _ in lists):
        die(f"{s12af} has no column {b_qcol}")
    for key, _ in lists:
        checks.append((f"B: {key} q drawn = S12af {b_qcol} (permutation q_bh {af[key].get('q_bh', 'NA')} not used)",
                       qtext(af[key][b_qcol]), af[key][b_qcol], af[key][b_qcol] not in ("", "NA")))

    # C: VFDB hits on all screened contigs per Mb
    sheet = P12.sheet_index(read(samples))
    mb = {r["sample"]: float(r["set_b_mb"]) for r in animals}
    hits = {s: 0 for s in mb}
    vcol = st.get("contig_vfdb_column", "vfdb_genes_bacteria_only")
    for c in read(lens_contigs):
        sr = sheet.get(c["run_accession"])
        if sr is not None and sr["sample"] in hits:
            hits[sr["sample"]] += len([x for x in (c.get(vcol) or "").replace(",", ";").split(";") if x.strip()])
    cvals = {d: [hits[s] / mb[s] for s in mb if diet[s] == d] for d in shown}
    m_rows = read(s14m)
    m_test = [r for r in m_rows if r["row_type"] == "test" and r["animal_set"] == "all" and r["scale"] == "per_mb"]
    if not m_test:
        die(f"{s14m} has no test row for animal set all, per_mb")
    for d in shown:
        t = [r for r in m_rows if r["row_type"] == "diet" and r["animal_set"] == "all" and r["scale"] == "per_mb"
             and r["diet"] == d]
        tv = t[0]["median"] if t else "NA"
        checks.append((f"C: VFDB hits per Mb median, {d} (vs S14m)", fmt(median(cvals[d])), tv,
                       same(median(cvals[d]), tv)))
    m_all = [r for r in m_rows if r["row_type"] == "diet" and r["animal_set"] == "all" and r["scale"] == "per_mb"
             and r["diet"] == "all"]
    if m_all:
        checks.append(("C: VFDB hits on the animals (vs S14m total_hits)", sum(hits.values()), m_all[0]["total_hits"],
                       sum(hits.values()) == int(m_all[0]["total_hits"])))
    # C table: lens per Mb (S14k medians and quartiles = the interquartile range, S14l q). Every cell is written with
    # the same number of decimals (`decimals`, chosen so the largest value of the table keeps 3 significant digits,
    # 2 to 4), the quartiles on a second line, so no cell runs into the next one.
    k_rows = read(s14k)
    l_rows = {r["measure"]: r for r in read(s14l) if r["animal_set"] == "all"}
    lenses = [("human", "Human lens"), ("animal", "Animal lens")]
    picked, tests = {}, {}
    for lens_, _ in lenses:
        src = f"{lens_}_commensal_diagnostic_hits_bacteria_only"
        lt = l_rows.get(f"{src}_per_mb")
        if lt is None:
            die(f"{s14l} has no row animal_set=all measure={src}_per_mb")
        tests[lens_] = lt
        for d in shown:
            k = [r for r in k_rows if r["diet"] == d and r["source_column"] == src]
            if not k:
                die(f"{s14k} has no row diet={d} source_column={src}")
            picked[(lens_, d)] = k[0]
            checks.append((f"C table: {lens_} lens per Mb median, {d} (S14k vs S14l)", k[0]["per_mb_median"],
                           lt.get(f"{d}_median", "NA"), same(k[0]["per_mb_median"], lt.get(f"{d}_median", "NA"))))
    values = [float(r[c]) for r in picked.values() for c in ("per_mb_median", "per_mb_q1", "per_mb_q3")]
    biggest = max([v for v in values if v > 0], default=1.0)
    decimals = st.get("table_decimals") or min(4, max(2, 3 - math.floor(math.log10(biggest)) - 1))
    lens_rows = [[name] + [f"{float(picked[(lens_, d)]['per_mb_median']):.{decimals}f}\n"
                           f"({float(picked[(lens_, d)]['per_mb_q1']):.{decimals}f}-"
                           f"{float(picked[(lens_, d)]['per_mb_q3']):.{decimals}f})" for d in shown]
                 + [qtext(tests[lens_]["q_bh"])] for lens_, name in lenses]

    plt = plt_setup()
    import matplotlib
    from matplotlib.patches import Patch
    fig = plt.figure(figsize=(WIDTH, 175 * MM))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.35, 0.9, 0.34], width_ratios=[1.35, 1, 1])
    a = fig.add_subplot(gs[0, 0], label="A")
    t9 = top[::-1]
    left = [0] * len(t9)
    for d in shown:
        v = [per[t["label"]][d] for t in t9]
        a.barh(range(len(t9)), v, left=left, color=colour[d], height=0.7, label=label[d], linewidth=0)
        left = [x + y for x, y in zip(left, v)]
    for i, t in enumerate(t9):
        a.text(left[i] + 1, i, t[col], va="center", fontsize=6.5)
    a.set_yticks(range(len(t9)))
    a.set_yticklabels([t["label"] for t in t9], fontstyle="italic")
    a.set_xlim(0, max(left) * 1.15 if max(left) else 1)
    a.set_xlabel("Animals in which the taxon is present")
    a.spines[["top", "right"]].set_visible(False)
    a.legend(handles=[Patch(color=colour[d], label=f"{label[d]} ({n[d]})") for d in shown], frameon=False,
             loc="upper center", bbox_to_anchor=(0.4, -0.2), ncol=2, fontsize=6, handlelength=1, columnspacing=0.8,
             borderaxespad=0.2)
    letter(a, "A", -0.55)
    for j, (key, title) in enumerate(lists):
        ax = fig.add_subplot(gs[0, 1 + j], label=f"B {key}")
        strip(ax, [(tick(label[d].split("-")[0], n[d]), bvals[key][d]) for d in shown], [colour[d] for d in shown],
              seed=11 + j)
        ax.set_ylabel(f"{title}\nper animal")
        ax.set_ylim(bottom=-0.4)
        ax.yaxis.get_major_locator().set_params(integer=True)
        ax.set_title(f"Kruskal-Wallis {qtext(af[key][b_qcol])}", fontsize=6.5, loc="right")
        if j == 0:
            letter(ax, "B", -0.38)
    c = fig.add_subplot(gs[1, :], label="C")
    strip(c, [(tick(label[d], n[d]), cvals[d]) for d in shown], [colour[d] for d in shown], seed=21)
    c.set_xlim(-0.6, len(shown) - 0.4)
    c.set_ylabel("VFDB virulence gene hits\nper Mb of screened contigs")
    c.set_yscale("symlog", linthresh=0.1, linscale=0.5)
    c.set_ylim(bottom=0)
    c.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    c.set_title(f"All screened contigs; Kruskal-Wallis {qtext(m_test[0]['q_bh'])}", fontsize=6.5, loc="right")
    letter(c, "C", -0.06)
    tb = fig.add_subplot(gs[2, :], label="C table")
    tb.axis("off")
    head = ["Hits per Mb in\nanalysed bins"] + [label[d].replace("-", "-\n", 1) for d in shown] + ["Kruskal-\nWallis"]
    widths = [1.5] + [1.0] * len(shown) + [1.0]
    table = tb.table(cellText=lens_rows, colLabels=head, loc="center", cellLoc="center",
                     colWidths=[w / sum(widths) for w in widths])
    table.auto_set_font_size(False)
    table.set_fontsize(6)
    table.scale(1, 2.1)
    for (i, j), cell in table.get_celld().items():
        cell.set_linewidth(0.4)
        cell.PAD = 0.08
        if i == 0:
            cell.set_text_props(fontweight="bold")
    legend = f"""Figure 2. Pathogen-related bacteria. A Number of animals in which each of the nine most widespread \
taxa of the pathogen list is present, coloured by diet (Supplementary Table {num['S12x']}). B Number of human-pathogen \
taxa and of animal-pathogen taxa present per animal in plant-eating, insect-eating, meat-eating, fish-eating and \
blood-feeding bats (points are animals, the bar is the median; Kruskal-Wallis test; q is the \
Benjamini-Hochberg q of the asymptotic p, column q_bh_asymptotic of Supplementary Table {num['S12af']}; \
Supplementary Tables {num['S12ae']} and {num['S12af']}). C Virulence gene hits (VFDB) per megabase of \
screened contigs on all screened contigs in the five diets (points are animals, the bar is the median; Kruskal-Wallis \
test with Benjamini-Hochberg correction; Supplementary Table {num['S14m']}; symmetric log scale); below, the diagnostic virulence \
gene hits of the human lens and of the animal lens in the analysed bins per megabase of screened contigs per diet, \
median above and the interquartile range (first to third quartile over the animals of the diet) in brackets below, \
with the Kruskal-Wallis test (Supplementary Tables {num['S14k']} and {num['S14l']}). The diets hold \
{n_text(shown, label, n)} animals ({sum(n.values())})."""
    save(fig, out_dir, "figure_2", legend, checks, lambda: fig.tight_layout(h_pad=1.2, w_pad=1.6), table)


# ---- Figure 4 -------------------------------------------------------------------------------------------------------
def figure4(per_animal, s15k, s15m, s15n, s15o, settings, out_dir):
    st = json.loads(settings)
    keys, label, colour = diet_settings(st)
    num = st["numbers"]
    rows = read(per_animal)
    n = {d: sum(1 for r in rows if r["diet"] == d) for d in keys}
    other = sorted({r["diet"] for r in rows} - set(keys))
    if other:
        die(f"diets {other} of {per_animal} are not in settings diets")
    shown = [d for d in keys if n[d]]
    checks = []
    tests = {r["measure"]: r for r in read(s15o) if r["comparison"] == "all animals"}
    byd = {r["diet"]: r for r in read(s15n) if r.get("animal_set", "all animals") == "all animals"}
    measures = [("genes_on_contigs", "median_genes_on_contigs", "Acquired resistance genes\nper animal"),
                ("genes_per_mb", "median_genes_per_mb", "Acquired resistance genes\nper Mb of screened contigs")]
    vals = {}
    for m, tcol, _ in measures:
        if m not in tests:
            die(f"{s15o} has no row comparison='all animals' measure={m}")
        vals[m] = {d: [float(r[m]) for r in rows if r["diet"] == d] for d in shown}
        for d in shown:
            tv = byd.get(d, {}).get(tcol, "NA")
            checks.append((f"A: {m} median, {d} (vs S15n)", fmt(median(vals[m][d])), tv, same(median(vals[m][d]), tv)))
    # B: drug classes
    diet_of = {r["run_accession"]: r["diet"] for r in rows}
    carriers = {}
    for r in read(s15k):
        if r["run_accession"] not in diet_of:
            die(f"{s15k}: {r['run_accession']} is not an animal of {per_animal}")
        for t in set(r["drug_class"].split(";")):
            carriers.setdefault(t, set()).add(r["run_accession"])
    classes = read(s15m)
    for c in classes:
        got = len(carriers.get(c["drug_class"], ()))
        checks.append((f"B: animals with a {c['drug_class']} gene (vs S15m)", got, c["animals"], got == int(c["animals"])))
    merge_sets = st.get("merge", [])
    merged_into, merged_label = {}, {}
    for group, lab in merge_sets:
        miss = [g for g in group if g not in carriers]
        if miss:
            die(f"merge {group}: no class {miss} in {s15k} (classes: {sorted(carriers)})")
        same_carriers = all(carriers[g] == carriers[group[0]] for g in group)
        checks.append((f"B: {' and '.join(group)} carried by the same animals",
                       "; ".join(str(len(carriers[g])) for g in group), "identical sets", same_carriers))
        for g in group:
            merged_into[g] = group[0]
        merged_label[group[0]] = lab
    order = []
    for c in classes:
        k = merged_into.get(c["drug_class"], c["drug_class"])
        if k not in order:
            order.append(k)
    unc_key = st.get("unclassified", "unclassified")
    order = [k for k in order if k != unc_key] + [k for k in order if k == unc_key]  # unclassified last
    abbrev = st.get("abbreviations", {})

    def row_label(k):
        return merged_label.get(k) or abbrev.get(k, k)

    M = [[100 * sum(1 for s in carriers[k] if diet_of[s] == d) / n[d] for d in shown] for k in order]
    unc = [c for c in classes if c["drug_class"] == unc_key]

    plt = plt_setup()
    import numpy as np
    fig = plt.figure(figsize=(WIDTH, max(95, 34 + 5.2 * len(order)) * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.2])
    for j, (m, _, ylab) in enumerate(measures):
        ax = fig.add_subplot(gs[0, j], label=f"A {m}")
        strip(ax, [(tick(label[d].split("-")[0], n[d]), vals[m][d]) for d in shown], [colour[d] for d in shown],
              seed=41 + j)
        ax.set_ylabel(ylab)
        ax.set_ylim(bottom=0)
        ax.set_title(f"Kruskal-Wallis {qtext(tests[m]['q_bh'])}", fontsize=6.5, loc="right")
        if j == 0:
            letter(ax, "A", -0.42)
    b = fig.add_subplot(gs[0, 2], label="B")
    arr = np.array(M) if M else np.zeros((0, len(shown)))
    b.imshow(arr, aspect="auto", cmap="Greys", vmin=0, vmax=100)
    b.set_xticks(range(len(shown)))
    b.set_xticklabels([tick(label[d].split("-")[0], n[d]) for d in shown])
    b.set_yticks(range(len(order)))
    b.set_yticklabels([row_label(k) for k in order])
    b.tick_params(length=0)
    for i in range(arr.shape[0]):
        for j in range(arr.shape[1]):
            b.text(j, i, f"{arr[i, j]:.0f}", ha="center", va="center", fontsize=6,
                   color="white" if arr[i, j] >= 55 else INK)
    b.set_title("Animals with a gene\nof the class (%)", fontsize=6.5)
    for s in b.spines.values():
        s.set_visible(False)
    letter(b, "B", -0.75)
    merge_txt = "; ".join(f"{' and '.join(g)} genes are carried by the same {len(carriers[g[0]])} animals and are "
                          f"shown as one row" for g, _ in merge_sets)
    unc_txt = (f" Unclassified: the database names no drug class for the gene ({unc[0]['gene_units']} gene units, "
               f"{unc[0].get('pct_of_gene_units', 'NA')} %, in {unc[0]['animals']} animals; Supplementary Table "
               f"{num['S15m']})." if unc else "")
    legend = f"""Figure 4. Acquired resistance genes. A Number of acquired resistance genes per animal and per \
megabase of screened contigs, from contigs, in the five diets (points are animals, the bar is the median; \
Kruskal-Wallis test with Benjamini-Hochberg correction over the two measures; Supplementary Tables {num['S15n']} and \
{num['S15o']}). B Share of animals with at least one acquired gene of each drug class in the five diets (MLS, \
macrolide-lincosamide-streptogramin; {merge_txt}; Supplementary Tables {num['S15k']} and {num['S15m']}).{unc_txt} \
The diets hold {n_text(shown, label, n)} animals ({sum(n.values())})."""
    save(fig, out_dir, "figure_4", legend, checks, lambda: fig.tight_layout(w_pad=0.4))


# ---- Figure 5 -------------------------------------------------------------------------------------------------------
def figure5(s5e, s5g, settings, out_dir):
    st = json.loads(settings)
    keys, label, colour = diet_settings(st)
    num = st["numbers"]
    rows = read(s5e)
    q = {r["family_id"]: r for r in read(s5g) if r["scope"] == "all_animals"}
    fams = list(dict.fromkeys(r["family_id"] for r in rows))  # S5e order
    other = sorted({r["diet"] for r in rows} - set(keys))
    if other:
        die(f"diets {other} of {s5e} are not in settings diets")
    animals = {}
    for f in fams:
        animals[f] = {r["sample"]: r["diet"] for r in rows if r["family_id"] == f}
    first = animals[fams[0]] if fams else {}
    checks = [(f"same animals as {fams[0]}: {f}", len(animals[f]), len(first), animals[f] == first) for f in fams[1:]]
    checks += [(f"S5g row (all_animals) for {f}", "", "", f in q) for f in fams]
    n = {d: sum(1 for s in first if first[s] == d) for d in keys}
    shown = [d for d in keys if n[d]]
    plt = plt_setup()
    cols = 4
    nr = max(1, math.ceil((len(fams) + 1) / cols))
    fig, axs = plt.subplots(nr, cols, figsize=(WIDTH, 52 * nr * MM))
    axs = list(axs.ravel()) if hasattr(axs, "ravel") else [axs]
    for k, (ax, f) in enumerate(zip(axs, fams)):
        ax.set_label(f)
        g = [(tick(label[d].split("-")[0], n[d]),
              [float(r["genes_per_mb"]) for r in rows if r["family_id"] == f and r["diet"] == d]) for d in shown]
        strip(ax, g, [colour[d] for d in shown], seed=51 + k, size=5)
        ax.set_title(f"{f.replace('_', ' ')}\n{qtext(q.get(f, {}).get('q_BH'))}", fontsize=6.5)
        ax.tick_params(axis="x", labelsize=5.5)
        ax.tick_params(axis="y", labelsize=6)
        ax.set_ylim(bottom=0)
    for ax in axs[len(fams):]:
        ax.axis("off")
        ax.set_label("empty")
    key = axs[len(fams)] if len(axs) > len(fams) else None
    if key is not None:
        for d in shown:
            key.scatter([], [], color=colour[d], s=14, label=f"{label[d]} ({n[d]})")
        key.plot([], [], color=INK, lw=1.4, label="median")
        key.legend(frameon=False, loc="center", fontsize=6.5)
    fig.supylabel("Marker genes per Mb of screened contigs", fontsize=7)
    legend = f"""Figure 5. Diet-related function. Marker genes of the {len(fams)} substrate families per Mb of \
screened contigs in the five diets (points are animals, the bar is the median; q from the Kruskal-Wallis test between \
the five diets with Benjamini-Hochberg correction; Supplementary Tables {num['S5e']} to {num['S5g']}); the diets hold \
{n_text(shown, label, n)} animals ({sum(n.values())})."""
    save(fig, out_dir, "figure_5", legend, checks, lambda: fig.tight_layout(h_pad=1.6, w_pad=0.8))


if __name__ == "__main__":
    a = sys.argv
    if len(a) == 7 and a[1] == "pairs":
        pairs(*a[2:7])
    elif len(a) == 13 and a[1] == "figure2":
        figure2(*a[2:13])
    elif len(a) == 9 and a[1] == "figure4":
        figure4(*a[2:9])
    elif len(a) == 6 and a[1] == "figure5":
        figure5(*a[2:6])
    else:
        sys.exit(__doc__)
