"""Patch 16: Figure 3 of the second paper in black and grey (Anbu, 2026-12-14; docs/csc/post/p16b_methods_figures.md).

usage: treeplot_python -I figure3_16.py SETTINGS TREE_DIR OUT_DIR

Panel A is figure4_plant.py's panel (the share of animals with plant-pathogen markers on contigs, S16a / S16b, and
with bins of plant-pathogen taxa, S12m / S12n, per diet) with lighter greys. Panel B is patch 10i's tree of
SETTINGS tree_key (amsH), drawn here instead of pasted as a picture: patch 10i's parser, rooting and layout
(plant_tree_figure_10i.py) are reused, so the tree, its rooting and the tip order are those of patch 10i; only the
style changes. Bat sequences in bold black type with a filled black circle at the tip, reference sequences in
normal grey type, the reference strain (SETTINGS reference_strain) with an open circle, larger tip labels, no colour.

SETTINGS (JSON of rule post_figure3_16): s16a, s16b, plant_bins_by_diet, plant_bins_diet_test, bins_set (the animal
set of the bin rows), markers, bat_hits, reference_copies (patch 10i), tree_key, expect_bat, expect_ref,
outgroup_genera, reference_strain, software (mafft, iqtree3 versions), bootstrap, width_in, dpi.

Writes figure_3.pdf / .png (A over B, the width of a journal page), figure_3b.pdf / .png (B alone), figure_3.tsv (what
was drawn) and figure_3_legend.txt (with the model ModelFinder chose, read from the tree's .iqtree file). Nothing of
patch 10i or figure4_plant.py is touched.
"""
import csv
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("plant_tree_figure_10i", os.path.join(HERE, "plant_tree_figure_10i.py"))
F10 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(F10)
plt = F10.plt

DIETS = ["plant", "insect", "meat", "fish", "blood"]
BAR = ["#8c8c8c", "#d9d9d9"]          # the two greys of figure4_plant.py (#4D4D4D, #A6A6A6), lighter
BLACK = "#000000"
REF_GREY = "#595959"
SUPPORT = "#7f7f7f"
TIP_PT = 7.0
SUPPORT_PT = 5.0
TIP_STEP_IN = 0.125                    # vertical inches per tip


def die(msg):
    sys.exit(f"figure3_16: {msg}")


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


# ---- panel A ---------------------------------------------------------------------------------------------------------
def panel_a_data(st):
    pick = lambda r: r["animal_set"] == "all" and r["tier"] == "primary" and r["marker_set"] == "all"
    s16a = [r for r in rd(st["s16a"]) if pick(r) and r["panel"] == "plant_pathogen"]
    s16b = [r for r in rd(st["s16b"]) if pick(r) and r["panel"] == "plant_pathogen" and r["measure"] == "markers"]
    bd = [r for r in rd(st["plant_bins_by_diet"]) if r["animal_set"] == st["bins_set"]]
    bt = [r for r in rd(st["plant_bins_diet_test"]) if r["animal_set"] == st["bins_set"]]
    if len(s16b) != 1 or len(bt) != 1:
        die(f"panel A: {len(s16b)} S16b rows and {len(bt)} S12n rows match (one each expected)")
    mk = {r["diet"]: r for r in s16a}
    bn = {r["diet"]: r for r in bd}
    diets = [d for d in DIETS if d in mk or d in bn]
    return {
        "diets": diets,
        "markers_pct": [float(mk[d]["animals_with_marker_pct"]) if d in mk else 0.0 for d in diets],
        "bins_pct": [100 * int(bn[d]["animals_with_plant_pathogen_bins"]) / int(bn[d]["animals"]) if d in bn else 0.0
                     for d in diets],
        "n_markers": {d: int(mk[d]["animals"]) for d in mk}, "n_bins": {d: int(bn[d]["animals"]) for d in bn},
        "q_markers": float(s16b[0]["q_bh"]), "q_bins": float(bt[0]["q_bh"]),
        "animals_markers": sum(int(r["animals"]) for r in s16a), "animals_bins": sum(int(r["animals"]) for r in bd),
    }


DIET_COL = {"plant": "#18A878", "insect": "#2878D0", "meat": "#885800", "fish": "#B03060", "blood": "#E86830"}


def draw_a(ax, a):
    xs = list(range(len(a["diets"])))
    cols = [DIET_COL.get(d, "#8c8c8c") for d in a["diets"]]
    ax.bar(xs, a["markers_pct"], width=0.62, color=cols, edgecolor=BLACK, linewidth=0.5)
    ax.set_xticks(xs)
    ax.set_xticklabels([d + "\n(n = " + str(a["n_markers"].get(d, 0)) + ")" for d in a["diets"]], fontsize=7)
    ax.set_ylabel("% of animals", fontsize=7.5)
    top = max(a["markers_pct"] + [1.0])
    ax.set_ylim(0, min(100.0, top * 1.15) if top > 60 else top * 1.45)
    ax.tick_params(axis="y", labelsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    q = a["q_markers"]
    ax.set_title("Animals with a plant-pathogen marker by diet\n(q = %.2g)" % q, loc="left", fontsize=7.5)


# ---- panel B ---------------------------------------------------------------------------------------------------------
def tree_data(st, tree_dir):
    built = [r for r in rd(st["markers"]) if r["tree_built"] == "yes"]
    row = [r for r in built if r["tree_key"] == st["tree_key"]]
    if not row:
        die(f"tree_key {st['tree_key']} has no built tree in {st['markers']}; built: "
            + ", ".join(r["tree_key"] for r in built))
    row = row[0]
    key = row["tree_key"]
    path = f"{tree_dir}/{key}.contree"
    if not os.path.exists(path):
        die(f"{key}: no {path}")
    bat_by = {r["label"]: r for r in rd(st["bat_hits"]) if r["tree_key"] == key}
    ref_by = {r["label"]: r for r in rd(st["reference_copies"]) if r["tree_key"] == key}
    tree = F10.Tree(open(path).read())
    genera = [g.lower() for g in st["outgroup_genera"]]
    outgroup = {n for n, name in tree.leaf.items()
                if name in ref_by and any(g in ref_by[name]["organism"].lower() for g in genera)}
    rooting = tree.root_on(outgroup)

    def order_key(t, node, parent):
        names = {t.leaf[n] for n in t.leaves_beyond(parent, node)} if node not in t.leaf else {t.leaf[node]}
        return (0 if names & set(bat_by) else 1, sorted(names)[0])

    x, y, order = F10.layout(tree, order_key)
    n_bat = sum(1 for name in tree.leaf.values() if name in bat_by)
    n_ref = sum(1 for name in tree.leaf.values() if name in ref_by)
    strain_tips = {name for name in tree.leaf.values()
                   if name in ref_by and ref_by[name]["accession"] == st["reference_strain"]}
    model, criterion = "NA", "NA"
    if os.path.exists(f"{tree_dir}/{key}.iqtree"):
        for line in open(f"{tree_dir}/{key}.iqtree"):
            if line.startswith("Best-fit model according to"):
                model = line.split(":", 1)[1].strip()
                criterion = line.split("according to", 1)[1].split(":")[0].strip()
    return {"row": row, "key": key, "tree": tree, "x": x, "y": y, "order": order, "bat_by": bat_by,
            "ref_by": ref_by, "rooting": rooting, "n_bat": n_bat, "n_ref": n_ref, "strain_tips": strain_tips,
            "model": model, "criterion": criterion}


def root_text(st, t):
    return ("rooted on " + " and ".join(st["outgroup_genera"])) if t["rooting"] == "outgroup" else "midpoint rooted"


def bat_parts(sample, bin_id, gtdb):
    """Bat tip label as (text, italic) pieces: animal and bin plain, the species name italic (GTDB prefix plain)."""
    pre = f"{sample} {bin_id} \u2014"
    if gtdb == "no GTDB name":
        return [(pre + " " + gtdb, False)]
    prefix = ""
    for p in ("s__", "g__"):
        if gtdb.startswith(p):
            prefix, gtdb = p, gtdb[len(p):]
    return [(pre + " " + prefix, False), (gtdb, True)]


def ref_parts(organism, accession):
    """Reference tip label: genus and species italic, a strain name after them and the accession plain."""
    words = organism.split()
    if len(words) < 2:
        return [(f"{organism} ({accession})", False)]
    rest = " ".join(words[2:])
    tail = (rest + " " if rest else "") + f"({accession})"
    return [(" ".join(words[:2]), True), (tail, False)]


def tip_label(ax, x, y, parts, colour, weight):
    """One tip label made of pieces set side by side on a common baseline, so part of it can be italic."""
    from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea
    boxes = []
    for s, italic in parts:
        s = s.strip()
        if s:
            boxes.append(TextArea(s, textprops=dict(fontsize=TIP_PT, color=colour, fontweight=weight,
                                                    fontstyle="italic" if italic else "normal")))
    pack = HPacker(children=boxes, align="baseline", pad=0, sep=TIP_PT * 0.28)
    ab = AnnotationBbox(pack, (x, y), xycoords="data", box_alignment=(0, 0.5), frameon=False, pad=0,
                        annotation_clip=False)
    ax.add_artist(ab)


def marker_tex(marker):
    """A gene name in italics for the title (plain letters and digits only; anything else stays as it is)."""
    import re
    return "$\\it{" + marker + "}$" if re.fullmatch(r"[A-Za-z0-9]+", marker) else marker


def draw_b(ax, st, t):
    tree, x, y = t["tree"], t["x"], t["y"]
    span = max(x.values()) or 1.0
    shown = []                          # support labels drawn; one that would overlap a drawn one is left out

    def walk(node, parent):
        kids = [c for c, _l in tree.adj[node] if c != parent]
        for c in kids:
            ax.plot([x[node], x[c]], [y[c], y[c]], color=BLACK, lw=0.7, solid_capstyle="butt")
            walk(c, node)
        if kids:
            ax.plot([x[node]] * 2, [min(y[c] for c in kids), max(y[c] for c in kids)], color=BLACK, lw=0.7)
        if parent is not None and kids and tree.support.get(node):
            px, py = x[node], y[node] - 0.3
            if all(abs(px - qx) > span * 0.06 or abs(py - qy) > 0.8 for qx, qy in shown):
                shown.append((px, py))
                ax.text(px, py, tree.support[node], fontsize=SUPPORT_PT, ha="right", color=SUPPORT)

    walk(tree.root, None)
    pad = span * 0.03
    for node, name in tree.leaf.items():
        if name in t["bat_by"]:
            r = t["bat_by"][name]
            gtdb = r["gtdb_name"] if r["gtdb_name"] not in ("", "NA") else "no GTDB name"
            parts, colour, weight = bat_parts(r["sample"], r["bin"], gtdb), BLACK, "bold"
            ax.plot(x[node], y[node], "o", ms=3.4, mfc=BLACK, mec=BLACK, mew=0.6, zorder=3)
        elif name in t["ref_by"]:
            r = t["ref_by"][name]
            parts, colour, weight = ref_parts(r["organism"], r["accession"]), REF_GREY, "normal"
            if name in t["strain_tips"]:
                ax.plot(x[node], y[node], "o", ms=3.8, mfc="white", mec=BLACK, mew=0.8, zorder=3)
        else:
            parts, colour, weight = [(name, False)], REF_GREY, "normal"
        tip_label(ax, x[node] + pad, y[node], parts, colour, weight)
    n = len(t["order"])
    ax.set_xlim(-span * 0.02, span * float(st.get("label_room", 2.1)))
    ax.set_ylim(n + 1.6, -1.0)
    ax.axis("off")
    step = F10.nice_scale(span)
    ax.plot([0, step], [n + 0.2, n + 0.2], color=BLACK, lw=1.0)
    ax.text(step / 2, n + 0.6, f"{step:g} substitutions per site", fontsize=6.5, ha="center", va="top")
    ax.set_title(f'{marker_tex(t["row"]["marker"])} protein tree: {t["n_bat"]} bat sequences (bold, filled circle) and '
                 f'{t["n_ref"]} reference sequences (grey);\nopen circle: reference strain {st["reference_strain"]}; '
                 f'{root_text(st, t)}', loc="left", fontsize=7.5, x=0.025)


def legend(st, a, t):
    sw = st["software"]
    strain_org = t["ref_by"][sorted(t["strain_tips"])[0]]["organism"] if t["strain_tips"] else "NA"
    return (
        "Figure 3. Plant-pathogen markers and bins by diet, and the amylovoran marker tree.\n"
        f"(A) Share of animals per diet with at least one plant-pathogen marker on bacterial and unclassified contigs "
        f">= 500 bp (dark grey; {a['animals_markers']} animals, primary tier, identity >= 80 %) and with at least one "
        f"bin of a plant-pathogen taxon (light grey; {a['animals_bins']} animals with analysed bins). Fruit- and "
        f"nectar-eating bats are shown as plant-eating. q: Kruskal-Wallis test of markers per animal between the diets "
        f"(Benjamini-Hochberg; {a['q_markers']:.2g}) and permutation chi-square test of the animals with plant-pathogen "
        f"bins (Benjamini-Hochberg over the three animal sets; {a['q_bins']:.2g}). Sources: Additional file 16, "
        f"Table S16a (animals_with_marker_pct; animal set all, tier primary, panel plant_pathogen, marker set all) and "
        f"Table S16b (q_bh, measure markers); Additional file 12, Table S12m (animal set '{st['bins_set']}') and "
        f"Table S12n (q_bh).\n"
        f"(B) Maximum-likelihood protein tree of {t['row']['marker']} ({t['row']['panel'].replace('_', ' ')} panel): "
        f"{t['n_bat']} sequences from bat bins (bold type, filled black circle) and {t['n_ref']} reference sequences "
        f"from the pinned reference genomes (grey type); the open circle marks the reference strain {strain_org} "
        f"({st['reference_strain']}). Bat labels give the animal, the bin and its GTDB-Tk species; reference labels the "
        f"organism and genome accession. Proteins were aligned with MAFFT {sw['mafft']} (--auto) and the tree was "
        f"inferred with IQ-TREE {sw['iqtree3']}; ModelFinder (-m MFP) chose {t['model']} ({t['criterion']}). Node "
        f"labels are support from {int(st['bootstrap']):,} ultrafast bootstrap replicates (a value that would overlap "
        f"another is not drawn; all are in {t['key']}.contree). The tree is {root_text(st, t)}. Scale bar: "
        f"substitutions per site. Sources: Additional file 17, Table S17b (this tree: sequences, aligned columns, "
        f"model, rooting), Table S17a (nearest reference of each bat sequence) and Table S17c (reference genomes).\n")


def main():
    st = json.loads(sys.argv[1])
    tree_dir, out = sys.argv[2], sys.argv[3]
    os.makedirs(out, exist_ok=True)
    a = panel_a_data(st)
    t = tree_data(st, tree_dir)
    width = float(st.get("width_in", 7.09))
    dpi = int(st.get("dpi", 600))
    # Inches, top to bottom: letter row, panel A, its tick labels, gap, panel B title (two lines), panel B.
    top, h_a, ticks, gap, title = 0.30, 1.55, 0.42, 0.18, 0.36
    h_b = TIP_STEP_IN * (len(t["order"]) + 2.6)
    H = top + h_a + ticks + gap + title + h_b + 0.05
    fig = plt.figure(figsize=(width, H))
    ax_a = fig.add_axes([0.55 / width, (H - top - h_a) / H, 0.56, h_a / H])
    ax_b = fig.add_axes([0.01, 0.05 / H, 0.98, h_b / H])
    draw_a(ax_a, a)
    draw_b(ax_b, st, t)
    fig.text(0.005, 1 - 0.05 / H, "A", fontsize=11, fontweight="bold", va="top")
    fig.text(0.005, (0.05 + h_b + title) / H, "B", fontsize=11, fontweight="bold", va="top")
    fig.savefig(f"{out}/figure_3.pdf")
    fig.savefig(f"{out}/figure_3.png", dpi=dpi)
    plt.close(fig)

    fig = plt.figure(figsize=(width, h_b + title + 0.1))
    ax = fig.add_axes([0.01, 0.05 / (h_b + title + 0.1), 0.98, h_b / (h_b + title + 0.1)])
    draw_b(ax, st, t)
    fig.savefig(f"{out}/figure_3b.pdf")
    fig.savefig(f"{out}/figure_3b.png", dpi=dpi)
    plt.close(fig)

    with open(f"{out}/figure_3_legend.txt", "w") as h:
        h.write(legend(st, a, t))
    with open(f"{out}/figure_3.tsv", "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["panel", "item", "value"])
        for d, m, b in zip(a["diets"], a["markers_pct"], a["bins_pct"]):
            w.writerow(["A", f"{d} markers_pct / bins_pct", f"{m:.1f} / {b:.1f}"])
        w.writerow(["A", "q markers / q bins", f"{a['q_markers']:.3g} / {a['q_bins']:.3g}"])
        for k in ("key", "n_bat", "n_ref", "rooting", "model", "criterion"):
            w.writerow(["B", k, t[k]])
        w.writerow(["B", "reference_strain_tips", len(t["strain_tips"])])
    if (t["n_bat"], t["n_ref"]) != (int(st["expect_bat"]), int(st["expect_ref"])):
        print(f"WARNING: {t['key']} has {t['n_bat']} bat and {t['n_ref']} reference tips, not "
              f"{st['expect_bat']} and {st['expect_ref']}", file=sys.stderr)
    if not t["strain_tips"]:
        print(f"WARNING: no tip of {t['key']} is the reference strain {st['reference_strain']}", file=sys.stderr)
    print(f"figure 3: A {len(a['diets'])} diets; B {t['key']} {t['n_bat']} bat + {t['n_ref']} reference tips, "
          f"{len(t['strain_tips'])} reference strain tip(s), {t['rooting']}, model {t['model']}", file=sys.stderr)


if __name__ == "__main__":
    main()
