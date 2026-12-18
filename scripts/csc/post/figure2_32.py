"""Patch 32 (scripts/csc/post/rules/p32_figure2.smk; Anbu, 2026-12-16): Figure 2 of the second paper redrawn for the
new human-pathogen screen of patches 27 and 28, with the numbers behind every drawn mark in one figure table (S12be).

usage: treeplot_python -I figure2_32.py S12AT S12AU S12AV P12_BY_ANIMAL P17_BY_ANIMAL SAMPLES_DIR SETTINGS OUT_DIR

  S12AT  pubmed_screen_27/pathogen_calls.tsv              the calls (species, taxid, host_group, call)
  S12AU  pubmed_screen_27/pathogen_calls_species_diet.tsv  the established and emerging species per diet
  S12AV  pubmed_screen_27/pathogen_calls_per_animal.tsv    the per-animal counts by diet and their Kruskal-Wallis tests
  P12_BY_ANIMAL, P17_BY_ANIMAL, SAMPLES_DIR                the inputs of patch 27's own step, for the per-animal values

Panel A  The `top_species` species with the most carrier animals among the species called `panel_a.call` for
         `panel_a.host_group` in S12au (ties by name), drawn as the share of the animals of each diet that carry the
         species (S12au <diet>_share). The species of `highlight` (Helicobacter mustelae and H. himalayensis) are drawn
         below them, after a gap, whatever their host group and call; their call is written beside the name. A
         highlight species must be in S12au (called established or emerging for some host group); the step stops
         otherwise.
Panel B  Number of species called `panel_b.host_group` pathogen per animal, per call of `panel_b.calls` (established
         and emerging), the animals of `animal_set` (patch 12's sets; `all` is every animal), by diet: box-plot
         statistics (type 7 quartiles, P12.quantile, as in S12av; whiskers the most extreme value within 1.5 x the
         interquartile range), S12av `q_column` of the test row and every animal's value. Patch 43 (Anbu, 17 December
         2026): panel B is no longer DRAWN - Figure 2 is panel A alone, with a single-panel legend - but its values
         are still computed, checked against S12av and written to the figure table (S12be/S12bk), which stays a
         supplementary table and whose animal rows patch 39 reads.

S12av holds per-diet summaries only, so the per-animal values are recomputed exactly as pubmed_tables_27.py computes
them: patch 26's screen() over the same animals, settings and calls. Nothing is trusted unchecked - per diet the
recomputed animals, median, quartiles, minimum and maximum must equal S12av's, and for every species of panel A the
recomputed carriers per diet must equal S12au's. A mismatch stops the step.

SETTINGS (JSON of rule post_figure2_32): diets [[key, label, colour], ...] (Figure 1's), numbers {name: table number},
top_species, highlight, panel_a {host_group, call}, panel_b {host_group, calls}, animal_set, q_column, and the
presence settings of patch 27 (min_bp, main_rule). Optional, for patch 33 (which draws Figure 2 with this script from
the combined human-pathogen list): title (the legend's first sentence) and source_labels {<a species row's
source_table>: text, per_animal: text} for the source column of the figure table; without them nothing changes.

Writes figure_2.png (600 dpi) / .pdf at 170 mm width (panel A only, since patch 43), figure_2_data.tsv (S12be: the
plotted values of panel A and the per-animal values of panel B), figure_2_check.tsv and figure_2_legend.txt (a draft;
the legend text is Anbu's). matplotlib and numpy only.
"""
import csv
import importlib.util
import json
import os
import sys

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = load("pathogen_contigs_12", "pathogen_contigs_12.py")
P26 = load("human_pathogen_screen_26", "human_pathogen_screen_26.py")
F21 = load("figures_21", "figures_21.py")
read, write, fmt, median, quantile = P12.read, P12.write, P12.fmt, P12.median, P12.quantile
MM, WIDTH, INK, BLACK = F21.MM, F21.WIDTH, F21.INK, "#000000"
DEFAULTS = {"top_species": 10, "highlight": ["Helicobacter mustelae", "Helicobacter himalayensis"],
            "panel_a": {"host_group": "human", "call": "established"},
            "panel_b": {"host_group": "human", "calls": ["established", "emerging"]},
            "animal_set": "all", "q_column": "q_bh_asymptotic", "min_bp": 500, "main_rule": "0.05pct_set_b"}
DATA_COLS = ["panel", "row_type", "item", "taxid", "host_group", "call", "diet", "sample", "animals", "carriers",
             "share_pct", "value", "median", "q1", "q3", "whisker_low", "whisker_high", "min", "max", "H", "df",
             "p_asymptotic", "q", "q_column", "source"]


def die(msg):
    sys.exit(f"figure2_32: {msg}")


def need(path, cols, what):
    """Stop when a column the step reads is not in the table (a missing column must never read as empty)."""
    with open(path, newline="") as h:
        have = next((line.rstrip("\r\n").split("\t") for line in h if not line.startswith("#")), [])
    miss = [c for c in cols if c not in have]
    if miss:
        die(f"{path} ({what}) has no column {miss}; its columns are {have[:15]}{' ...' if len(have) > 15 else ''}")


def g(v):
    """A count or a summary value as S12av writes it ({:g})."""
    return fmt(v, "{:g}")


def box_stats(v):
    q1, q3 = quantile(v, 0.25), quantile(v, 0.75)
    lo, hi = q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1)
    return {"med": median(v), "q1": q1, "q3": q3, "whislo": min(x for x in v if x >= lo),
            "whishi": max(x for x in v if x <= hi), "fliers": []}


def label_tex(name):
    """A species name in italics for a tick label (mathtext; spaces kept)."""
    return "$\\it{" + name.replace(" ", "\\ ") + "}$"


def main(s12at, s12au, s12av, p12_path, p17_path, sdir, settings, out_dir):
    st = {**DEFAULTS, **json.loads(settings)}
    keys, label, colour = F21.diet_settings(st)
    num = st["numbers"]
    pa, pb, aset, qcol = st["panel_a"], st["panel_b"], st["animal_set"], st["q_column"]
    # patch 33: optional source labels of the figure table (by a species row's `source_table`, and `per_animal`)
    lab = st.get("source_labels") or {}
    need(s12at, ["species", "taxid", "host_group", "call"], "S12at")
    need(s12au, ["species", "taxid", "host_group", "call", "animals", "animals_total"], "S12au")
    need(s12av, ["row_type", "animal_set", "host_group", "call", "diet", "animals", "median", "q1", "q3", "min",
                 "max", "H", "df", "p_asymptotic", qcol], "S12av")
    need(p12_path, ["sample", "diet"], "patch 12 by_animal.tsv")
    need(p17_path, ["sample", f"contigs_needed_{st['main_rule']}"], "patch 17 taxa_richness_by_animal.tsv")
    checks = []

    # ---- the animals and the presence of a species: pubmed_tables_27.py's, unchanged --------------------------------
    p12 = {r["sample"]: r for r in read(p12_path)}
    animals = []
    for r in read(p17_path):
        if r["sample"] not in p12:
            die(f"{r['sample']} of {p17_path} is not in {p12_path}")
        animals.append({**p12[r["sample"]], **r})
    if not animals:
        die(f"{p17_path} has no animal")
    diet_of = {a["sample"]: a["diet"] for a in animals}
    other = sorted(set(diet_of.values()) - set(keys))
    if other:
        die(f"diets {other} are not in settings diets")
    present, _names, _parent = P26.screen(animals, sdir, st)
    set_col = f"in_{aset}"
    if set_col in animals[0]:
        members = [a["sample"] for a in animals if a[set_col] == "yes"]
    elif aset == "all":
        members = [a["sample"] for a in animals]
    else:
        die(f"{p12_path} has no column {set_col} for animal set {aset}")
    n_all = {d: sum(1 for s in diet_of if diet_of[s] == d) for d in keys}
    n_set = {d: sum(1 for s in members if diet_of[s] == d) for d in keys}
    shown = [d for d in keys if n_set[d]]
    calls = read(s12at)
    rows = []

    # ---- A: the most widespread species of one call, and the highlighted species -----------------------------------
    au = read(s12au)
    need(s12au, [f"{d}_{x}" for d in keys if n_all[d] for x in ("animals", "share")], "S12au")
    pool = [r for r in au if r["host_group"] == pa["host_group"] and r["call"] == pa["call"]]
    if not pool:
        die(f"{s12au} has no species called {pa['call']} for {pa['host_group']}")
    top = sorted(pool, key=lambda r: (-int(r["animals"]), r["species"]))[:st["top_species"]]
    rest = [r for r in pool if r not in top]
    if rest and max(int(r["animals"]) for r in rest) == int(top[-1]["animals"]):
        print(f"note: a tie at the last place of panel A ({top[-1]['animals']} animals); the name decides")
    extra = []
    for name in st["highlight"]:
        if any(r["species"] == name for r in top):
            continue
        hit = sorted([r for r in au if r["species"] == name],
                     key=lambda r: (r["call"] != "established", r["host_group"]))
        if not hit:
            die(f"highlight species {name!r} is not in {s12au} (it is called neither established nor emerging "
                f"for any host group in S12at)")
        extra.append(hit[0])
    a_rows = top + extra
    for r in a_rows:
        car = {s for s in present if ("S", r["taxid"]) in present[s]}
        for d in keys:
            if not n_all[d]:
                continue
            mine = sum(1 for s in car if diet_of[s] == d)
            checks.append((f"A: {r['species']} carriers, {d} (recomputed vs S12au {d}_animals)", mine,
                           r[f"{d}_animals"], mine == int(r[f"{d}_animals"])))
            share = 100 * mine / n_all[d]
            checks.append((f"A: {r['species']} share, {d} (drawn vs S12au {d}_share)", fmt(share / 100),
                           r[f"{d}_share"], F21.same(share / 100, r[f"{d}_share"])))
            rows.append({"panel": "A", "row_type": "share", "item": r["species"], "taxid": r["taxid"],
                         "host_group": r["host_group"], "call": r["call"], "diet": d, "animals": n_all[d],
                         "carriers": mine, "share_pct": f"{share:.4g}",
                         "source": lab.get(r.get("source_table", ""), f"S12au ({num['S12au']})")})
        checks.append((f"A: {r['species']} carrier animals (sum over diets vs S12au animals)",
                       sum(1 for s in car), r["animals"], len(car) == int(r["animals"])))

    # ---- B: species of each call per animal ----------------------------------------------------------------------
    av = [r for r in read(s12av) if r["animal_set"] == aset and r["host_group"] == pb["host_group"]]
    bvals, tests = {}, {}
    for call in pb["calls"]:
        taxids = {r["taxid"] for r in calls if r["host_group"] == pb["host_group"] and r["call"] == call}
        val = {s: sum(1 for k in present[s] if k[0] == "S" and k[1] in taxids) for s in members}
        bvals[call] = {d: [val[s] for s in members if diet_of[s] == d] for d in shown}
        t = [r for r in av if r["call"] == call and r["row_type"] == "test"]
        if len(t) != 1:
            die(f"{s12av}: {len(t)} test rows for animal_set={aset} host_group={pb['host_group']} call={call}")
        tests[call] = t[0]
        checks.append((f"B: {call} q in the figure table = S12av {qcol}", F21.qtext(t[0][qcol]), t[0][qcol],
                       t[0][qcol] not in ("", "NA")))
        for d in shown:
            v = bvals[call][d]
            tr = [r for r in av if r["call"] == call and r["row_type"] == "diet" and r["diet"] == d]
            if len(tr) != 1:
                die(f"{s12av}: {len(tr)} diet rows for {aset}/{pb['host_group']}/{call}/{d}")
            tr = tr[0]
            mine = {"animals": len(v), "median": g(median(v)), "q1": g(quantile(v, 0.25)),
                    "q3": g(quantile(v, 0.75)), "min": min(v), "max": max(v)}
            for c, x in mine.items():
                checks.append((f"B: {call} {c}, {d} (recomputed vs S12av)", x, tr[c], str(x) == tr[c]
                               or F21.same(x, tr[c])))
            b = box_stats(v)
            rows.append({"panel": "B", "row_type": "box", "item": f"{pb['host_group']} {call} species per animal",
                         "host_group": pb["host_group"], "call": call, "diet": d, "animals": len(v),
                         "median": g(b["med"]), "q1": g(b["q1"]), "q3": g(b["q3"]), "whisker_low": g(b["whislo"]),
                         "whisker_high": g(b["whishi"]), "min": min(v), "max": max(v),
                         "source": lab.get("per_animal", f"S12av ({num['S12av']})")})
        rows.append({"panel": "B", "row_type": "test", "item": f"{pb['host_group']} {call} species per animal",
                     "host_group": pb["host_group"], "call": call, "diet": t[0]["diet"], "animals": t[0]["animals"],
                     "H": t[0]["H"], "df": t[0]["df"], "p_asymptotic": t[0]["p_asymptotic"], "q": t[0][qcol],
                     "q_column": qcol, "source": lab.get("per_animal", f"S12av ({num['S12av']})")})
    for s in sorted(members, key=lambda s: (keys.index(diet_of[s]), s)):
        for call in pb["calls"]:
            v = sum(1 for k in present[s] if k[0] == "S" and k[1] in
                    {r["taxid"] for r in calls if r["host_group"] == pb["host_group"] and r["call"] == call})
            rows.append({"panel": "B", "row_type": "animal", "item": f"{pb['host_group']} {call} species per animal",
                         "host_group": pb["host_group"], "call": call, "diet": diet_of[s], "sample": s,
                         "value": v, "source": "recomputed (patch 26 screen, as pubmed_tables_27.py)"})

    # ---- drawing: panel A alone (patch 43; panel B's values above stay in the figure table) -------------------------
    plt = F21.plt_setup()
    from matplotlib.patches import Patch
    na, gap = len(a_rows), (0.8 if extra else 0)
    h_a = 12 + 4.6 * (na + gap)
    fig = plt.figure(figsize=(WIDTH, (h_a + 16) * MM))
    gs = fig.add_gridspec(1, 1)
    a = fig.add_subplot(gs[0, 0], label="A")
    bh = 0.8 / max(1, len([d for d in keys if n_all[d]]))
    adiets = [d for d in keys if n_all[d]]
    ypos = []
    for i, r in enumerate(a_rows):
        y = i + (gap if i >= len(top) else 0)
        ypos.append(y)
        for j, d in enumerate(adiets):
            share = 100 * int(r[f"{d}_animals"]) / n_all[d]
            a.barh(y - 0.4 + bh * (j + 0.5), share, height=bh, color=colour[d], edgecolor=BLACK, linewidth=0.3)
    a.set_yticks(ypos)
    a.set_yticklabels([label_tex(r["species"]) + ("" if i < len(top) else f" ({r['host_group']}, {r['call']})")
                       for i, r in enumerate(a_rows)])
    a.invert_yaxis()
    a.set_ylim(max(ypos) + 0.6, -0.6)
    a.set_xlabel("Animals of the diet carrying the species (%)")
    a.set_xlim(0, None)
    a.spines[["top", "right"]].set_visible(False)
    a.tick_params(axis="y", length=0)
    if extra:
        a.axhline(len(top) - 0.5 + gap / 2, color="#bdbdbd", lw=0.6, ls=(0, (3, 2)))
    a.legend(handles=[Patch(facecolor=colour[d], edgecolor=BLACK, linewidth=0.3, label=f"{label[d]} ({n_all[d]})")
                      for d in adiets], frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=len(adiets),
             fontsize=6.5, handlelength=1, columnspacing=0.9, borderaxespad=0.3)

    os.makedirs(out_dir, exist_ok=True)
    write(f"{out_dir}/figure_2_data.tsv", DATA_COLS, rows)
    hl = " and ".join(f"{r['species']} ({r['host_group']}, {r['call']})" for r in extra)
    legend = f"""Figure 2. {st.get('title', 'Human-pathogen species.')} Share of the animals of each diet carrying each of the \
{len(top)} species called {pa['call']} human pathogens that are found in the most animals{'; ' + hl + ' shown below the dashed line for comparison' if extra else ''} \
(Supplementary Tables {num['S12at']} and {num['S12au']}). Every plotted value is in Supplementary Table {num['S12be']}. \
The diets hold {F21.n_text(adiets, label, n_all)} animals."""
    def layout():
        # the margins from the drawn text: the species names set the left edge, the legend the top, the axis label
        # the bottom
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        W_, H_ = fig.bbox.width, fig.bbox.height
        names = max(t.get_window_extent(r).width for t in a.get_yticklabels())
        leg = a.get_legend().get_window_extent(r).height
        ax_bottom = a.get_position().y0 * H_ - min(t.get_window_extent(r).y0 for t in
                                                   [a.xaxis.label] + a.get_xticklabels() if t.get_text())
        gs.update(left=min(0.45, (names + 14) / W_), right=0.985, top=1 - (leg + 16) / H_,
                  bottom=min(0.45, (ax_bottom + 10) / H_))
    layout()
    lb = a.get_legend().get_window_extent(fig.canvas.get_renderer())
    checks.append(("A: the diet legend lies inside the figure", f"{lb.x0:.0f}-{lb.x1:.0f} px",
                   f"0-{fig.bbox.width:.0f} px", lb.x0 >= 0 and lb.x1 <= fig.bbox.width))
    F21.save(fig, out_dir, "figure_2", legend, checks, layout)
    print(f"Figure 2 (panel A only): {len(top)} species + {len(extra)} highlighted; panel B values in the figure table: "
          f"{len(members)} animals ({', '.join(f'{d} {n_set[d]}' for d in shown)})")


if __name__ == "__main__":
    if len(sys.argv) != 9:
        sys.exit(__doc__)
    main(*sys.argv[1:])
