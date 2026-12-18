"""Patch 21/22: Supplementary Figure S1 (patch 10e's Figure 1 of the read-free set) by diet, with tick labels that do
not overlap and a paper-ready caption (Anbu, 2026-12-14). The figure is drawn by scripts/csc/post/table1_fig1_10e.py
itself, unchanged, with patch 10e's settings file and S1 table and the same jitter seed. Two things are changed around
it:
  - diets (patch 22): the S1 host column (the sample sheet's diet: fruit, nectar, insect, ...) is mapped to the five
    diets of Figures 2 to 5 (fruit and nectar = plant-eating), with their order, names and colours (DIETS_JSON:
    [[key, label, colour], ...], P21_DIETS of the rule file); every animal must map. The S1 table itself is not
    changed: the mapped copy is a temporary file.
  - panel C (patch 23): its axis label and caption term say "Analysed bins", not "Analysis-set bins" (patch 10e's
    `panel_d` setting; the bins are the same, S4's analysis set).
  - panel C (patch 50, Anbu 18 Dec): with patch 49's `analysis_set_columns` in the settings (the bacterial high- and
    medium-quality bins of S1), the panel counts the sum of those columns per animal, as Table 1's analysis-set rows,
    so archaeal bins are not counted (2,231 bins, not S1 bins_analysis_set's 2,243). The sum is a column of the
    temporary S1 copy only; S1 and its bins_analysis_set are unchanged for the other steps. The check file gets the
    panel's total against Table 1's hand count `analysis_set_bins`, and the step stops when they differ.
  - panel C caption (patch 51, Anbu 18 Dec): with the same setting, the caption reads "(C) Analysed bins per sample
    (bacterial bins of high and medium quality) on a symmetric log axis"; the axis label is unchanged.
  - the save is hooked: before the PNG and PDF are written, the x tick labels of a panel whose labels overlap are
    compacted (figures_21.fix_overlaps: "(n = 137)" as "n=137", then a smaller font, then every second label lower
    down) and the layout is redone.
The caption (patch 22) is the script's own panel text made paper-ready: "Supplementary Figure S1." for "Figure 1.",
"diet" for "host group", the n per diet, and no table-building sentence. Table 1 is not written ("-").

usage: figure_s1_21.py SETTINGS_JSON_FILE S1_SAMPLES BLANK_LIKE DIETS_JSON OUT_PNG OUT_PDF OUT_CAPTION OUT_CHECK
"""
import csv
import importlib.util
import json
import os
import re
import runpy
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DIET5 = {"fruit": "plant", "nectar": "plant", "plant": "plant", "insect": "insect", "meat": "meat", "fish": "fish",
         "blood": "blood"}
PANEL_C_COLUMN = "bacterial_analysis_set_bins"  # patch 50: the temporary copy's column panel C reads
PANEL_C_OLD = "(C) Analysed bins per sample on"  # patch 51: the caption's panel C text, and what it becomes
PANEL_C_NEW = "(C) Analysed bins per sample (bacterial bins of high and medium quality) on"


def die(msg):
    sys.exit(f"figure_s1_21: {msg}")


def by_diet(settings, s1_path, diets, tmp):
    """Settings and S1 copy with the host column mapped to the diets; returns (settings, s1 copy, n per diet, panel C
    total or None)."""
    with open(s1_path, newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
        cols = list(rows[0]) if rows else []
    label = {k: lab for k, lab, _ in diets}
    old = {h["host"] for h in settings["hosts"]}
    n = {k: 0 for k, _, _ in diets}
    for r in rows:
        if r["group"] != "sample":
            continue
        k = DIET5.get(r["host"].strip().lower())
        if k is None or k not in label:
            die(f"S1 host {r['host']!r} of {r['run_accession']} is not a diet of {sorted(DIET5)} in the settings")
        if r["host"] not in old:
            die(f"S1 host {r['host']!r} is not a host of patch 10e's settings {sorted(old)}")
        r["host"] = label[k]
        n[k] += 1
    # Patch 50: panel C counts Table 1's analysis-set columns (bacterial high + medium), summed in the copy
    bins_cols = settings.get("analysis_set_columns")
    total = None
    if bins_cols:
        missing = [c for c in bins_cols if c not in cols]
        if missing:
            die(f"S1 has no column {missing} of analysis_set_columns")
        cols = cols + [PANEL_C_COLUMN]
        total = 0
        for r in rows:
            vals = [r[c].strip() for c in bins_cols]
            if r["group"] == "sample" and "" in vals:
                die(f"{r['run_accession']} has no value in {bins_cols}")
            r[PANEL_C_COLUMN] = str(sum(int(float(v)) for v in vals if v != "")) if any(vals) else ""
            if r["group"] == "sample":
                total += int(r[PANEL_C_COLUMN])
    out = os.path.join(tmp, "S1_samples_by_diet.tsv")
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # tick label on two lines at the hyphen ("Plant-" / "eating"), so the five labels fit side by side
    hosts = [{"host": lab, "label": lab.replace("-", "-\n", 1), "colour": c} for k, lab, c in diets if n[k]]
    # Panel C wording (patch 23, Anbu 15 Dec): "Analysed bins", not "Analysis-set bins", on the axis and in the
    # caption; the column and the bins themselves are patch 10e's (S4 analysis set).
    panel_d = {**settings.get("panel_d", {}), "ylabel": "Analysed bins per sample", "caption_term": "analysed bins"}
    if bins_cols:
        panel_d["column"] = PANEL_C_COLUMN
    return {**settings, "hosts": hosts, "panel_d": panel_d, "caption_source": ""}, out, n, total


def paper_caption(text, diets, n):
    """Patch 10e's caption made paper-ready; every replacement must apply once at least."""
    per_diet = ", ".join(f"{lab[0].lower() + lab[1:]} {n[k]}" for k, lab, _ in diets if n[k])
    first, rest = text.split("\n", 1)
    head = first.split(" by host group (")[0]
    if head == first or not head.startswith("Figure 1. "):
        die(f"unexpected caption start: {first[:120]}")
    head = "Supplementary Figure S1. " + head[len("Figure 1. "):].replace(" animal samples,", " animals,")
    paras = [p.strip() for p in rest.strip().split("\n\n") if p.strip()]
    paras = [p for p in paras if not p.startswith("Built from")]  # the table-building sentence (caption_source)
    body = "\n\n".join(paras)
    for old, new in (("jittered within its host group, with the median of the group", "jittered within its diet, "
                      "with the median of the diet"), ("compared between host groups", "compared between diets")):
        if old not in body:
            die(f"caption: {old!r} not found")
        body = body.replace(old, new)
    if "host group" in body or re.search(r"\b(patch|script|rule|table1_fig1)", body, re.I):
        die(f"caption still names a host group, patch or script: {body}")
    return f"{head} by diet ({per_diet}).\n\n{body}\n"


def main(settings_file, s1, blank_like, diets_json, out_png, out_pdf, out_caption, out_check):
    spec = importlib.util.spec_from_file_location("figures_21", os.path.join(HERE, "figures_21.py"))
    f21 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(f21)
    diets = json.loads(diets_json)
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.figure import Figure
    original = Figure.savefig
    log = []

    def savefig(fig, *args, **kwargs):
        if not log:
            log.extend(f21.fix_overlaps(fig, lambda: fig.tight_layout(h_pad=1.6, w_pad=2.0)))
        return original(fig, *args, **kwargs)

    with tempfile.TemporaryDirectory() as tmp:
        settings, s1_diet, n, panel_c = by_diet(json.load(open(settings_file)), s1, diets, tmp)
        raw_caption = os.path.join(tmp, "caption.txt")
        Figure.savefig = savefig
        try:
            sys.argv = ["table1_fig1_10e.py", json.dumps(settings), s1_diet, blank_like, "-", "-", out_png, out_pdf,
                        raw_caption]
            runpy.run_path(os.path.join(HERE, "table1_fig1_10e.py"), run_name="__main__")
        finally:
            Figure.savefig = original
        caption = paper_caption(open(raw_caption).read(), diets, n)
        if panel_c is not None:  # patch 51 (Anbu, 18 Dec): panel C names the bins patch 50 counts
            if caption.count(PANEL_C_OLD) != 1:
                die(f"caption: {PANEL_C_OLD!r} not found once")
            caption = caption.replace(PANEL_C_OLD, PANEL_C_NEW)
        with open(out_caption, "w") as h:
            h.write(caption)
    rows = [{"check": f"overlapping tick labels in panel {chr(65 + k)} (before / after the fix)", "figure": str(b),
             "table": str(a), "agree": "yes" if a == 0 else "NO"} for k, (_, b, a) in enumerate(log)]
    rows.append({"check": "animals over the diets (vs patch 10e's expected_animals)", "figure": str(sum(n.values())),
                 "table": str(settings["expected_animals"]),
                 "agree": "yes" if sum(n.values()) == int(settings["expected_animals"]) else "NO"})
    if panel_c is not None:  # patch 50
        hand = settings.get("hand_counts", {}).get("analysis_set_bins")
        rows.append({"check": "analysed bins in panel C, all animals (vs Table 1's hand count analysis_set_bins)",
                     "figure": str(panel_c), "table": "" if hand is None else str(hand),
                     "agree": "yes" if hand is not None and panel_c == int(hand) else "NO"})
        has = PANEL_C_NEW in open(out_caption).read()  # patch 51
        rows.append({"check": f"caption contains {PANEL_C_NEW!r}", "figure": "yes" if has else "no",
                     "table": "yes", "agree": "yes" if has else "NO"})
    f21.write(out_check, ["check", "figure", "table", "agree"], rows)
    print("S1 by diet: " + ", ".join(f"{k} {v}" for k, v in n.items()) + "; tick labels: "
          + "; ".join(f"{r['check'].split(' (')[0]} {r['figure']} -> {r['table']}" for r in rows[:len(log)])
          + ("" if panel_c is None else f"; panel C bins {panel_c}"))
    if any(r["agree"] != "yes" for r in rows):
        sys.exit(f"figure_s1_21: a check failed (see {out_check})")


if __name__ == "__main__":
    if len(sys.argv) != 9:
        sys.exit(__doc__)
    main(*sys.argv[1:9])
