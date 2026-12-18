"""Three small supplement tables that need no rerun of anything upstream.

(a) S1 with one added column. `cell_equivalents_per_million_host_free_pairs` is the bacterial cell equivalents of
    the animal divided by its host-free read pairs in millions, so the load can be read independently of how deeply
    the animal was sequenced. Every published column is kept; the new one is appended. New file, `_v2`.

(b) S16, Spearman correlations of the host share with sequencing depth and with DNA yield, per host group and over
    all 60 animals, with p values. The rank correlation is the tie-corrected one of level_comparison.py; the p
    value is the two-sided t approximation t = rho * sqrt((n - 2) / (1 - rho^2)) on n - 2 degrees of freedom, which
    is coarse at the 10-15 animals of a single host group and is reported with its n so a reader can see that.
    DNA yield (extraction concentration or total nanograms) is NOT recorded anywhere in this repository - not in
    resources/samples.tsv, not in metadata/, not in any supplementary table - so its rows are written with the
    status `not_recorded` rather than silently dropped.

(c) S3f, the cleaned-against-unfiltered summary as a supplement table: one row per table with the cells, columns,
    p values, Holm crossings, calls and medians that move. The counts come from the existing comparison table
    docs/cleaned_all_levels/cleaned_vs_unfiltered.tsv; extra rows for tables rebuilt after it can be appended from
    further comparison files given in `extra_rows`. A readable Markdown rendering is written beside the TSV.

usage: supplement_s1_s3f_s16.py @<settings file> <out supplement dir> <out results dir>
"""
import csv
import json
import math
import os
import sys

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
SUP, OUT = sys.argv[2], sys.argv[3]
os.makedirs(SUP, exist_ok=True)
os.makedirs(OUT, exist_ok=True)


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def num(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------------------- (a) S1 with the per-depth load
NEW_COL = "cell_equivalents_per_million_host_free_pairs"
s1_out = []
for name, source in S["s1_tables"].items():
    rows = rd(source)
    cols = list(rows[0]) + [NEW_COL]
    for r in rows:
        cells, pairs = num(r.get("cell_equivalents")), num(r.get("host_free_pairs"))
        r[NEW_COL] = "" if (cells is None or not pairs) else f"{cells / (pairs / 1e6):.4g}"
    target = f"{SUP}/{name}"
    wr(target, cols, rows)
    s1_out.append((name, len(rows), sum(1 for r in rows if r[NEW_COL])))

    dict_source = S["s1_columns"].get(name)
    if dict_source:
        d = rd(dict_source)
        dcols = list(d[0])
        entry = {c: "" for c in dcols}
        for key, value in (("column", NEW_COL),
                           ("description", "Bacterial cell equivalents of the animal divided by its host-free "
                                           "read pairs in millions (cell_equivalents / (host_free_pairs / 1e6)): "
                                           "the load per unit of sequencing effort. Empty where either column is "
                                           "empty or the animal has no host-free pairs."),
                           ("source", "computed from cell_equivalents and host_free_pairs of this table")):
            if key in entry:
                entry[key] = value
        for c in dcols:
            if c not in ("column", "description", "source") and d:
                entry[c] = d[0][c]
        wr(f"{SUP}/{S['s1_columns_out'][name]}", dcols, d + [entry])

# ------------------------------------------------------------- (b) S16, Spearman of the host share with depth
def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        average = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            out[order[k]] = average
        i = j + 1
    return out


def spearman(pairs):
    """-> (rho, p, n); the tie-corrected rank correlation of level_comparison.py with a t-approximation p."""
    n = len(pairs)
    if n < 3:
        return None, None, n
    a, b = ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs])
    ma, mb = sum(a) / n, sum(b) / n
    numer = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5
    if not den:
        return None, None, n
    rho = numer / den
    if abs(rho) >= 1.0:
        return rho, 0.0, n
    t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    df = n - 2
    # two-sided Student t tail by the regularised incomplete beta function
    x = df / (df + t * t)
    p = betainc(df / 2.0, 0.5, x)
    return rho, min(1.0, max(0.0, p)), n


def betainc(a, b, x):
    """Regularised incomplete beta I_x(a, b) by the continued fraction of Numerical Recipes."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbeta = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lbeta) * betacf(a, b, x) / a
    return 1.0 - math.exp(lbeta) * betacf(b, a, 1 - x) / b


def betacf(a, b, x):
    tiny = 1e-30
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = tiny if abs(d) < tiny else d
    d = 1.0 / d
    h = d
    for m in range(1, 300):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = tiny if abs(d) < tiny else d
        c = 1.0 + aa / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-12:
            break
    return h


s1 = [r for r in rd(S["s1_for_correlations"]) if r["group"] == "sample"]
if len(s1) != S["expected_animals"]:
    sys.exit(f"{len(s1)} animals in {S['s1_for_correlations']}, expected {S['expected_animals']}")
groups = {}
for r in s1:
    groups.setdefault(r["host"], []).append(r)
order = sorted(groups) + ["all animals"]
groups["all animals"] = s1

corr_rows = []
for group in order:
    rows = groups[group]
    for label, column in (("raw read pairs", "raw_read_pairs"),
                          ("DNA yield", S["dna_yield_column"])):
        pairs = []
        for r in rows:
            x, y = num(r.get("host_share")), num(r.get(column))
            if x is not None and y is not None:
                pairs.append((x, y))
        if not pairs:
            corr_rows.append({"host_group": group, "animals_in_group": len(rows), "variable": label,
                              "column": column or "(none)", "n": 0, "spearman_rho": "", "p_value": "",
                              "status": "not_recorded",
                              "note": "no DNA yield, concentration or extraction mass is recorded for these "
                                      "samples anywhere in the repository, so the correlation cannot be computed"})
            continue
        rho, p, n = spearman(pairs)
        corr_rows.append({"host_group": group, "animals_in_group": len(rows), "variable": label,
                          "column": column, "n": n,
                          "spearman_rho": "" if rho is None else f"{rho:.3f}",
                          "p_value": "" if p is None else f"{p:.3g}",
                          "status": "computed",
                          "note": "two-sided t approximation on n - 2 degrees of freedom; coarse below ~20 animals"})
wr(f"{SUP}/{S['s16_name']}", list(corr_rows[0]), corr_rows)

# ------------------------------------------------------- (c) S3f, the cleaned-against-unfiltered summary table
base = rd(S["cleaned_vs_unfiltered"])
cols = list(base[0])
rows = list(base)
for extra in S.get("extra_rows", []):
    rows.append({**{c: "" for c in cols}, **extra})
wr(f"{SUP}/{S['s3f_name']}", cols, rows)

HEAD = {"table": "Table", "status": "Status", "rows": "Rows", "cells_changed": "Cells changed",
        "columns_changed": "Columns changed", "p_values_changed": "p values changed",
        "holm_crossings": "Holm crossings", "calls_changed": "Calls changed",
        "medians_changed": "Medians changed"}
# A cell such as `columns_changed` can hold a long list of column names; the readable rendering truncates it.
MAX_WIDTH = 44


def cell(row, column):
    value = str(row.get(column, ""))
    return value if len(value) <= MAX_WIDTH else value[:MAX_WIDTH - 1] + "\u2026"


width = {c: max(len(HEAD.get(c, c)), *(len(cell(r, c)) for r in rows)) for c in cols}
lines = ["# S3f. Cleaned against unfiltered, one row per table", "",
         "Every cell that moves by more than rounding between the unfiltered and the blank-removed version of a",
         "table, and whether that movement reaches a p value, a Holm-Bonferroni result, a call or a median that",
         "the text quotes. A `0` in the last four columns means the cleaned data changes nothing a reader would",
         "act on.", "", "```",
         "  ".join(HEAD.get(c, c).ljust(width[c]) for c in cols),
         "  ".join("-" * width[c] for c in cols)]
for r in rows:
    lines.append("  ".join(cell(r, c).ljust(width[c]) for c in cols))
lines += ["```", ""]
with open(f"{SUP}/{S['s3f_name'][:-4]}.md", "w") as fh:
    fh.write("\n".join(lines))

totals = {c: sum(int(r[c]) for r in rows if str(r.get(c, "")).isdigit())
          for c in ("cells_changed", "p_values_changed", "holm_crossings", "calls_changed", "medians_changed")}
wr(f"{OUT}/s3f_totals.tsv", list(totals), [totals])

for name, n, filled in s1_out:
    print(f"{name}: {n} rows, {filled} with {NEW_COL}")
print(f"{S['s16_name']}: {len(corr_rows)} rows, "
      f"{sum(1 for r in corr_rows if r['status'] == 'not_recorded')} not recorded")
print(f"{S['s3f_name']}: {len(rows)} tables; totals {totals}")
