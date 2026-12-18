"""Supplementary Table S10c: contig-level marker-family comparisons between mallards and Nathusius' bats.

S10 and S10b work on bins; S10c uses every assembled contig of the bacteria-only scope, so animals with few or no
bins still contribute. The animal is the unit. For every animal and each of the 13 marker families of
`contig_function_counts`, over its Kraken2-Bacteria contigs (>= 1.5 kb; the `_bacteria` columns):
  genes/Mb          family genes per megabase of the animal's Kraken2-Bacteria contig sequence
  depth per cell    family genes weighted by the mean read depth of their contig, divided by the animal's bacterial
                    cell equivalents (S1), i.e. copies of the family per bacterial cell
Mallards (group 1) against Nathusius' bats (group 2), Mann-Whitney U, two-sided; Holm-Bonferroni correction over
every row of S10c; Cliff's delta with Cliff's 95% consistent-variance interval. Three subsets: all animals, animals
with at least `load_low` and at least `load_high` bacterial cell equivalents. Animals with no gene of a family count
with 0. Each row also carries the share of the family's genes on analysis-set (high + medium) bin contigs: pooled
over the host's animals in the subset, and the per-animal median over animals with at least one gene. The share is
descriptive and not tested.

Sources (existing tables only, nothing is recomputed):
  supplement/S1_samples.tsv                               animals (`group` sample), host, cell_equivalents
  results/contig_function_counts/counts_by_sample.tsv     per run and family: genes_bacteria,
                                                          genes_per_mb_bacteria, depth_weighted_per_cell_bacteria,
                                                          genes_in_bins_bacteria
The statistics are imported from supplement_s10.py (path given on the command line).

`build_rows` and `column_dictionary` take a contig scope (SCOPES): S10c uses `bacteria`; S10f
(supplement_s10f.py) imports this file and repeats the comparison on `all` kept contigs.

A positive Cliff's delta means the mallards are higher.

usage: supplement_s10c.py @<settings json> <supplement_s10.py> <supplement dir>
"""
import csv
import importlib.util
import json
import statistics
import sys
from collections import defaultdict

M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
# Contig scope -> column suffix of counts_by_sample.tsv and the name of its contigs in labels.
SCOPES = {
    "bacteria": {"suffix": "_bacteria", "contigs": "Kraken2-Bacteria"},
    "all": {"suffix": "", "contigs": "kept (Kraken2 Bacteria + unclassified)"},
}


def measures(scope):
    """(key, counts column, label, unit, decimals) of the two per-animal measures of a scope."""
    sfx, name = SCOPES[scope]["suffix"], SCOPES[scope]["contigs"]
    return (
        ("genes_per_mb", f"genes_per_mb{sfx}", f"genes per megabase of {name} contig sequence", "genes/Mb", 3),
        ("depth_per_cell", f"depth_weighted_per_cell{sfx}",
         f"depth-weighted genes per bacterial cell equivalent on {name} contigs", "copies per cell", 4),
    )


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_statistics(path):
    """supplement_s10.py as a module: mann_whitney, cliffs_delta_ci, holm, fmt, fmt_p, med_range."""
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def subsets(settings):
    low, high = float(settings["load_low"]), float(settings["load_high"])
    return [("all animals", 0.0),
            (f"cell equivalents >= {low:g}", low),
            (f"cell equivalents >= {high:g}", high)]


def build_rows(settings, st, scope, table="S10c"):
    """Every comparison row of one contig scope, Holm-corrected over those rows. Returns (rows, families)."""
    sfx, contig_name = SCOPES[scope]["suffix"], SCOPES[scope]["contigs"]
    measure_list = measures(scope)

    def die(msg):
        sys.exit(f"{table}: {msg}")

    low, high = float(settings["load_low"]), float(settings["load_high"])

    # --- animals
    load, host_of = {}, {}
    for r in rd(settings["samples"]):
        if r["host"] not in HOSTS or r["group"] != "sample":
            continue
        host_of[r["run_accession"]] = r["host"]
        load[r["run_accession"]] = float(r["cell_equivalents"])
    for h in HOSTS:
        got = sum(1 for v in host_of.values() if v == h)
        if got != settings["expected_animals"][h]:
            die(f"{h}: {got} animals, expected {settings['expected_animals'][h]}")

    # --- per-animal family values of the scope
    families = []  # in table order
    fam_info = {}
    val = defaultdict(dict)  # family_id -> run -> record
    for r in rd(settings["counts"]):
        fid = r["family_id"]
        if fid not in fam_info:
            fam_info[fid] = {k: r[k] for k in ("family", "evidence", "identifiers")}
            families.append(fid)
        run = r["run_accession"]
        if run not in host_of:
            continue
        if r["host"] != host_of[run]:
            die(f"{run}: host {r['host']} in the counts table, {host_of[run]} in the sample sheet")
        if run in val[fid]:
            die(f"{run} {fid}: duplicate row")
        rec = {"genes": int(r[f"genes{sfx}"]), "in_bins": int(r[f"genes_in_bins{sfx}"])}
        for key, col, *_ in measure_list:
            if r[col] == "NA":
                die(f"{run} {fid}: {col} is NA")
            rec[key] = float(r[col])
        val[fid][run] = rec
    if len(families) != settings["expected_families"]:
        die(f"{len(families)} marker families in the counts table, expected {settings['expected_families']}")
    for fid in families:
        if set(val[fid]) != set(host_of):
            die(f"{fid}: {len(val[fid])} of the {len(host_of)} animals in the counts table")

    def pct(n, d):
        return f"{100 * n / d:.1f}" if d else "NA"

    def animal_share(recs):
        shares = [100 * x["in_bins"] / x["genes"] for x in recs if x["genes"]]
        return (st.med_range(shares, 1) + f" [n={len(shares)}]") if shares else "NA"

    rows = []
    for subset, floor in subsets(settings):
        runs = {h: sorted(r for r, hh in host_of.items() if hh == h and load[r] >= floor) for h in HOSTS}
        for fid in families:
            recs = {h: [val[fid][r] for r in runs[h]] for h in HOSTS}
            genes = {h: sum(x["genes"] for x in recs[h]) for h in HOSTS}
            in_bins = {h: sum(x["in_bins"] for x in recs[h]) for h in HOSTS}
            for key, _col, label, unit, dec in measure_list:
                m_vals = [x[key] for x in recs[M]]
                b_vals = [x[key] for x in recs[B]]
                u, p, how = st.mann_whitney(m_vals, b_vals)
                d, lo, hi = st.cliffs_delta_ci(m_vals, b_vals)
                zero = sum(1 for x in recs[M] + recs[B] if x["genes"] == 0)
                rows.append({
                    "comparison_id": f"{fid}_{key}", "family_id": fid, **fam_info[fid],
                    "comparison": f"{fam_info[fid]['family']}: {label}", "unit": unit, "subset": subset,
                    "test": f"Mann-Whitney U, two-sided ({how})",
                    "mallard_n": len(m_vals), "bat_n": len(b_vals),
                    "mallard_genes": genes[M], "bat_genes": genes[B],
                    "mallard_summary": st.med_range(m_vals, dec), "bat_summary": st.med_range(b_vals, dec),
                    "mallard_value": f"{statistics.median(m_vals):.{dec}f}",
                    "bat_value": f"{statistics.median(b_vals):.{dec}f}",
                    "statistic": f"{u:g}", "p_value": p,
                    "effect_measure": "Cliff's delta (mallard vs bat)",
                    "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
                    "mallard_pct_genes_in_bins": pct(in_bins[M], genes[M]),
                    "bat_pct_genes_in_bins": pct(in_bins[B], genes[B]),
                    "mallard_animal_pct_genes_in_bins": animal_share(recs[M]),
                    "bat_animal_pct_genes_in_bins": animal_share(recs[B]),
                    "note": f"per animal over its {contig_name} contigs >= 1.5 kb"
                            + (f"; {zero} animal(s) with no gene of the family, counted as 0" if zero else ""),
                })

    for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
        r["p_holm"] = p
    return rows, families


COLUMNS = ["comparison_id", "family_id", "family", "evidence", "identifiers", "comparison", "unit", "subset",
            "test", "mallard_n", "bat_n", "mallard_genes", "bat_genes", "mallard_summary", "bat_summary",
            "mallard_value", "bat_value", "statistic", "p_value", "p_holm", "effect_measure", "effect", "ci_low",
            "ci_high", "mallard_pct_genes_in_bins", "bat_pct_genes_in_bins", "mallard_animal_pct_genes_in_bins",
            "bat_animal_pct_genes_in_bins", "note"]


def write_rows(path, rows, st):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLUMNS)
        for r in rows:
            r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in COLUMNS])


def column_dictionary(settings, scope, holm_note):
    """(column, description) pairs; `holm_note` says which rows the Holm correction spans."""
    low, high = float(settings["load_low"]), float(settings["load_high"])
    name = SCOPES[scope]["contigs"]
    return [
    ("comparison_id", "Stable identifier: marker family and measure; the same id appears once per subset."),
    ("family_id", "Marker family identifier (contig_function_counts)."),
    ("family", "Marker family name."),
    ("evidence", "How genes are matched: `ko` = KEGG KO of the gene, `cazy_family` = its CAZy families "
                 "(subfamilies count for their family)."),
    ("identifiers", "The KOs or CAZy families of the family; a gene counts once per family."),
    ("comparison", "What is compared between mallards and Nathusius' bats, with the animal as the unit."),
    ("unit", f"genes/Mb: family genes per megabase of the animal's {name} contig sequence; copies "
             "per cell: family genes weighted by the mean read depth of their contig, divided by the animal's "
             "bacterial cell equivalents."),
    ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
               "equivalents (S1_samples.tsv cell_equivalents)."),
    ("test", "Mann-Whitney U, two-sided, with how the p was obtained (exact null distribution, or the "
             "tie-corrected normal approximation with a continuity correction); same implementation as S10."),
    ("mallard_n", "Mallards tested (every mallard of the subset; animals with no gene of the family count as 0)."),
    ("bat_n", "Nathusius' bats tested, on the same basis."),
    ("mallard_genes", f"Family genes on the {name} contigs of the tested mallards, summed."),
    ("bat_genes", "The same for the bats."),
    ("mallard_summary", "Median (min-max) of the per-animal values of the mallards."),
    ("bat_summary", "The same for the bats."),
    ("mallard_value", "Median of the per-animal values of the mallards."),
    ("bat_value", "The same for the bats."),
    ("statistic", "Mann-Whitney U of mallards against bats."),
    ("p_value", "Two-sided p of the test, uncorrected."),
    ("p_holm", f"Holm-Bonferroni adjusted p over every row of {holm_note}."),
    ("effect_measure", "Cliff's delta, oriented mallard against bat: above 0 means the mallards are higher."),
    ("effect", "Cliff's delta (the rank-biserial correlation, 2U/(n1 n2) - 1)."),
    ("ci_low", "Lower bound of Cliff's 95% consistent-variance interval for the delta."),
    ("ci_high", "Upper bound of the same interval."),
    ("mallard_pct_genes_in_bins", "% of the family's genes (summed over the tested mallards) that sit on a "
                                  "contig of a high- or medium-quality analysis bin. Descriptive, not tested; "
                                  "the same value on both measure rows of a family."),
    ("bat_pct_genes_in_bins", "The same for the bats."),
    ("mallard_animal_pct_genes_in_bins", "Median (min-max) of the per-animal % of the family's genes in bins, "
                                         "over mallards with at least one gene of the family [n = those "
                                         "animals]; NA when none has one."),
    ("bat_animal_pct_genes_in_bins", "The same for the bats."),
    ("note", "Contig scope, and the animals with no gene of the family."),
    ]


def write_dictionary(path, dictionary):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)


def main():
    args = sys.argv[1:]
    if len(args) != 3 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    st = load_statistics(args[1])
    out_dir = args[2].rstrip("/")

    rows, families = build_rows(settings, st, "bacteria")
    write_rows(f"{out_dir}/S10c_contig_marker_comparisons.tsv", rows, st)
    write_dictionary(f"{out_dir}/S10c_columns.tsv", column_dictionary(
        settings, "bacteria", "S10c (13 families x 2 measures x 3 subsets corrected together; S10 and S10b are "
                              "corrected separately)"))

    print(f"S10c: {len(rows)} rows, {len(families)} families, {len(subsets(settings))} subsets, "
          f"{settings['expected_animals'][M]} mallards, {settings['expected_animals'][B]} bats")


if __name__ == "__main__":
    main()
