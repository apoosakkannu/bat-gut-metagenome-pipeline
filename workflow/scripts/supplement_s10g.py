"""Supplementary Table S10g: nitrogen recycling genes compared between mallards and Nathusius' bats, with the
reductive uric acid route taken from the homology + synteny cluster call of rule uric_acid_cluster.

Measures, per animal, over its Kraken2-Bacteria contigs (>= 1.5 kb):
  reductive uric acid cluster   clusters per Mb and cluster genes per Mb
                                (results/uric_acid_cluster/clusters_per_mb_by_animal.tsv, `*_bacteria` columns)
  oxidative uric acid route     genes per Mb and depth-weighted genes per cell equivalent, as in S10e
  urease                        genes per Mb and depth-weighted genes per cell equivalent, as in S10e
The oxidative and urease values are computed by supplement_s10e.animal_values with the S10e settings, so they are
the S10e per-animal values themselves (with both S10e cross-checks). The S10e KO route `uric_acid_anaerobic` is
replaced by the cluster call here. The per-Mb denominator of the cluster measures is the same Kraken2-Bacteria contig
sequence (summary_by_sample `contig_bp_bacteria`); the script stops unless the cluster table's contig_mb_bacteria
and its rounded per-Mb figures agree with it.

Mallards (group 1) against Nathusius' bats (group 2), Mann-Whitney U, two-sided; Holm-Bonferroni over every row of
S10g; Cliff's delta with Cliff's 95% consistent-variance interval (statistics from supplement_s10.py). Three subsets:
all animals, at least `load_low` and at least `load_high` bacterial cell equivalents. A positive delta means the
mallards are higher.

usage: supplement_s10g.py @<settings json> <supplement_s10.py> <supplement_s10e.py> <supplement dir>
"""
import csv
import importlib.util
import json
import statistics
import sys


def die(msg):
    sys.exit(f"S10g: {msg}")


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    args = sys.argv[1:]
    if len(args) != 4 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    st = load_module("supplement_s10", args[1])
    s10e = load_module("supplement_s10e", args[2])
    out_dir = args[3].rstrip("/")
    M, B, HOSTS = s10e.M, s10e.B, s10e.HOSTS

    low, high = float(settings["load_low"]), float(settings["load_high"])
    subsets = [("all animals", 0.0),
               (f"cell equivalents >= {low:g}", low),
               (f"cell equivalents >= {high:g}", high)]

    host_of, sample_of, load, mb, routes, labels, route_kos, values = s10e.animal_values(settings)
    route_by_id = {rt["route_id"]: rt for rt in routes}
    for rid in settings["s10e_routes"]:
        if rid not in route_by_id:
            die(f"route {rid} is not in nitrogen_recycling.routes")

    # --- reductive uric acid cluster, per animal, on the same Kraken2-Bacteria denominator
    cluster = {}
    for r in s10e.rd(settings["cluster_table"]):
        run = r["run_accession"]
        if run not in host_of:
            continue
        if r["host"] != host_of[run]:
            die(f"{run}: host {r['host']} in the cluster table, {host_of[run]} in S1")
        if abs(float(r["contig_mb_bacteria"]) - mb[run]) > 0.0005:
            die(f"{run}: contig_mb_bacteria {r['contig_mb_bacteria']} in the cluster table, {mb[run]:.3f} here")
        c, g = int(r["clusters_bacteria"]), int(r["cluster_genes_bacteria"])
        for n, col in ((c, "clusters_per_mb_bacteria"), (g, "cluster_genes_per_mb_bacteria")):
            mine = n / mb[run] if mb[run] else 0.0
            if f"{mine:.3f}" != r[col]:
                die(f"{run}: {col} {r[col]} in the cluster table, {mine:.3f} here")
        cluster[run] = {"clusters": c, "cluster_genes": g}
    if set(cluster) != set(host_of):
        die(f"cluster table covers {len(cluster)} of the {len(host_of)} animals")
    print(f"S10g: cluster table agrees with the Kraken2-Bacteria contig totals for {len(cluster)} animals")

    cl = settings["cluster"]
    cluster_definition = (f"protein homology to {cl['reference_proteins']} UniProt reference proteins in "
                          f"{cl['families']} families (E. coli K-12 b2869-b2888, C. difficile 630 "
                          f"CD630_20690-CD630_20920 and CD630_20990-CD630_21010) plus synteny: at least "
                          f"{cl['min_genes']} hit genes within {cl['window_bp']:,} bp on one contig, not xanthine "
                          "dehydrogenase subunits alone (rule uric_acid_cluster)")

    # (measure id, route id, route, definition, comparison label, unit, decimals, value(run) -> (count, value))
    def per_mb(key):
        return lambda run: (cluster[run][key], cluster[run][key] / mb[run] if mb[run] else 0.0)

    def route_measure(rid, key):
        return lambda run: (values(run, ("route", rid))["genes"], values(run, ("route", rid))[key])

    measures = [
        ("reductive_cluster_clusters_per_mb", "reductive_uric_acid_cluster", settings["cluster_label"],
         cluster_definition, "clusters per megabase of Kraken2-Bacteria contig sequence", "clusters/Mb",
         "clusters", 4, per_mb("clusters")),
        ("reductive_cluster_genes_per_mb", "reductive_uric_acid_cluster", settings["cluster_label"],
         cluster_definition, "cluster genes per megabase of Kraken2-Bacteria contig sequence", "cluster genes/Mb",
         "cluster genes", 3, per_mb("cluster_genes")),
    ]
    for rid in settings["s10e_routes"]:
        definition = f"{route_by_id[rid]['name']}; KOs {';'.join(sorted(route_kos[rid]))}"
        for key, label, unit, dec in s10e.MEASURES:
            measures.append((f"{rid}_{key}", rid, labels[rid], definition, label, unit, "route genes", dec,
                             route_measure(rid, key)))

    # --- per-animal values
    with open(f"{out_dir}/S10g_per_animal.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "sample_id", "host", "cell_equivalents", "contig_mb_bacteria", "comparison_id",
                    "route", "unit", "counted", "count", "value"])
        for h in HOSTS:
            for run in sorted((r for r in host_of if host_of[r] == h), key=lambda r: sample_of[r]):
                for mid, _rid, route, _d, _l, unit, counted, dec, fn in measures:
                    n, v = fn(run)
                    w.writerow([run, sample_of[run], h, f"{load[run]:g}", f"{mb[run]:.3f}", mid, route, unit,
                                counted, n, f"{v:.{dec + 2}f}"])

    rows = []
    for subset, floor in subsets:
        runs = {h: sorted(r for r, hh in host_of.items() if hh == h and load[r] >= floor) for h in HOSTS}
        for mid, rid, route, definition, label, unit, counted, dec, fn in measures:
            recs = {h: [fn(r) for r in runs[h]] for h in HOSTS}
            m_vals = [v for _, v in recs[M]]
            b_vals = [v for _, v in recs[B]]
            u, p, how = st.mann_whitney(m_vals, b_vals)
            d, lo, hi = st.cliffs_delta_ci(m_vals, b_vals)
            zero = sum(1 for n, _ in recs[M] + recs[B] if n == 0)
            rows.append({
                "comparison_id": mid, "route_id": rid, "route": route, "definition": definition,
                "comparison": f"{route}: {label}", "unit": unit, "subset": subset,
                "test": f"Mann-Whitney U, two-sided ({how})",
                "mallard_n": len(m_vals), "bat_n": len(b_vals), "counted": counted,
                "mallard_with_any": sum(1 for n, _ in recs[M] if n),
                "bat_with_any": sum(1 for n, _ in recs[B] if n),
                "mallard_count": sum(n for n, _ in recs[M]), "bat_count": sum(n for n, _ in recs[B]),
                "mallard_summary": st.med_range(m_vals, dec), "bat_summary": st.med_range(b_vals, dec),
                "mallard_value": f"{statistics.median(m_vals):.{dec}f}",
                "bat_value": f"{statistics.median(b_vals):.{dec}f}",
                "statistic": f"{u:g}", "p_value": p,
                "effect_measure": "Cliff's delta (mallard vs bat)",
                "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
                "note": "per animal over its Kraken2-Bacteria contigs >= 1.5 kb"
                        + (f"; {zero} animal(s) with no {counted}, counted as 0" if zero else ""),
            })
    for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
        r["p_holm"] = p

    cols = ["comparison_id", "route_id", "route", "definition", "comparison", "unit", "subset", "test",
            "mallard_n", "bat_n", "counted", "mallard_with_any", "bat_with_any", "mallard_count", "bat_count",
            "mallard_summary", "bat_summary", "mallard_value", "bat_value", "statistic", "p_value", "p_holm",
            "effect_measure", "effect", "ci_low", "ci_high", "note"]
    with open(f"{out_dir}/S10g_nitrogen_recycling_cluster_comparisons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in cols])

    n_rows = len(rows)
    dictionary = [
        ("comparison_id", "Stable identifier: route and measure; the same id appears once per subset."),
        ("route_id", "reductive_uric_acid_cluster (rule uric_acid_cluster), or the route identifier of rule "
                     "nitrogen_recycling for the oxidative uric acid route and urease."),
        ("route", "Reductive uric acid cluster, oxidative uric acid route, or urease."),
        ("definition", "How the route is detected: the homology + synteny cluster call for the reductive cluster; "
                       "the nitrogen_recycling route name and its KEGG KOs for the other two (a gene counts once "
                       "per route however many of the KOs it carries)."),
        ("comparison", "What is compared between mallards and Nathusius' bats, with the animal as the unit."),
        ("unit", "clusters/Mb and cluster genes/Mb: reductive uric acid clusters, or genes inside them, per "
                 "megabase of the animal's Kraken2-Bacteria contig sequence; genes/Mb: route genes per megabase of "
                 "the same sequence; copies per cell: route genes weighted by the mean read depth of their contig, "
                 "divided by the animal's bacterial cell equivalents (as in S10e)."),
        ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                   "equivalents (S1_samples.tsv cell_equivalents)."),
        ("test", "Mann-Whitney U, two-sided, with how the p was obtained (exact null distribution, or the "
                 "tie-corrected normal approximation with a continuity correction); same implementation as S10."),
        ("mallard_n", "Mallards tested (every mallard of the subset; animals with none count as 0)."),
        ("bat_n", "Nathusius' bats tested, on the same basis."),
        ("counted", "What mallard_with_any / bat_with_any and mallard_count / bat_count count: clusters, cluster "
                    "genes or route genes."),
        ("mallard_with_any", "Tested mallards with at least one of what is counted. Descriptive, not tested."),
        ("bat_with_any", "The same for the bats."),
        ("mallard_count", "What is counted, on the Kraken2-Bacteria contigs of the tested mallards, summed."),
        ("bat_count", "The same for the bats."),
        ("mallard_summary", "Median (min-max) of the per-animal values of the mallards."),
        ("bat_summary", "The same for the bats."),
        ("mallard_value", "Median of the per-animal values of the mallards."),
        ("bat_value", "The same for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats."),
        ("p_value", "Two-sided p of the test, uncorrected."),
        ("p_holm", f"Holm-Bonferroni adjusted p over every row of S10g ({len(measures)} measures x {len(subsets)} "
                   f"subsets = {n_rows} rows corrected together; S10 to S10f are corrected separately)."),
        ("effect_measure", "Cliff's delta, oriented mallard against bat: above 0 means the mallards are higher."),
        ("effect", "Cliff's delta (the rank-biserial correlation, 2U/(n1 n2) - 1)."),
        ("ci_low", "Lower bound of Cliff's 95% consistent-variance interval for the delta."),
        ("ci_high", "Upper bound of the same interval."),
        ("note", "Contig scope, and the animals with none of what is counted."),
    ]
    with open(f"{out_dir}/S10g_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)
        w.writerow(["S10g_per_animal.tsv", "One row per animal and measure: the per-animal values every S10g test is "
                    "run on (count = clusters, cluster genes or route genes; value in the row's unit)."])

    print(f"S10g: {n_rows} rows, {len(measures)} measures, {len(subsets)} subsets, "
          f"{sum(1 for h in host_of.values() if h == M)} mallards, {sum(1 for h in host_of.values() if h == B)} bats")


if __name__ == "__main__":
    main()
