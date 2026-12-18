"""Supplementary Table S10e: nitrogen recycling genes compared between mallards and Nathusius' bats.

The three nitrogen recycling routes of rule `nitrogen_recycling`, kept apart and never summed:
  uric_acid_oxidative   oxidative uric acid route (urate oxidase / hydroxylase to glyoxylate)
  uric_acid_anaerobic   reductive uric acid cluster (xanthine dehydrogenase + glycine reductase, the anaerobic
                        purinolytic route)
  urease                urease structural subunits and maturation proteins
The animal is the unit. For every animal and route, over its Kraken2-Bacteria contigs (>= 1.5 kb, the bacteria-only
scope of contig_function_annotation):
  genes/Mb          route genes per megabase of the animal's Kraken2-Bacteria contig sequence
  depth per cell    route genes weighted by the mean read depth of their contig (Stage 3c samtools coverage
                    `meandepth`), divided by the animal's bacterial cell equivalents (S1): copies per bacterial cell
A gene counts once per route however many of the route's KOs it carries. Animals with no gene of a route count as 0.
Mallards (group 1) against Nathusius' bats (group 2), Mann-Whitney U, two-sided; Holm-Bonferroni over every row of
S10e; Cliff's delta with Cliff's 95% consistent-variance interval. Three subsets: all animals, animals with at least
`load_low` and at least `load_high` bacterial cell equivalents.

Route KOs come from `nitrogen_recycling.routes` in config/config.yaml (the same settings, passed in by the rule), so
S10e cannot drift from the route definition. Depth per cell is not in any existing per-route table, so the script
reads the gene table and the coverage tables itself, with the same rules as contig_function_counts.py, and then
checks itself against both existing tables before writing anything:
  - genes_bacteria and genes_per_mb_bacteria of every animal and route equal
    results/nitrogen_recycling/genes_per_mb_by_animal.tsv;
  - for the `check_families` of contig_function_counts (urease = the urease route; uric_acid = the oxidative route
    without allantoicase), genes_bacteria and depth_weighted_per_cell_bacteria recomputed here equal
    results/contig_function_counts/counts_by_sample.tsv.

A positive Cliff's delta means the mallards are higher.

usage: supplement_s10e.py @<settings json> <supplement_s10.py> <supplement dir>
"""
import csv
import gzip
import importlib.util
import json
import statistics
import sys
from collections import defaultdict

M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
MEASURES = (
    ("genes_per_mb", "genes per megabase of Kraken2-Bacteria contig sequence", "genes/Mb", 3),
    ("depth_per_cell", "depth-weighted genes per bacterial cell equivalent on Kraken2-Bacteria contigs",
     "copies per cell", 4),
)


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def die(msg):
    sys.exit(f"S10e: {msg}")


def split_ids(field):
    return [x for x in field.replace(";", ",").split(",") if x]


def load_statistics(path):
    """supplement_s10.py as a module: mann_whitney, cliffs_delta_ci, holm, fmt, fmt_p, med_range."""
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def animal_values(settings):
    """Per-animal route values, after both cross-checks. Also used by supplement_s10g.py.

    Returns host_of, sample_of, load (cell equivalents), mb (Kraken2-Bacteria contig Mb), routes, labels,
    route_kos and values(run, ("route", route_id)) -> {genes, genes_per_mb, depth_per_cell}.
    """
    bacteria = settings["bacteria_domain"]

    # --- animals
    load, host_of, sample_of = {}, {}, {}
    for r in rd(settings["samples"]):
        if r["host"] not in HOSTS or r["group"] != "sample":
            continue
        host_of[r["run_accession"]] = r["host"]
        sample_of[r["run_accession"]] = r["sample_id"]
        load[r["run_accession"]] = float(r["cell_equivalents"])
    for h in HOSTS:
        got = sum(1 for v in host_of.values() if v == h)
        if got != settings["expected_animals"][h]:
            die(f"{h}: {got} animals, expected {settings['expected_animals'][h]}")
    if any(v <= 0 for v in load.values()):
        die("an animal has no cell equivalents; depth per cell is undefined")

    # --- routes (nitrogen_recycling settings) and the contig_function_counts families used as cross-checks
    routes = settings["routes"]
    if len(routes) != settings["expected_routes"]:
        die(f"{len(routes)} routes, expected {settings['expected_routes']}")
    labels = settings["route_labels"]
    route_kos = {}
    for rt in routes:
        if rt["route_id"] not in labels:
            die(f"route {rt['route_id']} has no label in supplement_s10e.route_labels")
        route_kos[rt["route_id"]] = {k for step in rt["steps"] for k in step["kos"]}
    check_kos = {}
    for r in rd(settings["counts"]):
        if r["family_id"] in settings["check_families"] and r["family_id"] not in check_kos:
            if r["evidence"] != "ko":
                die(f"check family {r['family_id']} is not KO-based")
            check_kos[r["family_id"]] = set(split_ids(r["identifiers"]))
    if set(check_kos) != set(settings["check_families"]):
        die(f"check families missing from the counts table: {sorted(set(settings['check_families']) - set(check_kos))}")
    sets = {**{("route", k): v for k, v in route_kos.items()}, **{("check", k): v for k, v in check_kos.items()}}

    # --- one pass over the gene table: Kraken2-Bacteria genes of each set, per contig
    hits = defaultdict(lambda: defaultdict(int))  # (run, contig) -> set key -> genes
    seen = set()
    for r in rd(settings["genes"]):
        run = r["run_accession"]
        if run not in host_of:
            continue
        seen.add(run)
        if r["domain"] != bacteria or not r["gene"]:
            continue
        toks = set(split_ids(r["kegg_ko"]))
        if not toks:
            continue
        for key, kos in sets.items():
            if toks & kos:
                hits[(run, r["contig"])][key] += 1
    if seen != set(host_of):
        die(f"gene table covers {len(seen)} of the {len(host_of)} animals")

    # --- per-megabase denominator (gene-less contigs included) and contig depth
    mb = {}
    for r in rd(settings["summary"]):
        if r["run_accession"] in host_of:
            mb[r["run_accession"]] = int(r["contig_bp_bacteria"]) / 1e6
    if set(mb) != set(host_of):
        die(f"{settings['summary']} covers {len(mb)} of the {len(host_of)} animals")
    depth = {}
    for run in sorted(host_of):
        want = {c for (rr, c) in hits if rr == run}
        if not want:
            continue
        for r in rd(f"{settings['assembly_dir']}/{run}/map/coverage.tsv.gz"):
            if r["#rname"] in want:
                depth[(run, r["#rname"])] = float(r["meandepth"])
        absent = want - {c for (rr, c) in depth if rr == run}
        if absent:
            die(f"{run}: {len(absent)} contigs with route genes have no coverage row")

    acc = defaultdict(lambda: {"genes": 0, "depth": 0.0})  # (run, set key) -> sums
    for (run, contig), per in hits.items():
        d = depth[(run, contig)]
        for key, n in per.items():
            acc[(run, key)]["genes"] += n
            acc[(run, key)]["depth"] += n * d

    def values(run, key):
        a = acc.get((run, key), {"genes": 0, "depth": 0.0})
        return {"genes": a["genes"], "genes_per_mb": a["genes"] / mb[run] if mb[run] else 0.0,
                "depth_per_cell": a["depth"] / load[run]}

    # --- cross-check 1: route genes and genes/Mb against nitrogen_recycling
    checked = 0
    for r in rd(settings["route_table"]):
        run, rid = r["run_accession"], r["route_id"]
        if run not in host_of:
            continue
        v = values(run, ("route", rid))
        if int(r["genes_bacteria"]) != v["genes"] or r["genes_per_mb_bacteria"] != f"{v['genes_per_mb']:.3f}":
            die(f"{run} {rid}: {v['genes']} genes ({v['genes_per_mb']:.3f}/Mb) here, "
                f"{r['genes_bacteria']} ({r['genes_per_mb_bacteria']}/Mb) in {settings['route_table']}")
        checked += 1
    if checked != len(host_of) * len(routes):
        die(f"{checked} animal x route rows in {settings['route_table']}, expected {len(host_of) * len(routes)}")
    # --- cross-check 2: families of contig_function_counts, genes and depth per cell
    for r in rd(settings["counts"]):
        run, fid = r["run_accession"], r["family_id"]
        if run not in host_of or fid not in check_kos:
            continue
        v = values(run, ("check", fid))
        if int(r["genes_bacteria"]) != v["genes"] or \
                abs(float(r["depth_weighted_per_cell_bacteria"]) - v["depth_per_cell"]) > 5e-6:
            die(f"{run} {fid}: {v['genes']} genes / {v['depth_per_cell']:.6f} per cell here, "
                f"{r['genes_bacteria']} / {r['depth_weighted_per_cell_bacteria']} in {settings['counts']}")
    print(f"S10e: cross-checks passed ({checked} route rows; families {', '.join(sorted(check_kos))})")
    return host_of, sample_of, load, mb, routes, labels, route_kos, values


def main():
    args = sys.argv[1:]
    if len(args) != 3 or not args[0].startswith("@"):
        sys.exit(__doc__)
    settings = json.load(open(args[0][1:]))
    st = load_statistics(args[1])
    out_dir = args[2].rstrip("/")

    low, high = float(settings["load_low"]), float(settings["load_high"])
    subsets = [("all animals", 0.0),
               (f"cell equivalents >= {low:g}", low),
               (f"cell equivalents >= {high:g}", high)]
    host_of, sample_of, load, mb, routes, labels, route_kos, values = animal_values(settings)

    # --- per-animal values (also written out, so every test can be redone by hand)
    per_animal_cols = ["run_accession", "sample_id", "host", "cell_equivalents", "contig_mb_bacteria", "route_id",
                       "route", "genes_bacteria", "genes_per_mb_bacteria", "depth_weighted_per_cell_bacteria"]
    with open(f"{out_dir}/S10e_per_animal.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(per_animal_cols)
        for h in HOSTS:
            for run in sorted((r for r in host_of if host_of[r] == h), key=lambda r: sample_of[r]):
                for rt in routes:
                    v = values(run, ("route", rt["route_id"]))
                    w.writerow([run, sample_of[run], h, f"{load[run]:g}", f"{mb[run]:.3f}", rt["route_id"],
                                labels[rt["route_id"]], v["genes"], f"{v['genes_per_mb']:.3f}",
                                f"{v['depth_per_cell']:.6f}"])

    rows = []
    for subset, floor in subsets:
        runs = {h: sorted(r for r, hh in host_of.items() if hh == h and load[r] >= floor) for h in HOSTS}
        for rt in routes:
            rid = rt["route_id"]
            recs = {h: [values(r, ("route", rid)) for r in runs[h]] for h in HOSTS}
            for key, label, unit, dec in MEASURES:
                m_vals = [x[key] for x in recs[M]]
                b_vals = [x[key] for x in recs[B]]
                u, p, how = st.mann_whitney(m_vals, b_vals)
                d, lo, hi = st.cliffs_delta_ci(m_vals, b_vals)
                zero = sum(1 for x in recs[M] + recs[B] if x["genes"] == 0)
                rows.append({
                    "comparison_id": f"{rid}_{key}", "route_id": rid, "route": labels[rid],
                    "route_definition": rt["name"],
                    "kos": ";".join(sorted(route_kos[rid])),
                    "comparison": f"{labels[rid]}: {label}", "unit": unit, "subset": subset,
                    "test": f"Mann-Whitney U, two-sided ({how})",
                    "mallard_n": len(m_vals), "bat_n": len(b_vals),
                    "mallard_with_genes": sum(1 for x in recs[M] if x["genes"]),
                    "bat_with_genes": sum(1 for x in recs[B] if x["genes"]),
                    "mallard_genes": sum(x["genes"] for x in recs[M]),
                    "bat_genes": sum(x["genes"] for x in recs[B]),
                    "mallard_summary": st.med_range(m_vals, dec), "bat_summary": st.med_range(b_vals, dec),
                    "mallard_value": f"{statistics.median(m_vals):.{dec}f}",
                    "bat_value": f"{statistics.median(b_vals):.{dec}f}",
                    "statistic": f"{u:g}", "p_value": p,
                    "effect_measure": "Cliff's delta (mallard vs bat)",
                    "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
                    "note": "per animal over its Kraken2-Bacteria contigs >= 1.5 kb"
                            + (f"; {zero} animal(s) with no gene of the route, counted as 0" if zero else ""),
                })

    for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
        r["p_holm"] = p

    cols = ["comparison_id", "route_id", "route", "route_definition", "kos", "comparison", "unit", "subset", "test",
            "mallard_n", "bat_n", "mallard_with_genes", "bat_with_genes", "mallard_genes", "bat_genes",
            "mallard_summary", "bat_summary", "mallard_value", "bat_value", "statistic", "p_value", "p_holm",
            "effect_measure", "effect", "ci_low", "ci_high", "note"]
    with open(f"{out_dir}/S10e_nitrogen_recycling_comparisons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
            w.writerow([r[c] for c in cols])

    n_rows = len(rows)
    dictionary = [
        ("comparison_id", "Stable identifier: route and measure; the same id appears once per subset."),
        ("route_id", "Route identifier of rule nitrogen_recycling (config nitrogen_recycling.routes)."),
        ("route", "Route as named in S10e: oxidative uric acid route, reductive uric acid cluster (the anaerobic "
                  "purinolytic route: xanthine dehydrogenase and the glycine reductase complex), urease."),
        ("route_definition", "Route name in the nitrogen_recycling settings."),
        ("kos", "KEGG KOs of the route; a gene counts once per route however many of them it carries."),
        ("comparison", "What is compared between mallards and Nathusius' bats, with the animal as the unit."),
        ("unit", "genes/Mb: route genes per megabase of the animal's Kraken2-Bacteria contig sequence; copies per "
                 "cell: route genes weighted by the mean read depth of their contig, divided by the animal's "
                 "bacterial cell equivalents."),
        ("subset", f"Sensitivity subset: all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                   "equivalents (S1_samples.tsv cell_equivalents)."),
        ("test", "Mann-Whitney U, two-sided, with how the p was obtained (exact null distribution, or the "
                 "tie-corrected normal approximation with a continuity correction); same implementation as S10."),
        ("mallard_n", "Mallards tested (every mallard of the subset; animals with no gene of the route count as 0)."),
        ("bat_n", "Nathusius' bats tested, on the same basis."),
        ("mallard_with_genes", "Tested mallards with at least one gene of the route. Descriptive, not tested."),
        ("bat_with_genes", "The same for the bats."),
        ("mallard_genes", "Route genes on the Kraken2-Bacteria contigs of the tested mallards, summed."),
        ("bat_genes", "The same for the bats."),
        ("mallard_summary", "Median (min-max) of the per-animal values of the mallards."),
        ("bat_summary", "The same for the bats."),
        ("mallard_value", "Median of the per-animal values of the mallards."),
        ("bat_value", "The same for the bats."),
        ("statistic", "Mann-Whitney U of mallards against bats."),
        ("p_value", "Two-sided p of the test, uncorrected."),
        ("p_holm", f"Holm-Bonferroni adjusted p over every row of S10e ({len(routes)} routes x {len(MEASURES)} "
                   f"measures x {len(subsets)} subsets = {n_rows} rows corrected together; S10 to S10d are "
                   "corrected separately)."),
        ("effect_measure", "Cliff's delta, oriented mallard against bat: above 0 means the mallards are higher."),
        ("effect", "Cliff's delta (the rank-biserial correlation, 2U/(n1 n2) - 1)."),
        ("ci_low", "Lower bound of Cliff's 95% consistent-variance interval for the delta."),
        ("ci_high", "Upper bound of the same interval."),
        ("note", "Contig scope, and the animals with no gene of the route."),
    ]
    with open(f"{out_dir}/S10e_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "description"])
        w.writerows(dictionary)
        w.writerow(["S10e_per_animal.tsv", "One row per animal and route: the per-animal values every S10e test "
                    "is run on (genes, genes per Mb and depth-weighted genes per cell on Kraken2-Bacteria contigs)."])

    print(f"S10e: {n_rows} rows, {len(routes)} routes, {len(subsets)} subsets, "
          f"{settings['expected_animals'][M]} mallards, {settings['expected_animals'][B]} bats")


if __name__ == "__main__":
    main()
