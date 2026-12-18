"""Uric acid and urea nitrogen recycling genes per animal and per bin (rule `nitrogen_recycling`).

usage: nitrogen_recycling.py SETTINGS_JSON S1 GENES_TSV_GZ SUMMARY KO_COUNTS BIN_FUNCTION
                             OUT_ANIMAL OUT_STEPS OUT_BINS OUT_GENERA

Two sources, neither recomputed:

- the contig side is the gene table of `contig_function_annotation` (one row per predicted protein of the
  contigs >= 1.5 kb kept by the bacteria-only filter, with its contig, length, Kraken2 domain and KO list), with
  the per-megabase denominators taken from summary_by_sample.tsv of the same rule rather than from the gene table,
  because a kept contig on which pyrodigal called no gene has no row there;
- the bin side is results/funcgen/ko_counts.tsv (genes per KO per Stage 3m analysis bin), restricted to the
  bacterial analysis bins of results/bin_function_table (509 of the 517 analysis bins: 2 are Archaea and 6 are
  dropped for insufficient annotation evidence).

Three routes, defined KO by KO in config/config.yaml and split into named steps:

  uric_acid_oxidative   urate oxidase / urate hydroxylase to glyoxylate (HIU, OHCU, allantoin, allantoate,
                        ureidoglycolate), the aerobic route;
  uric_acid_anaerobic   uric acid to xanthine (xanthine dehydrogenase, which is reversible and also runs
                        xanthine -> urate) and the glycine reductase complex that makes acetate, the short-chain
                        fatty acid end of the purinolytic route;
  urease                urea to ammonia: the three structural subunits and the four maturation proteins.

A gene counts once per route no matter how many of the route's KOs it carries, and once per step. The same gene
can count for two routes if it carries KOs of both; no route shares a KO with another in the shipped config and
the script refuses a config where one does.

Contig scopes are the pair used throughout the contig tables: `all` = every kept contig (Kraken2 bacteria +
unclassified) and the `_bacteria` columns = the Kraken2-Bacteria contigs only.

A bin *carries* a route when at least one gene of the route is annotated in it; `multi_step` is the stricter call
of at least `min_steps_multi` distinct steps, which is what separates a genuine pathway from a single promiscuous
hit. Both are reported, never merged. The genus table ranks genera by carrying bins, ties broken by genes and then
by name, and adds `all_hosts` beside the four host groups.
"""

import collections
import csv
import gzip
import json
import sys


def read_tsv(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def split_ids(field):
    return [x for x in field.replace(";", ",").split(",") if x]


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main(settings, s1_path, genes_path, summary_path, ko_counts_path, bin_function_path,
         out_animal, out_steps, out_bins, out_genera):
    cfg = json.loads(settings)
    runs = list(cfg["runs"])
    run_set = set(runs)
    routes = cfg["routes"]
    domains = set(cfg["domains"])
    bacteria_domain = cfg["bacteria_domain"]
    top_n = int(cfg["top_genera"])
    min_steps_multi = int(cfg["min_steps_multi"])
    no_genus = cfg["unclassified_genus"]

    # ---------- KO -> route / step, with the no-shared-KO check
    ko_route = collections.defaultdict(list)   # ko -> [route_id]
    ko_step = collections.defaultdict(list)    # ko -> [(route_id, step_id)]
    route_kos, step_kos, steps_of = {}, {}, {}
    for rt in routes:
        rid = rt["route_id"]
        if rid in route_kos:
            sys.exit(f"duplicate route_id {rid}")
        kos = []
        steps_of[rid] = [s["step_id"] for s in rt["steps"]]
        for st in rt["steps"]:
            step_kos[(rid, st["step_id"])] = list(st["kos"])
            for ko in st["kos"]:
                ko_step[ko].append((rid, st["step_id"]))
                if rid not in ko_route[ko]:
                    ko_route[ko].append(rid)
                kos.append(ko)
        route_kos[rid] = sorted(set(kos))
    shared = sorted(ko for ko, rids in ko_route.items() if len(rids) > 1)
    if shared:
        sys.exit(f"KOs listed under more than one route: {shared}")

    with open(s1_path) as fh:
        s1 = {r["run_accession"]: r for r in csv.DictReader(fh, delimiter="\t") if r["run_accession"] in run_set}
    missing = run_set - set(s1)
    if missing:
        sys.exit(f"S1 is missing {len(missing)} of the binned runs: {sorted(missing)[:3]}")

    # ---------- the 509 bacterial analysis bins, and host -> host_group from the same table
    bins, host_group_of = {}, {}
    for r in read_tsv(bin_function_path):
        if r["gtdb_domain"] != "Bacteria":
            continue
        bins[r["bin_id"]] = r
        host_group_of.setdefault(r["host"], r["host_group"])
    if len(bins) != int(cfg["n_bins"]):
        sys.exit(f"expected {cfg['n_bins']} bacterial analysis bins, found {len(bins)}")

    # ---------- contig side: one pass over the gene table
    scopes_all = ("all", "bacteria")
    route_genes = collections.Counter()   # (run, scope, route_id) -> genes
    step_genes = collections.Counter()    # (run, scope, route_id, step_id) -> genes
    seen_runs = set()
    for r in read_tsv(genes_path):
        run = r["run_accession"]
        if run not in run_set:
            continue
        seen_runs.add(run)
        domain = r["domain"]
        if domain not in domains:
            sys.exit(f"{run} {r['contig']}: domain {domain} outside the kept set {sorted(domains)}")
        if not r["gene"]:
            continue
        toks = split_ids(r["kegg_ko"])
        if not toks:
            continue
        hit_routes, hit_steps = set(), set()
        for ko in toks:
            for rid in ko_route.get(ko, ()):
                hit_routes.add(rid)
            for pair in ko_step.get(ko, ()):
                hit_steps.add(pair)
        if not hit_routes:
            continue
        scopes = scopes_all if domain == bacteria_domain else ("all",)
        for s in scopes:
            for rid in hit_routes:
                route_genes[(run, s, rid)] += 1
            for rid, sid in hit_steps:
                step_genes[(run, s, rid, sid)] += 1
    if seen_runs != run_set:
        sys.exit(f"gene table covers {len(seen_runs)} runs, expected {len(run_set)}")

    # ---------- per-megabase denominators of the annotation rule (gene-less contigs included)
    scope_bp = {"all": "contig_bp", "bacteria": "contig_bp_bacteria"}
    bp = {}
    for r in read_tsv(summary_path):
        if r["run_accession"] in run_set:
            for scope, col in scope_bp.items():
                bp[(r["run_accession"], scope)] = int(r[col])
    if len(bp) != 2 * len(runs):
        sys.exit(f"{summary_path} covers {len(bp) // 2} of the {len(runs)} runs")

    def mb(n):
        return f"{n / 1e6:.3f}"

    def rate(n, bases):
        return f"{n / bases * 1e6:.3f}" if bases else "NA"

    animal_rows, step_rows = [], []
    for run in runs:
        s = s1[run]
        host = s["host"]
        hg = host_group_of.get(host, "")
        for rt in routes:
            rid = rt["route_id"]
            vals = []
            for scope in scopes_all:
                n = route_genes[(run, scope, rid)]
                vals += [n, mb(bp[(run, scope)]), rate(n, bp[(run, scope)])]
            animal_rows.append([run, s["sample_id"], host, hg, rid, rt["name"],
                                len(route_kos[rid]), ";".join(route_kos[rid]), *vals])
            for st in rt["steps"]:
                sid = st["step_id"]
                svals = []
                for scope in scopes_all:
                    n = step_genes[(run, scope, rid, sid)]
                    svals += [n, rate(n, bp[(run, scope)])]
                step_rows.append([run, s["sample_id"], host, hg, rid, rt["name"], sid, st["name"],
                                  ";".join(step_kos[(rid, sid)]), *svals])

    write_tsv(out_animal,
              ["run_accession", "sample_id", "host", "host_group", "route_id", "route", "kos", "ko_list",
               "genes", "contig_mb", "genes_per_mb",
               "genes_bacteria", "contig_mb_bacteria", "genes_per_mb_bacteria"],
              animal_rows)
    write_tsv(out_steps,
              ["run_accession", "sample_id", "host", "host_group", "route_id", "route", "step_id", "step",
               "ko_list", "genes", "genes_per_mb", "genes_bacteria", "genes_per_mb_bacteria"],
              step_rows)

    # ---------- bin side: genes per route per bacterial analysis bin
    bin_route_genes = collections.Counter()                   # (bin_id, route_id) -> genes
    bin_route_steps = collections.defaultdict(set)            # (bin_id, route_id) -> {step_id}
    for r in read_tsv(ko_counts_path):
        bid = r["bin_id"]
        if bid not in bins:
            continue
        ko = r["ko"]
        if ko not in ko_route:
            continue
        n = int(r["genes"])
        for rid in ko_route[ko]:
            bin_route_genes[(bid, rid)] += n
        for rid, sid in ko_step[ko]:
            bin_route_steps[(bid, rid)].add(sid)

    bin_rows = []
    for bid in sorted(bins):
        b = bins[bid]
        for rt in routes:
            rid = rt["route_id"]
            n = bin_route_genes[(bid, rid)]
            nsteps = len(bin_route_steps[(bid, rid)])
            bin_rows.append([bid, b["host_group"], b["quality"], b["gtdb_genus"] or "", b["gtdb_species"] or "",
                             rid, rt["name"], n, nsteps, len(steps_of[rid]),
                             ";".join(sorted(bin_route_steps[(bid, rid)])),
                             "yes" if n else "no", "yes" if nsteps >= min_steps_multi else "no"])
    write_tsv(out_bins,
              ["bin_id", "host_group", "quality", "gtdb_genus", "gtdb_species", "route_id", "route",
               "genes", "steps_present", "steps_total", "step_list", "carries", "multi_step"],
              bin_rows)

    # ---------- the commonest genera carrying each route, per host group and over all hosts
    groups = sorted({b["host_group"] for b in bins.values()})
    bins_in_group = collections.Counter(b["host_group"] for b in bins.values())
    bins_in_group["all_hosts"] = len(bins)
    genus_bins = collections.Counter()   # (group, route_id, genus) -> carrying bins
    genus_genes = collections.Counter()  # (group, route_id, genus) -> genes
    genus_multi = collections.Counter()  # (group, route_id, genus) -> multi-step bins
    genus_total = collections.Counter()  # (group, genus) -> bins of that genus in the group
    for bid, b in bins.items():
        genus = b["gtdb_genus"] or no_genus
        for g in (b["host_group"], "all_hosts"):
            genus_total[(g, genus)] += 1
        for rt in routes:
            rid = rt["route_id"]
            n = bin_route_genes[(bid, rid)]
            if not n:
                continue
            multi = len(bin_route_steps[(bid, rid)]) >= min_steps_multi
            for g in (b["host_group"], "all_hosts"):
                genus_bins[(g, rid, genus)] += 1
                genus_genes[(g, rid, genus)] += n
                genus_multi[(g, rid, genus)] += 1 if multi else 0

    genera_rows = []
    for g in groups + ["all_hosts"]:
        for rt in routes:
            rid = rt["route_id"]
            cand = [(genus, genus_bins[(g, rid, genus)]) for (gg, rr, genus) in genus_bins if gg == g and rr == rid]
            cand = sorted(set(cand), key=lambda x: (-x[1], -genus_genes[(g, rid, x[0])], x[0]))
            carrying_bins = sum(n for _, n in cand)
            for rank, (genus, n) in enumerate(cand[:top_n], start=1):
                genera_rows.append([g, bins_in_group[g], rid, rt["name"], carrying_bins, rank, genus,
                                    genus_total[(g, genus)], n,
                                    f"{100 * n / genus_total[(g, genus)]:.1f}",
                                    f"{100 * n / bins_in_group[g]:.2f}",
                                    genus_multi[(g, rid, genus)], genus_genes[(g, rid, genus)]])
    write_tsv(out_genera,
              ["host_group", "bins_in_group", "route_id", "route", "bins_carrying_route", "rank", "gtdb_genus",
               "bins_of_genus", "bins_carrying", "pct_of_genus_bins", "pct_of_group_bins",
               "bins_multi_step", "genes"],
              genera_rows)

    print(f"{len(runs)} animals x {len(routes)} routes, {len(step_rows)} step rows, {len(bins)} bacterial bins, "
          f"{len(genera_rows)} genus rows", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 11:
        sys.exit(__doc__)
    main(*sys.argv[1:])
