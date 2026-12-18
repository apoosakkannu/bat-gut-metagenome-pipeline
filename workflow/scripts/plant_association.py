"""Plant-association functions per animal, by host, mallard against bat, Blank2 and bin genera (rule `plant_association`).

usage: plant_association.py @<settings json> <supplement_s10.py> <output dir>

Existing eggNOG KO and CAZy calls only; nothing is searched again. The function list (function, evidence,
identifiers, reason) is the `plant_association.functions` block of config/config.yaml. A gene counts once per
function however many of its identifiers match; a CAZy family also matches its subfamilies (GH13_31 for GH13).
A function with evidence `none` is listed in the definitions table and not counted.

Animals: the gene table of `contig_function_annotation` (proteins of the contigs >= 1.5 kb of the bacteria-only
filter; Kraken2 eukaryotic, archaeal and viral contigs are already out). Main scope = Kraken2-Bacteria contigs,
sensitivity scope = the unclassified contigs. Per animal and function:
  genes            genes of the function on the scope's contigs
  genes_per_mb     genes / megabases of the scope's contig sequence (summary_by_sample.tsv, which also counts the
                   kept contigs on which no gene was called)
  contigs          contigs of the scope carrying at least one gene of the function
  contigs_per_mb   contigs / the same megabases
Flags: `blank_like` = listed in blank_audit_part2_blank_like_animals.tsv, `below_80_cells` = S1 cell_equivalents
below load_low. Blank2 (contig_function_blanks) gets the same values and is never part of a median or test.
Mallards (group 1) against Nathusius' bats (group 2): Mann-Whitney U, two-sided, Cliff's delta with its 95%
interval, on genes/Mb and contigs/Mb, in the S10c subsets (all, >= load_low, >= load_high cell equivalents);
animals with no gene count as 0. Holm over every row of a comparison table (main and sensitivity separately).
Statistics are imported from supplement_s10.py, the implementation of S10-S10g.

Bins: funcgen eggNOG of the bacterial analysis bins of bin_function_table.tsv (509). A bin carries a function
when at least one of its genes matches. Genera = GTDB genus of bin_function_table.tsv.
"""
import collections
import csv
import gzip
import importlib.util
import json
import statistics
import sys

M, B = "Mallard", "Nathusius bat"
HOST_ORDER = ("Mallard", "Nathusius bat", "Black bird", "Wood pigeon")
GROUP_ORDER = ("mallard", "nathusius_bat", "blackbird", "wood_pigeon")
SCOPES = {"bacteria": "Kraken2-Bacteria", "unclassified": "Kraken2-unclassified"}

COLUMNS = [
    ("plant_association_definitions.tsv", "function_id / function / category", "The function, its short name and group (plant growth promotion, plant compound metabolism, plant polymer degradation)."),
    ("plant_association_definitions.tsv", "evidence / identifiers", "ko = KEGG KOs of the gene, cazy_family = its eggNOG CAZy families (subfamilies count), mixed = both, none = no KO or CAZy family exists in these annotations, so the function is listed and not counted."),
    ("plant_association_definitions.tsv", "reason", "Why the function and these identifiers were chosen, and what was left out."),
    ("plant_association_definitions.tsv", "counted", "yes when the function is counted in the other tables."),
    ("plant_association_definitions.tsv", "eggnog_names_per_identifier", "Up to three eggNOG preferred names seen on genes with the identifier (animal contigs and bins); `no name` = only `-`, `not annotated` = no gene carries it."),
    ("plant_association_definitions.tsv", "genes_*_per_identifier", "Genes carrying each identifier: the 60 animals' Kraken2-Bacteria contigs, the 509 bins, Blank2's Kraken2-Bacteria contigs. A gene with two identifiers of one function counts under both here, once in the function totals."),
    ("plant_association_definitions.tsv", "identifiers_never_annotated", "Identifiers carried by no gene at all: they cannot contribute."),
    ("plant_association_per_animal.tsv", "run_accession ... cell_equivalents", "Animal (S1_samples.tsv); the last rows are Blank2 (group control), never part of a median or test."),
    ("plant_association_per_animal.tsv", "blank_like", "yes = listed in blank_audit_part2_blank_like_animals.tsv (10 animals)."),
    ("plant_association_per_animal.tsv", "below_80_cells", "yes = fewer than 80 bacterial cell equivalents (S1 cell_equivalents; 27 animals)."),
    ("plant_association_per_animal.tsv", "contig_mb", "Megabases of the animal's Kraken2-Bacteria contigs >= 1.5 kb (the unclassified contigs in the sensitivity file)."),
    ("plant_association_per_animal.tsv", "genes / genes_per_mb", "Genes of the function on those contigs, and per megabase. A gene counts once per function."),
    ("plant_association_per_animal.tsv", "contigs / contigs_per_mb", "Contigs carrying at least one gene of the function, and per megabase."),
    ("plant_association_by_host.tsv", "animals ... below_80_cells_animals", "Animals of the host, those with >= 1 gene of the function, and the flagged animals among them."),
    ("plant_association_by_host.tsv", "median_* / *_median_range", "Median, and median (min-max), over all animals of the host (animals with no gene count as 0)."),
    ("plant_association_by_host.tsv", "unflagged_*", "The same median over the animals that are neither blank-like nor below 80 cell equivalents."),
    ("plant_association_by_host.tsv", "blank2_*", "Blank2 on the same contig scope; blank2_above_host_median_genes_per_mb compares it with the host median."),
    ("plant_association_comparisons.tsv", "measure / unit / subset", "genes/Mb or function-carrying contigs/Mb; all animals, or animals with >= 80 or >= 350 cell equivalents (the S10c subsets)."),
    ("plant_association_comparisons.tsv", "mallard_* / bat_*", "Animals tested, animals with >= 1 gene, summed genes and contigs, median and median (min-max) of the per-animal values."),
    ("plant_association_comparisons.tsv", "statistic / p_value / p_holm", "Mann-Whitney U (mallard vs bat), two-sided p, Holm-Bonferroni over every row of the file (main and unclassified files corrected separately)."),
    ("plant_association_comparisons.tsv", "effect / ci_low / ci_high", "Cliff's delta, above 0 = mallards higher, with Cliff's 95% consistent-variance interval."),
    ("plant_association_comparisons.tsv", "blank2_value", "Blank2's value of the same measure, for reference."),
    ("plant_association_unclassified_*.tsv", "(as the main files)", "Sensitivity tables: the same values over the Kraken2-unclassified contigs >= 1.5 kb instead of the Kraken2-Bacteria contigs."),
    ("plant_association_bins.tsv", "<function_id> columns", "Genes of the function in each of the 509 bacterial analysis bins (funcgen eggNOG); functions_present = functions with >= 1 gene."),
    ("plant_association_bin_genera.tsv", "bins / bins_with_function / pct_bins", "Bins of the host group (or all) and those with >= 1 gene of the function."),
    ("plant_association_bin_genera.tsv", "genera", "Every GTDB genus among those bins with its bin count, most bins first; bins_no_gtdb_genus = carriers with no GTDB genus."),
]


def die(msg):
    sys.exit(f"plant_association: {msg}")


def rd(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def split_ids(field):
    return [x.removeprefix("ko:") for x in field.replace(";", ",").split(",") if x and x != "-"]


def load_statistics(path):
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Matcher:
    """Which identifiers of each counted function a gene carries."""

    def __init__(self, functions):
        self.functions = [f for f in functions if f["evidence"] != "none"]
        self.exact = collections.defaultdict(set)  # identifier -> function ids
        self.cazy = {}  # CAZy family -> function ids, for subfamily matching
        for f in self.functions:
            if not f["identifiers"]:
                die(f"{f['function_id']}: evidence {f['evidence']} with no identifiers")
            for i in f["identifiers"]:
                self.exact[i].add(f["function_id"])
                if not i.startswith("K"):
                    self.cazy.setdefault(i, set()).add(f["function_id"])

    def __call__(self, kos, cazys):
        """{function_id: {identifier, ...}} for one gene."""
        out = collections.defaultdict(set)
        for k in kos:
            for fid in self.exact.get(k, ()):
                out[fid].add(k)
        for c in cazys:
            fam = c if c in self.cazy else c.split("_")[0]
            for fid in self.cazy.get(fam, ()):
                out[fid].add(fam)
        return out


def count_contigs(genes_path, summary_path, runs, match, names, id_genes, tag):
    """Per (run, scope, function): genes and carrying contigs; per (run, scope): contig bp."""
    genes = collections.Counter()
    contigs = collections.defaultdict(set)
    seen = set()
    for r in rd(genes_path):
        run = r["run_accession"]
        if run not in runs:
            continue
        seen.add(run)
        dom = r["domain"]
        if dom not in SCOPES:
            die(f"{tag} {run} {r['contig']}: domain {dom} outside {sorted(SCOPES)}")
        if not r["gene"]:
            continue
        hits = match(split_ids(r["kegg_ko"]), split_ids(r["cazy_families"]))
        for fid, ids in hits.items():
            genes[(run, dom, fid)] += 1
            contigs[(run, dom, fid)].add(r["contig"])
            for i in ids:
                if dom == "bacteria":
                    id_genes[(tag, i)] += 1
                names[i][r["preferred_name"] or "-"] += 1
    if seen != set(runs):
        die(f"{genes_path}: {len(seen)} of the {len(runs)} runs")
    bp = {}
    for r in rd(summary_path):
        if r["run_accession"] in runs:
            total, bact = int(r["contig_bp"]), int(r["contig_bp_bacteria"])
            bp[(r["run_accession"], "bacteria")] = bact
            bp[(r["run_accession"], "unclassified")] = total - bact
    if len(bp) != 2 * len(runs):
        die(f"{summary_path}: {len(bp) // 2} of the {len(runs)} runs")
    return genes, {k: len(v) for k, v in contigs.items()}, bp


def main():
    args = sys.argv[1:]
    if len(args) != 3 or not args[0].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(args[0][1:]))
    st = load_statistics(args[1])
    out = args[2].rstrip("/")
    low, high = float(S["load_low"]), float(S["load_high"])
    functions = S["functions"]
    if len({f["function_id"] for f in functions}) != len(functions):
        die("duplicate function_id")
    match = Matcher(functions)
    counted = match.functions

    # ---------------- animals and flags
    animals = {}
    for r in rd(S["samples"]):
        if r["group"] == "sample":
            animals[r["run_accession"]] = r
    for h, n in S["expected_animals"].items():
        got = sum(1 for a in animals.values() if a["host"] == h)
        if got != n:
            die(f"{h}: {got} animals, expected {n}")
    if len(animals) != sum(S["expected_animals"].values()):
        die(f"{len(animals)} animals, more hosts than expected_animals lists")
    blank_like = {r["run_accession"] for r in rd(S["blank_like"])}
    if blank_like - set(animals):
        die(f"blank-like runs not in S1: {sorted(blank_like - set(animals))}")
    load = {run: float(a["cell_equivalents"]) for run, a in animals.items()}
    flags = {run: {"blank_like": run in blank_like, "low_load": load[run] < low} for run in animals}
    got = {k: sum(f[k] for f in flags.values()) for k in ("blank_like", "low_load")}
    if got != S["expected_flags"]:
        die(f"flags {got}, expected {S['expected_flags']}")

    # ---------------- contig counts: animals and Blank2
    names = collections.defaultdict(collections.Counter)
    id_genes = collections.Counter()
    a_genes, a_contigs, a_bp = count_contigs(S["genes"], S["summary"], set(animals), match, names, id_genes,
                                             "animals")
    blank = S["blank_run"]
    b_genes, b_contigs, b_bp = count_contigs(S["blank_genes"], S["blank_summary"], {blank}, match,
                                             collections.defaultdict(collections.Counter), id_genes, "blank2")

    def values(genes, contigs, bp, run, scope, fid):
        g, c, mb = genes[(run, scope, fid)], contigs.get((run, scope, fid), 0), bp[(run, scope)] / 1e6
        return {"genes": g, "contigs": c, "mb": mb,
                "genes_per_mb": g / mb if mb else None, "contigs_per_mb": c / mb if mb else None}

    val = {(run, scope, f["function_id"]): values(a_genes, a_contigs, a_bp, run, scope, f["function_id"])
           for run in animals for scope in SCOPES for f in counted}
    bval = {(scope, f["function_id"]): values(b_genes, b_contigs, b_bp, blank, scope, f["function_id"])
            for scope in SCOPES for f in counted}

    def num(x, dec=3):
        return "NA" if x is None else f"{x:.{dec}f}"

    run_order = sorted(animals, key=lambda r: (HOST_ORDER.index(animals[r]["host"]), animals[r]["sample_id"]))

    # ---------------- per-animal tables (+ Blank2 rows)
    def write_per_animal(scope, path):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["run_accession", "sample_id", "host", "group", "cell_equivalents", "blank_like",
                        "below_80_cells", "contig_mb", "function_id", "function", "genes", "genes_per_mb",
                        "contigs", "contigs_per_mb"])
            for run in run_order:
                a = animals[run]
                for f in counted:
                    v = val[(run, scope, f["function_id"])]
                    w.writerow([run, a["sample_id"], a["host"], "sample", a["cell_equivalents"],
                                "yes" if flags[run]["blank_like"] else "no",
                                "yes" if flags[run]["low_load"] else "no", num(v["mb"]), f["function_id"],
                                f["name"], v["genes"], num(v["genes_per_mb"]), v["contigs"],
                                num(v["contigs_per_mb"])])
            for f in counted:
                v = bval[(scope, f["function_id"])]
                w.writerow([blank, "Blank2_shotgun", "extraction blank", "control", "NA", "NA", "NA",
                            num(v["mb"]), f["function_id"], f["name"], v["genes"], num(v["genes_per_mb"]),
                            v["contigs"], num(v["contigs_per_mb"])])

    # ---------------- medians by host (+ Blank2 columns)
    def mr(xs, dec=3):
        xs = [x for x in xs if x is not None]
        return st.med_range(xs, dec) if xs else "NA"

    def write_by_host(scope, path):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["function_id", "function", "category", "host", "animals", "animals_with_genes",
                        "blank_like_animals", "below_80_cells_animals", "genes_total", "contigs_total",
                        "median_genes_per_mb", "genes_per_mb_median_range", "median_contigs", "contigs_median_range",
                        "median_contigs_per_mb", "unflagged_animals", "unflagged_median_genes_per_mb",
                        "unflagged_median_contigs", "blank2_genes", "blank2_genes_per_mb", "blank2_contigs",
                        "blank2_contigs_per_mb", "blank2_above_host_median_genes_per_mb"])
            for f in counted:
                fid = f["function_id"]
                bv = bval[(scope, fid)]
                for h in HOST_ORDER:
                    runs = [r for r in run_order if animals[r]["host"] == h]
                    vs = [val[(r, scope, fid)] for r in runs]
                    unfl = [val[(r, scope, fid)] for r in runs
                            if not flags[r]["blank_like"] and not flags[r]["low_load"]]
                    gpm = [v["genes_per_mb"] for v in vs if v["genes_per_mb"] is not None]
                    med = statistics.median(gpm) if gpm else None
                    above = ("NA" if med is None or bv["genes_per_mb"] is None
                             else ("yes" if bv["genes_per_mb"] > med else "no"))
                    w.writerow([fid, f["name"], f["category"], h, len(runs), sum(1 for v in vs if v["genes"]),
                                sum(flags[r]["blank_like"] for r in runs), sum(flags[r]["low_load"] for r in runs),
                                sum(v["genes"] for v in vs), sum(v["contigs"] for v in vs), num(med),
                                mr(gpm), f"{statistics.median([v['contigs'] for v in vs]):g}",
                                mr([v["contigs"] for v in vs], 0),
                                num(statistics.median([v["contigs_per_mb"] for v in vs if v["contigs_per_mb"] is not None]) if any(v["contigs_per_mb"] is not None for v in vs) else None),
                                len(unfl),
                                num(statistics.median([v["genes_per_mb"] for v in unfl if v["genes_per_mb"] is not None])) if unfl else "NA",
                                f"{statistics.median([v['contigs'] for v in unfl]):g}" if unfl else "NA",
                                bv["genes"], num(bv["genes_per_mb"]), bv["contigs"], num(bv["contigs_per_mb"]),
                                above])

    # ---------------- mallard against bat
    measures = (("genes_per_mb", "genes per megabase", "genes/Mb"),
                ("contigs_per_mb", "function-carrying contigs per megabase", "contigs/Mb"))
    subsets = [("all animals", 0.0), (f"cell equivalents >= {low:g}", low), (f"cell equivalents >= {high:g}", high)]

    def comparisons(scope):
        rows = []
        for subset, floor in subsets:
            runs = {h: [r for r in run_order if animals[r]["host"] == h and load[r] >= floor] for h in (M, B)}
            for f in counted:
                fid = f["function_id"]
                for key, label, unit in measures:
                    recs = {h: [val[(r, scope, fid)] for r in runs[h]] for h in (M, B)}
                    if any(v[key] is None for h in (M, B) for v in recs[h]):
                        die(f"{scope} {fid}: an animal with no {SCOPES[scope]} contig sequence")
                    x = [v[key] for v in recs[M]]
                    y = [v[key] for v in recs[B]]
                    u, p, how = st.mann_whitney(x, y)
                    d, lo, hi = st.cliffs_delta_ci(x, y)
                    zero = sum(1 for h in (M, B) for v in recs[h] if v["genes"] == 0)
                    rows.append({
                        "comparison_id": f"{fid}_{key}", "function_id": fid, "function": f["name"],
                        "category": f["category"], "evidence": f["evidence"],
                        "identifiers": ";".join(f["identifiers"]), "measure": label, "unit": unit,
                        "subset": subset, "test": f"Mann-Whitney U, two-sided ({how})",
                        "mallard_n": len(x), "bat_n": len(y),
                        "mallard_with_genes": sum(1 for v in recs[M] if v["genes"]),
                        "bat_with_genes": sum(1 for v in recs[B] if v["genes"]),
                        "mallard_genes": sum(v["genes"] for v in recs[M]),
                        "bat_genes": sum(v["genes"] for v in recs[B]),
                        "mallard_contigs": sum(v["contigs"] for v in recs[M]),
                        "bat_contigs": sum(v["contigs"] for v in recs[B]),
                        "mallard_median": f"{statistics.median(x):.4f}", "bat_median": f"{statistics.median(y):.4f}",
                        "mallard_summary": st.med_range(x, 3), "bat_summary": st.med_range(y, 3),
                        "statistic": f"{u:g}", "p_value": p, "effect_measure": "Cliff's delta (mallard vs bat)",
                        "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
                        "blank2_value": num(bval[(scope, fid)][key], 4),
                        "note": f"per animal over its {SCOPES[scope]} contigs >= 1.5 kb"
                                + (f"; {zero} animal(s) with no gene of the function, counted as 0" if zero else ""),
                    })
        for r, p in zip(rows, st.holm([r["p_value"] for r in rows])):
            r["p_holm"] = p
        return rows

    cmp_cols = ["comparison_id", "function_id", "function", "category", "evidence", "identifiers", "measure", "unit",
                "subset", "test", "mallard_n", "bat_n", "mallard_with_genes", "bat_with_genes", "mallard_genes",
                "bat_genes", "mallard_contigs", "bat_contigs", "mallard_median", "bat_median", "mallard_summary",
                "bat_summary", "statistic", "p_value", "p_holm", "effect_measure", "effect", "ci_low", "ci_high",
                "blank2_value", "note"]

    def write_comparisons(rows, path):
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(cmp_cols)
            for r in rows:
                r = dict(r, p_value=st.fmt_p(r["p_value"]), p_holm=st.fmt_p(r["p_holm"]))
                w.writerow([r[c] for c in cmp_cols])

    # ---------------- bins
    bins = {}
    for r in rd(S["bin_table"]):
        bins[r["bin_id"]] = r
    if len(bins) != S["expected_bins"]:
        die(f"{len(bins)} bins in {S['bin_table']}, expected {S['expected_bins']}")
    bin_genes = collections.Counter()
    bin_names = collections.defaultdict(collections.Counter)
    seen_bins = set()
    with open(S["bin_annotations"]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            bid = "__".join(f[0].split("__")[:2])
            if bid not in bins:
                continue
            seen_bins.add(bid)
            for fid, ids in match(split_ids(f[11]), split_ids(f[18])).items():
                bin_genes[(bid, fid)] += 1
                for i in ids:
                    id_genes[("bins", i)] += 1
                    bin_names[i][f[8]] += 1
    if len(seen_bins) != len(bins):
        die(f"eggNOG annotations cover {len(seen_bins)} of the {len(bins)} bins")
    bin_order = sorted(bins, key=lambda b: (GROUP_ORDER.index(bins[b]["host_group"]), b))

    with open(f"{out}/plant_association_bins.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["bin_id", "host_group", "run_accession", "gtdb_genus", "gtdb_species",
                    *[f["function_id"] for f in counted], "functions_present"])
        for b in bin_order:
            r = bins[b]
            cnt = [bin_genes[(b, f["function_id"])] for f in counted]
            w.writerow([b, r["host_group"], r["run_accession"], r["gtdb_genus"] or "NA", r["gtdb_species"] or "NA",
                        *cnt, sum(1 for c in cnt if c)])

    with open(f"{out}/plant_association_bin_genera.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["function_id", "function", "host_group", "bins", "bins_with_function", "pct_bins",
                    "genes_in_bins", "genera_with_function", "bins_no_gtdb_genus", "genera"])
        for f in counted:
            fid = f["function_id"]
            for grp in (*GROUP_ORDER, "all"):
                bs = [b for b in bin_order if grp == "all" or bins[b]["host_group"] == grp]
                carriers = [b for b in bs if bin_genes[(b, fid)]]
                gen = collections.Counter(bins[b]["gtdb_genus"] for b in carriers if bins[b]["gtdb_genus"])
                no_genus = sum(1 for b in carriers if not bins[b]["gtdb_genus"])
                w.writerow([fid, f["name"], grp, len(bs), len(carriers),
                            f"{100 * len(carriers) / len(bs):.1f}" if bs else "NA",
                            sum(bin_genes[(b, fid)] for b in bs), len(gen), no_genus,
                            "; ".join(f"{g} ({n})" for g, n in sorted(gen.items(), key=lambda x: (-x[1], x[0])))
                            or "none"])

    # ---------------- definitions
    with open(f"{out}/plant_association_definitions.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["function_id", "function", "category", "evidence", "identifiers", "reason", "counted",
                    "eggnog_names_per_identifier", "genes_animal_bacterial_contigs_per_identifier",
                    "genes_bins_per_identifier", "genes_blank2_bacterial_contigs_per_identifier",
                    "identifiers_never_annotated"])
        for f in functions:
            ids = f["identifiers"]

            def per(tag):
                return "; ".join(f"{i}:{id_genes[(tag, i)]}" for i in ids) or "NA"

            def nm(i):
                c = names[i] + bin_names[i]
                top = [n for n, _ in c.most_common() if n != "-"][:3]
                return f"{i}={'/'.join(top) if top else ('no name' if c else 'not annotated')}"

            never = [i for i in ids if not any(id_genes[(t, i)] for t in ("animals", "bins", "blank2"))
                     and not names[i]]
            w.writerow([f["function_id"], f["name"], f["category"], f["evidence"], ";".join(ids) or "none",
                        " ".join(f["reason"].split()), "no" if f["evidence"] == "none" else "yes",
                        "; ".join(nm(i) for i in ids) or "NA", per("animals"), per("bins"), per("blank2"),
                        ";".join(never) or "none"])

    write_per_animal("bacteria", f"{out}/plant_association_per_animal.tsv")
    write_by_host("bacteria", f"{out}/plant_association_by_host.tsv")
    main_rows = comparisons("bacteria")
    write_comparisons(main_rows, f"{out}/plant_association_comparisons.tsv")
    write_per_animal("unclassified", f"{out}/plant_association_unclassified_per_animal.tsv")
    write_by_host("unclassified", f"{out}/plant_association_unclassified_by_host.tsv")
    sens_rows = comparisons("unclassified")
    write_comparisons(sens_rows, f"{out}/plant_association_unclassified_comparisons.tsv")

    with open(f"{out}/plant_association_columns.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "column", "description"])
        w.writerows(COLUMNS)

    print(f"{len(functions)} functions ({len(counted)} counted), {len(animals)} animals, {len(bins)} bins; "
          f"main {len(main_rows)} comparison rows, Holm < 0.05: {sum(r['p_holm'] < 0.05 for r in main_rows)}; "
          f"unclassified {len(sens_rows)} rows, Holm < 0.05: {sum(r['p_holm'] < 0.05 for r in sens_rows)}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
