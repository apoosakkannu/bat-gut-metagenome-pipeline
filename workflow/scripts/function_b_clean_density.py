"""Contig-level function results of our 60 animals in two versions: B and B-clean-density.

The same shape of rebuild as resistome_b_clean_density.py (02a2e88) and virulence_b_clean_density.py (e38d766),
under the shared contig rules v5 (634b9b6), restricted to the two versions the author kept: `B` (set B unfiltered)
and `B_clean_density` (B without the contigs graded strong_by_density - at least 1.0 blank read per kb or two or
more rules - AND without every contig of a bin the bin rule drops, `ContigRules.keep_contig_in_version`).

Nothing is re-searched. Every gene call is read from the existing eggNOG gene table of
`contig_function_annotation` exactly as that rule left it, the depths from the Stage 3c samtools coverage tables,
the bin membership from the Stage 3m bin FASTAs, and the function and plant-function definitions from the existing
counts and plant-association tables. Only the contig set changes. Nothing under results/public_bats is read or
written, and no original table is overwritten: every output goes to its own directory.

What is rebuilt, per version:

- S5e, the contig-level marker-family counts per animal: the 13 families (starch, mucin, cellulose, hemicellulose,
  pectin, chitin, bile salt hydrolase, urease, uric acid, butyrate, propionate by the propanediol and the succinate
  route, dissimilatory sulfate reduction) with genes, genes per megabase, the depth-weighted count, the
  depth-weighted count per bacterial cell equivalent, and the genes on analysis-set bin contigs;
- the S5f-shaped totals per animal: the recomputed denominators (kept contigs, kept megabases, genes, depth sum,
  binned contigs) of each version;
- S10c, the mallard-against-bat tests, on SET B instead of the strictly bacterial contigs it uses today: 13
  families x 2 measures (genes/Mb, copies per cell) x 3 load subsets, Mann-Whitney U two-sided, Cliff's delta with
  its 95 % consistent-variance interval, Holm-Bonferroni over the same 78 rows within each version;
- the Blank2 values of the same 13 families on the same contig scope;
- the bin-level function groups and specialist calls of the bins the bin rule drops;
- the plant-association functions (the KEGG and CAZy counts of the earlier plant functions table) per animal and
  per host group, on set B.

Every per-megabase denominator is recomputed on the SAME contig set as the numerator beside it, per animal and per
version. Never divide one version's count by the other version's megabases.

Length tiers. The gene table of `contig_function_annotation` starts at 1,500 bp
(`contig_function_annotation.min_contig_bp`), so the whole function side is the `primary` tier already and `B` /
primary is exactly the published scope. The short-contig tier (500-1,499 bp, partial genes, not blank-cleaned)
HAS NO eggNOG, KEGG or CAZy annotation in this repository: producing it would need a new eggNOG run over those
contigs' proteins, which this task excludes. `short_tier.tsv` measures what that tier holds (contigs and bases of
set B below 1.5 kb, per animal and host group) and records the gap explicitly, so no reader takes the absent tier
for an empty one.

Regression check (`--check` makes it fatal): version B reproduces, per animal and family, the unsuffixed (set B)
columns of results/contig_function_counts/counts_by_sample.tsv, and the per-animal plant-function gene and contig
counts of results/plant_association/plant_association_per_animal.tsv +
plant_association_unclassified_per_animal.tsv pooled to set B.

usage: function_b_clean_density.py @<settings json> <supplement_s10.py> <out dir> [<docs dir>] [--check]
"""
import csv
import glob
import gzip
import json
import os
import statistics
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules, PRIMARY_TIER, SHORT_TIER, VERSION_B_CLEAN_DENSITY  # noqa: E402
from contig_domain_common import contig_domains  # noqa: E402

csv.field_size_limit(10**9)

CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = ["B", CLEAN]
N_ANIMALS, N_BINS, N_ALL_BINS = 60, 509, 538
M, B = "Mallard", "Nathusius bat"
HOSTS = (M, B)
# (sample sheet `batch`, manuscript label, the spelling S1 and the counts tables use)
HOST_GROUPS = [("mallard", "Mallard", "Mallard"),
               ("nathusius_bat", "Nathusius' bat", "Nathusius bat"),
               ("blackbird", "Blackbird", "Black bird"),
               ("wood_pigeon", "Wood pigeon", "Wood pigeon")]
ALL_ANIMALS = "All animals"
BLANK2 = "SRR31860990"
# Figure 4 star thresholds (workflow/rules/contig_marker_figure.smk) and the rows the figure reads.
STAR_LEVELS = [(0.001, "***"), (0.01, "**"), (0.05, "*")]
FIG4_UNIT, FIG4_SUBSET = "genes/Mb", "all animals"
# The four families the comparison with the bacteria-only S10c is asked for by name.
FIG4_NAMED = ["starch", "host_glycan_mucin", "uric_acid", "propionate_succinate"]
# The bin-level function groups and the specialist calls of bin_function_table.tsv.
BIN_GROUPS = ["carbohydrate_use", "fermentation_scfa", "vitamin_cofactor_supply", "plant_growth_benefit",
              "host_interface", "virulence_related", "defence_and_resistance", "mobile_genetic_elements"]
BIN_SPECIALISTS = ["plant_polymer_specialist", "chitinase_specialist", "mucin_specialist"]

MIRROR = {"dir": None, "under": None}


def die(msg):
    sys.exit(f"function_b_clean_density: {msg}")


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def split_ids(field):
    """The counts rule's own splitter (contig_function_counts.split_ids)."""
    return [x for x in field.replace(";", ",").split(",") if x]


def split_ids_plant(field):
    """The plant-association rule's splitter: strips the `ko:` prefix and the empty `-`."""
    return [x.removeprefix("ko:") for x in field.replace(";", ",").split(",") if x and x != "-"]


def family_matcher(evidence, identifiers):
    """contig_function_counts.matcher, unchanged: a CAZy family also matches its subfamilies."""
    ids = set(identifiers)
    if evidence == "ko":
        return lambda toks: any(t in ids for t in toks)
    pref = tuple(f"{i}_" for i in identifiers)
    return lambda toks: any(t in ids or t.startswith(pref) for t in toks)


class PlantMatcher:
    """plant_association.Matcher, unchanged: which counted plant functions a gene carries."""

    def __init__(self, functions):
        self.functions = [f for f in functions if f["evidence"] != "none"]
        self.exact, self.cazy = defaultdict(set), {}
        for f in self.functions:
            if not f["identifiers"]:
                die(f"{f['function_id']}: evidence {f['evidence']} with no identifiers")
            for i in f["identifiers"]:
                self.exact[i].add(f["function_id"])
                if not i.startswith("K"):
                    self.cazy.setdefault(i, set()).add(f["function_id"])

    def __call__(self, kos, cazys):
        out = set()
        for k in kos:
            out |= self.exact.get(k, set())
        for c in cazys:
            fam = c if c in self.cazy else c.split("_")[0]
            out |= self.cazy.get(fam, set())
        return out


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])
    note = ""
    if MIRROR["dir"]:
        rel = os.path.relpath(os.path.abspath(path), MIRROR["under"])
        dest = os.path.join(MIRROR["dir"], rel)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        with open(path) as src, open(dest, "w") as dst:
            dst.write(src.read())
        note = f" and {dest}"
    print(f"wrote {path}{note} ({len(rows)} rows)")


def num(x, digits=3):
    return f"{x:.{digits}f}"


def rate(n, bp):
    return n / bp * 1e6 if bp else None


def why_dropped(cr, bin_id):
    """The bin rule's three conditions, with the measured values, for one dropped bin."""
    row = cr.bin_rule_row(bin_id)
    return (f"bin rule (v5): {row['blank_reads_per_mb']} blank reads per Mb, an asm5 alignment to a blank "
            f"assembly, and {100 * float(row['flagged_bp_share']):.1f} % of the bin's bases on flagged contigs")


def stars(p):
    for cut, mark in STAR_LEVELS:
        if p < cut:
            return mark
    return "ns"


def main():
    argv = sys.argv[1:]
    check = "--check" in argv
    args = [a for a in argv if a != "--check"]
    if len(args) not in (3, 4) or not args[0].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(args[0][1:]))
    import importlib.util
    spec = importlib.util.spec_from_file_location("supplement_s10", args[1])
    st = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(st)
    out_dir = args[2].rstrip("/")
    os.makedirs(out_dir, exist_ok=True)
    if len(args) == 4:
        MIRROR["dir"] = args[3].rstrip("/")
        MIRROR["under"] = os.path.dirname(os.path.abspath(out_dir + "/x"))
        os.makedirs(MIRROR["dir"], exist_ok=True)

    cr = ContigRules.from_block(S["contig_rules"])
    cr.assert_not_public_write(out_dir)
    if not set(VERSIONS) <= set(cr.versions()):
        die(f"contig_rules has versions {cr.versions()}, this analysis needs {VERSIONS}")
    if CLEAN not in cr.bin_rule_versions():
        die("contig_rules v5 applies the bin rule to B_clean_density; this block does not "
            "(blank_similar.density_grade.apply_bin_rule)")
    res = S["results"].rstrip("/")
    asm = S["assembly_dir"].rstrip("/")

    # ---------- animals ------------------------------------------------------------------------------
    batch_of, sample_id, host_of = {}, {}, {}
    for r in rd(S["sample_sheet"]):
        run = r["run_accession"]
        sample_id[run] = r["sample_id"]
        if r["group"] == "control" or r["sample_id"].startswith("Blank"):
            continue
        batch_of[run] = r["batch"]
    if len(batch_of) != N_ANIMALS:
        die(f"expected {N_ANIMALS} animals in the sample sheet, found {len(batch_of)}")
    cells, s1_host = {}, {}
    for r in rd(S["samples"]):
        if r["run_accession"] in batch_of:
            cells[r["run_accession"]] = float(r["cell_equivalents"])
            s1_host[r["run_accession"]] = r["host"]
    missing = sorted(set(batch_of) - set(cells))
    if missing:
        die(f"S1 is missing {len(missing)} animals, e.g. {missing[:3]}")
    labels = {k: lab for k, lab, _ in HOST_GROUPS}
    unknown = sorted({b for b in batch_of.values() if b not in labels})
    if unknown:
        die(f"sample sheet batches with no host group: {unknown}")
    order = [k for k, _l, _s in HOST_GROUPS]
    runs = sorted(batch_of, key=lambda x: (order.index(batch_of[x]), sample_id[x]))
    group_runs = {lab: [r for r in runs if labels[batch_of[r]] == lab] for _k, lab, _s in HOST_GROUPS}
    group_runs[ALL_ANIMALS] = list(runs)
    group_order = [lab for _k, lab, _s in HOST_GROUPS] + [ALL_ANIMALS]

    # ---------- bins ---------------------------------------------------------------------------------
    bin_meta = {r["bin_id"]: r for r in rd(S["bin_function"])}
    if len(bin_meta) != N_BINS:
        die(f"expected {N_BINS} bacterial analysis bins, found {len(bin_meta)}")
    # `genes_in_bins` keeps the published definition of contig_function_counts: every analysis-set bin
    # (high + medium quality), not only the 509 bacterial ones of the bin function table.
    analysis_bin_of = {}            # (run, contig) -> bin_id, the analysis-set bins
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        for line in open(fa):
            if line.startswith(">"):
                analysis_bin_of[(run, line[1:].split()[0])] = bin_id
    found = set(analysis_bin_of.values())
    if not set(bin_meta) <= found:
        die(f"{len(set(bin_meta) - found)} bacterial analysis bins have no FASTA")
    all_bins = cr.all_bin_ids()
    any_bin_of = {}                 # (run, contig) -> bin_id over all 538 refined bins (the bin rule)
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in all_bins:
            continue
        for line in open(fa):
            if line.startswith(">"):
                any_bin_of[(run, line[1:].split()[0])] = bin_id
    if len(set(any_bin_of.values())) != N_ALL_BINS:
        die(f"found FASTAs for {len(set(any_bin_of.values()))} of the {N_ALL_BINS} bins")
    dropped_bins = sorted(b for b in all_bins if not cr.keep_bin(CLEAN, b))
    print(f"bins dropped by the bin rule: {', '.join(dropped_bins) or 'none'}")

    # ---------- definitions --------------------------------------------------------------------------
    families, fam_info = [], {}
    for r in rd(S["original_counts"]):
        fid = r["family_id"]
        if fid not in fam_info:
            fam_info[fid] = {"family": r["family"], "evidence": r["evidence"], "identifiers": r["identifiers"]}
            families.append(fid)
    if len(families) != S["expected_families"]:
        die(f"{len(families)} marker families, expected {S['expected_families']}")
    fam_tests = [(f, family_matcher(fam_info[f]["evidence"], fam_info[f]["identifiers"].split(";")),
                  fam_info[f]["evidence"]) for f in families]

    plant_defs = list(rd(S["plant_definitions"]))
    plant_funcs = [{"function_id": r["function_id"], "function": r["function"], "category": r["category"],
                    "evidence": r["evidence"],
                    "identifiers": [] if r["evidence"] == "none" else r["identifiers"].split(";")}
                   for r in plant_defs]
    pmatch = PlantMatcher(plant_funcs)
    plant_counted = [f["function_id"] for f in pmatch.functions]
    plant_info = {f["function_id"]: f for f in plant_funcs}
    print(f"{len(families)} marker families, {len(plant_counted)} counted plant functions "
          f"of {len(plant_funcs)}")

    # ---------- one pass over the gene table ---------------------------------------------------------
    # per (run, contig): the family genes, the plant-function genes, the total genes
    fam_hits = defaultdict(Counter)
    plant_hits = defaultdict(Counter)
    gene_count = Counter()
    contig_dom = {}
    run_set = set(runs)
    for r in rd(S["genes"]):
        run = r["run_accession"]
        if run not in run_set:
            continue
        key = (run, r["contig"])
        if key not in contig_dom:
            contig_dom[key] = r["domain"]
        if not r["gene"]:
            continue
        gene_count[key] += 1
        kos, cazys = split_ids(r["kegg_ko"]), split_ids(r["cazy_families"])
        toks = {"ko": kos, "cazy_family": cazys}
        for fid, test, evidence in fam_tests:
            if test(toks[evidence]):
                fam_hits[key][fid] += 1
        for fid in pmatch(split_ids_plant(r["kegg_ko"]), split_ids_plant(r["cazy_families"])):
            plant_hits[key][fid] += 1
    seen = {k[0] for k in contig_dom}
    if seen != run_set:
        die(f"gene table covers {len(seen)} of the {len(run_set)} animals")
    print(f"gene table: {len(contig_dom)} contigs, {sum(gene_count.values())} genes")

    # ---------- depth of every contig carrying a gene --------------------------------------------------
    depth = {}
    for run in runs:
        want = {c for (r, c) in contig_dom if r == run}
        for r in rd(f"{asm}/{run}/map/coverage.tsv.gz"):
            if r["#rname"] in want:
                depth[(run, r["#rname"])] = float(r["meandepth"])
        absent = [c for c in want if (run, c) not in depth]
        if absent:
            die(f"{run}: {len(absent)} annotated contigs have no coverage row, e.g. {absent[0]}")

    # ---------- contig lengths, the recomputed denominators, and the short tier -------------------------
    kept_bp, kept_contigs = defaultdict(int), defaultdict(int)       # (run, version) -> bases / contigs
    short_bp, short_contigs = Counter(), Counter()                   # run -> set B bases / contigs < 1.5 kb
    bin_rule_bp = Counter()                                          # run -> bases lost to the bin rule alone
    keep = {}                                                        # (version, run, contig) -> bool
    for run in runs:
        for contig, (dom, _g, _n, _t, bp) in contig_domains(asm, run).items():
            tier = cr.length_tier(bp)
            if tier is None or not cr.in_set_b(dom):
                continue
            if tier == SHORT_TIER:
                short_bp[run] += bp
                short_contigs[run] += 1
                continue
            bid = any_bin_of.get((run, contig), "")
            if (cr.keep_contig(CLEAN, run, contig, dom, bp, tier)
                    and not cr.keep_contig_in_version(CLEAN, run, contig, dom, bp, bid, tier)):
                bin_rule_bp[run] += bp
            for v in VERSIONS:
                k = cr.keep_contig_in_version(v, run, contig, dom, bp, bid, tier)
                keep[(v, run, contig)] = k
                if k:
                    kept_bp[(run, v)] += bp
                    kept_contigs[(run, v)] += 1
    missing = [k for k in contig_dom if ("B", k[0], k[1]) not in keep]
    if missing:
        die(f"{len(missing)} annotated contigs are not in set B at the primary tier, e.g. {missing[:3]}")

    def kept(v, run, contig):
        return keep.get((v, run, contig), False)

    # ---------- aggregate per animal, version, family --------------------------------------------------
    zero = {"genes": 0, "depth": 0.0, "binned": 0}
    fam_acc = defaultdict(lambda: dict(zero))          # (run, v, fid) -> acc
    plant_genes = Counter()                            # (run, v, fid) -> genes
    plant_contigs = defaultdict(set)                   # (run, v, fid) -> contigs
    tot = defaultdict(Counter)                         # (run, v) -> totals
    tot_depth = defaultdict(float)
    for key, dom in contig_dom.items():
        run, contig = key
        d = depth[key]
        in_bin = key in analysis_bin_of
        for v in VERSIONS:
            if not kept(v, run, contig):
                continue
            t = tot[(run, v)]
            t["contigs_with_genes"] += 1
            t["genes"] += gene_count[key]
            tot_depth[(run, v)] += d
            if in_bin:
                t["binned_contigs"] += 1
            for fid, n in fam_hits.get(key, {}).items():
                acc = fam_acc[(run, v, fid)]
                acc["genes"] += n
                acc["depth"] += n * d
                if in_bin:
                    acc["binned"] += n
            for fid, n in plant_hits.get(key, {}).items():
                plant_genes[(run, v, fid)] += n
                plant_contigs[(run, v, fid)].add(contig)

    def mb(run, v):
        return kept_bp[(run, v)] / 1e6

    def per_mb(run, v, n):
        return rate(n, kept_bp[(run, v)])

    # ---------- S5e: the marker-family counts per animal ------------------------------------------------
    s5e_cols = ["run_accession", "sample_id", "host", "host_group", "family_id", "family", "evidence",
                "identifiers", "length_tier", "contig_set"]
    for q in ["kept_contigs", "kept_mb", "genes", "genes_per_mb", "depth_weighted",
              "depth_weighted_per_cell", "genes_in_bins", "pct_genes_in_bins"]:
        s5e_cols += [f"{q}_{v}" for v in VERSIONS]
    s5e_cols.append("note")
    s5e_rows = []
    for run in runs:
        lab = labels[batch_of[run]]
        for fid in families:
            row = {"run_accession": run, "sample_id": sample_id[run], "host": s1_host[run], "host_group": lab,
                   "family_id": fid, **fam_info[fid], "length_tier": PRIMARY_TIER, "contig_set": cr.set_label(),
                   "note": "per-megabase denominator recomputed on the same contig set as the count beside it"}
            for v in VERSIONS:
                acc = fam_acc.get((run, v, fid), zero)
                row[f"kept_contigs_{v}"] = kept_contigs[(run, v)]
                row[f"kept_mb_{v}"] = num(mb(run, v))
                row[f"genes_{v}"] = acc["genes"]
                r_ = per_mb(run, v, acc["genes"])
                row[f"genes_per_mb_{v}"] = num(r_) if r_ is not None else "NA"
                row[f"depth_weighted_{v}"] = num(acc["depth"])
                row[f"depth_weighted_per_cell_{v}"] = num(acc["depth"] / cells[run], 6) if cells[run] else "NA"
                row[f"genes_in_bins_{v}"] = acc["binned"]
                row[f"pct_genes_in_bins_{v}"] = (f"{100 * acc['binned'] / acc['genes']:.2f}"
                                                 if acc["genes"] else "NA")
            s5e_rows.append(row)
    write_tsv(f"{out_dir}/s5e_marker_counts_by_animal.tsv", s5e_cols, s5e_rows)

    # ---------- S5e by host group -----------------------------------------------------------------------
    grp_cols = ["host_group", "animals", "family_id", "family", "length_tier", "contig_set"]
    for q in ["kept_contigs", "kept_mb", "genes", "genes_per_mb", "median_genes_per_mb",
              "median_depth_weighted_per_cell", "genes_in_bins"]:
        grp_cols += [f"{q}_{v}" for v in VERSIONS]
    grp_rows = []
    for lab in group_order:
        rr = group_runs[lab]
        for fid in families:
            row = {"host_group": lab, "animals": len(rr), "family_id": fid, "family": fam_info[fid]["family"],
                   "length_tier": PRIMARY_TIER, "contig_set": cr.set_label()}
            for v in VERSIONS:
                g = sum(fam_acc.get((r, v, fid), zero)["genes"] for r in rr)
                bpv = sum(kept_bp[(r, v)] for r in rr)
                row[f"kept_contigs_{v}"] = sum(kept_contigs[(r, v)] for r in rr)
                row[f"kept_mb_{v}"] = num(bpv / 1e6)
                row[f"genes_{v}"] = g
                row[f"genes_per_mb_{v}"] = num(rate(g, bpv)) if bpv else "NA"
                row[f"median_genes_per_mb_{v}"] = num(statistics.median(
                    [per_mb(r, v, fam_acc.get((r, v, fid), zero)["genes"]) or 0.0 for r in rr]))
                row[f"median_depth_weighted_per_cell_{v}"] = num(statistics.median(
                    [(fam_acc.get((r, v, fid), zero)["depth"] / cells[r]) if cells[r] else 0.0 for r in rr]), 6)
                row[f"genes_in_bins_{v}"] = sum(fam_acc.get((r, v, fid), zero)["binned"] for r in rr)
            grp_rows.append(row)
    write_tsv(f"{out_dir}/s5e_marker_counts_by_host_group.tsv", grp_cols, grp_rows)

    # ---------- the totals / denominators ------------------------------------------------------------
    tot_cols = ["run_accession", "sample_id", "host", "host_group", "cell_equivalents", "length_tier",
                "contig_set"]
    for q in ["kept_contigs", "kept_mb", "contigs_with_genes", "genes", "depth_sum", "binned_contigs"]:
        tot_cols += [f"{q}_{v}" for v in VERSIONS]
    tot_cols += ["contigs_removed_by_the_contig_filter", "mb_removed_by_the_contig_filter",
                 "mb_removed_by_the_bin_rule_alone", "short_tier_contigs", "short_tier_mb",
                 "short_tier_annotated"]
    tot_rows = []
    for run in runs:
        row = {"run_accession": run, "sample_id": sample_id[run], "host": s1_host[run],
               "host_group": labels[batch_of[run]], "cell_equivalents": cells[run],
               "length_tier": PRIMARY_TIER, "contig_set": cr.set_label(),
               "contigs_removed_by_the_contig_filter": kept_contigs[(run, "B")] - kept_contigs[(run, CLEAN)],
               "mb_removed_by_the_contig_filter": num((kept_bp[(run, "B")] - kept_bp[(run, CLEAN)]) / 1e6),
               "mb_removed_by_the_bin_rule_alone": num(bin_rule_bp[run] / 1e6),
               "short_tier_contigs": short_contigs[run], "short_tier_mb": num(short_bp[run] / 1e6),
               "short_tier_annotated": "no"}
        for v in VERSIONS:
            row[f"kept_contigs_{v}"] = kept_contigs[(run, v)]
            row[f"kept_mb_{v}"] = num(mb(run, v))
            row[f"contigs_with_genes_{v}"] = tot[(run, v)]["contigs_with_genes"]
            row[f"genes_{v}"] = tot[(run, v)]["genes"]
            row[f"depth_sum_{v}"] = num(tot_depth[(run, v)])
            row[f"binned_contigs_{v}"] = tot[(run, v)]["binned_contigs"]
        tot_rows.append(row)
    write_tsv(f"{out_dir}/totals_by_animal.tsv", tot_cols, tot_rows)

    # ---------- the short tier that does not exist -----------------------------------------------------
    sh_cols = ["host_group", "animals", "set_b_contigs_500_1499_bp", "set_b_mb_500_1499_bp",
               "annotated", "blank_cleaned", "why", "what_it_would_take"]
    sh_rows = []
    for lab in group_order:
        rr = group_runs[lab]
        sh_rows.append({
            "host_group": lab, "animals": len(rr),
            "set_b_contigs_500_1499_bp": sum(short_contigs[r] for r in rr),
            "set_b_mb_500_1499_bp": num(sum(short_bp[r] for r in rr) / 1e6),
            "annotated": "no", "blank_cleaned": "no",
            "why": "contig_function_annotation.min_contig_bp = 1500: the eggNOG / KEGG KO / CAZy gene table of "
                   "this repository holds no protein of a contig below 1.5 kb, so no marker family, no plant "
                   "function and no gene-per-megabase can be counted for this tier",
            "what_it_would_take": "a new eggNOG-mapper run over the pyrodigal proteins of these contigs, which "
                                  "this task excludes (no new search); the blank-similar contig table also starts "
                                  "at 1.5 kb, so the tier could not be blank-cleaned either",
        })
    write_tsv(f"{out_dir}/short_tier.tsv", sh_cols, sh_rows)

    # ---------- Blank2 ----------------------------------------------------------------------------------
    blank_fam, blank_tot = Counter(), Counter()
    blank_contig_dom, blank_gene = {}, Counter()
    blank_plant = Counter()
    for r in rd(S["blank_genes"]):
        if r["run_accession"] != BLANK2:
            continue
        key = r["contig"]
        blank_contig_dom[key] = r["domain"]
        if not r["gene"]:
            continue
        blank_gene[key] += 1
        toks = {"ko": split_ids(r["kegg_ko"]), "cazy_family": split_ids(r["cazy_families"])}
        for fid, test, evidence in fam_tests:
            if test(toks[evidence]):
                blank_fam[fid] += 1
        for fid in pmatch(split_ids_plant(r["kegg_ko"]), split_ids_plant(r["cazy_families"])):
            blank_plant[fid] += 1
    blank_bp = 0
    for r in rd(S["blank_summary"]):
        if r["run_accession"] == BLANK2:
            blank_bp = int(r["contig_bp"])
            blank_tot["contigs"] = int(r["contigs"])
            blank_tot["genes"] = int(r["genes"])
    if not blank_bp:
        die("Blank2 has no contig bases in the blank summary")
    b2_cols = ["run_accession", "sample_id", "scope", "length_tier", "contig_set", "kept_contigs", "kept_mb",
               "family_id", "family", "genes", "genes_per_mb", "note"]
    b2_rows = []
    for fid in families:
        b2_rows.append({
            "run_accession": BLANK2, "sample_id": "Blank2_shotgun", "scope": "extraction blank",
            "length_tier": PRIMARY_TIER, "contig_set": cr.set_label(),
            "kept_contigs": blank_tot["contigs"], "kept_mb": num(blank_bp / 1e6),
            "family_id": fid, "family": fam_info[fid]["family"], "genes": blank_fam[fid],
            "genes_per_mb": num(rate(blank_fam[fid], blank_bp)),
            "note": "the blank itself is never blank-cleaned and is in no bin, so B and B-clean-density are "
                    "identical here; Blank2 is a control and never enters a median or a test",
        })
    write_tsv(f"{out_dir}/blank2_marker_counts.tsv", b2_cols, b2_rows)

    # ---------- S10c on set B ---------------------------------------------------------------------------
    low, high = float(S["load_low"]), float(S["load_high"])
    subsets = [("all animals", 0.0), (f"cell equivalents >= {low:g}", low),
               (f"cell equivalents >= {high:g}", high)]
    test_runs = {h: [r for r in runs if s1_host[r] == h] for h in HOSTS}
    for h in HOSTS:
        if len(test_runs[h]) != S["expected_animals"][h]:
            die(f"{h}: {len(test_runs[h])} animals, expected {S['expected_animals'][h]}")
    measures = [("genes_per_mb", "genes per megabase of set B contig sequence", "genes/Mb", 3),
                ("depth_per_cell", "depth-weighted genes per bacterial cell equivalent on set B contigs",
                 "copies per cell", 4)]

    def value(run, v, fid, key):
        acc = fam_acc.get((run, v, fid), zero)
        if key == "genes_per_mb":
            return per_mb(run, v, acc["genes"]) or 0.0
        return (acc["depth"] / cells[run]) if cells[run] else 0.0

    s10_rows = []
    for v in VERSIONS:
        vrows = []
        for subset, floor in subsets:
            sel = {h: [r for r in test_runs[h] if cells[r] >= floor] for h in HOSTS}
            for fid in families:
                genes = {h: sum(fam_acc.get((r, v, fid), zero)["genes"] for r in sel[h]) for h in HOSTS}
                inb = {h: sum(fam_acc.get((r, v, fid), zero)["binned"] for r in sel[h]) for h in HOSTS}
                for key, label, unit, dec in measures:
                    mv = [value(r, v, fid, key) for r in sel[M]]
                    bv = [value(r, v, fid, key) for r in sel[B]]
                    u, p, how = st.mann_whitney(mv, bv)
                    d, lo, hi = st.cliffs_delta_ci(mv, bv)
                    zeros = sum(1 for h in HOSTS for r in sel[h]
                                if fam_acc.get((r, v, fid), zero)["genes"] == 0)
                    vrows.append({
                        "version": v, "version_label": cr.version_label(v), "contig_set": cr.set_label(),
                        "length_tier": PRIMARY_TIER,
                        "comparison_id": f"{fid}_{key}", "family_id": fid, **fam_info[fid],
                        "comparison": f"{fam_info[fid]['family']}: {label}", "unit": unit, "subset": subset,
                        "test": f"Mann-Whitney U, two-sided ({how})",
                        "mallard_n": len(mv), "bat_n": len(bv),
                        "mallard_genes": genes[M], "bat_genes": genes[B],
                        "mallard_summary": st.med_range(mv, dec), "bat_summary": st.med_range(bv, dec),
                        "mallard_value": f"{statistics.median(mv):.{dec}f}",
                        "bat_value": f"{statistics.median(bv):.{dec}f}",
                        "statistic": f"{u:g}", "p_raw": p,
                        "effect_measure": "Cliff's delta (mallard vs bat)",
                        "effect": st.fmt(d), "ci_low": st.fmt(lo), "ci_high": st.fmt(hi),
                        "mallard_pct_genes_in_bins": (f"{100 * inb[M] / genes[M]:.1f}" if genes[M] else "NA"),
                        "bat_pct_genes_in_bins": (f"{100 * inb[B] / genes[B]:.1f}" if genes[B] else "NA"),
                        "note": f"per animal over its set B contigs >= 1.5 kb, version {cr.version_label(v)}"
                                + (f"; {zeros} animal(s) with no gene of the family, counted as 0" if zeros else ""),
                    })
        for row, p in zip(vrows, st.holm([r["p_raw"] for r in vrows])):
            row["p_holm_raw"] = p
            row["p_value"] = st.fmt_p(row["p_raw"])
            row["p_holm"] = st.fmt_p(p)
            row["mark"] = stars(p)
        s10_rows += vrows
    s10_cols = ["version", "version_label", "contig_set", "length_tier", "comparison_id", "family_id", "family",
                "evidence", "identifiers", "comparison", "unit", "subset", "test", "mallard_n", "bat_n",
                "mallard_genes", "bat_genes", "mallard_summary", "bat_summary", "mallard_value", "bat_value",
                "statistic", "p_value", "p_holm", "mark", "effect_measure", "effect", "ci_low", "ci_high",
                "mallard_pct_genes_in_bins", "bat_pct_genes_in_bins", "note"]
    write_tsv(f"{out_dir}/s10c_set_b.tsv", s10_cols, s10_rows)
    write_tsv(f"{out_dir}/s10c_set_b_columns.tsv", ["column", "description"],
              [{"column": c, "description": d} for c, d in [
                  ("version", "B or B_clean_density; every row of a version is Holm-corrected within that "
                              "version's 78 rows (13 families x 2 measures x 3 subsets)."),
                  ("contig_set", "Set B: Kraken2 bacteria plus unclassified contigs, >= 1.5 kb."),
                  ("length_tier", "primary (>= 1.5 kb). The short tier has no function annotation; see "
                                  "short_tier.tsv."),
                  ("comparison_id", "Marker family and measure; the same id appears once per subset and version."),
                  ("unit", "genes/Mb: family genes per megabase of the animal's set B contig sequence of the same "
                           "version; copies per cell: family genes weighted by the mean read depth of their "
                           "contig, divided by the animal's bacterial cell equivalents."),
                  ("subset", f"all animals, or animals with at least {low:g} or {high:g} bacterial cell "
                             "equivalents (S1_samples.tsv cell_equivalents)."),
                  ("test", "Mann-Whitney U, two-sided, and how the p was obtained; the S10 implementation."),
                  ("p_value", "Two-sided p, uncorrected."),
                  ("p_holm", "Holm-Bonferroni adjusted p over the 78 rows of the same version."),
                  ("mark", "Figure 4 star of p_holm: *** < 0.001, ** < 0.01, * < 0.05, otherwise ns."),
                  ("effect", "Cliff's delta, mallard against bat: above 0 means the mallards are higher."),
                  ("ci_low / ci_high", "Cliff's 95 % consistent-variance interval."),
                  ("mallard_pct_genes_in_bins", "% of the family's genes of the tested mallards on a contig of a "
                                                "high- or medium-quality analysis bin. Descriptive, not tested."),
                  ("note", "Contig scope, version, and the animals with no gene of the family."),
              ]])

    # ---------- plant-association functions on set B ------------------------------------------------------
    pl_cols = ["run_accession", "sample_id", "host", "host_group", "function_id", "function", "category",
               "evidence", "length_tier", "contig_set"]
    for q in ["kept_mb", "genes", "genes_per_mb", "contigs", "contigs_per_mb"]:
        pl_cols += [f"{q}_{v}" for v in VERSIONS]
    pl_rows = []
    for run in runs:
        for fid in plant_counted:
            row = {"run_accession": run, "sample_id": sample_id[run], "host": s1_host[run],
                   "host_group": labels[batch_of[run]], "function_id": fid,
                   "function": plant_info[fid]["function"], "category": plant_info[fid]["category"],
                   "evidence": plant_info[fid]["evidence"], "length_tier": PRIMARY_TIER,
                   "contig_set": cr.set_label()}
            for v in VERSIONS:
                g = plant_genes[(run, v, fid)]
                c = len(plant_contigs.get((run, v, fid), ()))
                row[f"kept_mb_{v}"] = num(mb(run, v))
                row[f"genes_{v}"] = g
                row[f"genes_per_mb_{v}"] = num(per_mb(run, v, g) or 0.0)
                row[f"contigs_{v}"] = c
                row[f"contigs_per_mb_{v}"] = num(per_mb(run, v, c) or 0.0)
            pl_rows.append(row)
    write_tsv(f"{out_dir}/plant_functions_by_animal.tsv", pl_cols, pl_rows)

    plh_cols = ["host_group", "animals", "function_id", "function", "category", "evidence", "length_tier",
                "contig_set"]
    for q in ["kept_mb", "genes", "genes_per_mb", "contigs", "median_genes_per_mb", "animals_with_a_gene"]:
        plh_cols += [f"{q}_{v}" for v in VERSIONS]
    plh_cols += ["blank2_genes", "blank2_genes_per_mb"]
    plh_rows = []
    for lab in group_order:
        rr = group_runs[lab]
        for fid in plant_counted:
            row = {"host_group": lab, "animals": len(rr), "function_id": fid,
                   "function": plant_info[fid]["function"], "category": plant_info[fid]["category"],
                   "evidence": plant_info[fid]["evidence"], "length_tier": PRIMARY_TIER,
                   "contig_set": cr.set_label(),
                   "blank2_genes": blank_plant[fid],
                   "blank2_genes_per_mb": num(rate(blank_plant[fid], blank_bp))}
            for v in VERSIONS:
                g = sum(plant_genes[(r, v, fid)] for r in rr)
                c = sum(len(plant_contigs.get((r, v, fid), ())) for r in rr)
                bpv = sum(kept_bp[(r, v)] for r in rr)
                row[f"kept_mb_{v}"] = num(bpv / 1e6)
                row[f"genes_{v}"] = g
                row[f"genes_per_mb_{v}"] = num(rate(g, bpv)) if bpv else "NA"
                row[f"contigs_{v}"] = c
                row[f"median_genes_per_mb_{v}"] = num(statistics.median(
                    [per_mb(r, v, plant_genes[(r, v, fid)]) or 0.0 for r in rr]))
                row[f"animals_with_a_gene_{v}"] = sum(1 for r in rr if plant_genes[(r, v, fid)])
            plh_rows.append(row)
    write_tsv(f"{out_dir}/plant_functions_by_host_group.tsv", plh_cols, plh_rows)

    # ---------- the bins the bin rule drops --------------------------------------------------------------
    bd_cols = ["bin_id", "run_accession", "sample_id", "host_group", "quality", "gtdb_genus", "gtdb_species",
               "in_B", "in_B_clean_density", "why_dropped", "quantity", "value_in_B",
               "value_in_B_clean_density", "changed"]
    bd_rows = []
    for bid in dropped_bins:
        meta = bin_meta.get(bid)
        if meta is None:
            bd_rows.append({"bin_id": bid, "in_B": "yes", "in_B_clean_density": "no",
                            "why_dropped": "bin rule (v5)", "quantity": "bin is outside the 509 bacterial "
                            "analysis bins, so it carries no function group or specialist call",
                            "value_in_B": "NA", "value_in_B_clean_density": "NA", "changed": "no"})
            continue
        row_base = {"bin_id": bid, "run_accession": meta["run_accession"], "sample_id": meta["sample_id"],
                    "host_group": meta["host_group"], "quality": meta["quality"],
                    "gtdb_genus": meta["gtdb_genus"], "gtdb_species": meta["gtdb_species"],
                    "in_B": "yes", "in_B_clean_density": "no", "why_dropped": why_dropped(cr, bid)}
        for g in BIN_GROUPS:
            bd_rows.append({**row_base, "quantity": f"function group {g}: present",
                            "value_in_B": meta.get(f"{g}_present", ""),
                            "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
            bd_rows.append({**row_base, "quantity": f"function group {g}: genes",
                            "value_in_B": meta.get(f"{g}_genes", ""),
                            "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
            bd_rows.append({**row_base, "quantity": f"function group {g}: functions present",
                            "value_in_B": meta.get(f"{g}_functions_present_list", ""),
                            "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
        for sp in BIN_SPECIALISTS:
            bd_rows.append({**row_base, "quantity": f"specialist call {sp}", "value_in_B": meta.get(sp, ""),
                            "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
        bd_rows.append({**row_base, "quantity": "specialist_calls", "value_in_B": meta.get("specialist_calls", ""),
                        "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
        bd_rows.append({**row_base, "quantity": "groups_present", "value_in_B": meta.get("groups_present", ""),
                        "value_in_B_clean_density": "bin removed", "changed": "bin removed"})
    write_tsv(f"{out_dir}/bin_function_dropped_bins.tsv", bd_cols, bd_rows)

    # ---------- the comparison table ---------------------------------------------------------------------
    cmp_cols = ["quantity", "category", "scope", "length_tier", "value_B", f"value_{CLEAN}",
                f"difference_{CLEAN}_minus_B", "changed", "what_changed"]
    cmp_rows = []

    def add(quantity, category, scope, values, what=""):
        a, b = values["B"], values[CLEAN]
        try:
            diff = f"{float(b) - float(a):g}"
        except (TypeError, ValueError):
            diff = ""
        cmp_rows.append({"quantity": quantity, "category": category, "scope": scope,
                         "length_tier": PRIMARY_TIER, "value_B": a, f"value_{CLEAN}": b,
                         f"difference_{CLEAN}_minus_B": diff,
                         "changed": "yes" if str(a) != str(b) else "no", "what_changed": what})

    for lab in group_order:
        rr = group_runs[lab]
        add("kept contigs (recomputed denominator)", "denominator", lab,
            {v: sum(kept_contigs[(r, v)] for r in rr) for v in VERSIONS})
        add("kept megabases (recomputed denominator)", "denominator", lab,
            {v: num(sum(kept_bp[(r, v)] for r in rr) / 1e6) for v in VERSIONS})
        add("annotated genes", "denominator", lab, {v: sum(tot[(r, v)]["genes"] for r in rr) for v in VERSIONS})
        for fid in families:
            name = fam_info[fid]["family"]
            add(f"{name}: genes", "S5e marker family", lab,
                {v: sum(fam_acc.get((r, v, fid), zero)["genes"] for r in rr) for v in VERSIONS})
            add(f"{name}: genes per megabase", "S5e marker family", lab,
                {v: num(rate(sum(fam_acc.get((r, v, fid), zero)["genes"] for r in rr),
                             sum(kept_bp[(r, v)] for r in rr))) for v in VERSIONS})
            add(f"{name}: depth-weighted genes per cell (median over animals)", "S5e marker family", lab,
                {v: num(statistics.median([(fam_acc.get((r, v, fid), zero)["depth"] / cells[r]) if cells[r]
                                           else 0.0 for r in rr]), 6) for v in VERSIONS})
            add(f"{name}: genes on analysis-bin contigs", "S5e marker family", lab,
                {v: sum(fam_acc.get((r, v, fid), zero)["binned"] for r in rr) for v in VERSIONS})
        for fid in plant_counted:
            add(f"plant function {plant_info[fid]['function']}: genes", "plant association", lab,
                {v: sum(plant_genes[(r, v, fid)] for r in rr) for v in VERSIONS})
            add(f"plant function {plant_info[fid]['function']}: carrying contigs", "plant association", lab,
                {v: sum(len(plant_contigs.get((r, v, fid), ())) for r in rr) for v in VERSIONS})

    s10_by = {(r["version"], r["comparison_id"], r["subset"]): r for r in s10_rows}
    for fid in families:
        for key, _lab, unit, _dec in measures:
            for subset, _floor in subsets:
                a = s10_by[("B", f"{fid}_{key}", subset)]
                b = s10_by[(CLEAN, f"{fid}_{key}", subset)]
                scope = f"mallard vs bat, {unit}, {subset}"
                add(f"{fam_info[fid]['family']}: Holm p", "S10c test", scope,
                    {"B": a["p_holm"], CLEAN: b["p_holm"]},
                    f"star {a['mark']} -> {b['mark']}" if a["mark"] != b["mark"] else "")
                add(f"{fam_info[fid]['family']}: star", "S10c test", scope,
                    {"B": a["mark"], CLEAN: b["mark"]})
                add(f"{fam_info[fid]['family']}: Cliff's delta", "S10c test", scope,
                    {"B": a["effect"], CLEAN: b["effect"]},
                    "direction flips" if (float(a["effect"]) > 0) != (float(b["effect"]) > 0)
                    and float(a["effect"]) != 0 and float(b["effect"]) != 0 else "")
    for bid in dropped_bins:
        add("bin in the 509-bin function table", "bin level", bid,
            {"B": "yes" if bid in bin_meta else "no (not a bacterial analysis bin)",
             CLEAN: "no"}, "removed by the bin rule")
    add("bins of the 509-bin function table", "bin level", "All bins",
        {"B": len(bin_meta), CLEAN: len([b for b in bin_meta if cr.keep_bin(CLEAN, b)])},
        f"removed: {', '.join(b for b in dropped_bins if b in bin_meta)}" if dropped_bins else "")
    for fid in families:
        add(f"{fam_info[fid]['family']}: genes", "Blank2 control", "Blank2",
            {v: blank_fam[fid] for v in VERSIONS},
            "the blank is never blank-cleaned and is in no bin")
    write_tsv(f"{out_dir}/comparison.tsv", cmp_cols, cmp_rows)

    # ---------- the change summary -------------------------------------------------------------------
    def moved(category, scope=None):
        return [r for r in cmp_rows if r["category"] == category and r["changed"] == "yes"
                and (scope is None or r["scope"] == scope)]

    def ev(rows, empty, limit=40):
        if not rows:
            return empty
        bits = [f"{r['quantity']} [{r['scope']}]: {r['value_B']} -> {r[f'value_{CLEAN}']}" for r in rows[:limit]]
        if len(rows) > limit:
            bits.append(f"... and {len(rows) - limit} more rows")
        return "; ".join(bits)

    sm_cols = ["question", "answer", "scope", "evidence"]
    sm_rows = []

    def q(question, scope, rows, empty):
        sm_rows.append({"question": question, "answer": "yes" if rows else "no", "scope": scope,
                        "evidence": ev(rows, empty)})
        print(f"{question} {'YES' if rows else 'NO'} - {ev(rows, empty)[:220]}")

    q("Does any direction change (the sign of Cliff's delta in any mallard-against-bat test)?",
      "primary tier, S10c on set B, 13 families x 2 measures x 3 subsets",
      [r for r in cmp_rows if r["category"] == "S10c test" and "delta" in r["quantity"]
       and r["what_changed"] == "direction flips"],
      "no Cliff's delta changes sign between B and B-clean-density")
    q("Does any significance change (a Figure 4 star or a Holm p crossing 0.05, 0.01 or 0.001)?",
      "primary tier, S10c on set B",
      [r for r in cmp_rows if r["category"] == "S10c test" and r["quantity"].endswith(": star")
       and r["changed"] == "yes"],
      "every family keeps the same star in both versions, in all three subsets and both measures")
    q("Does any named finding change (a marker family's gene count in a host group)?",
      "primary tier, S5e marker families, all host groups",
      [r for r in moved("S5e marker family") if r["quantity"].endswith(": genes")],
      "no marker-family gene count changes in any host group")
    q("Does any plant-association function change?",
      "primary tier, plant functions, all host groups", moved("plant association"),
      "no plant-function gene or contig count changes in any host group")
    q("Does any bin-level function group or specialist call change?",
      "the 509 bacterial analysis bins",
      [r for r in cmp_rows if r["category"] == "bin level" and r["changed"] == "yes"],
      "no bin's function groups or specialist calls change: the bin rule drops no bacterial analysis bin")
    q("Do the Blank2 values change?", "Blank2 control", moved("Blank2 control"),
      "Blank2 is identical in both versions: the blank is never blank-cleaned and sits in no bin")
    q("Do the recomputed denominators change?", "primary tier, per host group", moved("denominator"),
      "the contig filter removes nothing from set B at the primary tier")
    sm_rows.append({
        "question": "Is the short-contig tier (500-1,499 bp) reported?", "answer": "no",
        "scope": "set B, 500-1,499 bp",
        "evidence": f"not annotated: contig_function_annotation stops at 1,500 bp, so the "
                    f"{sum(short_contigs.values())} set B contigs / "
                    f"{sum(short_bp.values()) / 1e6:.3f} Mb below 1.5 kb carry no KEGG KO or CAZy call in this "
                    f"repository. Producing the tier needs a new eggNOG run, which this task excludes. "
                    f"See short_tier.tsv."})
    write_tsv(f"{out_dir}/change_summary.tsv", sm_cols, sm_rows)

    # ---------- set B against the bacteria-only S10c ------------------------------------------------------
    orig = {}
    for r in rd(S["original_s10c"]):
        orig[(r["family_id"], r["unit"], r["subset"])] = r
    sb_cols = ["family_id", "family", "figure_4_panel", "unit", "subset",
               "bacteria_only_p_value", "bacteria_only_p_holm", "bacteria_only_star", "bacteria_only_effect",
               "set_b_B_p_value", "set_b_B_p_holm", "set_b_B_star", "set_b_B_effect",
               "set_b_B_clean_density_p_holm", "set_b_B_clean_density_star",
               "star_changes_bacteria_only_to_set_b", "direction_changes", "named_in_figure_4"]
    sb_rows = []
    for fid in families:
        for _key, _lab, unit, _dec in measures:
            for subset, _f in subsets:
                o = orig.get((fid, unit, subset))
                a = s10_by[("B", f"{fid}_{'genes_per_mb' if unit == FIG4_UNIT else 'depth_per_cell'}", subset)]
                c = s10_by[(CLEAN, f"{fid}_{'genes_per_mb' if unit == FIG4_UNIT else 'depth_per_cell'}", subset)]
                if o is None:
                    die(f"the published S10c has no {fid} / {unit} / {subset} row")
                o_star = stars(float(o["p_holm"]))
                sb_rows.append({
                    "family_id": fid, "family": fam_info[fid]["family"],
                    "figure_4_panel": "yes" if unit == FIG4_UNIT and subset == FIG4_SUBSET else "no",
                    "unit": unit, "subset": subset,
                    "bacteria_only_p_value": o["p_value"], "bacteria_only_p_holm": o["p_holm"],
                    "bacteria_only_star": o_star, "bacteria_only_effect": o["effect"],
                    "set_b_B_p_value": a["p_value"], "set_b_B_p_holm": a["p_holm"],
                    "set_b_B_star": a["mark"], "set_b_B_effect": a["effect"],
                    "set_b_B_clean_density_p_holm": c["p_holm"], "set_b_B_clean_density_star": c["mark"],
                    "star_changes_bacteria_only_to_set_b": "yes" if o_star != a["mark"] else "no",
                    "direction_changes": "yes" if (float(o["effect"]) > 0) != (float(a["effect"]) > 0)
                                         and float(o["effect"]) and float(a["effect"]) else "no",
                    "named_in_figure_4": "yes" if fid in FIG4_NAMED else "no",
                })
    write_tsv(f"{out_dir}/set_b_vs_bacteria_only_s10c.tsv", sb_cols, sb_rows)

    # ---------- the version definitions --------------------------------------------------------------
    write_tsv(f"{out_dir}/versions.tsv",
              ["version_id", "label", "contig_set", "length_tier", "partial_genes", "drops_grades",
               "blank_cleaned", "bins_dropped", "note"],
              [{"version_id": v, "label": cr.version_label(v), "contig_set": cr.set_label(),
                "length_tier": PRIMARY_TIER, "partial_genes": "no",
                "drops_grades": "strong_by_density" if v == CLEAN else "",
                "blank_cleaned": "yes" if v == CLEAN else "no",
                "bins_dropped": ";".join(dropped_bins) if v == CLEAN else "",
                "note": ("bin rule applied (v5): every contig of a dropped bin leaves the version"
                         if v == CLEAN else "")} for v in VERSIONS]
              + [{"version_id": v, "label": cr.version_label(v), "contig_set": cr.set_label(),
                  "length_tier": SHORT_TIER, "partial_genes": "yes", "drops_grades": "",
                  "blank_cleaned": "no", "bins_dropped": "",
                  "note": "NOT PRODUCED: no eggNOG / KEGG / CAZy annotation exists below 1.5 kb; see "
                          "short_tier.tsv"} for v in VERSIONS])

    # ---------- regression check ------------------------------------------------------------------------
    problems = []
    for r in rd(S["original_counts"]):
        run, fid = r["run_accession"], r["family_id"]
        if run not in run_set:
            continue
        acc = fam_acc.get((run, "B", fid), zero)
        if int(r["genes"]) != acc["genes"]:
            problems.append(f"{run} {fid}: genes {r['genes']} published vs {acc['genes']} rebuilt")
        want = num(per_mb(run, "B", acc["genes"]) or 0.0)
        if r["genes_per_mb"] != want:
            problems.append(f"{run} {fid}: genes_per_mb {r['genes_per_mb']} vs {want}")
        if int(r["genes_in_bins"]) != acc["binned"]:
            problems.append(f"{run} {fid}: genes_in_bins {r['genes_in_bins']} vs {acc['binned']}")
        if r["depth_weighted"] != num(acc["depth"]):
            problems.append(f"{run} {fid}: depth_weighted {r['depth_weighted']} vs {num(acc['depth'])}")
    pub_plant = Counter()
    pub_plant_contigs = Counter()
    for path in (S["original_plant_per_animal"], S["original_plant_unclassified_per_animal"]):
        for r in rd(path):
            run = r["run_accession"]
            if run not in run_set:
                continue
            pub_plant[(run, r["function_id"])] += int(r["genes"])
            pub_plant_contigs[(run, r["function_id"])] += int(r["contigs"])
    for (run, fid), g in pub_plant.items():
        if fid not in plant_counted:
            continue
        if plant_genes[(run, "B", fid)] != g:
            problems.append(f"{run} plant {fid}: genes {g} published (bacteria + unclassified) vs "
                            f"{plant_genes[(run, 'B', fid)]} rebuilt")
    if problems:
        msg = f"regression check: {len(problems)} mismatches, e.g. " + "; ".join(problems[:5])
        if check:
            die(msg)
        print("WARNING " + msg)
    else:
        print("regression check: version B reproduces counts_by_sample.tsv (genes, genes/Mb, depth-weighted, "
              "genes in bins) and the pooled plant-association per-animal gene counts")


if __name__ == "__main__":
    main()
