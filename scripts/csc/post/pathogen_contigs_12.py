"""Patch 12: the 71-taxon human and animal list on contigs, compared between the five diets, and the bin-level diet
comparison of acquired resistance genes (scripts/csc/post/rules/p12_pathogen_contigs.smk). Anbu, 2026-12-14.

usage:
  pathogen_contigs_12.py taxa BASE EXTENSION RULE_B SIDE_ONLY CONVERSION SAMPLES POST_SAMPLES SAMPLES_DIR S4
                              P9_BINS P9_TAXA EXCLUDED_BINS MARKERS_BY_SAMPLE SETTINGS OUT_DIR STUDY [STUDY ...]
  pathogen_contigs_12.py acquired ACQ S4 EXCLUDED_BINS SAMPLES TAXA_BY_ANIMAL SETTINGS OUT_DIR STUDY [...]

The list
  The 71 targets of groups pathogen (patch 8 list, 57), animal_human (10) and human_opportunist (4) of patch 9's
  target list (pathogen_extended.load_targets: the same aliases, renames and guards). The plant groups are not part of
  it. `category` below is that group.

Contigs (taxa)
  Every contig >= MIN_BP (500) of the sample's assembly whose Kraken2 domain is bacteria or unclassified (set B, the
  rule of every other contig screen: the sample's kraken2/report.txt tree, contig_domain_common.report_lineage). Its
  Kraken2 (NCBI) name is converted to the GTDB name with CONVERSION: the contig's own taxon and each ancestor up to
  the genus are looked up, lowest first; the first row found sets the GTDB name. The converted species and genus are
  then matched exactly as patch 9 matches a bin (a genus target on the genus, a species target on the species; list
  names, gtdb_aliases and the GTDB alphabet-suffix rule). Rule B (a species not reported as a pathogen) is applied to
  contigs as to bins. Rule A (reagent contaminants) is a target-level rule of the bins; its bin verdict is a column
  here and nothing is removed for it on contigs. An unclassified contig or one Kraken2 places above the genus matches
  nothing; it counts in the screened Mb only.

Bins
  Patch 9's kept (target, bin) rows (left_out = no, target not left out by rule A) of the 71 targets, without patch
  10's left-out bins (excluded_bins.tsv), as patch 11 does.

Animal sets (the repeats of the bin test)
  all          every post-set animal with screened contigs
  set_b_<N>mb  the animals with at least N Mb of set B contigs >= 500 bp (set_b_mb of the plant screens,
               markers_by_sample.tsv, the value patch 10h filters on; the value computed here is a column beside it)
  two_studies  the animals of the studies given on the command line (the rule passes pd_studies(): the studies with
               more than two diets)

Test
  Per animal set and row (taxon, category, list): carrier animals (at least one contig) against the diets present,
  Pearson chi-square of the 2 x k table, p by permutation of the diet labels (settings n_perm, seed; p = (1 + number
  of permutations with a statistic >= the observed) / (1 + n_perm)), and the asymptotic p beside it. Each permutation
  shuffles the animals' diets once and every row of the animal set is read off the same shuffle. Benjamini-Hochberg q
  over the tested taxon rows of an animal set, and separately over its category and list rows. A row with no carrier,
  every animal a carrier or a single diet is not tested (NA).

Acquired
  Version 3 (patch 15; the paper's version): ACQ is patch 10e's contigs_only/acquired_tables/acquired_v3_animal_genes.tsv,
  the calls resistance_v3_tables.py reads (rows acquired_v3 = 1). Per animal, acquired_genes_bin_n = the distinct gene
  units of those rows with a bin in bins_509 (a supporting call on a contig of a bacterial analysis bin of the set;
  the column name is the first manuscript's, the bins are the set's), so the carriers are those of S15g / S15n
  (acquired_genes_bin_n > 0). Every animal of the taxa step's by_animal.tsv is an animal here (0 without a row).
  The per-animal table of patch 10e (acquired_v5_by_animal.tsv, columns acquired_genes_bin_n and acquired_genes_bin;
  patch 12 read version 5) is still read when given. Animals per diet with at least one, the same three animal sets
  (set B Mb read from the taxa step's by_animal.tsv) and the same test.

Standard library only.
"""
import csv
import gzip
import glob
import importlib.util
import json
import math
import os
import random
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(TOP, "workflow", "scripts"))
from contig_domain_common import report_lineage  # noqa: E402

DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
DIET_ORDER = ["plant", "insect", "blood", "meat", "fish"]
LIST_GROUPS = ["pathogen", "animal_human", "human_opportunist"]
LIST_NAME = "human_and_animal_list"
SET_B = ("bacteria", "unclassified")
DEFAULTS = {"min_bp": 500, "min_mb": 20, "n_perm": 9999, "seed": 20261214, "expected_targets": 71,
            "min_carriers_taxon_test": 1,
            "presence_pct": [0.05, 0.1],
            "lists": {"human_list": ["pathogen", "human_opportunist"], "animal_list": ["animal_human"]}}


def die(msg):
    sys.exit(f"pathogen_contigs_12: {msg}")


def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def write(path, cols, rows):
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def load_p9():
    spec = importlib.util.spec_from_file_location("pathogen_extended", os.path.join(HERE, "pathogen_extended.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sheet_index(rows):
    idx = {}
    for r in rows:
        for key in [r["sample"]] + [x.strip() for x in re.split(r"[;,]", r.get("runs", "")) if x.strip()]:
            if key in idx and idx[key] is not r:
                die(f"{key} names two rows of the sample sheet")
            idx[key] = r
    return idx


def fmt(x, f="{:.4g}"):
    return "NA" if x is None else f.format(x)


def median(v):
    v = sorted(v)
    n = len(v)
    if not n:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def chi2_sf(x, df):
    """Upper tail of the chi-square distribution, closed form for integer df (as plant_diet_10h.py)."""
    if x <= 0:
        return 1.0
    h = x / 2
    if df % 2 == 0:
        term, s = 1.0, 1.0
        for i in range(1, df // 2):
            term *= h / i
            s += term
        return min(1.0, math.exp(-h) * s)
    s = math.erfc(math.sqrt(h))
    for i in range(1, (df - 1) // 2 + 1):
        s += math.exp((i - 0.5) * math.log(h) - h - math.lgamma(i + 0.5))
    return min(1.0, s)


def bh(ps):
    idx = sorted((p, i) for i, p in enumerate(ps) if p is not None)
    m = len(idx)
    q = [None] * len(ps)
    run = 1.0
    for rank in range(m, 0, -1):
        p, i = idx[rank - 1]
        run = min(run, p * m / rank)
        q[i] = run
    return q


def chisq(counts, sizes, c, n):
    """Pearson chi-square of the 2 x k table (carriers counts[d] of sizes[d] animals; c carriers of n)."""
    p = c / n
    den = p * (1 - p)
    return sum((counts[d] - sizes[d] * p) ** 2 / (sizes[d] * den) for d in range(len(sizes)))


def diet_tests(animals, diet_of, rows, n_perm, seed, min_carriers=None):
    """rows: list of (key, carrier set). Returns key -> dict(statistic, df, p_perm, p_asym, diets).
    min_carriers(key): a row with fewer carriers is not tested (NA), as the bin test's taxa below five carrier animals.

    One shuffle of the animals' diet labels per permutation serves every row: the diets of a row's c carriers under a
    permutation have the distribution of the first c labels of the shuffled list, so each row reads the cumulative
    diet counts of the shuffle at its own c."""
    diets = [d for d in DIET_ORDER if any(diet_of[a] == d for a in animals)]
    di = {d: i for i, d in enumerate(diets)}
    labels = [di[diet_of[a]] for a in animals]
    sizes = [labels.count(i) for i in range(len(diets))]
    n, k = len(animals), len(diets)
    res, todo = {}, []
    for key, car in rows:
        car = [a for a in animals if a in car]
        c = len(car)
        if k < 2 or c == 0 or c == n or (min_carriers and c < min_carriers(key)):
            res[key] = {"statistic": None, "df": k - 1 if k else None, "p_perm": None, "p_asym": None,
                        "diets": ";".join(diets), "carriers": c, "animals": n}
            continue
        counts = [0] * k
        for a in car:
            counts[di[diet_of[a]]] += 1
        x = chisq(counts, sizes, c, n)
        res[key] = {"statistic": x, "df": k - 1, "p_perm": None, "p_asym": chi2_sf(x, k - 1),
                    "diets": ";".join(diets), "carriers": c, "animals": n}
        todo.append((key, c, x))
    if todo:
        rng = random.Random(seed)
        need = sorted({c for _, c, _ in todo})
        ge = {key: 0 for key, _, _ in todo}
        perm = labels[:]
        for _ in range(n_perm):
            rng.shuffle(perm)
            cum, at = [0] * k, {}
            j = 0
            for c in need:
                while j < c:
                    cum[perm[j]] += 1
                    j += 1
                at[c] = cum[:]
            for key, c, x in todo:
                if chisq(at[c], sizes, c, n) >= x - 1e-9 * max(1.0, x):
                    ge[key] += 1
        for key, _, _ in todo:
            res[key]["p_perm"] = (1 + ge[key]) / (1 + n_perm)
    return res


def ranks(values):
    """Average ranks (1-based) and the tie term sum(t^3 - t)."""
    order = sorted(range(len(values)), key=lambda i: values[i])
    r, ties, i = [0.0] * len(values), 0, 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        t = j - i + 1
        ties += t ** 3 - t
        i = j + 1
    return r, ties


def kw_h(rank_sums, sizes, n, tie):
    """Kruskal-Wallis H with the tie correction (as scipy.stats.kruskal)."""
    h = 12 / (n * (n + 1)) * sum(rs * rs / m for rs, m in zip(rank_sums, sizes) if m) - 3 * (n + 1)
    den = 1 - tie / (n ** 3 - n)
    return h / den if den > 0 else None


def kw_tests(animals, diet_of, rows, n_perm, seed):
    """rows: list of (key, {animal: value}). Kruskal-Wallis H of the values between the diets present, p by permutation
    of the diet labels (p = (1 + permutations with H >= observed) / (1 + n_perm); one shuffle per permutation serves
    every row, as diet_tests) and the asymptotic chi-square p (df = diets - 1) beside it. All values equal or a single
    diet: not tested (NA)."""
    diets = [d for d in DIET_ORDER if any(diet_of[a] == d for a in animals)]
    di = {d: i for i, d in enumerate(diets)}
    labels = [di[diet_of[a]] for a in animals]
    sizes = [labels.count(i) for i in range(len(diets))]
    n, k = len(animals), len(diets)
    res, todo = {}, []
    for key, val in rows:
        v = [val[a] for a in animals]
        r, tie = ranks(v)
        h = None
        if k >= 2 and n > 1 and len(set(v)) > 1:
            rs = [0.0] * k
            for lab, x in zip(labels, r):
                rs[lab] += x
            h = kw_h(rs, sizes, n, tie)
        res[key] = {"H": h, "df": k - 1, "p_perm": None, "p_asym": None if h is None else chi2_sf(h, k - 1),
                    "diets": ";".join(diets), "animals": n}
        if h is not None:
            todo.append((key, r, tie, h))
    if todo:
        rng = random.Random(seed)
        ge = {key: 0 for key, *_ in todo}
        perm = labels[:]
        for _ in range(n_perm):
            rng.shuffle(perm)
            for key, r, tie, h in todo:
                rs = [0.0] * k
                for lab, x in zip(perm, r):
                    rs[lab] += x
                if kw_h(rs, sizes, n, tie) >= h - 1e-9 * max(1.0, h):
                    ge[key] += 1
        for key, *_ in todo:
            res[key]["p_perm"] = (1 + ge[key]) / (1 + n_perm)
    return res


def quantile(v, q):
    """Linear interpolation between order statistics (type 7: R's default, numpy's default)."""
    v = sorted(v)
    if not v:
        return None
    h = (len(v) - 1) * q
    lo = math.floor(h)
    return v[lo] + (h - lo) * (v[min(lo + 1, len(v) - 1)] - v[lo])


def pct_tag(pct):
    return f"{pct:g}pct"


def animal_sets(animals, meta, min_mb, studies):
    name = f"set_b_{min_mb:g}mb"
    return [("all", list(animals)),
            (name, [a for a in animals if meta[a]["set_b_mb"] is not None and meta[a]["set_b_mb"] >= min_mb]),
            ("two_studies", [a for a in animals if meta[a]["study"] in studies])]


# ---- taxa on contigs -------------------------------------------------------------------------------------------------
def report_tree(path):
    """taxid -> list of (rank, name), the taxon itself first and then its ancestors."""
    out, stack = {}, []
    with open(path) as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            raw = f[5]
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            stack = stack[:depth] + [(f[3], raw.strip())]
            out[f[4]] = list(reversed(stack))
    return out


def classify(path, conv, norm):
    """The contig's converted (genus, species, gtdb_name, conversion row, ncbi_name) from its lineage."""
    if not path:
        return None
    ncbi_name = path[0][1]
    genus = species = ""
    for rank, name in path:
        if not species and rank == "S":
            species = name
        if rank == "G":
            genus = name
            break
    for rank, name in path:
        if name in conv:
            c = conv[name]
            g = norm(c["gtdb_name"]).split(" ")
            gtdb_species = " ".join(g[:2]) if len(g) >= 2 and c["ncbi_rank"] != "genus" else ""
            return {"genus": g[0], "species": gtdb_species, "gtdb_name": c["gtdb_name"], "conv": c,
                    "ncbi_name": ncbi_name, "ncbi_matched": name, "ncbi_species": species, "ncbi_genus": genus}
        if rank == "G":
            break
    if not genus:
        return None                                         # above the genus: matches nothing
    return {"genus": norm(genus), "species": norm(species), "gtdb_name": species or genus, "conv": None,
            "ncbi_name": ncbi_name, "ncbi_matched": "", "ncbi_species": species, "ncbi_genus": genus}


def taxa(base, ext, ruleb_path, side_only, conv_path, samples_path, post_samples_path, sdir, s4_path, p9_bins_path,
         p9_taxa_path, excluded_path, markers_path, settings_json, out, studies):
    st = {**DEFAULTS, **json.loads(settings_json)}
    p9 = load_p9()
    norm = p9.norm
    targets, _renames = p9.load_targets(base, ext, side_only)
    targets = [t for t in targets if t["group"] in LIST_GROUPS]
    if len(targets) != st["expected_targets"]:
        die(f"{len(targets)} targets in groups {LIST_GROUPS}, expected {st['expected_targets']}")
    by_label = {t["label"]: t for t in targets}
    pcts = [float(x) for x in st["presence_pct"]]
    if not pcts or any(x <= 0 for x in pcts) or len(set(pcts)) != len(pcts):
        die(f"presence_pct must be distinct positive percentages, the first the main one: {st['presence_pct']}")
    tags = [pct_tag(x) for x in pcts]
    # The human and animal lists (patch 14c): from the category files of pathogen_two_groups.py when the settings name
    # them (list_categories: label -> category; the part after the last '_' is the list, e.g. established_human ->
    # human_list), otherwise from groups of patch 9's list (settings `lists`).
    labels_of, desc_of = {}, {}
    if st.get("list_categories"):
        cat = {}
        for path in st["list_categories"]:
            for r in read(path):
                cat[r["label"]] = r["category"]
        miss = sorted(lab for lab in by_label if lab not in cat)
        if miss:
            die(f"{len(miss)} list taxa have no category in {st['list_categories']}: {miss}")
        for lab in by_label:
            ln = cat[lab].split("_")[-1] + "_list"
            if ln not in ("human_list", "animal_list"):
                die(f"{lab}: category {cat[lab]!r} ends neither in _human nor in _animal")
            labels_of.setdefault(ln, set()).add(lab)
        for ln in ("human_list", "animal_list"):
            labels_of.setdefault(ln, set())
            desc_of[ln] = f"category *_{ln[:-5]} of " + ";".join(os.path.basename(x) for x in st["list_categories"])
    else:
        for ln, gs in st["lists"].items():
            if ln in LIST_GROUPS or ln == LIST_NAME or not gs or any(g not in LIST_GROUPS for g in gs):
                die(f"list {ln!r}: groups {gs} must be a non-empty subset of {LIST_GROUPS} under a new name")
            labels_of[ln] = {lab for lab, t in by_label.items() if t["group"] in gs}
            desc_of[ln] = ";".join(gs)
    lists = list(labels_of)
    non_pathogen = {norm(r["species"]) for r in read(ruleb_path)}
    conv = {}
    for r in read(conv_path):
        if r["ncbi_name"] in conv:
            die(f"{r['ncbi_name']} has two rows in {conv_path}")
        if r.get("target_label") and r["target_label"] not in by_label:
            die(f"{conv_path}: target_label {r['target_label']!r} is not a label of the list")
        conv[r["ncbi_name"]] = r

    sheet = sheet_index(read(samples_path))
    post = [x.strip() for x in open(post_samples_path) if x.strip()]
    meta = {}
    for s in post:
        r = sheet.get(s)
        if r is None:
            die(f"{s} is not in {samples_path}")
        if r["diet"] not in DIET5:
            die(f"{s}: diet {r['diet']!r} is none of {sorted(DIET5)}")
        meta[s] = {"sample": s, "study": r.get("study", ""), "species": r.get("species", ""),
                   "diet_sheet": r["diet"], "diet": DIET5[r["diet"]], "set_b_mb": None, "set_b_mb_here": None}
    plant_mb = {}
    if markers_path and os.path.exists(markers_path):
        for r in read(markers_path):
            if r.get("set_b_mb") not in (None, "", "NA"):
                plant_mb.setdefault(r["sample"], float(r["set_b_mb"]))

    # S4 bins: the analysed bacterial bins without patch 10's left-out bins (patch 11's filter).
    left_out_bins = {r["bin_id"] for r in read(excluded_path)} if os.path.getsize(excluded_path) else set()
    s4 = {}
    for b in read(s4_path):
        if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes" and b.get("eukaryotic_flag") != "yes" \
                and b["bin_id"] not in left_out_bins:
            sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", ""))
            if sr is not None:
                s4[(sr["sample"], b["bin"])] = b

    # ---- every animal's set B contigs ------------------------------------------------------------------------------
    hits = {}            # (animal, label) -> {"contigs", "bp", "longest", "in_bin", "bins"}
    conv_used = {}       # (ncbi_matched, gtdb_name, label) -> {"contigs", "bp", "animals"}
    pairs = {}           # (ncbi species of the contig, gtdb species of its bin) -> counts
    missing = []
    for s in post:
        base_dir = f"{sdir}/{s}"
        labels_p, rep_p = f"{base_dir}/contig_labels.tsv.gz", f"{base_dir}/kraken2/report.txt"
        if not (os.path.exists(labels_p) and os.path.exists(rep_p)):
            missing.append(s)
            continue
        dom = report_lineage(rep_p)
        tree = report_tree(rep_p)
        bin_of = {}
        for fa in glob.glob(f"{base_dir}/bins/refined_bins/*.fa"):
            b = os.path.basename(fa)[:-3]
            with open(fa) as h:
                for line in h:
                    if line.startswith(">"):
                        bin_of[line[1:].split()[0]] = b
        bp_b, n_b, n_all, cache = 0, 0, 0, {}
        with gzip.open(labels_p, "rt") as h:
            for r in csv.DictReader(h, delimiter="\t"):
                n_all += 1
                L = int(r["length"])
                if L < st["min_bp"]:
                    continue
                tx = r["kraken2_taxid"] or "0"
                d = "unclassified" if tx == "0" else dom.get(tx, ("unclassified", ""))[0]
                if d not in SET_B:
                    continue
                bp_b += L
                n_b += 1
                if tx == "0":
                    continue
                if tx not in cache:
                    cache[tx] = classify(tree.get(tx), conv, norm)
                c = cache[tx]
                if c is None:
                    continue
                matched = set()
                if c["conv"] is not None and c["conv"].get("target_label"):
                    matched.add(c["conv"]["target_label"])
                elif not (c["species"] and c["species"] in non_pathogen):
                    for t in targets:
                        if (t["rank"] == "genus" and c["genus"] in t["names"]) or \
                                (c["species"] and c["species"] in t["names"]):
                            matched.add(t["label"])
                b = bin_of.get(r["contig"], "")
                ab = s4.get((s, b)) if b else None
                if ab is not None and c["ncbi_species"]:
                    gs = norm(ab.get("gtdb_species", ""))
                    on_list_bin = {t["label"] for t in targets
                                   if (t["rank"] == "genus" and norm(ab.get("gtdb_genus", "")) in t["names"])
                                   or (gs and gs in t["names"])}
                    if matched or on_list_bin:
                        gg = norm(ab.get("gtdb_genus", ""))
                        key = (c["ncbi_species"], c["gtdb_name"],
                               gs or (f"{gg} (genus only)" if gg else "(no GTDB genus)"))
                        e = pairs.setdefault(key, {"contigs": 0, "bp": 0, "bins": set(), "animals": set(),
                                                   "by_contig": ";".join(sorted(matched)),
                                                   "by_bin": ";".join(sorted(on_list_bin))})
                        e["contigs"] += 1
                        e["bp"] += L
                        e["bins"].add((s, b))
                        e["animals"].add(s)
                for label in matched:
                    e = hits.setdefault((s, label), {"contigs": 0, "bp": 0, "longest": 0, "in_bin": 0,
                                                     "bins": set(), "names": set()})
                    e["contigs"] += 1
                    e["bp"] += L
                    e["longest"] = max(e["longest"], L)
                    e["names"].add(c["gtdb_name"])
                    if ab is not None:
                        e["in_bin"] += 1
                        e["bins"].add(b)
                    if c["conv"] is not None:
                        k = (c["ncbi_matched"], c["gtdb_name"], label)
                        u = conv_used.setdefault(k, {"contigs": 0, "bp": 0, "animals": set()})
                        u["contigs"] += 1
                        u["bp"] += L
                        u["animals"].add(s)
        meta[s]["set_b_mb_here"] = bp_b / 1e6
        meta[s]["set_b_contigs"] = n_b
        meta[s]["labelled_contigs"] = n_all
        meta[s]["set_b_mb"] = plant_mb.get(s, bp_b / 1e6)
    if missing:
        die(f"{len(missing)} post-set animals have no contig_labels.tsv.gz or kraken2/report.txt, e.g. {missing[:5]}")
    animals = [s for s in post]
    no_plant = [s for s in animals if s not in plant_mb]
    differ = [s for s in animals if s in plant_mb and abs(plant_mb[s] - meta[s]["set_b_mb_here"]) > 0.01]

    # ---- bins (patch 9) --------------------------------------------------------------------------------------------
    p9_taxa = {r["label"]: r for r in read(p9_taxa_path)}
    rule_a = {lab for lab, r in p9_taxa.items() if r.get("left_out") == "yes"}
    bin_animals, bin_count = {}, {}
    all_bin_animals, all_bin_count = {}, {}
    for r in read(p9_bins_path):
        if r["label"] not in by_label:
            continue
        # Every bin row of the taxon, whatever rule left it out (the bin side of pathogen_two_groups.py).
        sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
        if sr is not None and sr["sample"] in meta:
            all_bin_animals.setdefault(r["label"], set()).add(sr["sample"])
            all_bin_count[r["label"]] = all_bin_count.get(r["label"], 0) + 1
        if r.get("left_out") != "no" or r["label"] in rule_a:
            continue
        if r["bin_id"] in left_out_bins:
            continue
        sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
        if sr is None or sr["sample"] not in meta:
            continue
        bin_animals.setdefault(r["label"], set()).add(sr["sample"])
        bin_count[r["label"]] = bin_count.get(r["label"], 0) + 1

    # ---- presence: the relative rule -------------------------------------------------------------------------------
    # A taxon is present in an animal when its contigs are at least pct % of the animal's set B contigs >= min_bp (the
    # contig set the numerator is counted on: Kraken2 bacteria + unclassified, >= 500 bp). One contig is enough only
    # where pct % of the denominator is at most one contig.
    def present(s, lab, pct):
        e = hits.get((s, lab))
        den = meta[s]["set_b_contigs"]
        return bool(e) and den > 0 and e["contigs"] * 100 >= pct * den - 1e-9

    any_car = {t["label"]: {s for (s, lab) in hits if lab == t["label"]} for t in targets}
    car = {tag: {lab: {s for s in any_car[lab] if present(s, lab, pct)} for lab in by_label}
           for tag, pct in zip(tags, pcts)}
    main = tags[0]

    # ---- per taxon -------------------------------------------------------------------------------------------------
    taxon_rows = []
    for t in targets:
        lab = t["label"]
        c, b = car[main][lab], bin_animals.get(lab, set())
        hs = [hits[(s, lab)] for s in any_car[lab]]
        hp = [hits[(s, lab)] for s in c]

        def found(cc):
            return "contigs_and_bins" if cc and b else "contigs_only" if cc else "bins_only" if b else "not_found"
        row = {"label": lab, "category": t["group"], "rank": t["rank"], "grain": t["grain"],
               "gtdb_names_on_contigs": ";".join(sorted({n for h in hs for n in h["names"]})),
               "contig_animals": len(c)}
        for tag in tags[1:]:
            row[f"contig_animals_{tag}"] = len(car[tag][lab])
        row.update({
            "animals_with_any_contig": len(any_car[lab]),
            "contigs": sum(h["contigs"] for h in hp), "contig_bp": sum(h["bp"] for h in hp),
            "contigs_any_animal": sum(h["contigs"] for h in hs),
            "median_contigs_per_animal": fmt(median([h["contigs"] for h in hp]), "{:g}"),
            "median_contig_share_pct": fmt(median([100 * hits[(s, lab)]["contigs"] / meta[s]["set_b_contigs"]
                                                  for s in c])),
            "longest_contig_bp": max([h["longest"] for h in hp] or [0]),
            "contig_studies": len({meta[s]["study"] for s in c}),
            "contig_diets": ";".join(d for d in DIET_ORDER if any(meta[s]["diet"] == d for s in c)),
            "animals_with_target_contig_in_analysed_bin": sum(1 for h in hp if h["in_bin"]),
            "bin_animals": len(b), "bins": bin_count.get(lab, 0), "animals_contigs_and_bins": len(c & b),
            "animals_contigs_only": len(c - b), "animals_bins_only": len(b - c), "found_as": found(c)})
        for tag in tags[1:]:
            row[f"found_as_{tag}"] = found(car[tag][lab])
        row["found_as_any_contig"] = found(any_car[lab])
        row["bin_rule_a_left_out"] = "yes" if lab in rule_a else "no"
        row["bin_animals_any_bin_row"] = len(all_bin_animals.get(lab, set()))
        row["bins_any_bin_row"] = all_bin_count.get(lab, 0)
        row["list"] = ";".join(ln for ln in lists if lab in labels_of[ln])
        taxon_rows.append(row)

    # ---- per animal ------------------------------------------------------------------------------------------------
    sets = animal_sets(animals, meta, st["min_mb"], set(studies))
    set_names = [n for n, _ in sets]
    # The per-animal levels: each category, each list of the settings and the whole list.
    for g in LIST_GROUPS:
        labels_of[g], desc_of[g] = {lab for lab, t in by_label.items() if t["group"] == g}, g
    labels_of[LIST_NAME], desc_of[LIST_NAME] = set(by_label), ";".join(LIST_GROUPS)
    groups_of = {nm: labels_of[nm] for nm in LIST_GROUPS + lists + [LIST_NAME]}
    lv_of = {**{g: "category" for g in LIST_GROUPS}, **{ln: "list" for ln in lists}, LIST_NAME: "list"}
    animal_rows, n_present = [], {}
    for s in animals:
        m = meta[s]
        row = {"sample": s, "study": m["study"], "species": m["species"], "diet_sheet": m["diet_sheet"],
               "diet": m["diet"], "set_b_mb": fmt(m["set_b_mb"], "{:.3f}"),
               "set_b_mb_computed_here": fmt(m["set_b_mb_here"], "{:.3f}"),
               "set_b_contigs": m["set_b_contigs"], "labelled_contigs_all_lengths": m["labelled_contigs"],
               **{f"in_{n}": "yes" if s in a else "no" for n, a in sets}}
        for tag, pct in zip(tags, pcts):
            row[f"contigs_needed_{tag}"] = math.ceil(pct * m["set_b_contigs"] / 100 - 1e-9) or 1
            mine = sorted(lab for lab in by_label if s in car[tag][lab])
            for name, gs in groups_of.items():
                n_present[(s, tag, name)] = sum(1 for lab in mine if lab in gs)
                row[f"{name}_taxa_n_{tag}"] = n_present[(s, tag, name)]
            row[f"taxa_present_{tag}"] = ";".join(mine)
        mine_any = sorted(lab for lab in by_label if s in any_car[lab])
        row["taxa_on_any_contig_n"] = len(mine_any)
        row["taxa_on_any_contig"] = ";".join(mine_any)
        bins_here = sorted(lab for lab, a in bin_animals.items() if s in a)
        row["taxa_as_bins_n"] = len(bins_here)
        row["taxa_as_bins"] = ";".join(bins_here)
        animal_rows.append(row)
    arow = {r["sample"]: r for r in animal_rows}

    # ---- per diet: shares (chi-square) and taxa per animal (Kruskal-Wallis) ---------------------------------------
    diet_of = {s: meta[s]["diet"] for s in animals}
    diet_rows, test_rows, count_rows, kw_rows = [], [], [], []
    for tag, pct in zip(tags, pcts):
        levels = [("taxon", lab, car[tag][lab]) for lab in by_label]
        levels += [(lv_of[nm], nm, {s for s in animals if n_present[(s, tag, nm)]}) for nm in groups_of]

        def per_animal(s, level, name):
            if level == "taxon":
                return hits[(s, name)]["contigs"] if (s, name) in hits else 0
            return n_present[(s, tag, name)]

        for set_name, members in sets:
            res = diet_tests(members, diet_of, [((lv, nm), c) for lv, nm, c in levels], st["n_perm"], st["seed"],
                             lambda key: st["min_carriers_taxon_test"] if key[0] == "taxon" else 1)
            for fam in (("taxon",), ("category", "list")):
                keys = [(lv, nm) for lv, nm, _ in levels if lv in fam]
                qs = bh([res[k]["p_perm"] for k in keys])
                qa = bh([res[k]["p_asym"] for k in keys])
                for k, q, q_a in zip(keys, qs, qa):
                    res[k]["q"], res[k]["q_asym"] = q, q_a
            for lv, nm, c in levels:
                r = res[(lv, nm)]
                cat = by_label[nm]["group"] if lv == "taxon" else (nm if lv == "category" else "all")
                row = {"presence_rule": tag, "animal_set": set_name, "level": lv, "name": nm, "category": cat,
                       "animals": r["animals"], "carrier_animals": r["carriers"], "diets": r["diets"],
                       "chi_square": fmt(r["statistic"]), "df": "NA" if r["statistic"] is None else r["df"],
                       "p_asymptotic": fmt(r["p_asym"]), "q_bh_asymptotic": fmt(r.get("q_asym")),
                       "p_permutation": fmt(r["p_perm"]), "q_bh": fmt(r.get("q")),
                       "bh_family": f"tested taxon rows (>= {st['min_carriers_taxon_test']} carrier animals) of the "
                       "animal set and rule" if lv == "taxon"
                       else "category and list rows of the animal set and rule",
                       "n_perm": st["n_perm"]}
                for d in DIET_ORDER:
                    dm = [s for s in members if diet_of[s] == d]
                    cc = [s for s in dm if s in c]
                    row[f"{d}_carriers_of_n"] = f"{len(cc)}/{len(dm)}"
                test_rows.append(row)
                for d in DIET_ORDER:
                    dm = [s for s in members if diet_of[s] == d]
                    if not dm:
                        continue
                    cc = [s for s in dm if s in c]
                    vals = [per_animal(s, lv, nm) for s in dm]
                    diet_rows.append({
                        "presence_rule": tag, "animal_set": set_name, "level": lv, "name": nm, "category": cat,
                        "diet": d, "animals": len(dm), "carrier_animals": len(cc),
                        "share_pct": f"{100 * len(cc) / len(dm):.1f}",
                        "measure": "contigs of the taxon per animal" if lv == "taxon"
                        else "taxa of the list present per animal",
                        "median_per_animal": fmt(median(vals), "{:g}"),
                        "median_per_carrier": fmt(median([v for s, v in zip(dm, vals) if s in c]), "{:g}"),
                        "sum": sum(vals)})

            # Taxa present per animal, compared between the diets (category, list and whole-list rows).
            kw_keys = [(lv_of[nm], nm) for nm in groups_of]
            kres = kw_tests(members, diet_of, [(k, {s: n_present[(s, tag, k[1])] for s in members})
                                               for k in kw_keys], st["n_perm"], st["seed"])
            qs = bh([kres[k]["p_perm"] for k in kw_keys])
            qa = bh([kres[k]["p_asym"] for k in kw_keys])
            for k, q, q_a in zip(kw_keys, qs, qa):
                r = kres[k]
                krow = {"presence_rule": tag, "animal_set": set_name, "level": k[0], "name": k[1],
                        "groups": desc_of[k[1]], "animals": r["animals"], "diets": r["diets"],
                        "kruskal_wallis_H": fmt(r["H"]), "df": "NA" if r["H"] is None else r["df"],
                        "p_asymptotic": fmt(r["p_asym"]), "q_bh_asymptotic": fmt(q_a),
                        "p_permutation": fmt(r["p_perm"]), "q_bh": fmt(q),
                        "bh_family": "category and list rows of the animal set and rule", "n_perm": st["n_perm"],
                        "seed": st["seed"]}
                for d in DIET_ORDER:
                    v = [n_present[(s, tag, k[1])] for s in members if diet_of[s] == d]
                    krow[f"{d}_median"] = fmt(median(v), "{:g}")
                    if v:
                        count_rows.append({
                            "presence_rule": tag, "animal_set": set_name, "level": k[0], "name": k[1],
                            "groups": desc_of[k[1]], "diet": d, "animals": len(v),
                            "animals_with_a_taxon": sum(1 for x in v if x), "median": fmt(median(v), "{:g}"),
                            "q1": fmt(quantile(v, 0.25), "{:g}"), "q3": fmt(quantile(v, 0.75), "{:g}"),
                            "min": min(v), "max": max(v), "mean": f"{sum(v) / len(v):.2f}"})
                kw_rows.append(krow)
    # ---- name conversion -------------------------------------------------------------------------------------------
    conv_rows = []
    for name, r in conv.items():
        used = [(k, v) for k, v in conv_used.items() if k[0] == name]
        labs = sorted({k[2] for k, _ in used})
        conv_rows.append({"ncbi_name": name, "ncbi_rank": r["ncbi_rank"], "gtdb_name": r["gtdb_name"],
                          "list_taxa": ";".join(labs) or (r.get("target_label") or ""),
                          "contigs_converted": sum(v["contigs"] for _, v in used),
                          "bp_converted": sum(v["bp"] for _, v in used),
                          "animals": len(set().union(*[v["animals"] for _, v in used] or [set()])),
                          "basis": r["basis"], "note": r.get("note", "")})
    pair_rows = []
    for (ncbi_sp, conv_name, gtdb_sp), e in sorted(pairs.items(), key=lambda x: -x[1]["bp"]):
        pair_rows.append({"ncbi_species_of_contig": ncbi_sp, "name_after_conversion": conv_name,
                          "gtdb_name_of_bin": gtdb_sp, "list_taxa_by_contig_name": e["by_contig"],
                          "list_taxa_by_bin_name": e["by_bin"],
                          "agree": "yes" if e["by_contig"] == e["by_bin"] else "no",
                          "contigs": e["contigs"], "bp": e["bp"], "bins": len(e["bins"]),
                          "animals": len(e["animals"])})

    # ---- summary ---------------------------------------------------------------------------------------------------
    def nf(tag):
        col = "found_as" if tag == main else f"found_as_{tag}"
        return {k: sum(1 for r in taxon_rows if r[col] == k)
                for k in ("contigs_and_bins", "contigs_only", "bins_only", "not_found")}
    any_b = {s for s in animals if arow[s]["taxa_as_bins_n"]}
    # S12ag: for each presence rule and list, the list taxa found on contigs and how many of them are also bins.
    found_rows = []
    for tag in tags + ["any"]:
        col = "found_as" if tag == main else ("found_as_any_contig" if tag == "any" else f"found_as_{tag}")
        for name, gs in groups_of.items():
            mine = [r for r in taxon_rows if r["label"] in gs]
            n = {k: sum(1 for r in mine if r[col] == k)
                 for k in ("contigs_and_bins", "contigs_only", "bins_only", "not_found")}
            found_rows.append({"presence_rule": "any_contig" if tag == "any" else tag, "level": lv_of[name],
                               "name": name, "groups": desc_of[name], "taxa_in_list": len(mine),
                               "found_on_contigs": n["contigs_and_bins"] + n["contigs_only"],
                               "found_on_contigs_and_as_bins": n["contigs_and_bins"],
                               "found_only_on_contigs": n["contigs_only"], "found_only_as_bins": n["bins_only"],
                               "taxa_as_bins": n["contigs_and_bins"] + n["bins_only"], "not_found": n["not_found"],
                               "taxa_with_any_bin_row": sum(1 for r in mine if r["bin_animals_any_bin_row"]),
                               "found_on_contigs_with_any_bin_row": sum(
                                   1 for r in mine if r["bin_animals_any_bin_row"]
                                   and r[col] in ("contigs_and_bins", "contigs_only"))})
    summ = [("list taxa", len(targets)),
            ("taxa per list", "; ".join(f"{nm} {len(gs)}" for nm, gs in groups_of.items())),
            ("presence rule", f"contigs of the taxon >= pct % of the animal's set B contigs >= {st['min_bp']} bp; "
                              f"main {pcts[0]:g} %, check {', '.join(f'{x:g} %' for x in pcts[1:]) or 'none'}")]
    for r in found_rows:
        summ.append((f"{r['presence_rule']}: {r['name']}: found on contigs / also as bins / only on contigs "
                     f"(of {r['taxa_in_list']})",
                     f"{r['found_on_contigs']} / {r['found_on_contigs_and_as_bins']} / {r['found_only_on_contigs']}"
                     f"; with any bin row (as pathogen_two_groups.py): {r['taxa_with_any_bin_row']} taxa, "
                     f"{r['found_on_contigs_with_any_bin_row']} of them found on contigs"))
    for tag in tags:
        n_found = nf(tag)
        any_c = {s for s in animals if arow[s][f"{LIST_NAME}_taxa_n_{tag}"]}
        summ += [(f"{tag}: taxa found on contigs", n_found["contigs_and_bins"] + n_found["contigs_only"]),
                 (f"{tag}: taxa on contigs and as bins", n_found["contigs_and_bins"]),
                 (f"{tag}: taxa on contigs only", n_found["contigs_only"]),
                 (f"{tag}: taxa as bins only", n_found["bins_only"]),
                 (f"{tag}: taxa not found", n_found["not_found"]),
                 (f"{tag}: animals with at least one list taxon present", len(any_c)),
                 (f"{tag}: animals with a list taxon present and as a bin", len(any_c & any_b))]
        for name in groups_of:
            summ.append((f"{tag}: {name}: animals with a taxon present",
                         sum(1 for s in animals if n_present[(s, tag, name)])))
            summ.append((f"{tag}: {name}: median taxa per animal by diet ({'/'.join(DIET_ORDER)})",
                         "/".join(fmt(median([n_present[(s, tag, name)] for s in animals if diet_of[s] == d]), "{:g}")
                                  for d in DIET_ORDER)))
    summ += [("any contig (the earlier rule): taxa found on contigs",
              sum(1 for r in taxon_rows if r["found_as_any_contig"] in ("contigs_and_bins", "contigs_only"))),
             ("taxa found as bins", sum(1 for r in taxon_rows if r["bin_animals"])),
             ("animals screened", len(animals)),
             ("animals with at least one list taxon as a bin", len(any_b)),
             ("median set B contigs per animal", fmt(median([meta[s]["set_b_contigs"] for s in animals]), "{:g}")),
             ("NCBI names converted (rows with a contig)", sum(1 for r in conv_rows if r["contigs_converted"])),
             ("contigs converted (any animal)", sum(r["contigs_converted"] for r in conv_rows)),
             ("animals in set_b set", sum(1 for s in animals if arow[s][f"in_{set_names[1]}"] == "yes")),
             ("animals in two_studies set", sum(1 for s in animals if arow[s]["in_two_studies"] == "yes")),
             ("two_studies", ";".join(studies)),
             ("animals without a plant-screen set_b_mb (value computed here used)", len(no_plant)),
             ("animals whose set_b_mb differs from the one computed here by > 0.01 Mb", len(differ))]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/name_conversion.tsv", list(conv_rows[0].keys()) if conv_rows else ["ncbi_name"], conv_rows)
    write(f"{out}/name_pairs_in_bins.tsv",
          ["ncbi_species_of_contig", "name_after_conversion", "gtdb_name_of_bin", "list_taxa_by_contig_name",
           "list_taxa_by_bin_name", "agree", "contigs", "bp", "bins", "animals"], pair_rows)
    write(f"{out}/taxa_contigs.tsv", list(taxon_rows[0].keys()), taxon_rows)
    write(f"{out}/by_animal.tsv", list(animal_rows[0].keys()), animal_rows)
    write(f"{out}/by_diet.tsv", ["presence_rule", "animal_set", "level", "name", "category", "diet", "animals",
                                 "carrier_animals", "share_pct", "measure", "median_per_animal", "median_per_carrier",
                                 "sum"], diet_rows)
    write(f"{out}/tests.tsv", list(test_rows[0].keys()), test_rows)
    write(f"{out}/taxa_per_animal_by_diet.tsv", list(count_rows[0].keys()), count_rows)
    write(f"{out}/taxa_per_animal_tests.tsv", list(kw_rows[0].keys()), kw_rows)
    write(f"{out}/taxa_found_by_list.tsv", list(found_rows[0].keys()), found_rows)
    write(f"{out}/summary.tsv", ["item", "value"], [{"item": k, "value": v} for k, v in summ])
    print("\n".join(f"{k}: {v}" for k, v in summ) + f"\n-> {out}")


# ---- acquired genes in bins ------------------------------------------------------------------------------------------
def acquired_rows(acq_path):
    """One row per animal with run_accession, sample_id, acquired_genes_bin_n and acquired_genes_bin, from version 3's
    acquired_v3_animal_genes.tsv (one row per animal and gene unit) or from a per-animal table of patch 10e."""
    rows = read(acq_path)
    if rows and {"gene_unit", "acquired_v3", "bins_509"} <= set(rows[0]):
        per = {}
        for r in rows:
            e = per.setdefault(r["run_accession"], {"run_accession": r["run_accession"],
                                                    "sample_id": r.get("sample_id", ""), "units": set()})
            if r["acquired_v3"] == "1" and any(b for b in r["bins_509"].split(";")):
                e["units"].add(r["gene_unit"])
        return [{"run_accession": e["run_accession"], "sample_id": e["sample_id"],
                 "acquired_genes_bin_n": str(len(e["units"])), "acquired_genes_bin": ";".join(sorted(e["units"]))}
                for e in per.values()]
    for c in ("run_accession", "acquired_genes_bin_n", "acquired_genes_bin"):
        if rows and c not in rows[0]:
            die(f"{acq_path} has no column {c} (and is not acquired_v3_animal_genes.tsv)")
    return rows


def acquired(acq_path, s4_path, excluded_path, samples_path, taxa_by_animal, settings_json, out, studies):
    st = {**DEFAULTS, **json.loads(settings_json)}
    sheet = sheet_index(read(samples_path))
    ta = {r["sample"]: r for r in read(taxa_by_animal)}
    left_out_bins = {r["bin_id"] for r in read(excluded_path)} if os.path.getsize(excluded_path) else set()
    with_bins = {}
    for b in read(s4_path):
        if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes" and b.get("eukaryotic_flag") != "yes" \
                and b["bin_id"] not in left_out_bins:
            sr = sheet.get(b["run_accession"]) or sheet.get(b.get("sample_id", ""))
            if sr is not None:
                with_bins[sr["sample"]] = with_bins.get(sr["sample"], 0) + 1
    rows = acquired_rows(acq_path)
    meta, carriers, animal_rows = {}, set(), []
    seen = set()
    for r in rows:
        sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
        if sr is None:
            die(f"{r['run_accession']} is not in {samples_path}")
        s = sr["sample"]
        if s not in ta:
            die(f"{s} has acquired genes rows but no row in {taxa_by_animal}")
        seen.add(s)
        meta[s] = {"study": sr.get("study", ""), "diet": DIET5[sr["diet"]],
                   "set_b_mb": None if ta[s]["set_b_mb"] == "NA" else float(ta[s]["set_b_mb"])}
        n = int(r["acquired_genes_bin_n"] or 0)
        if n:
            carriers.add(s)
        animal_rows.append({"sample": s, "study": meta[s]["study"], "diet": meta[s]["diet"],
                            "set_b_mb": ta[s]["set_b_mb"], "analysed_bins": with_bins.get(s, 0),
                            "acquired_genes_bin_n": n, "acquired_genes_bin": r["acquired_genes_bin"]})
    for s in ta:                                            # animals with no acquired-gene row (version 3): 0
        if s in seen:
            continue
        sr = sheet.get(s)
        if sr is None:
            die(f"{s} of {taxa_by_animal} is not in {samples_path}")
        meta[s] = {"study": sr.get("study", ""), "diet": DIET5[sr["diet"]],
                   "set_b_mb": None if ta[s]["set_b_mb"] == "NA" else float(ta[s]["set_b_mb"])}
        animal_rows.append({"sample": s, "study": meta[s]["study"], "diet": meta[s]["diet"],
                            "set_b_mb": ta[s]["set_b_mb"], "analysed_bins": with_bins.get(s, 0),
                            "acquired_genes_bin_n": 0, "acquired_genes_bin": ""})
    animals = list(meta)
    diet_of = {s: meta[s]["diet"] for s in animals}
    n_of = {r["sample"]: r["acquired_genes_bin_n"] for r in animal_rows}
    test_rows, diet_rows = [], []
    sets = animal_sets(animals, meta, st["min_mb"], set(studies))
    for set_name, members in sets:
        for denom, mem in (("all animals of the set", members),
                           ("animals of the set with an analysed bin", [s for s in members if with_bins.get(s)])):
            r = diet_tests(mem, diet_of, [("acquired", carriers)], st["n_perm"], st["seed"])["acquired"]
            row = {"animal_set": set_name, "denominator": denom, "animals": r["animals"],
                   "carrier_animals": r["carriers"], "diets": r["diets"], "chi_square": fmt(r["statistic"]),
                   "df": "NA" if r["statistic"] is None else r["df"], "p_permutation": fmt(r["p_perm"]),
                   "p_asymptotic": fmt(r["p_asym"]), "n_perm": st["n_perm"]}
            for d in DIET_ORDER:
                dm = [s for s in mem if diet_of[s] == d]
                cc = [s for s in dm if s in carriers]
                row[f"{d}_carriers_of_n"] = f"{len(cc)}/{len(dm)}"
                if dm:
                    diet_rows.append({"animal_set": set_name, "denominator": denom, "diet": d, "animals": len(dm),
                                      "carrier_animals": len(cc), "share_pct": f"{100 * len(cc) / len(dm):.1f}",
                                      "median_acquired_genes_in_bins_per_animal": fmt(median([n_of[s] for s in dm]), "{:g}"),
                                      "median_per_carrier": fmt(median([n_of[s] for s in cc]), "{:g}")})
            test_rows.append(row)
    qs = bh([None if r["p_permutation"] == "NA" else float(r["p_permutation"]) for r in test_rows])
    for r, q in zip(test_rows, qs):
        r["q_bh_over_these_tests"] = fmt(q)
    os.makedirs(out, exist_ok=True)
    write(f"{out}/acquired_bins_by_animal.tsv", list(animal_rows[0].keys()), animal_rows)
    write(f"{out}/acquired_bins_by_diet.tsv", list(diet_rows[0].keys()), diet_rows)
    write(f"{out}/acquired_bins_tests.tsv", list(test_rows[0].keys()), test_rows)
    print(f"acquired in bins: {len(carriers)} of {len(animals)} animals; "
          + "; ".join(f"{r['animal_set']} / {r['denominator']}: "
                      + ", ".join(f"{d} {r[f'{d}_carriers_of_n']}" for d in DIET_ORDER)
                      + f", p_perm {r['p_permutation']}" for r in test_rows) + f" -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "taxa" and len(sys.argv) >= 18:
        taxa(*sys.argv[2:17], sys.argv[17:])
    elif sys.argv[1] == "acquired" and len(sys.argv) >= 10:
        acquired(*sys.argv[2:9], sys.argv[9:])
    else:
        sys.exit(__doc__)
