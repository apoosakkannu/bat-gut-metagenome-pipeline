"""Patch 41: the amsH and amsI protein trees with the bat sequences of the main rule AND of the 60 % tier, and how
specific every marker and marker family is at those two settings (scripts/csc/post/rules/p41_ams_trees.smk,
docs/csc/post/p41_ams_trees.md).

usage: python3 -I ams_trees_41.py <step> ...

  collect   SETTINGS OUT_DIR
            The bat protein of amsH and amsI for the bins the two settings give, by patch 10i's machinery and with
            patch 10i's filters: the left-out taxa of patch 10, in_analysis_set, and a protein recovered from the
            animal's pyrodigal FASTA for the marker's best contig. Which bins go on a tree:

              - every bin of the main rule (the primary tier), whatever its genus;
              - at the 60 % tier, every bin of the genera of `full_genera` (Erwinia, Pantoea, Lonsdalea,
                Gibbsiella, Rahnella);
              - at the 60 % tier, for every other genus the `sample_per_genus` bins of the highest identity, ties
                broken by bin name, so that the tree stays readable.

            Writes bat/<key>.faa, tips.tsv (S17s), sampling.tsv (S17t), markers.tsv and figure_labels.tsv (the two
            files the drawing scripts of patches 10i and 16 read) and collect_checks.tsv.

  genera    SETTINGS OUT_DIR
            Bins per genus at the two settings, for amsH and amsI separately and for every marker family of the
            existing plant-pathogen panel: genus_by_marker.tsv (S17u), genus_summary.tsv (S17v) and
            ams_checks.tsv, which puts the hand counts of config/csc/post/ams_expected_41.tsv beside the observed
            ones. A disagreement is reported, not fatal.

  build     SETTINGS TREE_DIR OUT_DIR
            The build record of the two finished trees: sequences, aligned columns, the model ModelFinder chose,
            the rooting and the tree file. A working file; Table S17b (patch 10i) is not touched.

The genus of a bin is its GTDB-Tk genus where it has one, and otherwise the commonest Kraken2 genus of the contigs
its marker genes lie on; `genus_source` says which. That is the rule of Table S17o (patch 40).

Only the existing plant-pathogen panel is read. The extension panel of patch 37 carries neither amsH nor amsI and
is covered at bin grain by Tables S17o and S17p.

Standard library only; every table is tab separated with Unix line endings. Nothing here reads a read-level file,
and nothing here writes outside OUT_DIR.
"""
import collections
import csv
import gzip
import json
import os
import re
import sys

PANEL = "plant_pathogen"
DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}

TIP_COLS = ["marker", "tree_key", "label", "tier", "selection", "bin_id", "sample", "host_species", "diet",
            "study", "bin", "genus", "genus_source", "gtdb_genus", "gtdb_name", "kraken2_genus", "quality",
            "completeness", "contamination", "identity", "query_cover", "subject_cover", "bitscore",
            "best_contig", "gene", "length_aa", "reference_accession"]
SAMPLING_COLS = ["marker", "genus", "genus_source", "rule", "bins_main", "bins_sens60", "bins_on_tree",
                 "bins_left_out", "animals_on_tree", "animals_left_out", "min_identity_on_tree",
                 "max_identity_left_out", "bins_on_tree_list", "bins_left_out_list"]
MARKER_COLS = ["panel", "marker", "tree_key", "bat_sequences", "reference_sequences", "sequences", "animals",
               "bins", "reference_genomes", "tree_built", "skip_reason"]
# patch 10i's bat_hits.tsv layout, which plant_tree_figure_10i.py and figure3_16.py read
LABEL_COLS = ["panel", "marker", "tree_key", "label", "sample", "batch", "study", "diet", "bin", "gtdb_name",
              "gtdb_genus", "gtdb_lowest_rank", "quality", "completeness", "contamination", "in_analysis_set",
              "best_contig", "gene", "length_aa", "reference_accession", "identity", "query_cover",
              "subject_cover", "bitscore"]
GENUS_COLS = ["grain", "key", "family", "specific", "tier", "genus", "genus_source", "bins", "animals", "diets",
              "bin_list"]
SUMMARY_COLS = ["grain", "key", "family", "specific", "tier", "genera", "bins", "animals", "bins_gtdbtk",
                "bins_kraken2_contigs", "bins_without_genus", "top_genera", "genus_list"]
CHECK_COLS = ["marker", "tier", "scope", "key", "expected", "observed", "agree", "note", "detail"]
BUILD_COLS = ["marker", "tree_key", "sequences", "bat_sequences", "reference_sequences", "aligned_columns",
              "model", "criterion", "rooting", "bootstrap_replicates", "tree_file"]
CC_COLS = ["check", "value", "detail"]


def die(msg):
    sys.exit(f"ams_trees_41: {msg}")


def rd(path, opener=open):
    with opener(path, "rt", newline="") as h:
        return list(csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "NA") for c in cols})


def need(st, *keys):
    for k in keys:
        if k not in st:
            die(f"the settings have no {k}")
    return [st[k] for k in keys]


def clean(s):
    """patch 10i's label cleaner, so a tip name is the same string the tree files carry."""
    return re.sub(r"[^A-Za-z0-9_.\-]+", "_", s).strip("_")


def key_of(panel, marker):
    return f"{panel}__{marker}"


def read_faa(path):
    seqs, name, buf = {}, None, []
    with open(path) as h:
        for line in h:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].strip().split()[0], []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def write_faa(path, pairs):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w") as h:
        for name, seq in pairs:
            h.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                h.write(seq[i:i + 60] + "\n")


def num(v, default=-1.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def sheet_of(st):
    """{sample: row} of the set's sample table, with the five diets."""
    sheet = {}
    if not os.path.exists(st["samples_tsv"]):
        die(f"no {st['samples_tsv']}: the set's sample table")
    for r in rd(st["samples_tsv"]):
        r["diet5"] = DIET5.get(r.get("diet", ""), "") or "NA"
        sheet[r["sample"]] = r
    if not sheet:
        die(f"{st['samples_tsv']}: no animal")
    return sheet


def left_out_bins(path):
    """{(sample, bin)} of patch 10's excluded_bins.tsv, read by path exactly as patch 10i reads it."""
    if not path or path == "NONE":
        return set()
    if not os.path.exists(path):
        die(f"no {path}: run post_excluded_bins_list (patch 10) first, or set plant_trees_excluded to NONE")
    return {(r["sample"], r["bin"]) for r in rd(path)}


def bin_rows(st, tiers, markers=None):
    """The rows of the existing panel's combined markers_by_bin.tsv at `tiers`, optionally one marker set."""
    path = st["markers_by_bin"]
    if not os.path.exists(path):
        die(f"no {path}: the set's combined bin table of the plant-pathogen screens")
    out = []
    for r in rd(path):
        if r.get("panel") != PANEL or r.get("tier") not in tiers:
            continue
        if markers is not None and r["marker"] not in markers:
            continue
        out.append(r)
    if not out:
        die(f"no row of panel {PANEL} at tier(s) {sorted(tiers)} in {path}")
    return out


def kraken_genus(st, samples, tiers):
    """{bin_id: Counter(kraken2 genus)} over the marker genes of the per-animal contig tables.

    Read by PATH for patch 40's reason: declared as inputs these files would pull the screens job into the DAG.
    Only the animals that have a bin without a GTDB-Tk genus are read, so the usual run opens nothing.
    """
    out = collections.defaultdict(collections.Counter)
    missing = []
    for s in sorted(samples):
        for t in sorted(tiers):
            path = f"{st['runs_dir']}/{s}/markers_by_contig_{PANEL}_{t}.tsv.gz"
            if not os.path.exists(path):
                missing.append(path)
                continue
            for r in rd(path, gzip.open):
                b = (r.get("bin") or "").strip()
                g = (r.get("kraken2_genus") or "NA") or "NA"
                if b and g != "NA":
                    out[f"{s}__{b}"][g] += 1
    return out, missing


def genus_of(gtdb, kraken, bid):
    """The bin's GTDB-Tk genus, else the commonest Kraken2 genus of its marker contigs (Table S17o's rule)."""
    gtdb = (gtdb or "NA") or "NA"
    if gtdb not in ("", "NA"):
        return gtdb, "gtdbtk"
    k = kraken.get(bid)
    if k:
        return k.most_common(1)[0][0], "kraken2_contigs"
    return "no_genus", "none"


def panel_families(path):
    """{family_id: (family name, specific yes/no)} of the existing panel, decoy families left out."""
    if not os.path.exists(path):
        die(f"no {path}: the loose-tier panel table that defines the families and the specific flag")
    out = {}
    for r in rd(path):
        if r.get("role", "marker") != "marker":
            continue
        fid = r["family_id"]
        spec = "yes" if str(r.get("specific", "no")).lower() in ("true", "yes") else "no"
        if fid in out and out[fid][1] != spec:
            die(f"{path}: family {fid} is both specific and not specific")
        out[fid] = (r.get("family", fid), spec)
    if not out:
        die(f"{path}: no marker family")
    return out


# ---------------------------------------------------------------------------- collect


def best_protein(st, sample, wanted):
    """{(marker, gene): bitscore} of the animal's hit table, for the markers wanted, and its proteins."""
    rdir = f"{st['runs_dir']}/{sample}"
    prot = {}
    for which in ("long", "short"):
        p = f"{rdir}/genes/{which}/{sample}.faa"
        if os.path.exists(p):
            prot.update(read_faa(p))
    if not prot:
        die(f"{sample}: no proteins in {rdir}/genes/<long|short>/{sample}.faa")
    hp = f"{rdir}/hits_pathogen.tsv.gz"
    if not os.path.exists(hp):
        die(f"{sample}: no {hp}")
    best = {}
    for h in rd(hp, gzip.open):
        marker = h["sseqid"].split("|")[0]
        if marker not in wanted:
            continue
        k = (marker, h["qseqid"])
        if k not in best or num(h["bitscore"]) > best[k]:
            best[k] = num(h["bitscore"])
    return prot, best


def step_collect(st, out_dir):
    markers = list(st["markers"])
    main_tier, sens_tier = need(st, "main_tier", "sens_tier")
    full = set(st["full_genera"])
    per_genus = int(st["sample_per_genus"])
    excluded = left_out_bins(st["excluded_bins"])
    sheet = sheet_of(st)

    rows = bin_rows(st, {main_tier, sens_tier}, set(markers))
    # the Kraken2 fallback is only needed for the bins GTDB-Tk did not name
    unnamed = {r["sample"] for r in rows if (r.get("gtdb_genus") or "NA") in ("", "NA")}
    kraken, kr_missing = kraken_genus(st, unnamed, {main_tier, sens_tier})

    # one candidate per marker, bin and tier; the main rule wins when a bin is in both
    cand = {}
    dropped = collections.Counter()
    for r in rows:
        bid = f"{r['sample']}__{r['bin']}"
        if (r["sample"], r["bin"]) in excluded:
            dropped["left_out_taxon"] += 1
            continue
        if r.get("in_analysis_set") != "yes":
            dropped["not_in_analysis_set"] += 1
            continue
        k = (r["marker"], bid)
        tier = "main" if r["tier"] == main_tier else "sens60"
        if k in cand and cand[k]["tier"] == "main":
            continue
        if k in cand and tier != "main":
            # two sens60 rows of the same bin and marker cannot happen; keep the higher bitscore if they do
            if num(r["bitscore"]) <= num(cand[k]["row"]["bitscore"]):
                continue
        cand[k] = {"tier": tier, "row": r}
    if not cand:
        die(f"no bin carries {' or '.join(markers)} at tier {main_tier} or {sens_tier} after the filters")

    # the proteins, one animal at a time (patch 10i's rule: the best gene of the marker's best contig)
    want_samples = sorted({c["row"]["sample"] for c in cand.values()})
    seqs, missing = {}, []
    for s in want_samples:
        prot, best = best_protein(st, s, set(markers))
        for (marker, bid), c in cand.items():
            r = c["row"]
            if r["sample"] != s:
                continue
            prefix = f'{s}__{r["best_contig"]}_'
            pick = [(bs, gene) for (mk, gene), bs in best.items()
                    if mk == marker and gene.startswith(prefix) and gene in prot]
            if not pick:
                missing.append({"sample": s, "marker": marker, "bin": r["bin"], "best_contig": r["best_contig"]})
                continue
            gene = max(pick)[1]
            seqs[(marker, bid)] = (gene, prot[gene])
    for k in list(cand):
        if k not in seqs:
            cand.pop(k)
            dropped["no_protein_recovered"] += 1
    if not cand:
        die("no bat protein could be recovered for either marker")

    # the genus of every candidate bin, then the readability sample, marker by marker
    for c in cand.values():
        r = c["row"]
        bid = f"{r['sample']}__{r['bin']}"
        c["genus"], c["genus_source"] = genus_of(r.get("gtdb_genus"), kraken, bid)

    tips, sampling = [], []
    per_marker = collections.defaultdict(list)
    for marker in markers:
        mine = {bid: c for (mk, bid), c in cand.items() if mk == marker}
        by_genus = collections.defaultdict(list)
        for bid, c in mine.items():
            by_genus[c["genus"]].append((bid, c))
        for genus, items in sorted(by_genus.items()):
            take_all = genus in full
            main_ids = {bid for bid, c in items if c["tier"] == "main"}
            # highest identity first, ties broken by bin name, as asked
            order = sorted(items, key=lambda it: (-num(it[1]["row"]["identity"]), it[0]))
            chosen = set(main_ids)
            if take_all:
                chosen |= {bid for bid, _c in items}
                rule = "all_bins"
            else:
                # the `per_genus` bins of the highest identity, ties broken by bin name; a bin of the main rule
                # is on the tree whatever its rank, because every main-rule bin is kept
                extra = [bid for bid, _c in order if bid not in main_ids]
                chosen = set(main_ids) | set(extra[:per_genus])
                rule = "top5_by_identity" if len(extra) > per_genus else "all_bins_under_sample_size"
            left = [bid for bid, _c in order if bid not in chosen]
            on = [bid for bid, _c in order if bid in chosen]
            sampling.append({
                "marker": marker, "genus": genus,
                "genus_source": ";".join(sorted({c["genus_source"] for _b, c in items})),
                "rule": rule,
                "bins_main": len(main_ids),
                "bins_sens60": len(items),
                "bins_on_tree": len(on), "bins_left_out": len(left),
                "animals_on_tree": len({b.split("__", 1)[0] for b in on}),
                "animals_left_out": len({b.split("__", 1)[0] for b in left}),
                "min_identity_on_tree": min((num(mine[b]["row"]["identity"]) for b in on), default="NA"),
                "max_identity_left_out": max((num(mine[b]["row"]["identity"]) for b in left), default="NA"),
                "bins_on_tree_list": ";".join(sorted(on))[:4000] or "NA",
                "bins_left_out_list": ";".join(sorted(left))[:4000] or "NA"})
            for bid in sorted(chosen):
                c = mine[bid]
                r = c["row"]
                meta = sheet.get(r["sample"], {})
                gene, seq = seqs[(marker, bid)]
                sel = "main_rule" if c["tier"] == "main" else ("sens60_all_genus" if take_all else "sens60_top5")
                label = "bat_" + clean(f'{r["sample"]}|{r["bin"]}|{c["genus"]}|{c["tier"]}')
                tips.append({
                    "marker": marker, "tree_key": key_of(PANEL, marker), "label": label, "tier": c["tier"],
                    "selection": sel, "bin_id": bid, "sample": r["sample"],
                    "host_species": meta.get("species", "NA"), "diet": meta.get("diet5", "NA"),
                    "study": meta.get("study", "NA"), "bin": r["bin"], "genus": c["genus"],
                    "genus_source": c["genus_source"], "gtdb_genus": (r.get("gtdb_genus") or "NA") or "NA",
                    "gtdb_name": (r.get("gtdb_name") or "NA") or "NA",
                    "kraken2_genus": (kraken[bid].most_common(1)[0][0] if kraken.get(bid) else "NA"),
                    "quality": r.get("quality", "NA"), "completeness": r.get("completeness", "NA"),
                    "contamination": r.get("contamination", "NA"), "identity": r.get("identity", "NA"),
                    "query_cover": r.get("query_cover", "NA"), "subject_cover": r.get("subject_cover", "NA"),
                    "bitscore": r.get("bitscore", "NA"), "best_contig": r.get("best_contig", "NA"),
                    "gene": gene, "length_aa": len(seq),
                    "reference_accession": r.get("reference_accession", "NA"),
                    "batch": r.get("batch", meta.get("batch", "NA")), "in_analysis_set": "yes", "panel": PANEL})
                per_marker[key_of(PANEL, marker)].append((label, seq))

    seen = set()
    for key, pairs in per_marker.items():
        for label, _s in pairs:
            if (key, label) in seen:
                die(f"{key}: two bat sequences with the label {label}")
            seen.add((key, label))
        write_faa(f"{out_dir}/bat/{key}.faa", sorted(pairs))

    tips.sort(key=lambda r: (r["marker"], r["tier"] != "main", r["genus"], -num(r["identity"]), r["bin_id"]))
    sampling.sort(key=lambda r: (r["marker"], -r["bins_sens60"], r["genus"]))
    wr(f"{out_dir}/tips.tsv", TIP_COLS, tips)
    wr(f"{out_dir}/sampling.tsv", SAMPLING_COLS, sampling)
    wr(f"{out_dir}/bat_hits_without_protein.tsv", ["sample", "marker", "bin", "best_contig"], missing)

    # the two files the drawing scripts read: patch 10i's bat_hits layout, with the display string in gtdb_name
    labels = []
    for r in tips:
        tier = "main rule" if r["tier"] == "main" else "60 %"
        labels.append({**r, "gtdb_name": f'{r["genus"]}, {tier}, {r["diet"]}'})
    wr(f"{out_dir}/figure_labels.tsv", LABEL_COLS, labels)

    refs = collections.Counter()
    ref_genomes = collections.defaultdict(set)
    if os.path.exists(st["reference_copies"]):
        for r in rd(st["reference_copies"]):
            refs[r["tree_key"]] += 1
            ref_genomes[r["tree_key"]].add(r["accession"])
    mrows = []
    for marker in markers:
        key = key_of(PANEL, marker)
        bat = [r for r in tips if r["tree_key"] == key]
        n = len(bat) + refs[key]
        built = n >= int(st["min_sequences"])
        mrows.append({"panel": PANEL, "marker": marker, "tree_key": key, "bat_sequences": len(bat),
                      "reference_sequences": refs[key], "sequences": n,
                      "animals": len({r["sample"] for r in bat}), "bins": len({r["bin_id"] for r in bat}),
                      "reference_genomes": len(ref_genomes[key]),
                      "tree_built": "yes" if built else "no",
                      "skip_reason": "NA" if built else f"fewer than {st['min_sequences']} sequences"})
    wr(f"{out_dir}/markers.tsv", MARKER_COLS, mrows)

    checks = [{"check": "tips", "value": len(tips), "detail": ";".join(
                   f"{m['marker']}:{m['bat_sequences']}" for m in mrows)},
              {"check": "bins_left_out_by_the_sample", "value": sum(r["bins_left_out"] for r in sampling),
               "detail": ";".join(f"{r['marker']}/{r['genus']}:{r['bins_left_out']}"
                                  for r in sampling if r["bins_left_out"])[:4000] or "none"},
              {"check": "genera_at_sens60", "value": ";".join(
                   f"{m}:{len({r['genus'] for r in tips if r['marker'] == m})}" for m in markers),
               "detail": "genera that reached the tree, not the genera of Table S17v"},
              {"check": "bins_without_protein", "value": len(missing),
               "detail": ";".join(f"{m['sample']}/{m['marker']}/{m['bin']}" for m in missing)[:4000] or "none"},
              {"check": "filtered_out", "value": sum(dropped.values()),
               "detail": ";".join(f"{k}:{v}" for k, v in sorted(dropped.items())) or "none"},
              {"check": "contig_tables_missing", "value": len(kr_missing),
               "detail": ";".join(kr_missing)[:4000] or "none"}]
    wr(f"{out_dir}/collect_checks.tsv", CC_COLS, checks)
    print(f"collect: {len(tips)} tips over {len(markers)} markers, "
          f"{sum(r['bins_left_out'] for r in sampling)} bins left out by the sample", file=sys.stderr)


# ---------------------------------------------------------------------------- genera


def step_genera(st, out_dir):
    main_tier, sens_tier = need(st, "main_tier", "sens_tier")
    markers = list(st["markers"])
    excluded = left_out_bins(st["excluded_bins"])
    families = panel_families(st["panel_tsv"])
    sheet = sheet_of(st)

    rows = bin_rows(st, {main_tier, sens_tier})
    unnamed = {r["sample"] for r in rows if (r.get("gtdb_genus") or "NA") in ("", "NA")}
    kraken, _missing = kraken_genus(st, unnamed, {main_tier, sens_tier})

    # (grain, key, tier, genus) -> {bins, animals, diets, sources}
    agg = collections.defaultdict(lambda: {"bins": set(), "animals": set(), "diets": set(),
                                           "sources": collections.Counter()})
    for r in rows:
        if (r["sample"], r["bin"]) in excluded or r.get("in_analysis_set") != "yes":
            continue
        bid = f"{r['sample']}__{r['bin']}"
        genus, source = genus_of(r.get("gtdb_genus"), kraken, bid)
        diet = sheet.get(r["sample"], {}).get("diet5", "NA")
        tiers = ["sens60"] if r["tier"] == sens_tier else ["main"]
        for tier in tiers:
            for grain, key in (("marker", r["marker"]), ("family", r["family_id"])):
                a = agg[(grain, key, tier, genus)]
                a["bins"].add(bid)
                a["animals"].add(r["sample"])
                a["diets"].add(diet)
                a["sources"][source] += 1

    grows = []
    for (grain, key, tier, genus), a in sorted(agg.items()):
        fam, spec = families.get(key, ("NA", "NA")) if grain == "family" else ("NA", "NA")
        grows.append({"grain": grain, "key": key, "family": fam, "specific": spec, "tier": tier, "genus": genus,
                      "genus_source": ";".join(f"{k}:{v}" for k, v in sorted(a["sources"].items())),
                      "bins": len(a["bins"]), "animals": len(a["animals"]),
                      "diets": ";".join(sorted(a["diets"])),
                      "bin_list": ";".join(sorted(a["bins"]))[:4000],
                      "_animals": set(a["animals"])})
    grows.sort(key=lambda r: (r["grain"], r["key"], r["tier"], -r["bins"], r["genus"]))
    wr(f"{out_dir}/genus_by_marker.tsv", GENUS_COLS, grows)

    per = collections.defaultdict(list)
    for r in grows:
        per[(r["grain"], r["key"], r["tier"])].append(r)
    srows = []
    for (grain, key, tier), sub in sorted(per.items()):
        fam, spec = sub[0]["family"], sub[0]["specific"]
        bins = sum(r["bins"] for r in sub)
        top = sorted(sub, key=lambda r: (-r["bins"], r["genus"]))[:10]
        counts = collections.Counter()
        for r in sub:
            for part in r["genus_source"].split(";"):
                k, _sep, v = part.partition(":")
                counts[k] += int(v or 0)
        animals = set().union(*(r["_animals"] for r in sub))
        srows.append({"grain": grain, "key": key, "family": fam, "specific": spec, "tier": tier,
                      "genera": len(sub), "bins": bins, "animals": len(animals),
                      "bins_gtdbtk": counts.get("gtdbtk", 0),
                      "bins_kraken2_contigs": counts.get("kraken2_contigs", 0),
                      "bins_without_genus": counts.get("none", 0),
                      "top_genera": ";".join(f'{r["genus"]}:{r["bins"]}' for r in top),
                      "genus_list": ";".join(sorted(r["genus"] for r in sub))[:4000]})
    srows.sort(key=lambda r: (r["grain"], r["key"], r["tier"]))
    wr(f"{out_dir}/genus_summary.tsv", SUMMARY_COLS, srows)

    # the hand counts of 17 December beside the observed ones
    obs_genus = {(r["key"], r["tier"], r["genus"]): r["bins"] for r in grows if r["grain"] == "marker"}
    obs_total = {(r["key"], r["tier"]): r["genera"] for r in srows if r["grain"] == "marker"}
    named = collections.Counter()
    checks = []
    expected = rd(st["expected_tsv"]) if os.path.exists(st["expected_tsv"]) else []
    if not expected:
        die(f"no hand counts in {st['expected_tsv']}")
    for e in expected:
        if e["scope"] == "genus":
            named[(e["marker"], e["tier"])] += 1
    for e in expected:
        mk, tier, scope, key = e["marker"], e["tier"], e["scope"], e["key"]
        if scope == "genus":
            got = obs_genus.get((mk, tier, key))
            detail = "genus not in the table at this tier" if got is None else ""
        elif scope == "genera_total":
            got = obs_total.get((mk, tier))
            detail = "marker not in the table at this tier" if got is None else ""
        elif scope == "genera_named":
            got = named[(mk, tier)]
            detail = ("how many genera the hand list names; compare with the genera_total row, the difference "
                      "is the genera with no hand number")
        else:
            die(f"{st['expected_tsv']}: unknown scope {scope!r}")
        exp = int(e["expected"])
        checks.append({"marker": mk, "tier": tier, "scope": scope, "key": key, "expected": exp,
                       "observed": "NA" if got is None else got,
                       "agree": "yes" if got == exp else "no", "note": e.get("note", ""), "detail": detail})
    # every genus the hand list did not name, so the table says what it adds rather than only what it checks
    for mk in markers:
        for tier in ("main", "sens60"):
            hand = {e["key"] for e in expected
                    if e["marker"] == mk and e["tier"] == tier and e["scope"] == "genus"}
            extra = sorted((g for (k, t, g) in obs_genus if k == mk and t == tier and g not in hand),
                           key=lambda g: -obs_genus[(mk, tier, g)])
            if not extra:
                continue
            checks.append({"marker": mk, "tier": tier, "scope": "genera_not_named_by_hand", "key": "NA",
                           "expected": "NA", "observed": len(extra), "agree": "NA",
                           "note": "genera in the table that the hand list does not mention",
                           "detail": ";".join(f"{g}:{obs_genus[(mk, tier, g)]}" for g in extra)[:4000]})
    wr(f"{out_dir}/ams_checks.tsv", CHECK_COLS, checks)
    bad = [c for c in checks if c["agree"] == "no"]
    print(f"genera: {len(grows)} genus rows, {len(srows)} summary rows, {len(checks)} checks, "
          f"{len(bad)} hand counts disagree" + (": " + ";".join(
              f'{c["marker"]}/{c["tier"]}/{c["key"]} hand {c["expected"]} table {c["observed"]}' for c in bad)
              if bad else ""), file=sys.stderr)


# ---------------------------------------------------------------------------- build


def step_build(st, tree_dir, out_dir):
    tips = rd(f"{out_dir}/tips.tsv")
    mrows = rd(f"{out_dir}/markers.tsv")
    rows = []
    for m in mrows:
        if m["tree_built"] != "yes":
            continue
        key = m["tree_key"]
        aln = f"{tree_dir}/{key}.aln.faa"
        iq = f"{tree_dir}/{key}.iqtree"
        if not os.path.exists(iq):
            die(f"{key}: no {iq}")
        cols, model, criterion = "NA", "NA", "NA"
        for line in open(iq):
            if line.startswith("Best-fit model according to"):
                model = line.split(":", 1)[1].strip()
                criterion = line.split("according to", 1)[1].split(":")[0].strip()
            if "columns" in line and line.strip().startswith("Input data:"):
                cols = line.split("with")[-1].strip()
        if os.path.exists(aln):
            seqs = read_faa(aln)
            cols = len(next(iter(seqs.values()))) if seqs else cols
        rows.append({"marker": m["marker"], "tree_key": key, "sequences": m["sequences"],
                     "bat_sequences": len([t for t in tips if t["tree_key"] == key]),
                     "reference_sequences": m["reference_sequences"], "aligned_columns": cols,
                     "model": model, "criterion": criterion,
                     "rooting": f"outgroup {' and '.join(st['outgroup_genera'])} where present, else midpoint",
                     "bootstrap_replicates": st["bootstrap"], "tree_file": f"{key}.contree"})
    wr(f"{out_dir}/tree_build_41.tsv", BUILD_COLS, rows)
    print(f"build: {len(rows)} trees", file=sys.stderr)


def main():
    if len(sys.argv) < 3:
        die(__doc__.strip().splitlines()[2])
    step, st = sys.argv[1], json.loads(sys.argv[2])
    if step == "collect":
        step_collect(st, sys.argv[3])
    elif step == "genera":
        step_genera(st, sys.argv[3])
    elif step == "build":
        step_build(st, sys.argv[3], sys.argv[4])
    else:
        die(f"unknown step {step!r}")


if __name__ == "__main__":
    main()
