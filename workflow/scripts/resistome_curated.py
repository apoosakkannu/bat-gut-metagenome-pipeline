"""Acquired-gene layer before and after the MEGARes curation (config/megares_curation.tsv), side by side.

Old layer: ResFinder calls (reads strict_v1, contigs main), as in the earlier acquired-gene tables.
Curated layer: ResFinder and MEGARes calls (same thresholds) categorised by the curation table:
- a MEGARes hit takes the category of its accession override row, else of its group row; a hit on an accession that
  needs a mutation (RequiresSNPConfirmation) is `requires_mutation` unless the row has mutation_confirmed = 1;
- a ResFinder hit takes the category of the curation row for the same gene (override row naming that ResFinder gene in
  other_database_name, else override row with that gene key, else the group whose gene key it is, else the group listing
  it in matched_gene_keys); a ResFinder gene with no MEGARes row stays acquired (`resfinder_only`);
- headline acquired = category acquired and headline = 1 (single-database MEGARes groups are 0, listed separately).
- native_on_mobile_element = 1: a native (species-intrinsic) gene counted acquired because its own contig carries
  replication or mobilisation genes (blaOXA-85 in 20_Saintes). The `native_intrinsic` columns of hosts.tsv and the
  class tables are the second set with those genes counted intrinsic instead.
Gene units: a ResFinder gene and the MEGARes group it maps to count as one gene (the group's gene key), so a gene
seen by both databases is never counted twice. MEGARes 3 and 4 are not added together: a group's hits come from
MEGARes 4 when it hit the group anywhere, otherwise from MEGARes 3.

Bacteria-only filter: every contig-route hit carries the Kraken2 domain of its contig (`contig_domain`) and
`bacteria_only` = 1 when the filter keeps it (bacterial, or unclassified and therefore flagged rather than
dropped). Beside every count built from those hits stands the same count over the kept hits only, named
`..._bacteria_only`; the read route has no contig and is unchanged, so its bacteria-only columns equal the
old ones. `bacteria_only_changes.tsv` says per host group how many contigs, hits and distinct gene units the
filter drops, and which genes.

Samples: adequate = cells >= 80 (Stage 3i load tier adequate_low/high); the class table is also written for cells >= 350
(class_adequate_350.tsv). Blanks are their own host group and each run
is counted once although the blanks appear in every host set. Routes: reads, contigs and either (reads or contigs).

usage: python3 -I resistome_curated.py <results dir> <curation tsv> <contig domain labels> <out dir>
"""
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resistome_curation_common import Curation, megares_fields  # noqa: E402  (shared with level_comparison.py)
from contig_domain_common import contig_domain_map, keeps  # noqa: E402

RES, CUR, LABELS, OUT = sys.argv[1:5]
LAYERS = ("all", "bacteria_only")
csv.field_size_limit(10**9)
SETS = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon", "blank"]
ROUTES = ["reads", "contigs", "either"]
ADEQUATE = 80.0
HIGH = 350.0


def rd(p):
    return csv.DictReader(open(p, newline=""), delimiter="\t")


def write(name, rows, cols):
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ---------- curation
curation = Curation(CUR)


# ---------- samples
samples = {}  # run -> dict
for host, suf in SETS:
    for s in rd(f"{RES}/stage3b_reads{suf}/samples.tsv"):
        ctrl = s["group"] == "control" or s["sample_id"].lower().startswith("blank")
        samples.setdefault(s["run_accession"], {"run_accession": s["run_accession"], "sample_id": s["sample_id"],
                                                "host_group": "blank" if ctrl else host, "cells": float(s["cells"])})
for s in samples.values():
    s["adequate"] = int(s["cells"] >= ADEQUATE)

# ---------- hits
raw = []
seen = {}
for host, suf in SETS:
    for route, path, col, flag in (("reads", f"{RES}/stage3b_reads{suf}/hits_card_internal.tsv", "template", "strict_v1"),
                                   ("contigs", f"{RES}/stage3c_assembly{suf}/hits_card_internal.tsv", "reference", "main")):
        for x in rd(path):
            run = x["run_accession"]
            if seen.setdefault((route, run), host) != host:
                continue
            if x[flag] != "1" or not (x["database"] == "resfinder" or x["database"].startswith("megares")):
                continue
            raw.append((route, run, x, col))
v4_groups = {x[col].split("|")[4] for _, _, x, col in raw if x["database"] == "megares4"}

# ---------- contig domains of the contigs these hits sit on
wanted = {(run, x["contig"]) for route, run, x, _ in raw if route == "contigs" and x.get("contig")}
domain = contig_domain_map(LABELS, wanted)
unknown = wanted - set(domain)
if unknown:
    sys.exit(f"{len(unknown)} contig-route hits sit on contigs with no Kraken2 domain label, "
             f"e.g. {sorted(unknown)[:3]}")

hits = []
for route, run, x, col in raw:
    db = x["database"]
    h = {"route": route, "run_accession": run, "sample_id": samples[run]["sample_id"],
         "host_group": samples[run]["host_group"], "adequate": samples[run]["adequate"], "database": db,
         "gene": x["gene"], "gene_key": x["gene_key"], "class": x["class"], "contig": x.get("contig", ""),
         "old_acquired": int(db == "resfinder")}
    # Read-route hits have no contig: the filter cannot touch them, so they are kept.
    h["contig_domain"] = domain[(run, x["contig"])] if route == "contigs" else ""
    h["bacteria_only"] = int(keeps(h["contig_domain"])) if route == "contigs" else 1
    if db.startswith("megares"):
        meg, grp, snp = megares_fields(x[col])
        if (db == "megares4") != (grp in v4_groups):
            continue
        cf = curation.megares(meg, grp, snp)
        if cf is None:
            sys.exit(f"MEGARes group {grp} ({meg}) is not in {CUR}; rebuild the curation table")
        h.update(cf)
    else:
        h.update(curation.resfinder(x["gene_key"], x["gene"]))
    h["native_intrinsic_headline"] = int(h["curated_headline"] and not h["native_on_mobile_element"])
    hits.append(h)

os.makedirs(OUT, exist_ok=True)
hcols = ["route", "host_group", "run_accession", "sample_id", "adequate", "database", "gene", "gene_key", "class", "contig",
         "contig_domain", "bacteria_only",
         "megares_group", "megares_accession", "old_acquired", "curated_category", "curated_headline",
         "curated_single_database", "native_on_mobile_element", "native_intrinsic_headline", "gene_unit", "curation_rule"]
hits.sort(key=lambda h: (HOSTS.index(h["host_group"]), h["sample_id"], h["route"], h["gene_unit"], h["database"]))
write("hits.tsv", hits, hcols)


def routes_of(h):
    return (h["route"], "either")


# ---------- per sample: old vs curated genes
# Every accumulator is built twice: `all` over all hits, `bacteria_only` over the hits the filter keeps.
SUF = {"all": "", "bacteria_only": "_bacteria_only"}


def acc():
    return {lay: defaultdict(set) for lay in LAYERS}


old = acc()      # layer -> (run, route) -> gene keys (ResFinder)
new = acc()      # layer -> (run, route) -> gene units (headline acquired)
single = acc()   # layer -> (run, route) -> gene units (acquired, single database)
nat = acc()      # layer -> (run, route) -> gene units (headline acquired, native-on-mobile counted intrinsic)
old_cls = acc()  # layer -> (run, route) -> classes
new_cls = acc()
nat_cls = acc()
for h in hits:
    layers = LAYERS if h["bacteria_only"] else ("all",)
    for rt in routes_of(h):
        k = (h["run_accession"], rt)
        for lay in layers:
            if h["old_acquired"]:
                old[lay][k].add(h["gene_key"])
                old_cls[lay][k].update(h["class"].split(";"))
            if h["curated_headline"]:
                new[lay][k].add(h["gene_unit"])
                new_cls[lay][k].update(h["class"].split(";"))
            if h["native_intrinsic_headline"]:
                nat[lay][k].add(h["gene_unit"])
                nat_cls[lay][k].update(h["class"].split(";"))
            if h["curated_single_database"]:
                single[lay][k].add(h["gene_unit"])
srows = []
for s_ in sorted(samples.values(), key=lambda s: (HOSTS.index(s["host_group"]), s["sample_id"])):
    r = dict(s_, cells=f"{s_['cells']:.1f}")
    for rt in ROUTES:
        k = (s_["run_accession"], rt)
        for lay in LAYERS:
            sfx = SUF[lay]
            r.update({f"old_n_{rt}{sfx}": len(old[lay][k]), f"curated_n_{rt}{sfx}": len(new[lay][k]),
                      f"old_genes_{rt}{sfx}": ",".join(sorted(old[lay][k])),
                      f"curated_genes_{rt}{sfx}": ",".join(sorted(new[lay][k])),
                      f"single_database_genes_{rt}{sfx}": ",".join(sorted(single[lay][k])),
                      f"native_on_mobile_genes_{rt}{sfx}": ",".join(sorted(new[lay][k] - nat[lay][k]))})
    srows.append(r)
scols = ["host_group", "run_accession", "sample_id", "cells", "adequate"] + \
    [f"{a}_{rt}{SUF[lay]}" for rt in ROUTES
     for a in ("old_n", "curated_n", "old_genes", "curated_genes", "single_database_genes", "native_on_mobile_genes")
     for lay in LAYERS]
write("samples.tsv", srows, scols)

# ---------- per host: samples with >= 1 acquired gene
hrows = []
for host in HOSTS:
    ss = [s_ for s_ in samples.values() if s_["host_group"] == host]
    for rt in ROUTES:
        r = {"host_group": host, "route": rt, "samples": len(ss), "adequate_samples": sum(s_["adequate"] for s_ in ss)}
        for lay_name, d in (("old", old), ("curated", new), ("native_intrinsic", nat)):
            for lay in LAYERS:
                sfx = SUF[lay]
                dd = d[lay]
                r[f"{lay_name}_samples_with_acquired{sfx}"] = sum(1 for s_ in ss if dd[(s_["run_accession"], rt)])
                r[f"{lay_name}_adequate_with_acquired{sfx}"] = sum(
                    1 for s_ in ss if s_["adequate"] and dd[(s_["run_accession"], rt)])
                r[f"{lay_name}_distinct_genes{sfx}"] = len(
                    set().union(*[dd[(s_["run_accession"], rt)] for s_ in ss]))
        for lay in LAYERS:
            r[f"samples_with_single_database_only{SUF[lay]}"] = sum(
                1 for s_ in ss if single[lay][(s_["run_accession"], rt)] and not new[lay][(s_["run_accession"], rt)])
        hrows.append(r)
write("hosts.tsv", hrows, list(hrows[0]))


# ---------- class table, adequate samples (cells >= 80, and separately cells >= 350)
def class_table(name, min_cells):
    crows = []
    for host in HOSTS:
        ss = [s_ for s_ in samples.values() if s_["host_group"] == host and s_["cells"] >= min_cells]
        classes = sorted({c for s_ in ss for rt in ROUTES
                          for c in old_cls["all"][(s_["run_accession"], rt)] | new_cls["all"][(s_["run_accession"], rt)]})
        for c in classes:
            r = {"host_group": host, "class": c, "adequate_samples": len(ss)}
            for rt in ROUTES:
                for lay in LAYERS:
                    sfx = SUF[lay]
                    r[f"old_{rt}{sfx}"] = sum(1 for s_ in ss if c in old_cls[lay][(s_["run_accession"], rt)])
                    r[f"curated_{rt}{sfx}"] = sum(1 for s_ in ss if c in new_cls[lay][(s_["run_accession"], rt)])
                    r[f"native_intrinsic_{rt}{sfx}"] = sum(1 for s_ in ss if c in nat_cls[lay][(s_["run_accession"], rt)])
            for lay in LAYERS:
                r[f"curated_genes_either{SUF[lay]}"] = ",".join(sorted(
                    {h["gene_unit"] for h in hits if h["host_group"] == host
                     and samples[h["run_accession"]]["cells"] >= min_cells and h["curated_headline"]
                     and c in h["class"].split(";") and (lay == "all" or h["bacteria_only"])}))
            crows.append(r)
    write(name, crows, ["host_group", "class", "adequate_samples"] +
          [f"{a}_{rt}{SUF[lay]}" for rt in ROUTES for a in ("old", "curated", "native_intrinsic") for lay in LAYERS] +
          [f"curated_genes_either{SUF[lay]}" for lay in LAYERS])


class_table("class_adequate.tsv", ADEQUATE)
class_table("class_adequate_350.tsv", HIGH)

# ---------- gene-level changes and the single-database list
grows = []
for host in HOSTS:
    units = defaultdict(lambda: {"old": set(), "cur": set(), "cat": set(), "db": set(), "single": set(), "nom": 0,
                                 "old_bo": set(), "cur_bo": set(), "single_bo": set()})
    for h in hits:
        if h["host_group"] != host:
            continue
        u = units[h["gene_unit"]]
        u["db"].add(h["database"])
        u["cat"].add(h["curated_category"])
        u["nom"] |= h["native_on_mobile_element"]
        if h["old_acquired"]:
            u["old"].add(h["run_accession"])
            if h["bacteria_only"]:
                u["old_bo"].add(h["run_accession"])
        if h["curated_headline"]:
            u["cur"].add(h["run_accession"])
            if h["bacteria_only"]:
                u["cur_bo"].add(h["run_accession"])
        if h["curated_single_database"]:
            u["single"].add(h["run_accession"])
            if h["bacteria_only"]:
                u["single_bo"].add(h["run_accession"])
    for g, u in sorted(units.items()):
        if not (u["old"] or u["cur"] or u["single"]):
            continue
        ch = "kept" if u["old"] and u["cur"] else ("added" if u["cur"] else ("drops_out" if u["old"] else "single_database"))
        grows.append({"host_group": host, "gene_unit": g, "change": ch, "old_samples": len(u["old"]),
                      "old_samples_bacteria_only": len(u["old_bo"]),
                      "curated_samples": len(u["cur"]), "curated_samples_bacteria_only": len(u["cur_bo"]),
                      "single_database_samples": len(u["single"]),
                      "single_database_samples_bacteria_only": len(u["single_bo"]),
                      "curated_category": ",".join(sorted(u["cat"])), "native_on_mobile_element": u["nom"],
                      "databases": ",".join(sorted(u["db"]))})
write("gene_changes.tsv", grows, list(grows[0]))
write("single_database.tsv", [h for h in hits if h["curated_single_database"]], hcols)

# ---------- what the bacteria-only filter drops, per host group
crows = []
for host in HOSTS + ["all"]:
    hh = [h for h in hits if h["route"] == "contigs" and (host == "all" or h["host_group"] == host)]
    dropped = [h for h in hh if not h["bacteria_only"]]
    contigs = {(h["run_accession"], h["contig"]) for h in hh}
    contigs_dropped = {(h["run_accession"], h["contig"]) for h in dropped}
    genes = {h["gene_unit"] for h in hh}
    genes_kept = {h["gene_unit"] for h in hh if h["bacteria_only"]}
    acq = {h["gene_unit"] for h in hh if h["curated_headline"]}
    acq_kept = {h["gene_unit"] for h in hh if h["curated_headline"] and h["bacteria_only"]}
    by_domain = defaultdict(int)
    for h in dropped:
        by_domain[h["contig_domain"]] += 1
    crows.append({
        "table": "resistome_curated", "host_group": host,
        "contigs_with_hits": len(contigs), "contigs_with_hits_dropped": len(contigs_dropped),
        "hits": len(hh), "hits_dropped": len(dropped),
        "hits_dropped_pct": round(100 * len(dropped) / len(hh), 4) if hh else "",
        "hits_dropped_eukaryota": by_domain["eukaryota"], "hits_dropped_archaea": by_domain["archaea"],
        "hits_dropped_viruses": by_domain["viruses"],
        "hits_on_unclassified_contigs": sum(1 for h in hh if h["contig_domain"] == "unclassified"),
        "distinct_gene_units": len(genes), "distinct_gene_units_lost": len(genes - genes_kept),
        "gene_units_lost": ",".join(sorted(genes - genes_kept)),
        "acquired_gene_units": len(acq), "acquired_gene_units_lost": len(acq - acq_kept),
        "acquired_gene_units_lost_list": ",".join(sorted(acq - acq_kept)),
    })
write("bacteria_only_changes.tsv", crows, list(crows[0]))
print(f"{len(hits)} hits, {len(samples)} runs -> {OUT}", file=sys.stderr)
