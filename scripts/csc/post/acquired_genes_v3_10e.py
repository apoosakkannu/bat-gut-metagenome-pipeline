"""Patch 10e copy of workflow/scripts/acquired_genes_v3.py (scripts/csc/post/readfree_view.py, docs/csc/post/p10e_contigs_only.md).
Two changes, nothing else: (1) the animals are read from <RESULTS>/animals.tsv (the sample sheet's analysed animals,
written by readfree_view.py view) instead of the non-blank runs of level_comparison/genes.tsv, so an animal with no
gene call on a contig keeps its place in every denominator; (2) the first manuscript's helpers are imported from
workflow/scripts/. The original docstring follows.

Acquired resistance genes version 3, per animal (60 animals), with CARD first and a two-database rule for the
genes CARD does not find; how it differs from Table 4 version 2.

Calls (all Stage 3c contig calls on bacteria-only contigs: the contig-domain filter drops eukaryotic, archaeal and
viral contigs; no new tool runs):
- CARD: RGI main 6.0.3 (CARD 4.0.2), Perfect and Strict hits of protein homolog models (hits_card_internal.tsv
  tool rgi*, main = 1), on the pyrodigal proteins of the contigs.
- ResFinder and MEGARes 4: results/resistome_curated/hits.tsv route contigs, bacteria_only = 1 (blastn main:
  identity >= 90%, coverage >= 80%; MEGARes 4 only for groups v4 carries, as the current table does).
- AMRFinderPlus 4.2.7 (the tool, database amrfinderplus_tool) main = 1: not HMM-only and identity >= 80%; virulence
  elements (Type VIRULENCE) dropped.
- SARG (ARGs-OAP, DIAMOND blastp) main = 1: identity >= 90%, coverage >= 80%.
These are the thresholds of the calls behind the current table (assembly_tables.py `main`).

Gene names: every call takes its row in config/megares_curation.tsv, so one gene has one name (the row's gene key,
`gene unit`) in every database. MEGARes and ResFinder calls carry it in hits.tsv (Curation.megares / .resfinder). A
CARD, AMRFinderPlus or SARG name is looked up as card_acquired.py does: the accession override row whose gene key is
the allele name first (OXA-85 -> blaoxa85), then the ResFinder lookup (gene key and the other databases' names the
curation matched), then config/card_aliases.tsv by name (SARG carries CARD model names) or by a gene key only one
alias has (AMRFinderPlus mrmA = CARD MrmA). An AMRFinderPlus or SARG name with no row is matched to a
ResFinder-only unit with the same gene key (ResFinder genes with no MEGARes row are acquired, `resfinder_only`), else
it is `unmapped`: listed, never counted.

Rule, per animal and gene unit whose curation category is acquired:
1 CARD finds the gene in the animal (any Perfect/Strict call of that unit): acquired when a CARD call reaches 80%
  protein identity to its CARD reference; a gene CARD finds only below 80% is not acquired, whatever the other
  databases say (listed per animal, `card_below80_not_counted`).
  As in card_acquired.py, a CARD call of a non-headline (single-database) curation row is not counted.
2 CARD does not find it: acquired when at least two of ResFinder, AMRFinderPlus, MEGARes and SARG find it in the
  animal (on any of its bacteria-only contigs). The headline flag is not used here: the two-database requirement
  replaces it. Genes one database alone finds are listed (`single_database_not_counted`).
Bin level: an acquired gene is in a bin when a call that supports it (a CARD call >= 80% for rule 1, a call of one
of its supporting databases for rule 2) sits on a contig of one of the 509 bacterial analysis bins (the 517 high- and
medium-quality bins minus the 8 non-bacterial ones; refined bin FASTAs, results/bin_function_table).

Table 4 version 2 (the comparison): carriers and contig genes = hits.tsv route contigs, curated_headline 1,
bacteria_only 1; bin genes = level_comparison/genes.tsv resistome_acquired, bin_list_bacteria_only on the 509 bins.
The script checks the contig genes against level_comparison contigs_bacteria_only and the carriers against
table4_v2.tsv.

Outputs (OUT_DIR):
- acquired_v3_by_animal.tsv: one row per animal: v3 acquired genes at contig and bin level with the databases
  supporting each, v2 genes, genes only in v3 / only in v2, the genes not counted and why, whether the animal differs;
- acquired_v3_animal_genes.tsv: one row per animal and acquired gene unit found by v3 or v2: rule, each database's
  call (CARD with its best identity), supporting databases, contigs, bins, in v2;
- acquired_v3_by_host_group.tsv: per host group and all animals: carriers v3 / v2 of n, carriers by rule, distinct
  acquired genes at contig and bin level (v3 and v2) with the gene lists;
- acquired_v3_genes.tsv: one row per gene unit and host group: class, rule, supporting databases, animals, contigs,
  bins (v3), animals and bins in v2;
- acquired_v3_differences.tsv: one row per gene unit whose animals or bins differ between v3 and v2, with the reason.

Version 4 (`--version v4`, rule acquired_genes_v4_tables) is the same rule and the same script run against the
curation after decision 19 (CGB-1 species-intrinsic, megares_curation_apply.py), written as acquired_v4_*.tsv. The
option only names the output files; everything the tables contain follows from config/megares_curation.tsv, so
rebuilding the acquired_v3_* files against the current curation now reproduces the version 4 content.

Version 5 (`--version v5 --exclude mphb`, rule acquired_genes_v5_tables) is version 4 with the listed gene units
taken out of the acquired set after the rule has run: the MEGARes 4 / SARG MPHB calls have no blastp alignment to
the CARD mphB reference (acquired_v3_selected_calls.tsv), so mphB is not counted. An excluded unit keeps its row in
acquired_v5_animal_genes.tsv (acquired_v3 0, rule `excluded from the acquired set`) and is listed per animal in the
extra column `excluded_not_counted` of acquired_v5_by_animal.tsv; it counts nowhere else. Column names keep the
`v3` of the version 3 rule (carrier_v3, acquired_v3); `v2` is still Table 4 version 2. Without --exclude the output
is exactly as before, so the v3 and v4 tables are unchanged.

usage: acquired_genes_v3.py RESULTS CURATION ALIASES BIN_FUNCTION TABLE4_V2 OUT_DIR [--version v3|v4|v5]
       [--exclude unit,unit]
"""
import csv
import glob
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))  # 10e: the first manuscript's helpers
from resistome_curation_common import Curation  # noqa: E402
from contig_domain_common import excluded_contigs  # noqa: E402

csv.field_size_limit(10**9)
RES, CURATION, ALIASES, BIN_FUNCTION, T4V2, OUT = sys.argv[1:7]
OPT = dict(zip(sys.argv[7::2], sys.argv[8::2]))
assert len(sys.argv[7:]) % 2 == 0 and set(OPT) <= {"--version", "--exclude"}, OPT
VERSION = OPT.get("--version", "v3")
assert VERSION in ("v3", "v4", "v5"), VERSION
EXCLUDE = {u for u in OPT.get("--exclude", "").split(",") if u}  # gene units taken out of the acquired set
SETS = ["", "_blackbird", "_nathusius_bat", "_wood_pigeon"]  # megares_curation.smk MC_SETS (mallard = "")
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
OTHER = ["ResFinder", "AMRFinderPlus", "MEGARes", "SARG"]
DBS = ["CARD"] + OTHER
FLOOR = 80.0
N_BINS, N_ANIMALS = 509, 60


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


cur = Curation(CURATION)
alias = {}
for a in rd(ALIASES):
    assert a["card_model_name"] not in alias, a["card_model_name"]
    alias[a["card_model_name"]] = a
alias_keys = defaultdict(set)
for a in alias.values():
    alias_keys[a["gene_key"]].add((a["category"], a["gene_key"]))


def override_row(name):
    k = re.sub(r"[^a-z0-9]", "", name.lower())
    return cur.by_key_override.get(k) or cur.by_key_override.get("bla" + k)


def curation_of(gene_key, name):
    """(category, gene unit, headline) of a CARD / AMRFinderPlus / SARG name, or None when no table knows it."""
    row = override_row(name) or cur.resfinder_row(gene_key, name)
    if row is not None:
        return row["category"], row["gene_key"], row["headline"] == "1"
    if name in alias:  # SARG carries CARD model names (Escherichia coli acrA)
        return alias[name]["category"], alias[name]["gene_key"], True
    if len(alias_keys.get(gene_key, ())) == 1:  # AMRFinderPlus mrmA = CARD MrmA
        cat, unit = next(iter(alias_keys[gene_key]))
        return cat, unit, True
    return None


# ---------- animals, the 509 bins and the bacteria-only filter
animals = {}  # run -> (host, sample_id)
for r in rd(f"{RES}/animals.tsv"):  # 10e: the sheet's analysed animals (readfree_view.py), not level_comparison
    if r["host_group"] != "blank":
        animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
if len(animals) != N_ANIMALS:
    sys.exit(f"expected {N_ANIMALS} animals, found {len(animals)}")
bins509 = {r["bin_id"] for r in rd(BIN_FUNCTION) if r["gtdb_domain"] == "Bacteria"}
if len(bins509) != N_BINS:
    sys.exit(f"expected {N_BINS} bacterial analysis bins, found {len(bins509)}")
bin_of = {}  # (run, contig) -> bin_id
for fa in sorted(glob.glob(f"{RES}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
    run = fa.split("/")[-3]
    bid = f"{run}__{os.path.basename(fa)[:-3]}"
    if bid in bins509:
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = bid
if len(set(bin_of.values())) != N_BINS:
    sys.exit(f"found FASTAs for {len(set(bin_of.values()))} of the {N_BINS} bins")
DROP = excluded_contigs(f"{RES}/contig_domain/contig_domain_labels.tsv.gz")

# ---------- calls: (run, unit) -> db -> {"contigs", "names", "ids"(CARD)}
calls = defaultdict(lambda: defaultdict(lambda: {"contigs": set(), "names": set(), "ids": []}))
cls_of = defaultdict(set)  # unit -> drug classes
headline_ok = {}       # (run, unit, "CARD") -> False when the CARD call's row is non-headline
unmapped = defaultdict(set)  # "db:name" -> runs
resfinder_only = set()       # units of ResFinder genes with no curation row


def add(run, unit, db, contig, name, cls, ident=None):
    e = calls[(run, unit)][db]
    e["contigs"].add(contig)
    e["names"].add(name)
    if ident is not None:
        e["ids"].append(ident)
    cls_of[unit].update(c for c in cls.split(";") if c)


# ResFinder and MEGARes 4 from the curated hits
for r in rd(f"{RES}/resistome_curated/hits.tsv"):
    run = r["run_accession"]
    if r["route"] != "contigs" or run not in animals:
        continue
    if (r["bacteria_only"] == "1") == (r["contig"] in DROP.get(run, ())):
        sys.exit(f"hits.tsv bacteria_only disagrees with the contig-domain filter: {run} {r['contig']}")
    if r["bacteria_only"] != "1":
        continue
    if r["curation_rule"].startswith("resfinder_only"):
        resfinder_only.add(r["gene_unit"])
    if r["curated_category"] == "acquired":  # hit-level (an accession needing an unconfirmed mutation is not)
        add(run, r["gene_unit"], "MEGARes" if r["database"] == "megares4" else "ResFinder", r["contig"], r["gene"],
            r["class"])

# CARD, AMRFinderPlus, SARG from the Stage 3c hit tables
pending = []  # AMRFinderPlus / SARG calls with no curation row, resolved after resfinder_only is known
seen = set()
n_card_dropped = 0
for s in SETS:
    for r in rd(f"{RES}/stage3c_assembly{s}/hits_card_internal.tsv"):
        run, contig = r["run_accession"], r["contig"]
        if run not in animals or r["main"] != "1":
            continue
        if r["tool"].startswith("rgi"):
            db = "CARD"
        elif r["database"] == "amrfinderplus_tool":
            db = "AMRFinderPlus"
            if r["element_type"].startswith("VIRULENCE"):
                continue
        elif r["database"] == "sarg":
            db = "SARG"
        else:
            continue
        k = (db, run, contig, r["start"], r["end"], r["strand"], r["gene"])
        if k in seen:
            continue
        seen.add(k)
        if contig in DROP.get(run, ()):
            n_card_dropped += db == "CARD"
            continue
        c = curation_of(r["gene_key"], r["gene"])
        if c is None:
            pending.append((db, r))
            continue
        cat, unit, headline = c
        if cat != "acquired":
            continue
        ident = float(r["identity"]) if db == "CARD" else None
        if db == "CARD" and not headline:
            headline_ok[(run, unit)] = False
        add(run, unit, db, contig, r["gene"], r["class"], ident)
for db, r in pending:
    if r["gene_key"] in resfinder_only:
        add(r["run_accession"], r["gene_key"], db, r["contig"], r["gene"], r["class"])
    else:
        unmapped[f"{db}:{r['gene']}"].add(r["run_accession"])

# ---------- the v3 rule
v3 = {}  # (run, unit) -> {"rule", "dbs", "contigs", "bins"}
card_below = defaultdict(set)   # run -> units CARD finds only below the floor
card_nonheadline = defaultdict(set)
single_db = defaultdict(set)    # run -> units one of the four finds (CARD absent)
for (run, unit), d in calls.items():
    if "CARD" in d:
        if headline_ok.get((run, unit)) is False:
            card_nonheadline[run].add(unit)
            continue
        if max(d["CARD"]["ids"]) < FLOOR:
            card_below[run].add(unit)
            continue
        v3[(run, unit)] = {"rule": "CARD >= 80% identity", "dbs": [x for x in DBS if x in d]}
    else:
        dbs = [x for x in OTHER if x in d]
        if len(dbs) >= 2:
            v3[(run, unit)] = {"rule": "CARD absent, >= 2 of 4 databases", "dbs": dbs}
        elif dbs:
            single_db[run].add(unit)
excluded = defaultdict(set)  # run -> units the rule calls acquired but --exclude removes
for run, unit in [k for k in v3 if k[1] in EXCLUDE]:
    excluded[run].add(unit)
    del v3[(run, unit)]
if EXCLUDE and not excluded:
    sys.exit(f"--exclude {j(EXCLUDE)}: no animal has an acquired call of these units")

# contigs of the supporting calls; CARD contigs only for calls >= the floor (second pass over the CARD hits)
card_good_contigs = defaultdict(set)  # (run, unit) -> contigs with a CARD call >= floor
seen = set()
for s in SETS:
    for r in rd(f"{RES}/stage3c_assembly{s}/hits_card_internal.tsv"):
        if not (r["tool"].startswith("rgi") and r["main"] == "1") or r["run_accession"] not in animals:
            continue
        if r["contig"] in DROP.get(r["run_accession"], ()) or float(r["identity"]) < FLOOR:
            continue
        c = curation_of(r["gene_key"], r["gene"])
        if c is not None:
            card_good_contigs[(r["run_accession"], c[1])].add(r["contig"])
for (run, unit), e in v3.items():
    d = calls[(run, unit)]
    if e["rule"].startswith("CARD >="):
        e["contigs"] = card_good_contigs[(run, unit)]
        assert e["contigs"], (run, unit)
    else:
        e["contigs"] = set().union(*[d[x]["contigs"] for x in e["dbs"]])
    e["bins"] = {bin_of[(run, c)] for c in e["contigs"] if (run, c) in bin_of}

# ---------- Table 4 version 2
v2_contig = defaultdict(set)
for r in rd(f"{RES}/resistome_curated/hits.tsv"):
    if (r["route"] == "contigs" and r["run_accession"] in animals and r["curated_headline"] == "1"
            and r["bacteria_only"] == "1"):
        v2_contig[r["run_accession"]].add(r["gene_unit"])
v2_bins = defaultdict(set)  # (run, unit) -> bins
lc_contig = defaultdict(set)
for r in rd(f"{RES}/level_comparison/genes.tsv"):
    if r["run_accession"] in animals and r["gene_set"] == "resistome_acquired":
        if r["contigs_bacteria_only"] == "1":
            lc_contig[r["run_accession"]].add(r["gene"])
        bs = {f"{r['run_accession']}__{b}" for b in r["bin_list_bacteria_only"].split(";") if b} & bins509
        if bs:
            v2_bins[(r["run_accession"], r["gene"])] |= bs
if {k: v for k, v in v2_contig.items() if v} != {k: v for k, v in lc_contig.items() if v}:
    sys.exit("Table 4 v2 contig genes: hits.tsv and level_comparison disagree")
v2_bin = defaultdict(set)
for (run, unit) in v2_bins:
    v2_bin[run].add(unit)

# ---------- per animal
order = {h: i for i, (h, _) in enumerate(HOSTS)}
label = dict(HOSTS)
runs = sorted(animals, key=lambda x: (order[animals[x][0]], animals[x][1]))


def g3(run, level="contig"):
    return {u for (r, u), e in v3.items() if r == run and (level == "contig" or e["bins"])}


def support(run, unit):
    d = calls[(run, unit)]
    parts = []
    for x in DBS:
        if x in d:
            parts.append(f"CARD {max(d[x]['ids']):.1f}%" if x == "CARD" else x)
    return ", ".join(parts)


acols = ["host_group", "run_accession", "sample_id", "carrier_v3", "carrier_v2",
         "acquired_genes_contig_n", "acquired_genes_contig", "acquired_gene_support",
         "genes_by_card_rule", "genes_by_two_database_rule",
         "acquired_genes_bin_n", "acquired_genes_bin",
         "v2_acquired_genes_contig_n", "v2_acquired_genes_contig", "v2_acquired_genes_bin_n", "v2_acquired_genes_bin",
         "only_v3_contig", "only_v2_contig", "only_v3_bin", "only_v2_bin",
         "card_below80_not_counted", "card_nonheadline_not_counted", "single_database_not_counted", "differs"]
if EXCLUDE:
    acols.insert(acols.index("differs"), "excluded_not_counted")
arows = []
for run in runs:
    host, sid = animals[run]
    c3, b3 = g3(run), g3(run, "bin")
    oc, ou, obc, obu = c3 - v2_contig[run], v2_contig[run] - c3, b3 - v2_bin[run], v2_bin[run] - b3
    arows.append({
        "host_group": label[host], "run_accession": run, "sample_id": sid,
        "carrier_v3": int(bool(c3)), "carrier_v2": int(bool(v2_contig[run])),
        "acquired_genes_contig_n": len(c3), "acquired_genes_contig": j(c3),
        "acquired_gene_support": "; ".join(f"{u} [{support(run, u)}]" for u in sorted(c3, key=str.lower)),
        "genes_by_card_rule": j(u for u in c3 if v3[(run, u)]["rule"].startswith("CARD >=")),
        "genes_by_two_database_rule": j(u for u in c3 if not v3[(run, u)]["rule"].startswith("CARD >=")),
        "acquired_genes_bin_n": len(b3), "acquired_genes_bin": j(b3),
        "v2_acquired_genes_contig_n": len(v2_contig[run]), "v2_acquired_genes_contig": j(v2_contig[run]),
        "v2_acquired_genes_bin_n": len(v2_bin[run]), "v2_acquired_genes_bin": j(v2_bin[run]),
        "only_v3_contig": j(oc), "only_v2_contig": j(ou), "only_v3_bin": j(obc), "only_v2_bin": j(obu),
        "card_below80_not_counted": "; ".join(f"{u} [{support(run, u)}]" for u in sorted(card_below[run], key=str.lower)),
        "card_nonheadline_not_counted": j(card_nonheadline[run]),
        "single_database_not_counted": "; ".join(f"{u} [{support(run, u)}]"
                                                 for u in sorted(single_db[run], key=str.lower)),
        "differs": ("carrier status" if bool(c3) != bool(v2_contig[run]) else
                    "gene list" if (oc or ou or obc or obu) else "")})
    if EXCLUDE:
        arows[-1]["excluded_not_counted"] = "; ".join(f"{u} [{support(run, u)}]"
                                                      for u in sorted(excluded[run], key=str.lower))

# check the v2 carriers against table4_v2.tsv
t4 = {r["host_group"]: r["animals_with_acquired_gene_curated_contig_of_n"] for r in rd(T4V2)}
for key, lab in HOSTS + [(None, "All animals")]:
    rr = [a for a in arows if key is None or a["host_group"] == lab]
    got = f"{sum(a['carrier_v2'] for a in rr)}/{len(rr)}"
    if t4.get(lab) != got:
        sys.exit(f"v2 carriers {lab}: {got} here, {t4.get(lab)} in {T4V2}")

# ---------- per animal and gene
ncols = ["host_group", "run_accession", "sample_id", "gene_unit", "class", "acquired_v3", "rule", "in_v2_contig",
         "card", "card_best_identity", "resfinder", "amrfinderplus", "megares", "sarg", "supporting_databases",
         "database_names", "contigs", "bins_509", "in_v2_bins_509"]
nrows = []
for run in runs:
    host, sid = animals[run]
    units = g3(run) | v2_contig[run] | v2_bin[run] | excluded[run]
    for u in sorted(units, key=str.lower):
        d, e = calls[(run, u)], v3.get((run, u))
        nrows.append({
            "host_group": label[host], "run_accession": run, "sample_id": sid, "gene_unit": u,
            "class": j(cls_of[u]), "acquired_v3": int(e is not None),
            "rule": e["rule"] if e else ("excluded from the acquired set" if u in excluded[run] else
                                          "CARD below 80% identity" if u in card_below[run] else
                                          "CARD non-headline row" if u in card_nonheadline[run] else
                                          "one database only" if u in single_db[run] else "no call"),
            "in_v2_contig": int(u in v2_contig[run]),
            "card": int("CARD" in d), "card_best_identity": f"{max(d['CARD']['ids']):.1f}" if "CARD" in d else "",
            "resfinder": int("ResFinder" in d), "amrfinderplus": int("AMRFinderPlus" in d),
            "megares": int("MEGARes" in d), "sarg": int("SARG" in d),
            "supporting_databases": ",".join(e["dbs"]) if e else "",
            "database_names": "; ".join(f"{x}: {j(d[x]['names'])}" for x in DBS if x in d),
            "contigs": j(e["contigs"]) if e else "", "bins_509": j(e["bins"]) if e else "",
            "in_v2_bins_509": j(v2_bins[(run, u)])})

# ---------- per host group
hcols = ["host_group", "animals_n", "carriers_v3_of_n", "carriers_v2_of_n", "carriers_card_rule_of_n",
         "carriers_two_database_rule_only_of_n", "acquired_genes_contig", "acquired_genes_bin_509",
         "v2_acquired_genes_contig", "v2_acquired_genes_bin_509", "acquired_gene_list_contig",
         "acquired_gene_list_bin_509", "v2_acquired_gene_list_contig", "v2_acquired_gene_list_bin_509",
         "animals_differing_n", "unmapped_names"]
hrows = []
for key, lab in HOSTS + [(None, "All animals")]:
    rr = [r for r in runs if key is None or animals[r][0] == key]
    gc, gb = set().union(*[g3(r) for r in rr]), set().union(*[g3(r, "bin") for r in rr])
    vc, vb = set().union(*[v2_contig[r] for r in rr]), set().union(*[v2_bin[r] for r in rr])
    card_c = sum(1 for r in rr if any(v3[(r, u)]["rule"].startswith("CARD >=") for u in g3(r)))
    two_only = sum(1 for r in rr if g3(r) and all(not v3[(r, u)]["rule"].startswith("CARD >=") for u in g3(r)))
    hrows.append({"host_group": lab, "animals_n": len(rr),
                  "carriers_v3_of_n": f"{sum(1 for r in rr if g3(r))}/{len(rr)}",
                  "carriers_v2_of_n": f"{sum(1 for r in rr if v2_contig[r])}/{len(rr)}",
                  "carriers_card_rule_of_n": f"{card_c}/{len(rr)}",
                  "carriers_two_database_rule_only_of_n": f"{two_only}/{len(rr)}",
                  "acquired_genes_contig": len(gc), "acquired_genes_bin_509": len(gb),
                  "v2_acquired_genes_contig": len(vc), "v2_acquired_genes_bin_509": len(vb),
                  "acquired_gene_list_contig": j(gc), "acquired_gene_list_bin_509": j(gb),
                  "v2_acquired_gene_list_contig": j(vc), "v2_acquired_gene_list_bin_509": j(vb),
                  "animals_differing_n": sum(1 for a in arows if a["run_accession"] in rr and a["differs"]),
                  "unmapped_names": j(n for n, rs in unmapped.items() if rs & set(rr))})

# ---------- per gene unit and host group
gcols = ["host_group", "gene_unit", "class", "rules", "supporting_databases", "animals_n", "animals", "contigs",
         "bins_509", "bin_list_509", "v2_animals_n", "v2_bins_509"]
grows = []
for key, lab in HOSTS + [(None, "All animals")]:
    rr = [r for r in runs if key is None or animals[r][0] == key]
    units = {u for r in rr for u in g3(r) | v2_contig[r] | v2_bin[r]}
    for u in sorted(units, key=str.lower):
        ev = [(r, v3[(r, u)]) for r in rr if (r, u) in v3]
        bins = set().union(*[e["bins"] for _, e in ev] or [set()])
        grows.append({"host_group": lab, "gene_unit": u, "class": j(cls_of[u]),
                      "rules": j({e["rule"] for _, e in ev}),
                      "supporting_databases": j({x for _, e in ev for x in e["dbs"]}),
                      "animals_n": len(ev), "animals": j(animals[r][1] for r, _ in ev),
                      "contigs": sum(len(e["contigs"]) for _, e in ev), "bins_509": len(bins),
                      "bin_list_509": j(bins), "v2_animals_n": sum(1 for r in rr if u in v2_contig[r]),
                      "v2_bins_509": len(set().union(*[v2_bins[(r, u)] for r in rr]))})

# ---------- differences against Table 4 v2
dcols = ["gene_unit", "class", "v3_animals_n", "v2_animals_n", "only_v3_animals", "only_v2_animals", "v3_bins_509",
         "v2_bins_509", "reason"]
drows = []
for u in sorted({u for (_, u) in v3} | {u for r in runs for u in v2_contig[r] | v2_bin[r]}, key=str.lower):
    a3 = {r for r in runs if (r, u) in v3}
    a2 = {r for r in runs if u in v2_contig[r]}
    b3 = set().union(*[v3[(r, u)]["bins"] for r in a3] or [set()])
    b2 = set().union(*[v2_bins[(r, u)] for r in runs])
    if a3 == a2 and b3 == b2:
        continue
    why = []
    for r in sorted(a3 - a2, key=lambda x: animals[x][1]):
        why.append(f"{animals[r][1]}: v3 {v3[(r, u)]['rule']} [{support(r, u)}], not a v2 headline call")
    for r in sorted(a2 - a3, key=lambda x: animals[x][1]):
        reason = ("excluded from the acquired set" if u in excluded[r] else
                  "CARD finds it only below 80%" if u in card_below[r] else
                  "CARD call is a non-headline row" if u in card_nonheadline[r] else
                  "one of the four databases only" if u in single_db[r] else "not acquired in v3")
        why.append(f"{animals[r][1]}: {reason} [{support(r, u)}]")
    if a3 == a2:
        why.append("same animals, different bins (v3 bins follow the supporting calls' contigs)")
    drows.append({"gene_unit": u, "class": j(cls_of[u]), "v3_animals_n": len(a3), "v2_animals_n": len(a2),
                  "only_v3_animals": j(animals[r][1] for r in a3 - a2),
                  "only_v2_animals": j(animals[r][1] for r in a2 - a3),
                  "v3_bins_509": len(b3), "v2_bins_509": len(b2), "reason": "; ".join(why)})

os.makedirs(OUT, exist_ok=True)
for name, cols, rows in (("by_animal", acols, arows), ("animal_genes", ncols, nrows), ("by_host_group", hcols, hrows),
                         ("genes", gcols, grows), ("differences", dcols, drows)):
    with open(f"{OUT}/acquired_{VERSION}_{name}.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
print(f"CARD calls dropped as non-bacterial: {n_card_dropped}")
print("unmapped names:", j(unmapped) or "none")
for r in hrows:
    print(r["host_group"], "carriers v3", r["carriers_v3_of_n"], "v2", r["carriers_v2_of_n"],
          "genes contig/bin", r["acquired_genes_contig"], r["acquired_genes_bin_509"],
          "v2", r["v2_acquired_genes_contig"], r["v2_acquired_genes_bin_509"])
print("animals that differ:", sum(1 for a in arows if a["differs"]), "; genes that differ:", len(drows))
