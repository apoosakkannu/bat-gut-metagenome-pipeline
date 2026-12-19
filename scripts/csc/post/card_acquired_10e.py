"""Patch 10e copy of workflow/scripts/card_acquired.py (scripts/csc/post/readfree_view.py, docs/csc/post/p10e_contigs_only.md).
Two changes, nothing else: (1) the animals are read from <RESULTS>/animals.tsv (the sample sheet's analysed animals,
written by readfree_view.py view) instead of the non-blank runs of level_comparison/genes.tsv, so an animal with no
gene call on a contig keeps its place in every denominator; (2) the first manuscript's helpers are imported from
workflow/scripts/. The original docstring follows.

Acquired resistance genes per animal with CARD as the main source, and how they differ from the current acquired
table (the ResFinder + MEGARes curated layer).

Calls: Stage 3c RGI `main` (6.0.3, CARD 4.0.2, protein mode on the pyrodigal proteins of the contigs): Perfect and
Strict hits of protein homolog models only (overexpression and Loose hits are not used). Contigs: bacteria-only
(the contig-domain filter drops eukaryotic, archaeal and viral contigs). Bins: the 509 bacterial analysis bins
(the 517 high- and medium-quality bins minus the 8 non-bacterial ones, results/bin_function_table).

Category: a CARD model name takes its curation row from config/megares_curation.tsv through the ResFinder lookup
(`Curation.resfinder_row`), else from config/card_aliases.tsv, as the intrinsic CARD table does
(intrinsic_genes_card.py), with one addition: a CARD allele name that is the gene key of an accession override row
(OXA-85 -> blaoxa85, OXA-449, DHA-16, CARB-7, SFO-1, tet(41), catB9, AAC(6')-Ic, ...) takes that row first, because the
ResFinder lookup strips the allele number and would give the allele its generic group's category. The gene unit is the curation row's gene key (the alias's gene key for alias rows), so a
CARD gene and the ResFinder / MEGARes gene it maps to count as one gene and can be compared with the current table.
Acquired = category acquired and headline = 1 in the curation row (alias rows have no headline flag and count when
acquired); acquired genes of non-headline (single-database) rows are listed separately. A CARD name neither table
knows is `unmapped` and listed, never counted in a category.

Current acquired table: results/resistome_curated/hits.tsv, route contigs, curated_headline 1, bacteria_only 1 (the
carriers of Table 4 v2); its bin level is level_comparison/genes.tsv resistome_acquired, bin_list_bacteria_only on the
509 bins (the acquired_genes_bin_509 column of Table 4 v2).

Outputs (OUT_DIR):
- card_acquired_by_animal.tsv: one row per animal (60): CARD acquired genes on contigs and in bins, the current
  acquired genes on contigs and in bins, genes only in CARD / only in the current table, and whether the animal
  differs (carrier status or gene list);
- card_acquired_by_host_group.tsv: per host group and all animals: carriers (CARD and current) of n, CARD carriers
  whose acquired hit reaches 80% identity to its CARD reference (a side column; RGI Strict has no identity cut and
  several acquired CARD calls are distant homologues at 30-50% identity), distinct genes
  per category (acquired, intrinsic, species-intrinsic, biocide/metal) at contig and bin level with the gene lists;
- card_acquired_genes.tsv: one row per gene unit and host group: category, CARD model names, drug class, animals,
  hits with their identity range, contigs and bins with CARD hits, animals and bins in the current table;
- card_acquired_differences.tsv: one row per acquired gene unit found by either source: animals per source, animals
  only in one, and why, with the calls the other source makes on those contigs.

Version 2 (options, rule card_acquired_v2_tables): `--identity-floor F` drops every CARD acquired call (headline or
not) below F% protein identity to its CARD reference before anything is counted, so every acquired column of the four
tables uses only calls at >= F%; the dropped calls are listed per animal (`card_acquired_below_floor_names`) and the
host-group side column becomes the animals whose only CARD acquired calls were below the floor. `--suffix S` names the
tables card_acquired{S}_*.tsv. `--detail-genes a,b,... --card-json card.json` adds card_acquired{S}_selected_genes.tsv:
one row per RGI main call of those CARD model names on an animal's contig (bacteria-only or not), with the closest CARD
reference allele and its species (card.json), identity, Kraken2 contig taxon, geNomad plasmid score and call, bin and
its GTDB species, and a native / acquired call (card_call_common.call_of gives the rule).

usage: card_acquired.py RESULTS CURATION ALIASES BIN_FUNCTION OUT_DIR [--identity-floor F] [--suffix S]
       [--detail-genes a,b,...] [--card-json card.json]
"""
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "workflow", "scripts"))  # 10e: the first manuscript's helpers
from resistome_curation_common import Curation  # noqa: E402
from contig_domain_common import excluded_contigs  # noqa: E402
from card_call_common import call_of, genus_of  # noqa: E402

csv.field_size_limit(10**9)
RES, CURATION, ALIASES, BIN_FUNCTION, OUT = sys.argv[1:6]
OPT = dict(zip(sys.argv[6::2], sys.argv[7::2]))
assert len(sys.argv[6:]) % 2 == 0 and set(OPT) <= {"--identity-floor", "--suffix", "--detail-genes", "--card-json"}, OPT
FLOOR = float(OPT.get("--identity-floor", 0))
SUFFIX = OPT.get("--suffix", "")
DETAIL = [g for g in OPT.get("--detail-genes", "").split(",") if g]
assert not DETAIL or ("--card-json" in OPT and FLOOR), "--detail-genes needs --card-json and --identity-floor"
SETS = ["", "_blackbird", "_nathusius_bat", "_wood_pigeon"]  # megares_curation.smk MC_SETS (mallard = "")
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
CATS = ["acquired", "intrinsic", "species_intrinsic", "biocide_metal"]
N_BINS, N_ANIMALS = 509, 60


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


cur = Curation(CURATION)
alias = {}
for a in rd(ALIASES):
    assert a["card_model_name"] not in alias, a["card_model_name"]
    if a["megares_group"]:
        assert cur.grp_row[a["megares_group"]]["category"] == a["category"], a["card_model_name"]
    alias[a["card_model_name"]] = a


def override_row(name):
    """The accession override row (blaOXA-85, tet(41), AAC(6')-Ic, ...) whose gene key is this CARD allele name.
    The ResFinder lookup strips the allele number from a CARD name (OXA-85 -> oxa), which would send these alleles to
    their generic group and its category; the override rows are allele-level decisions, so they are matched first."""
    k = re.sub(r"[^a-z0-9]", "", name.lower())
    return cur.by_key_override.get(k) or cur.by_key_override.get("bla" + k)


def curation_of(gene_key, name):
    """(category, gene unit, headline, mapped_by) of a CARD model name, or None when neither table knows it."""
    row = override_row(name) or cur.resfinder_row(gene_key, name)
    if row is not None:
        return row["category"], row["gene_key"], row["headline"] == "1", "curation"
    a = alias.get(name)
    if a is not None:
        return a["category"], a["gene_key"], True, "card_alias"
    return None


# ---------- animals and the 509 bins
animals = {}  # run -> (host, sample_id)
for r in rd(f"{RES}/animals.tsv"):  # 10e: the sheet's analysed animals (readfree_view.py), not level_comparison
    if r["host_group"] != "blank":
        animals[r["run_accession"]] = (r["host_group"], r["sample_id"])
if len(animals) != N_ANIMALS:
    sys.exit(f"expected {N_ANIMALS} animals, found {len(animals)}")
bin_species = {r["bin_id"]: r["gtdb_species"] or (r["gtdb_genus"] and r["gtdb_genus"] + " sp.") or ""
               for r in rd(BIN_FUNCTION) if r["gtdb_domain"] == "Bacteria"}
bins509 = set(bin_species)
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

# ---------- CARD calls
seen = set()
card = defaultdict(lambda: {"names": set(), "classes": set(), "contigs": set(), "bins": set(), "hits": 0, "ids": []})
# (run, category, gene unit) -> evidence
nonheadline = defaultdict(set)  # run -> acquired gene units of non-headline rows
names_cat = defaultdict(set)    # gene unit -> categories its CARD names took (for the difference reasons)
unmapped = defaultdict(set)     # CARD name -> runs
card_on = defaultdict(set)      # (run, contig) -> "CARD name:category" of every CARD call on it
below_floor = defaultdict(set)  # run -> CARD acquired names whose calls are all below the identity floor there
above_floor = defaultdict(set)  # run -> CARD acquired names with a call at or above the floor
detail = []                     # RGI main calls of the --detail-genes names
n_hits = n_dropped = n_floor = 0
for s in SETS:
    for r in rd(f"{RES}/stage3c_assembly{s}/hits_card_internal.tsv"):
        if not (r["tool"].startswith("rgi") and r["main"] == "1"):
            continue
        if r["rgi_cutoff"] not in ("Perfect", "Strict") or r["model_type"] != "protein homolog model":
            sys.exit(f"RGI main hit outside Perfect/Strict protein homolog: {r['rgi_cutoff']} {r['model_type']}")
        run, contig = r["run_accession"], r["contig"]
        if run not in animals:
            continue
        k = (run, contig, r["start"], r["end"], r["strand"], r["gene"])
        if k in seen:
            continue
        seen.add(k)
        n_hits += 1
        if r["gene"] in DETAIL:
            detail.append(r)
        if contig in DROP.get(run, ()):
            n_dropped += 1
            continue
        c = curation_of(r["gene_key"], r["gene"])
        if c is not None and c[0] == "acquired" and float(r["identity"]) < FLOOR:
            n_floor += 1
            below_floor[run].add(r["gene"])
            card_on[(run, contig)].add(f"{r['gene']}:acquired below {FLOOR:g}% identity")
            continue
        if c is not None and c[0] == "acquired":
            above_floor[run].add(r["gene"])
        card_on[(run, contig)].add(f"{r['gene']}:{c[0] if c else 'unmapped'}")
        if c is None:
            unmapped[r["gene"]].add(run)
            continue
        cat, unit, headline, _ = c
        names_cat[unit].add(cat)
        if cat == "acquired" and not headline:
            nonheadline[run].add(unit)
            continue
        if cat not in CATS:
            continue
        e = card[(run, cat, unit)]
        e["names"].add(r["gene"])
        e["classes"].update(x for x in r["class"].split(";") if x)
        e["contigs"].add(contig)
        e["hits"] += 1
        e["ids"].append(float(r["identity"]))
        if (run, contig) in bin_of:
            e["bins"].add(bin_of[(run, contig)])

# ---------- current acquired table
cur_contig = defaultdict(set)  # run -> gene units
cur_contigs_of = defaultdict(set)  # (run, unit) -> contigs
cur_on = defaultdict(set)  # (run, contig) -> "gene unit:category" of every curated ResFinder / MEGARes contig call
for r in rd(f"{RES}/resistome_curated/hits.tsv"):
    if r["route"] == "contigs" and r["run_accession"] in animals:
        hl = "" if r["curated_category"] != "acquired" or r["curated_headline"] == "1" else " (not headline)"
        cur_on[(r["run_accession"], r["contig"])].add(f"{r['gene_unit']}:{r['curated_category']}{hl}")
    if (r["route"] == "contigs" and r["run_accession"] in animals and r["curated_headline"] == "1"
            and r["bacteria_only"] == "1"):
        cur_contig[r["run_accession"]].add(r["gene_unit"])
        cur_contigs_of[(r["run_accession"], r["gene_unit"])].add(r["contig"])
cur_bin = defaultdict(set)  # run -> gene units
cur_bins_of = defaultdict(set)
for r in rd(f"{RES}/level_comparison/genes.tsv"):
    if r["run_accession"] in animals and r["gene_set"] == "resistome_acquired":
        bs = {f"{r['run_accession']}__{b}" for b in r["bin_list_bacteria_only"].split(";") if b} & bins509
        if bs:
            cur_bin[r["run_accession"]].add(r["gene"])
            cur_bins_of[(r["run_accession"], r["gene"])] |= bs

# ---------- per animal
order = {h: i for i, (h, _) in enumerate(HOSTS)}
label = dict(HOSTS)
runs = sorted(animals, key=lambda x: (order[animals[x][0]], animals[x][1]))


def genes_of(run, cat, level):
    return {u for (r, c, u), e in card.items() if r == run and c == cat and (level == "contig" or e["bins"])}


acols = ["host_group", "run_accession", "sample_id", "card_carrier", "current_carrier",
         "card_acquired_genes_contig_n", "card_acquired_genes_contig", "card_acquired_card_names",
         "card_acquired_genes_bin_n", "card_acquired_genes_bin",
         "current_acquired_genes_contig_n", "current_acquired_genes_contig",
         "current_acquired_genes_bin_n", "current_acquired_genes_bin",
         "only_card_contig", "only_current_contig", "only_card_bin", "only_current_bin",
         "card_acquired_nonheadline_genes", "differs"]
if FLOOR:
    acols.insert(acols.index("differs"), "card_acquired_below_floor_names")
arows = []
for run in runs:
    host, sid = animals[run]
    cc, cb = genes_of(run, "acquired", "contig"), genes_of(run, "acquired", "bin")
    names = set().union(*([card[(run, "acquired", u)]["names"] for u in cc] or [set()]))
    oc, ou = cc - cur_contig[run], cur_contig[run] - cc
    obc, obu = cb - cur_bin[run], cur_bin[run] - cb
    arows.append({"host_group": label[host], "run_accession": run, "sample_id": sid,
                  "card_carrier": int(bool(cc)), "current_carrier": int(bool(cur_contig[run])),
                  "card_acquired_genes_contig_n": len(cc), "card_acquired_genes_contig": j(cc),
                  "card_acquired_card_names": j(names),
                  "card_acquired_genes_bin_n": len(cb), "card_acquired_genes_bin": j(cb),
                  "current_acquired_genes_contig_n": len(cur_contig[run]),
                  "current_acquired_genes_contig": j(cur_contig[run]),
                  "current_acquired_genes_bin_n": len(cur_bin[run]), "current_acquired_genes_bin": j(cur_bin[run]),
                  "only_card_contig": j(oc), "only_current_contig": j(ou), "only_card_bin": j(obc),
                  "only_current_bin": j(obu), "card_acquired_nonheadline_genes": j(nonheadline[run]),
                  "card_acquired_below_floor_names": j(below_floor[run] - above_floor[run]),
                  "differs": ("carrier status" if bool(cc) != bool(cur_contig[run]) else
                              "gene list" if (oc or ou or obc or obu) else "")})

# ---------- per host group
ID80 = 80.0  # side column only: carriers whose CARD acquired hit reaches 80% identity to the CARD reference


def carrier80(run):
    return any(r == run and c == "acquired" and max(e["ids"]) >= ID80 for (r, c, u), e in card.items())


hcols = ["host_group", "animals_n", "carriers_card_of_n", "carriers_current_of_n",
         "carriers_card_below_floor_only_of_n" if FLOOR else "carriers_card_identity80_of_n"]
for cat in CATS:
    hcols += [f"card_{cat}_genes_contig", f"card_{cat}_genes_bin_509"]
hcols += ["current_acquired_genes_contig", "current_acquired_genes_bin_509"]
for cat in CATS:
    hcols += [f"card_{cat}_gene_list_contig", f"card_{cat}_gene_list_bin_509"]
hcols += ["current_acquired_gene_list_contig", "current_acquired_gene_list_bin_509", "card_unmapped_names"]
hrows = []
for key, lab in HOSTS + [(None, "All animals")]:
    rr = [r for r in runs if key is None or animals[r][0] == key]
    row = {"host_group": lab, "animals_n": len(rr),
           "carriers_card_of_n": f"{sum(1 for r in rr if genes_of(r, 'acquired', 'contig'))}/{len(rr)}",
           "carriers_current_of_n": f"{sum(1 for r in rr if cur_contig[r])}/{len(rr)}",
           "carriers_card_identity80_of_n": f"{sum(1 for r in rr if carrier80(r))}/{len(rr)}",
           "carriers_card_below_floor_only_of_n":
               f"{sum(1 for r in rr if below_floor[r] and not genes_of(r, 'acquired', 'contig'))}/{len(rr)}"}
    row.pop("carriers_card_below_floor_only_of_n" if not FLOOR else "carriers_card_identity80_of_n")
    for cat in CATS:
        for lev, col in (("contig", "contig"), ("bin", "bin_509")):
            g = set().union(*[genes_of(r, cat, lev) for r in rr])
            row[f"card_{cat}_genes_{col}"] = len(g)
            row[f"card_{cat}_gene_list_{col}"] = j(g)
    for src, col in ((cur_contig, "contig"), (cur_bin, "bin_509")):
        g = set().union(*[src[r] for r in rr])
        row[f"current_acquired_genes_{col}"] = len(g)
        row[f"current_acquired_gene_list_{col}"] = j(g)
    row["card_unmapped_names"] = j(n for n, rs in unmapped.items() if rs & set(rr))
    hrows.append(row)

# ---------- per gene unit and host group
gcols = ["host_group", "category", "gene_unit", "card_model_names", "class", "card_animals_n", "card_animals",
         "card_hits", "card_identity_min", "card_identity_max", "card_contigs", "card_bins_509", "card_bin_list",
         "current_animals_n", "current_bins_509"]
grows = []
for key, lab in HOSTS + [(None, "All animals")]:
    rr = {r for r in runs if key is None or animals[r][0] == key}
    units = {(c, u) for (r, c, u) in card if r in rr}
    units |= {("acquired", u) for r in rr for u in cur_contig[r] | cur_bin[r]}
    for cat, unit in sorted(units, key=lambda x: (CATS.index(x[0]), x[1].lower())):
        ev = [(r, card[(r, cat, unit)]) for r in sorted(rr) if (r, cat, unit) in card]
        cr = {r for r in rr if unit in cur_contig[r]} if cat == "acquired" else set()
        cb = set().union(*[cur_bins_of[(r, unit)] for r in rr]) if cat == "acquired" else set()
        grows.append({
            "host_group": lab, "category": cat, "gene_unit": unit,
            "card_model_names": j(set().union(*[e["names"] for _, e in ev] or [set()])),
            "class": j(set().union(*[e["classes"] for _, e in ev] or [set()])),
            "card_animals_n": len(ev), "card_animals": j(animals[r][1] for r, _ in ev),
            "card_hits": sum(e["hits"] for _, e in ev),
            "card_identity_min": f"{min(i for _, e in ev for i in e['ids']):.1f}" if ev else "",
            "card_identity_max": f"{max(i for _, e in ev for i in e['ids']):.1f}" if ev else "",
            "card_contigs": sum(len(e["contigs"]) for _, e in ev),
            "card_bins_509": sum(len(e["bins"]) for _, e in ev),
            "card_bin_list": j(set().union(*[e["bins"] for _, e in ev] or [set()])),
            "current_animals_n": len(cr), "current_bins_509": len(cb)})
    for name, rs in sorted(unmapped.items(), key=lambda x: x[0].lower()):
        if rs & rr:
            grows.append({"host_group": lab, "category": "unmapped", "gene_unit": "", "card_model_names": name,
                          "class": "", "card_animals_n": len(rs & rr), "card_animals": j(animals[r][1] for r in rs & rr),
                          "card_hits": "", "card_identity_min": "", "card_identity_max": "", "card_contigs": "", "card_bins_509": "", "card_bin_list": "",
                          "current_animals_n": "", "current_bins_509": ""})

# ---------- acquired genes that differ between the two sources
dcols = ["gene_unit", "card_model_names", "card_identity_range", "card_animals_n", "current_animals_n", "only_card_animals",
         "only_current_animals", "card_bins_509", "current_bins_509", "reason",
         "current_calls_on_card_only_contigs", "card_calls_on_current_only_contigs"]
drows = []
units = {u for (r, c, u) in card if c == "acquired"} | {u for r in runs for u in cur_contig[r] | cur_bin[r]}
for unit in sorted(units, key=str.lower):
    ca = {r for r in runs if (r, "acquired", unit) in card}
    cu = {r for r in runs if unit in cur_contig[r]}
    cbn = set().union(*[card[(r, "acquired", unit)]["bins"] for r in ca] or [set()])
    cub = set().union(*[cur_bins_of[(r, unit)] for r in runs])
    if ca == cu and cbn == cub:
        continue
    other = names_cat.get(unit, set()) - {"acquired"}
    if not ca:
        reason = (f"CARD names of this gene are {j(other)} in the curation" if other
                  else "no CARD Perfect/Strict hit for this gene on a bacteria-only contig")
    elif not cu:
        reason = "not in the current table (no ResFinder/MEGARes headline acquired call)"
    elif ca != cu:
        reason = "both sources find it, in different animals"
    else:
        reason = "same animals, different bins"
    on_card = set().union(*[cur_on[(r, c)] for r in ca - cu for c in card[(r, "acquired", unit)]["contigs"]] or [set()])
    on_cur = set().union(*[card_on[(r, c)] for r in cu - ca for c in cur_contigs_of[(r, unit)]] or [set()])
    ids = [i for r in ca for i in card[(r, "acquired", unit)]["ids"]]
    drows.append({"gene_unit": unit, "card_identity_range": f"{min(ids):.1f}-{max(ids):.1f}" if ids else "",
                  "current_calls_on_card_only_contigs": j(on_card),
                  "card_calls_on_current_only_contigs": j(on_cur),
                  "card_model_names": j(set().union(*[card[(r, "acquired", unit)]["names"] for r in ca] or [set()])),
                  "card_animals_n": len(ca), "current_animals_n": len(cu),
                  "only_card_animals": j(animals[r][1] for r in ca - cu),
                  "only_current_animals": j(animals[r][1] for r in cu - ca),
                  "card_bins_509": len(cbn), "current_bins_509": len(cub), "reason": reason})


# ---------- selected genes: one row per call, closest CARD reference allele and a native / acquired call
# The rule is card_call_common.call_of (shared with acquired_v3_calls.py).
scols = ["card_model_name", "host_group", "sample_id", "run_accession", "contig", "contig_length", "gene_start",
         "gene_end", "strand", "bacteria_only_contig", "closest_reference_allele", "reference_protein_accession",
         "reference_aro", "reference_species", "identity", "coverage", "rgi_cutoff", "passes_identity_floor",
         "contig_taxon", "contig_taxon_rank", "plasmid_score", "chromosome_score", "genomad_call", "bin_509",
         "bin_gtdb_species", "call", "call_basis"]
srows = []
if DETAIL:
    ref = {}  # ARO accession -> (allele, protein accession, species)
    for m in json.load(open(OPT["--card-json"])).values():
        if isinstance(m, dict) and m.get("model_name") in DETAIL:
            seqs = list(m["model_sequences"]["sequence"].values())
            ref[f"ARO:{m['ARO_accession']}"] = (m["model_name"], ";".join(s["protein_sequence"]["accession"] for s in seqs),
                                                ";".join(sorted({s["NCBI_taxonomy"]["NCBI_taxonomy_name"] for s in seqs})))
    missing = set(DETAIL) - {v[0] for v in ref.values()}
    if missing:
        sys.exit(f"--detail-genes not in card.json: {j(missing)}")
    for r in sorted(detail, key=lambda r: (DETAIL.index(r["gene"]), order[animals[r["run_accession"]][0]],
                                           r["sample_id"], r["contig"], int(r["start"]))):
        allele, acc, species = ref[r["reference"]]
        assert allele == r["gene"], (allele, r["gene"])
        run, ident = r["run_accession"], float(r["identity"])
        cg = genus_of(r["taxon"], r["taxon_rank"])
        call, basis = call_of(ident, r["genomad_call"], cg, species.split()[0], FLOOR)
        b = bin_of.get((run, r["contig"]), "")
        srows.append({"card_model_name": r["gene"], "host_group": label[animals[run][0]],
                      "sample_id": animals[run][1], "run_accession": run, "contig": r["contig"],
                      "contig_length": r["contig_length"], "gene_start": r["start"], "gene_end": r["end"],
                      "strand": r["strand"], "bacteria_only_contig": int(r["contig"] not in DROP.get(run, ())),
                      "closest_reference_allele": allele, "reference_protein_accession": acc,
                      "reference_aro": r["reference"], "reference_species": species, "identity": r["identity"],
                      "coverage": r["coverage"], "rgi_cutoff": r["rgi_cutoff"],
                      "passes_identity_floor": int(ident >= FLOOR), "contig_taxon": r["taxon"],
                      "contig_taxon_rank": r["taxon_rank"], "plasmid_score": r["plasmid_score"],
                      "chromosome_score": r["chromosome_score"], "genomad_call": r["genomad_call"],
                      "bin_509": b, "bin_gtdb_species": bin_species.get(b, ""), "call": call, "call_basis": basis})

os.makedirs(OUT, exist_ok=True)
outs = [("by_animal", acols, arows), ("by_host_group", hcols, hrows), ("genes", gcols, grows),
        ("differences", dcols, drows)] + ([("selected_genes", scols, srows)] if DETAIL else [])
for name, cols, rows in outs:
    with open(f"{OUT}/card_acquired{SUFFIX}_{name}.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
print(f"RGI main hits on animals {n_hits}, dropped as non-bacterial {n_dropped}")
if FLOOR:
    print(f"CARD acquired calls below {FLOOR:g}% identity dropped: {n_floor}")
print("unmapped CARD names:", j(unmapped) or "none")
for r in hrows:
    print(r["host_group"], "carriers card", r["carriers_card_of_n"], "current", r["carriers_current_of_n"],
          "side", r[hcols[4]],
          "acquired contig/bin", r["card_acquired_genes_contig"], r["card_acquired_genes_bin_509"])
for r in srows:
    print(r["card_model_name"], r["sample_id"], r["contig"], r["identity"], r["contig_taxon"], r["genomad_call"],
          r["call"], sep="\t")
print("animals that differ:", sum(1 for r in arows if r["differs"]), "; genes that differ:", len(drows))
