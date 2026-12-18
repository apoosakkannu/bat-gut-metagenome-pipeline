"""Native / acquired call for every call of the genes acquired genes version 3 adds to Table 4 version 2, one row per
animal and contig.

Version 3 (acquired_genes_v3.py) adds seven gene units to the Table 4 v2 headline set: oqxB, mphB, cfxA, fosA5,
tet(M), catS and MrmA. This table takes every contig behind those calls and applies the five-step rule of the CARD
acquired table version 2 (card_call_common.call_of): protein identity to the closest CARD reference allele, the
geNomad call of the contig, and the contig's Kraken2 genus against the genus of the reference allele's source species.

Identity to the CARD reference. Four of the seven units are version 3 rule-1 calls (RGI main, Perfect or Strict), so
the identity the rule uses is the one RGI reports, exactly as in card_acquired_v2_selected_genes.tsv. The other three
(oqxB, mphB, cfxA) are rule-2 calls: CARD makes no main call there, so there is no RGI identity. For those contigs the
script aligns the contig's pyrodigal proteins against the protein homolog models of that gene unit with blastp
(`identity_source` = blastp_card_reference) and keeps the best hit, which gives the same quantity - percent identity to
the closest CARD reference allele - for every row. A contig with no blastp alignment to any model of its unit at all keeps `identity_source` = none and `call` =
undetermined: what the other databases called there is not the CARD gene, so the rule has nothing to measure.

The CARD models of a gene unit are the protein homolog models of card.json whose normalised name is the unit's gene
key followed by an allele suffix only (cfx -> CfxA, CfxA2 ... CfxA6; oqxb -> oqxB; tetm -> tet(M)).

Inputs are existing tables and the Stage 3c predicted proteins; no tool other than blastp is run and nothing in the
version 3 tables changes. The animals, contigs and supporting databases come from
results/manuscript/acquired_v3_animal_genes.tsv (rows with acquired_v3 = 1), the contig metadata and the database
calls from the Stage 3c hit tables and results/resistome_curated/hits.tsv, and the bins from the 509 bacterial
analysis bins.

Columns of acquired_v3_selected_calls.tsv:
  gene_unit, gene_label, class, v3_rule           acquired_v3_animal_genes.tsv
  host_group, sample_id, run_accession, contig    the same
  databases_on_contig                             every main call of the unit on this contig; db:name with the
                                                  identity to that database's reference where the hit table gives one
  contig_length, contig_taxon, contig_taxon_rank,
  plasmid_score, chromosome_score, genomad_call   Stage 3c hits_card_internal.tsv
  bacteria_only_contig                            contig-domain filter (always 1 here: version 3 counts only these)
  card_models                                     the CARD protein homolog models of the unit
  closest_reference_allele, reference_protein_accession,
  reference_aro, reference_species                card.json, the best-scoring model of the unit on this contig
  identity, coverage, identity_source, orf,
  gene_start, gene_end, strand                    RGI main call, or the best blastp hit of the contig's proteins
  passes_identity_floor                           identity >= 80
  bin_509, bin_gtdb_species                       results/bin_function_table + the refined bin FASTAs
  call, call_basis                                card_call_common.call_of

usage: acquired_v3_calls.py RESULTS CURATION ALIASES BIN_FUNCTION CARD_JSON ANIMAL_GENES OUT_TSV [--units a,b,...]
"""
import csv
import glob
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import excluded_contigs  # noqa: E402
from card_call_common import call_of, genus_of  # noqa: E402

csv.field_size_limit(10**9)
RES, CURATION, ALIASES, BIN_FUNCTION, CARD_JSON, ANIMAL_GENES, OUT = sys.argv[1:8]
OPT = dict(zip(sys.argv[8::2], sys.argv[9::2]))
assert len(sys.argv[8:]) % 2 == 0 and set(OPT) <= {"--units"}, OPT
UNITS = [u for u in OPT.get("--units", "oqxb,mphb,cfx,fosa5,tetm,cats,mrma").split(",") if u]
SETS = ["", "_blackbird", "_nathusius_bat", "_wood_pigeon"]  # megares_curation.smk MC_SETS (mallard = "")
HOSTS = [("mallard", "Mallard"), ("nathusius_bat", "Nathusius' bat"), ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
FLOOR = 80.0
N_BINS = 509


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def norm(name):
    return re.sub(r"[^a-z0-9]", "", name.lower())


# ---------- the 509 bins and the bacteria-only filter
bins509, bin_species = set(), {}
for r in rd(BIN_FUNCTION):
    if r["gtdb_domain"] == "Bacteria":
        bins509.add(r["bin_id"])
        bin_species[r["bin_id"]] = r["gtdb_species"] or (r["gtdb_genus"] and r["gtdb_genus"] + " sp.") or ""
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
DROP = excluded_contigs(f"{RES}/contig_domain/contig_domain_labels.tsv.gz")

# ---------- the version 3 calls of the selected units
want = []  # (unit, run, contig) in table order
meta = {}  # (unit, run) -> the acquired_v3_animal_genes.tsv row
for r in rd(ANIMAL_GENES):
    if r["gene_unit"] in UNITS and r["acquired_v3"] == "1":
        meta[(r["gene_unit"], r["run_accession"])] = r
        for c in r["contigs"].split(";"):
            if c:
                want.append((r["gene_unit"], r["run_accession"], c))
missing = set(UNITS) - {u for u, _, _ in want}
if missing:
    sys.exit(f"no version 3 call of: {';'.join(sorted(missing))}")
targets = {(run, contig) for _, run, contig in want}
wanted = set(want)

# ---------- CARD models of each unit, from card.json
models = defaultdict(list)  # unit -> [(model name, protein accessions, species, ARO, [protein sequences])]
for m in json.load(open(CARD_JSON)).values():
    if not isinstance(m, dict) or m.get("model_type") != "protein homolog model" or "model_name" not in m:
        continue
    nk = norm(m["model_name"])
    for u in UNITS:
        if nk.startswith(u) and re.fullmatch(r"[a-z]?[0-9]*", nk[len(u):]):
            seqs = list(m["model_sequences"]["sequence"].values())
            models[u].append((m["model_name"],
                              ";".join(s["protein_sequence"]["accession"] for s in seqs),
                              ";".join(sorted({s["NCBI_taxonomy"]["NCBI_taxonomy_name"] for s in seqs})),
                              f"ARO:{m['ARO_accession']}",
                              [s["protein_sequence"]["sequence"] for s in seqs]))
for u in UNITS:
    if not models[u]:
        sys.exit(f"no CARD protein homolog model for gene unit {u}")
    models[u].sort()
model_of = {n: (n, acc, sp, aro) for u in UNITS for n, acc, sp, aro, _ in models[u]}

# ---------- the Stage 3c calls on the target contigs
contig_meta = {}                 # (run, contig) -> contig columns
on_contig = defaultdict(set)     # (unit, run, contig) -> "db:name(identity)"
rgi_main = {}                    # (unit, run, contig) -> the best RGI main Perfect/Strict call of a model of the unit
DB = {"amrfinderplus_tool": "AMRFinderPlus", "sarg": "SARG"}
for s in SETS:
    for r in rd(f"{RES}/stage3c_assembly{s}/hits_card_internal.tsv"):
        key = (r["run_accession"], r["contig"])
        if key not in targets:
            continue
        contig_meta[key] = r
        if r["main"] != "1":
            continue
        if r["tool"].startswith("rgi"):
            db = "CARD"
        elif r["database"] in DB and not (r["database"] == "amrfinderplus_tool"
                                          and r["element_type"].startswith("VIRULENCE")):
            db = DB[r["database"]]
        else:
            continue
        for u in UNITS:
            if (u, ) + key not in wanted:
                continue
            if db == "CARD":
                if r["gene"] not in model_of or r["gene"] not in {n for n, *_ in models[u]}:
                    continue
                if r["rgi_cutoff"] not in ("Perfect", "Strict"):
                    continue
                best = rgi_main.get((u, ) + key)
                if best is None or float(r["identity"]) > float(best["identity"]):
                    rgi_main[(u, ) + key] = r
                on_contig[(u, ) + key].add(f"CARD:{r['gene']}({float(r['identity']):.1f}%)")
            elif norm(r["gene"]).startswith(u) or norm(r["gene_key"]) == u:
                on_contig[(u, ) + key].add(f"{db}:{r['gene']}({float(r['identity']):.1f}%)")
for r in rd(f"{RES}/resistome_curated/hits.tsv"):
    key = (r["run_accession"], r["contig"])
    if r["route"] == "contigs" and key in targets and r["gene_unit"] in UNITS:
        db = "MEGARes" if r["database"] == "megares4" else "ResFinder" if r["database"] == "resfinder" else ""
        if db:
            on_contig[(r["gene_unit"], ) + key].add(f"{db}:{r['gene']}")

# ---------- blastp of the contig proteins against the unit's CARD models, where RGI makes no main call
need = sorted({(u, run, c) for u, run, c in want if (u, run, c) not in rgi_main})
blast = {}  # (unit, run, contig) -> best hit dict
if need:
    faa = {}  # run -> {protein id: (header, sequence)}
    for run in sorted({run for _, run, _ in need}):
        for s in SETS:
            path = f"{RES}/stage3c_assembly{s}/runs/{run}/genes/{run}.faa"
            if os.path.exists(path):
                break
        else:
            sys.exit(f"no predicted proteins for {run}")
        cur = None
        faa[run] = {}
        for line in open(path):
            if line.startswith(">"):
                cur = line[1:].split()[0]
                faa[run][cur] = [line[1:].rstrip("\n"), []]
            else:
                faa[run][cur][1].append(line.strip())
    with tempfile.TemporaryDirectory() as tmp:
        for u, run, contig in need:
            prots = {p: v for p, v in faa[run].items() if p.rsplit("_", 1)[0] == contig}
            if not prots:
                sys.exit(f"no predicted proteins on {run} {contig}")
            q, sub = f"{tmp}/q.faa", f"{tmp}/s.faa"
            with open(q, "w") as fh:
                for p, (_, seq) in sorted(prots.items()):
                    fh.write(f">{p}\n{''.join(seq)}\n")
            with open(sub, "w") as fh:
                for n, acc, _, _, seqs in models[u]:
                    for i, seq in enumerate(seqs):
                        fh.write(f">{n}||{i}\n{seq}\n")
            out = subprocess.run(["blastp", "-query", q, "-subject", sub, "-evalue", "1e-5", "-seg", "no",
                                  "-outfmt", "6 qseqid sseqid pident length bitscore slen"],
                                 check=True, capture_output=True, text=True).stdout
            best = None
            for line in out.splitlines():
                qid, sid, pident, length, bits, slen = line.split("\t")
                if best is None or float(bits) > float(best["bitscore"]):
                    f = prots[qid][0].split("#")
                    best = {"orf": qid, "model": sid.split("||")[0], "identity": float(pident),
                            "coverage": 100.0 * int(length) / int(slen), "bitscore": float(bits),
                            "start": f[1].strip(), "end": f[2].strip(),
                            "strand": "+" if f[3].strip() == "1" else "-"}
            if best is not None:
                blast[(u, run, contig)] = best

# ---------- rows
order = {label: i for i, (_, label) in enumerate(HOSTS)}
cols = ["gene_unit", "gene_label", "class", "v3_rule", "host_group", "sample_id", "run_accession", "contig",
        "databases_on_contig", "contig_length", "bacteria_only_contig", "card_models", "closest_reference_allele",
        "reference_protein_accession", "reference_aro", "reference_species", "identity", "coverage",
        "identity_source", "orf", "gene_start", "gene_end", "strand", "passes_identity_floor", "contig_taxon",
        "contig_taxon_rank", "plasmid_score", "chromosome_score", "genomad_call", "bin_509", "bin_gtdb_species",
        "call", "call_basis"]
rows = []
for u, run, contig in sorted(want, key=lambda x: (UNITS.index(x[0]), order[meta[(x[0], x[1])]["host_group"]],
                                                 meta[(x[0], x[1])]["sample_id"], x[2])):
    m = meta[(u, run)]
    cm = contig_meta.get((run, contig))
    if cm is None:
        sys.exit(f"no Stage 3c row for {run} {contig}")
    hit = rgi_main.get((u, run, contig))
    b = blast.get((u, run, contig))
    if hit is not None:
        allele, acc, species, aro = model_of[hit["gene"]]
        ident, cov, src = float(hit["identity"]), hit["coverage"], "rgi_main"
        orf, start, end, strand = hit["protein"], hit["start"], hit["end"], hit["strand"]
    elif b is not None:
        allele, acc, species, aro = model_of[b["model"]]
        ident, cov, src = b["identity"], f"{b['coverage']:.2f}", "blastp_card_reference"
        orf, start, end, strand = b["orf"], b["start"], b["end"], b["strand"]
    else:
        allele = acc = species = aro = ""
        ident, cov, src, orf, start, end, strand = "", "", "none", "", "", "", ""
    if src == "none":
        call = "undetermined"
        basis = ("no blastp alignment (E < 1e-5) between the contig's proteins and any CARD model of this gene "
                 "unit: the call of the other databases is not the CARD gene, so the rule cannot be applied")
    else:
        call, basis = call_of(ident, cm["genomad_call"], genus_of(cm["taxon"], cm["taxon_rank"]),
                              species.split()[0] if species and " " in species else "", FLOOR)
    bid = bin_of.get((run, contig), "")
    rows.append({"gene_unit": u, "gene_label": m["database_names"], "class": m["class"], "v3_rule": m["rule"],
                 "host_group": m["host_group"], "sample_id": m["sample_id"], "run_accession": run, "contig": contig,
                 "databases_on_contig": ";".join(sorted(on_contig[(u, run, contig)], key=str.lower)),
                 "contig_length": cm["contig_length"],
                 "bacteria_only_contig": int(contig not in DROP.get(run, ())),
                 "card_models": ";".join(n for n, *_ in models[u]), "closest_reference_allele": allele,
                 "reference_protein_accession": acc, "reference_aro": aro, "reference_species": species,
                 "identity": f"{ident:.2f}" if src != "none" else "", "coverage": cov, "identity_source": src,
                 "orf": orf, "gene_start": start, "gene_end": end, "strand": strand,
                 "passes_identity_floor": int(ident >= FLOOR) if src != "none" else "",
                 "contig_taxon": cm["taxon"], "contig_taxon_rank": cm["taxon_rank"],
                 "plasmid_score": cm["plasmid_score"], "chromosome_score": cm["chromosome_score"],
                 "genomad_call": cm["genomad_call"], "bin_509": bid, "bin_gtdb_species": bin_species.get(bid, ""),
                 "call": call, "call_basis": basis})

os.makedirs(os.path.dirname(OUT) or ".", exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
n = defaultdict(int)
for r in rows:
    n[r["call"] or "no call"] += 1
print(f"{len(rows)} calls of {len(UNITS)} gene units on {len({(r['run_accession'], r['contig']) for r in rows})} "
      f"contigs -> {OUT}")
print("identity source:", dict(sorted({s: sum(r["identity_source"] == s for r in rows)
                                       for s in {r["identity_source"] for r in rows}}.items())))
print("calls:", dict(sorted(n.items())))
