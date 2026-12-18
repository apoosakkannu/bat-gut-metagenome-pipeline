"""Draft curation table for every MEGARes group hit in Stage 3b (reads) and Stage 3c (contigs), all host sets.

Reads the committed Stage 3b/3c hit tables (the *_card_internal versions, so CARD is available as support) and the
MEGARes v4 annotation and provenance files. Writes one row per MEGARes group with its class and mechanism, flags,
supporting databases, hits and samples per host group and a proposed category with a reason and its source.
Nothing downstream reads this table: it is a draft for review, not applied anywhere.

Counting
- Reads: Stage 3b `strict_v1` rows (template identity >= 90, coverage >= 60). Contigs: Stage 3c `main` rows
  (identity >= 90, coverage >= 80). `*_any` columns count every hit row, whatever its threshold.
- MEGARes 3 and 4 are joined by group name. Hits and samples come from the primary version of the group
  (MEGARes 4 when it hit the group at all, otherwise 3), so the two releases are never added together.
- The two blanks appear in every host set's tables; each run is counted once.

Support (single_database flag): another database hit the same gene anywhere in the 62 runs, at any threshold.
The gene names compared are the group name and the names its accessions carry in ResFinder, CARD and the NCBI
Reference Gene Catalog (MEGARes v4 identity report and source-header mapping), normalised with the Stage 3b
gene_key rule. AMRFinderPlus = the amrfinderplus (KMA/BLAST on its nucleotide catalog), amrfinderplus_tool and
abricate_ncbi (the same catalog) databases.

The second output lists, per host group, the acquired-gene calls that would change if the proposal were applied:
the reference is the current acquired layer (ResFinder strict_v1/main calls); a ResFinder gene drops out when the
MEGARes group carrying the same gene is proposed as something other than acquired, and a gene is added when a
MEGARes group proposed as acquired has strict/main hits in that host but ResFinder has no strict/main call of it there.

usage: python3 -I megares_curation_draft.py <results dir> <megares v4 dir> <megares v3 dir> <resfinder repo> <out tsv> <changes tsv>
"""
import csv, re, sys
from collections import Counter, defaultdict

RES, M4, M3, RF, OUT, CHANGES = sys.argv[1:7]
csv.field_size_limit(10**9)
HOSTS = ["mallard", "blackbird", "nathusius_bat", "wood_pigeon", "blank"]
SETS = [("mallard", ""), ("blackbird", "_blackbird"), ("nathusius_bat", "_nathusius_bat"), ("wood_pigeon", "_wood_pigeon")]
CORE = {"resfinder": "ResFinder", "card": "CARD", "amrfinderplus": "AMRFinderPlus", "amrfinderplus_tool": "AMRFinderPlus",
        "abricate_ncbi": "AMRFinderPlus"}


def gene_key(g):  # Stage 3b reads_resistance_tables.gene_key
    g = re.sub(r"^\(\w+\)", "", g)
    g = re.sub(r"^bla", "", g, flags=re.I)
    g = re.sub(r"-\d.*$", "", g)
    return re.sub(r"[^a-z0-9]", "", g.lower())


def rd(p, sep="\t"):
    return csv.DictReader(open(p, newline=""), delimiter=sep)


# ---------- hits
hits = []          # (route, host, run, db, gene_key, pass, megares fields or None)
seen_run_set = {}  # run -> host set that first supplied it (blanks repeat in every set)
for hs, suf in SETS:
    for route, path, col, flag in (("reads", f"{RES}/stage3b_reads{suf}/hits_card_internal.tsv", "template", "strict_v1"),
                                   ("contigs", f"{RES}/stage3c_assembly{suf}/hits_card_internal.tsv", "reference", "main")):
        for x in rd(path):
            run = x["run_accession"]
            ctrl = x["sample_id"].lower().startswith("blank") or x.get("group") == "control"
            if seen_run_set.setdefault((route, run), hs) != hs:
                continue
            host = "blank" if ctrl else hs
            m = None
            if x["database"].startswith("megares"):
                p = x[col].split("|")
                tax = (x.get("taxon") or "").split(" ")[0] if x.get("taxon_rank") in ("G", "S", "S1", "S2") else ""
                m = {"meg": p[0], "type": p[1], "class": p[2], "mech": p[3], "group": p[4], "snp": len(p) > 5,
                     "genus": tax, "call": x.get("genomad_call", "")}
            hits.append((route, host, run, x["database"], x["gene_key"], x[flag] == "1", m))
runs_by_host = defaultdict(set)
for route, host, run, *_ in hits:
    runs_by_host[(route, host)].add(run)

# ---------- MEGARes annotations
ext = {r["header"].split("|")[0]: r for r in rd(f"{M4}/megares_extended_annotations_v4.00.csv", ",")}
prov = {r["meg_id"]: r for r in rd(f"{M4}/megares_ncbi_provenance_v4.00.tsv")}
group_megs = defaultdict(set)
for meg, r in ext.items():
    group_megs[r["group"]].add(meg)
for r in rd(f"{M3}/megares_annotations_v3.00.csv", ","):
    group_megs[r["group"]].add(r["header"].split("|")[0])
names = defaultdict(set)  # MEG id -> other databases' names for that sequence


def add_names(meg, db, h):
    for one in h.split(" ; "):
        if not one:
            continue
        if db == "ResFinder":
            names[meg].add(re.split(r"_\d+_", one)[0])
        elif db in ("CARD",):
            names[meg].add(one.split("|")[-1].split(" ")[0] if "ARO:" in one else one)
        elif db in ("NCBI_AMRFinderPlus", "AMRFinder"):
            f = one.split("|")
            if len(f) > 5:
                names[meg].update(f[-3:-1])  # allele and gene symbol (the mapping file has an extra leading id)


for r in rd(f"{M4}/megares_identity_report_v4.00.tsv"):
    meg = r["MEGARes_Accession"].split("|")[0]
    for db in ("ResFinder", "CARD", "NCBI_AMRFinderPlus"):
        add_names(meg, db, r[db])
for r in rd(f"{M4}/megares_external_header_mappings_v4.00.csv", ","):
    meg = r["MEGARes_header"].split("|")[0]
    db, h = r["Database"], r["Source_header"]
    if db == "ResFinder":  # CARD names come from the identity report (short model names, as RGI reports them)
        add_names(meg, "ResFinder", h)
    elif db in ("AMRFinder", "NCBI_AMRFinderPlus"):
        add_names(meg, "AMRFinder", h.split(" ")[0])
in_resfinder = defaultdict(bool)
for r in rd(f"{M4}/megares_external_header_mappings_v4.00.csv", ","):
    if r["Database"] == "ResFinder":
        in_resfinder[r["MEGARes_header"].split("|")[0]] = True
for r in rd(f"{M4}/megares_identity_report_v4.00.tsv"):
    if r["ResFinder"]:
        in_resfinder[r["MEGARes_Accession"].split("|")[0]] = True
rf_notes = {}
for r in rd(f"{RF}/phenotypes.txt"):
    rf_notes[r["Gene_accession no."].split("_")[0]] = r.get("Notes", "")

# ---------- other databases' gene keys (any threshold / pass)
other = defaultdict(lambda: defaultdict(set))  # gene_key -> db -> {(route, pass)}
other_runs = defaultdict(set)                   # (gene_key, core) -> runs with any core hit
for route, host, run, db, gk, ok, m in hits:
    if m is None and gk:
        other[gk][db].add((route, ok))
        if db in CORE:
            other_runs[gk].add(run)

# ---------- per group
G = defaultdict(lambda: {"v": set(), "rows": []})
for h in hits:
    if h[6] is not None:
        G[h[6]["group"]]["v"].add(h[3])
        G[h[6]["group"]]["rows"].append(h)

MOBILE = re.compile(r"transposase|integrase|resolvase|recombinase|insertion sequence|\bIS\d+|\bTn\d+|mobile element", re.I)
BROAD = re.compile(r"efflux|transport|porin|pump|regulat|membrane|cell wall|lipid|penicillin.binding|permease|MDR|"
                   r"multidrug|outer|resistance.protein|two.component|stress|repair|undecaprenyl|phosphatase|lipid A|phosphoethanolamine|"
                   r"aminoarabinose|ribosom|rRNA|methyltransferase|elongation|synthase|ligase", re.I)
DRUGTYPE = {"Drugs", "Multi-compound"}

# Curated calls where the MEGARes Origin label misleads for this dataset; each with its evidence.
CUR = {
    "CTX": ("not_resistance", "MEGARes CTX accessions MEG_2378/2430/2435 are IS903 transposase, not blaCTX-M; no CTX-M in any other database",
            "MEGARes v4 NCBI provenance annotated_products; birds-bat CTX check 2026-11-18"),
    "ACC": ("species_intrinsic", "blaACC is the chromosomal AmpC of Hafnia alvei; bat contigs carrying it are Hafnia chromosome",
            "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20); ResFinder/CARD descriptions"),
    "RAHN": ("species_intrinsic", "blaRAHN is the chromosomal class A beta-lactamase of Rahnella; bat contigs are Rahnella",
             "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20)"),
    "FONA": ("species_intrinsic", "blaFONA is the chromosomal class A beta-lactamase of Serratia fonticola; bat contigs are Serratia",
             "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20)"),
    "SRT": ("species_intrinsic", "blaSRT is the chromosomal AmpC of Serratia marcescens; bat contigs are Serratia",
            "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20)"),
    "CPHA": ("species_intrinsic", "cphA is the chromosomal metallo-beta-lactamase of Aeromonas; bat contigs are Aeromonas",
             "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20)"),
    "TET41": ("species_intrinsic", "tet(41) sits on Serratia chromosome contigs in the bat samples",
              "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20)"),
    "CFXA": ("acquired", "cfxA is carried on the mobilisable transposon MTn4555 in Bacteroidales; mallard contigs include plasmid calls",
             "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed); Stage 3c geNomad"),
    "TETQ": ("acquired", "tet(Q) is carried on CTnDOT-type conjugative transposons in Bacteroides",
             "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed)"),
    "LSA": ("species_intrinsic", "lsa(A) is species-intrinsic in Enterococcus faecalis (acquired elsewhere); the bat contigs are Enterococcus chromosome",
            "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed); Stage 3c contig Kraken2"),
    "MEFE": ("acquired", "mef(E)/mef(En2) macrolide efflux is carried on mobile elements (MEGE, Bacteroides transposons)",
             "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed)"),
    "DFRE": ("species_intrinsic", "dfrE is species-intrinsic in Enterococcus faecalis", "birds-bat gene layer curation 2026-11-18"),
    "EMEA": ("species_intrinsic", "emeA is an Enterococcus chromosomal efflux pump", "birds-bat gene layer curation 2026-11-18"),
    "EFRA": ("species_intrinsic", "efrA is an Enterococcus chromosomal ABC efflux pump", "birds-bat gene layer curation 2026-11-18"),
    "EFRB": ("species_intrinsic", "efrB is an Enterococcus chromosomal ABC efflux pump", "birds-bat gene layer curation 2026-11-18"),
    "LMRD": ("species_intrinsic", "lmrD is a Lactococcus chromosomal efflux pump", "birds-bat gene layer curation 2026-11-18"),
    "TVAB": ("species_intrinsic", "tva(B) is a Brachyspira chromosomal ABC-F", "birds-bat gene layer curation 2026-11-18"),
    "MRMA": ("species_intrinsic", "mrmA is Streptococcus suis chromosomal", "birds-bat gene layer curation 2026-11-18"),
    "MPHB": ("acquired", "mph(B) is a plasmid-borne macrolide phosphotransferase; the hit allele is MEGARes-intrinsic (E. coli chromosome copy)",
             "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed); MEGARes v4 Origin=intrinsic disagrees"),
    "QACEDELTA": ("acquired", "qacEdelta1 is the class 1 integron 3'-conserved segment (mobile); the 2026-11-18 layer put it in intrinsic only on request",
                  "class 1 integron structure; birds-bat gene layer note 2026-11-18"),
}

# E. coli / Enterobacteriaceae chromosomal genes of the 2026-11-18 gene layer (Anbu-reviewed), by gene key.
ECOLI = set("acra acrb acrd acre acrf acrs tolc mara crp cpxa gadw gadx hns evga evgs emrr leuo kdpe baca epta pmrf ugd arna "
            "amph pbp2 pbp4b mdfa emra emrb emrd emrk emry emre mdta mdtb mdtc mdte mdtf mdtg mdth mdtk mdtl mdtm mdtn mdto "
            "mdtp msba maca macb asma bcr".split())

# Accession-level calls, used when every strict/main hit of the group is that accession.
CUR_MEG = {
    "MEG_7023": ("species_intrinsic", "all strict/main TETA hits are the tet(41) allele (MEG_7023), on Serratia chromosome contigs",
                 "Stage 3c contig Kraken2 (birds-bat ARG review 2026-11-20); MEGARes v4 identity report (tet(41))"),
}
TARGET = re.compile(r"resistant|mutation|mutant|rRNA|ribosomal|topoisomerase|gyrase|RNA polymerase|elongation factor|"
                    r"dihydropteroate|penicillin.binding|target", re.I)

cols = (["megares_group", "gene_key", "megares_versions", "megares_type", "megares_class", "megares_mechanism",
         "n_megares_accessions_hit", "flag_mobile_element", "flag_regulator", "flag_requires_snp", "flag_biocide_metal_only",
         "flag_single_database", "supporting_databases_strict", "supporting_databases_any", "other_databases_any",
         "samples_with_core_support"]
        + [f"{r}_{k}_{h}" for r in ("reads", "contigs") for h in HOSTS for k in ("hits", "samples")]
        + ["hits_any", "samples_any", "megares_origin", "megares_gene_role", "ncbi_top_genera", "ncbi_plasmid_chromosome",
           "megares_cluster_other_groups", "matched_gene_keys", "contig_top_genera", "contig_plasmid_virus_chromosome", "in_resfinder_db",
           "proposed_category", "confidence", "reason", "source", "review_note", "review_rank"])
out = []
for grp, d in G.items():
    vprim = "megares4" if "megares4" in d["v"] else "megares3"
    rows = [h for h in d["rows"] if h[3] == vprim]
    pas = [h for h in rows if h[5]]
    use = pas or rows
    megw = Counter(h[6]["meg"] for h in use)
    megs = set(h[6]["meg"] for h in rows)
    m0 = rows[0][6]
    ann = [ext[m] for m in megw if m in ext]
    typ = Counter(h[6]["type"] for h in use).most_common(1)[0][0]
    cls = Counter(h[6]["class"] for h in use).most_common(1)[0][0].replace("_", " ")
    mech = Counter(h[6]["mech"] for h in use).most_common(1)[0][0].replace("_", " ")
    snp_n = sum(w for m, w in megw.items() if any(h[6]["snp"] for h in use if h[6]["meg"] == m))
    snp = "yes" if snp_n == sum(megw.values()) else ("some" if snp_n else "no")
    snp_doc = any(ext.get(m, {}).get("SNP_requirement_evidence") == "documented" for m in megw)
    origin = Counter()
    role = Counter()
    for m, w in megw.items():
        e = ext.get(m)
        origin[e["Origin"] if e else "not_in_v4"] += w
        role[e["Gene_role"] if e else "not_in_v4"] += w
    tot = sum(origin.values())
    o_top, o_w = origin.most_common(1)[0]
    o_frac = o_w / tot
    regulator = role.most_common(1)[0][0] == "regulator" or bool(re.search(r"regulator", mech, re.I))
    top_prod = Counter()  # most frequent NCBI product name of each hit accession, weighted by hits
    for m, w in megw.items():
        first = prov.get(m, {}).get("annotated_products", "").split(";")[0]
        top_prod[re.sub(r" \(\d+\)$", "", first.strip())] += w
    prods = top_prod.most_common(1)[0][0] if top_prod else ""
    mob_w = sum(w for p_, w in top_prod.items() if MOBILE.search(p_))
    mobile = mob_w * 2 > sum(megw.values()) or bool(MOBILE.search(mech))
    bm_only = typ in ("Metals", "Biocides") or cls in ("Biocide and metal resistance",)
    # NCBI provenance of the most-hit accessions
    gen, npl, nch = Counter(), 0, 0
    for m, w in megw.most_common(5):
        p = prov.get(m, {})
        for g, n in re.findall(r"([A-Z][\w\[\]]+) \((\d+)\)", p.get("top_genera", "")):
            gen[g] += int(n)
        npl += int(p.get("n_plasmid") or 0)
        nch += int(p.get("n_chromosome") or 0)
    clus = sorted({o for e in ann for o in e["Cluster_other_groups"].split("; ") if o})
    # contig evidence (pass hits)
    cg = Counter(h[6]["genus"] or "unclassified" for h in rows if h[0] == "contigs" and h[5])
    cc = Counter(h[6]["call"] for h in rows if h[0] == "contigs" and h[5])
    # support
    keys = {gene_key(grp)}
    for m in megs:  # names of the accessions actually hit (a group can mix real genes and mislabelled ones, e.g. CTX)
        keys.update(gene_key(n) for n in names.get(m, ()) if n)
    keys = {k for k in keys if len(k) >= 3 and not k.isdigit()}
    sup_s, sup_a, oth = set(), set(), set()
    core_runs = set()
    for k in keys:
        for db, lv in other[k].items():
            if db in CORE:
                sup_a.add(CORE[db])
                if any(ok for _, ok in lv):
                    sup_s.add(CORE[db])
            elif not db.startswith("megares"):
                oth.add(db)
        core_runs |= other_runs.get(k, set())
    single = not sup_a
    pass_runs = {h[2] for h in pas}
    in_rf = any(in_resfinder[m] for m in group_megs.get(grp, set()) | megs)
    rfi = any("intrinsic" in rf_notes.get(n, "").lower() for m in megs for n in names.get(m, ()))
    # ---------- proposal
    gsum = f"NCBI identical records: {', '.join(f'{g} {n}' for g, n in gen.most_common(3)) or 'none'}; plasmid {npl} / chromosome {nch}"
    note = []
    pass_megs = {h[6]["meg"] for h in pas}
    if grp in CUR:
        cat, reason, src = CUR[grp]
        conf = "high"
    elif gene_key(grp) in ECOLI:
        cat, reason, src = "intrinsic", "E. coli / Enterobacteriaceae chromosomal gene (efflux, envelope or regulator)", \
            "birds-bat gene layer curation 2026-11-18 (Anbu-reviewed ECOLI set)"
        conf = "high"
    elif pass_megs and len({CUR_MEG.get(m, (None,))[0] for m in pass_megs}) == 1 and next(iter(pass_megs)) in CUR_MEG:
        cat, reason, src = CUR_MEG[next(iter(pass_megs))]
        conf = "medium"
        note.append("group-level row: other accessions of the group hit below strict/main")
    elif mobile:
        cat, reason, src = "not_resistance", f"mobile-element gene, not a resistance determinant ({prods.strip()[:80] or mech})", \
            "MEGARes v4 NCBI provenance annotated_products"
        conf = "high"
    elif snp == "yes" and (snp_doc or TARGET.search(mech)):
        cat, reason, src = "not_resistance", "wild-type copy of a drug-target gene; resistance needs a mutation that was not checked", \
            "MEGARes header RequiresSNPConfirmation"
        conf = "high"
    elif bm_only:
        cat, reason, src = "biocide_metal", f"MEGARes type {typ} ({cls}); no antibiotic class", "MEGARes header type/class"
        conf = "high"
    elif regulator:
        if o_top == "acquired":
            cat, reason = "acquired", "regulator of an acquired resistance operon (counts with its operon, not on its own)"
        else:
            cat, reason = "intrinsic", "chromosomal regulator of intrinsic resistance (efflux/envelope); no resistance on its own"
        src = f"MEGARes v4 Gene_role=regulator, Origin={o_top}"
        conf = "medium"
    elif o_top == "acquired":
        cat, reason, src = "acquired", f"mobile allele: {gsum}", "MEGARes v4 Origin=acquired"
        conf = "high" if o_frac >= 0.8 else "medium"
    elif o_top == "intrinsic":
        g1 = gen.most_common(1)[0][0] if gen else (f"{cg.most_common(1)[0][0]} (contigs here)" if cg else "one genus")
        if BROAD.search(mech) or typ == "Multi-compound":
            cat, reason = "intrinsic", f"chromosomal core gene (efflux/envelope/housekeeping); {gsum}"
        else:
            cat, reason = "species_intrinsic", f"chromosomal gene native to {g1}; {gsum}"
        src = "MEGARes v4 Origin=intrinsic"
        conf = "high" if o_frac >= 0.8 else "medium"
    else:  # mixed / undetermined / not in v4: fall back on ResFinder membership, then NCBI spread, then mechanism
        spread = len({"Escherichia" if g == "Shigella" else g for g in gen}) >= 3 or npl > nch
        conf = "low"
        if rfi:
            cat, reason, src = "species_intrinsic", "ResFinder notes call the gene chromosomal/intrinsic in its species", \
                "ResFinder phenotypes.txt Notes"
        elif in_rf:
            cat, reason, src = "acquired", f"in ResFinder (acquired-gene database); {gsum}", \
                f"ResFinder membership (MEGARes v4 Origin={o_top})"
            conf = "medium" if spread else "low"
        elif BROAD.search(mech) or typ == "Multi-compound":
            cat, reason, src = "intrinsic", f"efflux/envelope/housekeeping mechanism, not in ResFinder; {gsum}", \
                f"MEGARes mechanism (Origin={o_top})"
        elif spread:
            cat, reason, src = "acquired", f"identical copies in several genera or mostly plasmid; {gsum}", \
                f"MEGARes v4 NCBI provenance (Origin={o_top})"
        else:
            g1 = gen.most_common(1)[0][0] if gen else (f"{cg.most_common(1)[0][0]} (contigs here)" if cg else "an unknown genus")
            cat, reason, src = "species_intrinsic", f"not in ResFinder, chromosomal in {g1}; {gsum}", \
                f"MEGARes v4 NCBI provenance (Origin={o_top})"
    # ---------- checks that lower confidence
    ncon = sum(cc.values())
    mob_con = cc.get("plasmid", 0) + cc.get("virus", 0)
    if cat in ("intrinsic", "species_intrinsic") and ncon and mob_con / ncon >= 0.5:
        note.append(f"{mob_con}/{ncon} contigs called plasmid/virus")
        conf = "medium" if gene_key(grp) in ECOLI else "low"
    if cat == "acquired" and ncon >= 3 and len(cg) == 1 and mob_con == 0:
        note.append(f"all {ncon} contigs chromosome of one genus ({next(iter(cg))})")
        conf = "low" if conf != "high" else "medium"
    if cat == "acquired" and single:
        note.append("MEGARes-only: no ResFinder/AMRFinderPlus/CARD hit for the same gene")
        conf = "low" if conf == "medium" else ("medium" if conf == "high" else conf)
    if clus and cat == "acquired":
        note.append(f"shares an 80% cluster with {', '.join(clus[:4])}")
    if snp == "yes" and cat != "not_resistance":
        note.append("MEGARes marks it RequiresSNPConfirmation only by inference (no documented variant), ignored for the category")
        conf = "medium" if conf == "high" else conf
    if snp == "some":
        note.append("some hit accessions RequiresSNPConfirmation")
    if o_top == "acquired" and cat in ("intrinsic", "species_intrinsic") and grp not in CUR:
        note.append("MEGARes Origin says acquired")
    if o_top == "intrinsic" and cat == "acquired" and grp not in CUR:
        note.append("MEGARes Origin says intrinsic")
    row = {"megares_group": grp, "gene_key": gene_key(grp), "megares_versions": ",".join(sorted(v[-1] for v in d["v"])),
           "megares_type": typ, "megares_class": cls, "megares_mechanism": mech, "n_megares_accessions_hit": len(megs),
           "flag_mobile_element": int(mobile), "flag_regulator": int(regulator), "flag_requires_snp": snp,
           "flag_biocide_metal_only": int(bm_only), "flag_single_database": int(single),
           "supporting_databases_strict": ",".join(sorted(sup_s)), "supporting_databases_any": ",".join(sorted(sup_a)),
           "other_databases_any": ",".join(sorted(oth)), "samples_with_core_support": len(pass_runs & core_runs),
           "hits_any": len(rows), "samples_any": len({h[2] for h in rows}),
           "megares_origin": "; ".join(f"{k} {v / tot:.0%}" for k, v in origin.most_common()),
           "megares_gene_role": role.most_common(1)[0][0], "ncbi_top_genera": ", ".join(f"{g} ({n})" for g, n in gen.most_common(3)),
           "ncbi_plasmid_chromosome": f"{npl}/{nch}", "megares_cluster_other_groups": "; ".join(clus),
           "matched_gene_keys": ",".join(sorted(k for k in keys if k in other)),
           "contig_top_genera": ", ".join(f"{g} ({n})" for g, n in cg.most_common(3)),
           "contig_plasmid_virus_chromosome": f"{cc.get('plasmid', 0)}/{cc.get('virus', 0)}/{cc.get('chromosome', 0)}",
           "in_resfinder_db": int(in_rf), "proposed_category": cat, "confidence": conf, "reason": reason, "source": src,
           "review_note": "; ".join(note)}
    for r in ("reads", "contigs"):
        for hst in HOSTS:
            sel = [h for h in pas if h[0] == r and h[1] == hst]
            row[f"{r}_hits_{hst}"] = len(sel)
            row[f"{r}_samples_{hst}"] = len({h[2] for h in sel})
    out.append(row)

# review order: low before medium confidence, then by strict/main hits, then by all hits (high-confidence rows: blank)
def strict_hits(r):
    return sum(r[f"{x}_hits_{h}"] for x in ("reads", "contigs") for h in HOSTS)


unsure = sorted((r for r in out if r["confidence"] != "high"),
                key=lambda r: (r["confidence"] != "low", -strict_hits(r), -r["hits_any"], r["megares_group"]))
for i, r in enumerate(out):
    r["review_rank"] = ""
for i, r in enumerate(unsure, 1):
    r["review_rank"] = i
out.sort(key=lambda r: (r["megares_type"], r["megares_class"], r["megares_mechanism"], r["megares_group"]))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)
print(f"{len(out)} MEGARes groups -> {OUT}", file=sys.stderr)

# ---------- acquired-layer changes per host group
rf_pass = defaultdict(lambda: defaultdict(set))  # host -> gene_key -> runs (ResFinder strict/main)
rf_name = {}
for route, host, run, db, gk, ok, m in hits:
    if db == "resfinder" and ok:
        rf_pass[host][gk].add(run)
by_key = defaultdict(list)
for r in out:
    for k in r["matched_gene_keys"].split(","):
        if k:
            by_key[k].append(r)
ch = []
for host in HOSTS:
    for gk, rs in sorted(rf_pass[host].items()):
        rows_ = by_key.get(gk, [])
        cats = sorted({r["proposed_category"] for r in rows_})
        if rows_ and "acquired" not in cats:
            ch.append({"host_group": host, "change": "drops_out", "gene_key": gk, "samples": len(rs),
                       "megares_groups": ",".join(r["megares_group"] for r in rows_), "proposed_category": ",".join(cats),
                       "reason": " | ".join(r["reason"] for r in rows_), "confidence": ",".join(r["confidence"] for r in rows_)})
    for r in out:
        if r["proposed_category"] != "acquired":
            continue
        n = r[f"reads_samples_{host}"] + r[f"contigs_samples_{host}"]
        if not n:
            continue
        ks = [k for k in r["matched_gene_keys"].split(",") if k] + [r["gene_key"]]
        if any(k in rf_pass[host] for k in ks):
            continue
        runs_ = {h[2] for h in G[r["megares_group"]]["rows"] if h[1] == host and h[5]}
        ch.append({"host_group": host, "change": "added", "gene_key": r["gene_key"], "samples": len(runs_),
                   "megares_groups": r["megares_group"], "proposed_category": "acquired", "reason": r["reason"],
                   "confidence": r["confidence"]})
with open(CHANGES, "w", newline="") as fh:
    w = csv.DictWriter(fh, ["host_group", "change", "gene_key", "samples", "megares_groups", "proposed_category", "confidence",
                            "reason"], delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(ch)
