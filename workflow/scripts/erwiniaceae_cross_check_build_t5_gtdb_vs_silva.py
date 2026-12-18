#!/usr/bin/env python3
"""Item 2 (revised): GTDB species beside the SILVA 138.1 top BLASTN hit for every 16S rRNA
gene found in the item-1a bins or in the Erwiniaceae contigs, with skani ANI of the bin to the
reference genome of the SILVA-named species wherever the two names differ, so the 95 % rule decides."""
import csv, os, sys
from collections import defaultdict

W = sys.argv[1]
OUT = os.path.join(W, "out", "T5_gtdb_vs_silva_names_decided_by_ani.tsv")

REF_LABEL = {
    "asaia_bogorensis":       ("Asaia bogorensis NBRC 16594", "GCF_001547995.1"),
    "serratia_fonticola":     ("Serratia fonticola DSM 4576", "GCF_001006005.1"),
    "hafnia_paralvei":        ("Hafnia paralvei AVS0177", "GCF_020150375.1"),
    "enterobacter_cloacae":   ("Enterobacter cloacae subsp. cloacae ATCC 13047", "GCF_000025565.1"),
    "budvicia_aquatica":      ("Budvicia aquatica FDAARGOS_387", "GCF_002591785.1"),
    "erwinia_persicina_Cp2":  ("Erwinia persicina Cp2", "GCF_019844095.1"),
}
# which reference stands for each SILVA top-hit label
SILVA_TO_REF = {
    "Serratia sp. P2ACOL2":   "serratia_fonticola",     # SILVA label is not a named species; nearest named
    "Asaia bogorensis NBRC 16594": "asaia_bogorensis",
    "Hafnia paralvei":        "hafnia_paralvei",
    "Enterobacter cloacae":   "enterobacter_cloacae",
    "Erwinia persicina":      "erwinia_persicina_Cp2",
    "enterobacterium dtb112": "budvicia_aquatica",      # SILVA genus is Budvicia; label is not a species
}
SPECIES_ANI = 95.0
MIN_AF = 50.0          # a HIGH ANI over less than this much of the query is not a species statement
GENOME_SCALE_BP = 500_000   # below this the query is a contig, not a genome: ANI cannot decide

# --- SILVA top hit per 16S query ---------------------------------------------------------------
silva = {}
for line in open(os.path.join(W, "out", "_silva_blast_raw.tsv")):
    p = line.rstrip("\n").split("\t")
    if p[0] in silva:
        continue
    silva[p[0]] = dict(acc=p[1], pident=p[2], length=p[3],
                       label=p[12].split(";")[-1], lineage=p[12])

# --- skani of the bin / contig against the SILVA-named reference --------------------------------
ani = defaultdict(dict)
for r in csv.DictReader(open(os.path.join(W, "out", "skani_16s_vs_silva_named.tsv")), delimiter="\t"):
    q = os.path.basename(r["Query_file"]).rsplit(".fa", 1)[0]
    k = os.path.basename(r["Ref_file"]).rsplit(".fn", 1)[0]
    ani[q][k] = (r["ANI"], r["Align_fraction_query"], r["Align_fraction_ref"])

bins1a = {r["bin_id"]: r for r in
          csv.DictReader(open(os.path.join(W, "out", "T1a_T2_bins_gtdb_silva_ani.tsv")), delimiter="\t")}
contigs = {}
for r in csv.DictReader(open(os.path.join(W, "out", "T1c_contigs_erwiniaceae_per_contig.tsv")), delimiter="\t"):
    contigs[(r["run_accession"], r["contig"])] = r

rows = []
for line in open(os.path.join(W, "out", "sixteenS_all.fasta")):
    if not line.startswith(">"):
        continue
    sid = line[1:].strip()
    kind = sid.split("|")[0]
    h = silva.get(sid, {})
    d = dict(source=("bin" if kind == "BIN" else "unbinned contig"))

    if kind == "BIN":
        b = sid.split("|")[1]
        base = bins1a[b]
        q = b
        d.update(bin_id=b, run_accession=base["run_accession"], sample_id=base["sample_id"],
                 host=base["host"], carrier=b, carrier_bp=base["size_bp"],
                 gtdb_species=base["gtdb_species"], gtdb_genus=base["gtdb_genus"],
                 checkm2_completeness_pct=base["checkm2_completeness_pct"],
                 in_a_bin="yes")
    else:
        run = sid.split("|")[1]
        cid = sid.split("|")[2].split("::")[1].split(":")[0]
        c = contigs[(run, cid)]
        q = f"{run}__{cid}"
        d.update(bin_id="", run_accession=run, sample_id=c["sample_id"], host=c["host"],
                 carrier=cid, carrier_bp=c["contig_bp"],
                 gtdb_species=f"(not binned; Kraken2 contig label: {c['kraken2_label']})",
                 gtdb_genus="", checkm2_completeness_pct="", in_a_bin="no")

    d.update(sixteenS_query_id=sid, sixteenS_length_bp=sid.rsplit("|", 1)[1], rrna_tool="barrnap 0.9 (nhmmer, HMMER 3.4)",
             silva_top_hit_label=h.get("label", ""), silva_top_hit_pident=h.get("pident", ""),
             silva_top_hit_alignment_bp=h.get("length", ""), silva_top_hit_accession=h.get("acc", ""),
             silva_top_hit_lineage=h.get("lineage", ""))

    gsp = d["gtdb_species"]
    same = gsp.replace("_A ", " ").replace("_J ", " ").strip().lower() == h.get("label", "").strip().lower()
    d["names_agree"] = "yes" if same else "no"

    refk = SILVA_TO_REF.get(h.get("label", ""))
    if refk:
        lab, acc = REF_LABEL[refk]
        v = ani[q].get(refk)
        d.update(silva_named_reference=lab, silva_named_reference_accession=acc)
        # the spread of ANI over ALL references: for a short contig every reference scores high,
        # because the only thing that aligns is the conserved rRNA operon.
        allv = sorted(((float(x[0]), k2) for k2, x in ani[q].items()), reverse=True)
        d["skani_ani_all_references"] = "; ".join(f"{k2}={a:.2f}" for a, k2 in allv)
        d["skani_n_references_ge95"] = sum(1 for a, _ in allv if a >= SPECIES_ANI)

        genome_scale = int(d["carrier_bp"]) >= GENOME_SCALE_BP
        if not v:
            d.update(skani_ani_to_silva_named_ref="<70 (below skani screen)", skani_af_query="", skani_af_ref="")
            d["decision_95pct_rule"] = ("SILVA name REJECTED: no skani alignment above the 70 % screen"
                                        if genome_scale else
                                        "not decidable: query is only %s bp, not a genome" % d["carrier_bp"])
        else:
            d.update(skani_ani_to_silva_named_ref=v[0], skani_af_query=v[1], skani_af_ref=v[2])
            a, afq = float(v[0]), float(v[1])
            if not genome_scale and d["skani_n_references_ge95"] > 1:
                d["decision_95pct_rule"] = (
                    "NOT DECIDABLE: the query is a %s bp contig, not a genome, and %d of the %d "
                    "references score >= 95 %% (only %s %% of the reference is covered), so this ANI "
                    "is the conserved rRNA operon aligning, not species identity"
                    % (d["carrier_bp"], d["skani_n_references_ge95"], len(allv), v[2]))
            elif not genome_scale:
                d["decision_95pct_rule"] = (
                    "SILVA name NOT SUPPORTED (indicative, not a genome): ANI %s %% < 95 %% over "
                    "%s %% of a %s bp contig; no reference reaches 95 %%"
                    % (v[0], v[1], d["carrier_bp"]))
            elif a < SPECIES_ANI:
                # a low ANI with a low aligned fraction is itself evidence of a different species
                d["decision_95pct_rule"] = ("SILVA name REJECTED: ANI %s %% < 95 %% (%s %% of the bin aligned)"
                                            % (v[0], v[1]))
            elif afq >= MIN_AF:
                d["decision_95pct_rule"] = ("SILVA name CONFIRMED: ANI %s %% >= 95 %% over %s %% of the bin"
                                            % (v[0], v[1]))
            else:
                d["decision_95pct_rule"] = ("AMBIGUOUS: ANI %s %% >= 95 %% but over only %s %% of the bin"
                                            % (v[0], v[1]))
    else:
        d.update(silva_named_reference="", silva_named_reference_accession="",
                 skani_ani_to_silva_named_ref="",
                 decision_95pct_rule="names agree; no second reference needed" if same else "")
    rows.append(d)

cols = ["source", "in_a_bin", "bin_id", "run_accession", "sample_id", "host", "carrier", "carrier_bp",
        "checkm2_completeness_pct", "gtdb_genus", "gtdb_species",
        "rrna_tool", "sixteenS_query_id", "sixteenS_length_bp",
        "silva_top_hit_label", "silva_top_hit_pident", "silva_top_hit_alignment_bp",
        "silva_top_hit_accession", "silva_top_hit_lineage", "names_agree",
        "silva_named_reference", "silva_named_reference_accession",
        "skani_ani_to_silva_named_ref", "skani_af_query", "skani_af_ref",
        "skani_ani_all_references", "skani_n_references_ge95", "decision_95pct_rule"]
rows.sort(key=lambda r: (r["in_a_bin"] == "no", r["run_accession"]))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print("rows", len(rows), "| bins", sum(1 for r in rows if r["in_a_bin"] == "yes"))
