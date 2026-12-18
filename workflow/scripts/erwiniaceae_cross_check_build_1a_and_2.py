#!/usr/bin/env python3
"""Items 1a and 2: one row per bin of the Erwiniaceae / named-genus set, with GTDB label,
CheckM2 quality, size, depth, skani ANI to six pinned references, and the SILVA 138.1
top BLASTN hit of its 16S rRNA gene where barrnap found one."""
import csv, os, re, sys
from collections import defaultdict

W = sys.argv[1]
E = os.path.join(W, "export")
REFS = ["erwinia_persicina_Cp2", "erwinia_rhapontici_BY21311", "erwinia_aphidicola_JCM21238",
        "erwinia_tasmaniensis_Et1_99", "pantoea_agglomerans_FDAARGOS1447", "pantoea_ananatis_PA13"]
REF_LABEL = {
    "erwinia_persicina_Cp2": ("Erwinia persicina Cp2", "GCF_019844095.1"),
    "erwinia_rhapontici_BY21311": ("Erwinia rhapontici BY21311", "GCF_020683125.1"),
    "erwinia_aphidicola_JCM21238": ("Erwinia aphidicola JCM 21238", "GCF_054780415.1"),
    "erwinia_tasmaniensis_Et1_99": ("Erwinia tasmaniensis Et1/99", "GCF_000026185.1"),
    "pantoea_agglomerans_FDAARGOS1447": ("Pantoea agglomerans FDAARGOS_1447", "GCF_019048385.1"),
    "pantoea_ananatis_PA13": ("Pantoea ananatis PA13", "GCF_000233595.1"),
}
NCBI_ERW = {"Erwinia", "Pantoea", "Rosenbergiella"}

sel = list(csv.DictReader(open(os.path.join(W, "out", "_selected_bins.tsv")), delimiter="\t"))

# skani (widest screen run)
ani = defaultdict(dict)
for r in csv.DictReader(open(os.path.join(W, "out", "skani_bins_vs_refs_s70.tsv")), delimiter="\t"):
    b = os.path.basename(r["Query_file"])[:-3]
    k = os.path.basename(r["Ref_file"])[:-4]
    ani[b][k] = (r["ANI"], r["Align_fraction_query"], r["Align_fraction_ref"])

# SILVA top hit per 16S sequence (first row per query = best bitscore)
silva = {}
for line in open(os.path.join(W, "out", "_silva_blast_raw.tsv")):
    p = line.rstrip("\n").split("\t")
    if p[0] in silva:
        continue
    tax = p[12].split(";")
    silva[p[0]] = dict(acc=p[1], pident=p[2], length=p[3],
                       label=tax[-1] if tax else "", lineage=p[12])

# which 16S belongs to which bin
bin16 = {}
for line in open(os.path.join(W, "out", "sixteenS_all.fasta")):
    if line.startswith(">BIN|"):
        sid = line[1:].strip()
        bin16[sid.split("|")[1]] = sid

cols = (["bin_id", "run_accession", "sample_id", "host", "host_group", "bin",
         "gtdb_family", "gtdb_genus", "gtdb_species", "gtdb_classification",
         "ncbi_family_of_genus", "in_ncbi_family_erwiniaceae",
         "quality", "checkm2_completeness_pct", "checkm2_contamination_pct",
         "size_bp", "contigs", "mean_depth",
         "gtdb_closest_reference", "gtdb_closest_ani"]
        + [f"skani_ani_{k}" for k in REFS]
        + [f"skani_af_query_{k}" for k in REFS]
        + ["skani_best_reference", "skani_best_ani", "skani_best_af_query",
           "barrnap_16S_copies_in_bin", "silva_query_id", "silva_top_hit_species",
           "silva_top_hit_pident", "silva_top_hit_alignment_length",
           "silva_top_hit_accession", "silva_top_hit_lineage",
           "gtdb_vs_silva_same_species"])

ncbi_fam = {r["genus"]: r["ncbi_lineage_family"]
            for r in csv.DictReader(open(os.path.join(W, "out", "ncbi_family_of_genus.tsv")), delimiter="\t")}
ncbi_fam["Serratia"] = "Yersiniaceae"  # NCBI homonym guard: bacterial Serratia, taxid 613

rows = []
for s in sel:
    b = s["bin_id"]
    base = s["gtdb_genus"].split("_")[0] if s["gtdb_genus"] else ""
    d = {c: "" for c in cols}
    d.update(bin_id=b, run_accession=s["run_accession"], sample_id=s["sample_id"],
             host=s["host"], host_group=s["host_group"], bin=s["bin"],
             gtdb_family=s["gtdb_family"], gtdb_genus=s["gtdb_genus"],
             gtdb_species=s["gtdb_species"] or "(no GTDB species)",
             gtdb_classification=s["gtdb_classification"],
             ncbi_family_of_genus=ncbi_fam.get(base, ""),
             in_ncbi_family_erwiniaceae=("yes" if base in NCBI_ERW else "no"),
             quality=s["quality"], checkm2_completeness_pct=s["checkm2_completeness"],
             checkm2_contamination_pct=s["checkm2_contamination"], size_bp=s["size_bp"],
             contigs=s["contigs"], mean_depth=s["mean_depth"],
             gtdb_closest_reference=s["gtdb_closest_reference"],
             gtdb_closest_ani=s["gtdb_closest_ani"])
    best = (None, -1.0)
    for k in REFS:
        v = ani[b].get(k)
        if v:
            d[f"skani_ani_{k}"] = v[0]
            d[f"skani_af_query_{k}"] = v[1]
            if float(v[0]) > best[1]:
                best = (k, float(v[0]))
        else:
            d[f"skani_ani_{k}"] = "<70 (below skani screen)"
            d[f"skani_af_query_{k}"] = ""
    if best[0]:
        d["skani_best_reference"] = REF_LABEL[best[0]][0] + " " + REF_LABEL[best[0]][1]
        d["skani_best_ani"] = ani[b][best[0]][0]
        d["skani_best_af_query"] = ani[b][best[0]][1]
    else:
        d["skani_best_reference"] = "none above skani screen"

    n16 = 0
    p = os.path.join(W, "out", "barrnap", b + ".rrna.fa")
    if os.path.exists(p):
        n16 = sum(1 for l in open(p) if l.startswith(">16S"))
    d["barrnap_16S_copies_in_bin"] = n16
    sid = bin16.get(b)
    if sid and sid in silva:
        h = silva[sid]
        d.update(silva_query_id=sid, silva_top_hit_species=h["label"],
                 silva_top_hit_pident=h["pident"], silva_top_hit_alignment_length=h["length"],
                 silva_top_hit_accession=h["acc"], silva_top_hit_lineage=h["lineage"])
        g_sp = (s["gtdb_species"] or "").split("_")[0] + " " + " ".join((s["gtdb_species"] or "").split()[1:])
        d["gtdb_vs_silva_same_species"] = "yes" if h["label"].startswith(
            (s["gtdb_species"] or "###").replace("_A", "").replace("_J", "")) else "no"
    else:
        d["silva_top_hit_species"] = "no 16S rRNA gene in this bin (barrnap 0.9)"
        d["gtdb_vs_silva_same_species"] = "not comparable"
    rows.append(d)

rows.sort(key=lambda r: (r["in_ncbi_family_erwiniaceae"] == "no", r["gtdb_genus"], r["bin_id"]))
with open(os.path.join(W, "out", "T1a_T2_bins_gtdb_silva_ani.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(rows)
print("bins", len(rows), "| with 16S", sum(1 for r in rows if r["barrnap_16S_copies_in_bin"]))
