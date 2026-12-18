"""Patch 37, item 3: the candidate list of the plant-pathogen panel extension, and the panel it becomes.

usage: python3 -I plant_ext_candidates_37.py candidates <phibase csv> <phibase meta tsv> <phibase fas>
                                                        <species tsv> <overrides tsv> <out dir>
       python3 -I plant_ext_candidates_37.py panel <out dir> <reference tsv> <faa>

`candidates` reads PHI-base 4.19 and writes, in <out dir>:
  candidates.tsv            one row per PHI-base protein of the species of <species tsv>, with the decision
                            (include / exclude) and the reason for it
  candidates_summary.tsv    the decisions counted per genus and per reason
  phenotype_cost.tsv        the proteins that the function-class rules would include and that only the phenotype
                            rule rejects, so the cost of that rule is visible before the screen is run
  species_coverage.tsv      every PHI-base entry of the five genera against <species tsv>, so that no entry of a
                            target species is dropped by a name that the species file does not list

`panel` turns the included rows into the extension panel: the reference FASTA and a reference table with the same
columns as resources/plant_pathogen_markers/reference_proteins.tsv, one sha256 per protein, plus the decoys of
resources/plant_pathogen_markers/marker_proteins.faa, which are the same related families the existing panel uses
(animal type III secretion of the Esc, Fli, Inv, Prg, Spa and Ssa families, and the Wca/Wz capsule family).

The rule, from Anbu's request of 17 December:
  entries of Xanthomonas (campestris, hortorum, oryzae), Ralstonia (solanacearum, pseudosolanacearum),
  Burkholderia (glumae, contaminans), Paracidovorax (avenae, citrulli) and Acidovorax sacchari,
  with host_type plant or both, phenotype loss_of_pathogenicity or effector_(plant_avirulence_determinant), and a
  function in one of the classes the existing panel uses: type III secretion (hrp, hrc), effectors (xop, avr, rip,
  pth and similar), toxins, exopolysaccharide, cell-wall-degrading enzymes. General genes are left out: regulators
  (rpoN, rcs and the like), metabolism, iron uptake, efflux, and quorum sensing.

Nothing of the existing panel is read except its decoys, and nothing of it is rewritten.
"""
import csv
import hashlib
import os
import re
import sys

# The phenotype rule, in two parts (Anbu, 17 December, after reading Table S17j):
#   effector classes          loss of pathogenicity or effector (plant avirulence determinant), as first written
#   every other class         reduced virulence as well, because PHI-base records the knockouts of the toxin,
#                             exopolysaccharide, cell-wall and type III secretion genes as reduced virulence, and
#                             the first rule therefore left Burkholderia without a single marker
# Every row the second part adds is marked `added_by_reduced_virulence` in the candidate table, so the group can be
# reviewed on its own, and Table S17j still lists what the strict rule rejects.
PHENOTYPES_STRICT = {"loss of pathogenicity", "effector (plant avirulence determinant)"}
PHENOTYPES_RELAXED = PHENOTYPES_STRICT | {"reduced virulence"}
EFFECTOR_CLASSES = {"effector", "effector_tal"}
HOST_TYPES = {"plant", "both"}


def allowed_phenotypes(cls):
    return PHENOTYPES_STRICT if cls in EFFECTOR_CLASSES else PHENOTYPES_RELAXED

# The classes of the existing panel, in the order they are tried. Each is (family_id, family, name regex,
# Function-text regex); a row matches the class when either regex matches. Names are matched case-insensitively on
# the cleaned gene name (locus tag in brackets removed), Function on the joined Function text of the entry.
CLASSES = [
    ("t3ss_hrc", "hrc type III secretion system core, extension genera",
     r"^hrc[a-z]?$", r"\bhrc[a-z]\b"),
    ("t3ss_hrp", "hrp and hpa type III secretion system, extension genera",
     r"^(hrp[a-z0-9]*|hpa[abc])$", r"\b(hrp[a-z]|t3s chaperone|t3s component|type iii secretion protein)\b"),
    ("effector_tal", "transcription activator-like (TAL) effectors",
     r"^(tal[0-9a-z]*|avrxa[0-9]+|pthxo[0-9]+|avrbs3)$", r"\b(tal|transcription activat\w+-like)\b.*effector"),
    ("effector", "type III effectors of the extension genera (Xop, Avr, Rip, Pop, Awr and locus-tag names)",
     r"^(xop[a-z0-9]*|avr[a-z0-9]*|rip[a-z0-9]*|rip[0-9]+|pop[a-z0-9]*|pth[a-z0-9]*|awr[0-9]*|hax[0-9]*|xrp[0-9]*|"
     r"brg[0-9]*|rs[cp][0-9]+|rs_rs[0-9]+|xc[_]?[0-9]+|aave_[0-9]+|aop[a-z]|pxo_[0-9]+|ba[0-9]{5}|pt[0-9]{5}|"
     r"rrsl_[0-9]+)$",
     r"\b(effector|t3e)\b"),
    ("toxin", "toxin biosynthesis of the extension genera",
     r"^tox[a-z0-9]*$", r"\b(toxin|toxoflavin|phytotoxin)\b"),
    ("eps", "exopolysaccharide biosynthesis of the extension genera",
     r"^(gum[a-z]|eps[a-z]|xps[a-z])$", r"\b(exopolysaccharide|xanthan)\b"),
    ("cwde", "cell-wall-degrading enzymes of the extension genera",
     r"^(pel[a-z0-9]*|peh[a-z]?|peg[a-z]?|clsa|engxca|xyn[a-z]?|cbh[a-z]?)$",
     r"\b(pectate lyase|polygalacturonase|pectin\w*|cellulase|cellobiohydrolase|xylanase)\b"),
]

# Exclusions, tried before the classes: a general gene can carry a Function text that names an effector, and a gene
# name can start like a class (hpaS is a sensor kinase). Each is (reason, name regex, Function-text regex).
EXCLUSIONS = [
    ("type_vi_secretion", r"^(tss[a-z0-9]*|hcp[0-9]?)$", r"\b(type (vi|ⅵ)|t6ss|hcp)\b"),
    ("quorum_sensing", r"^(tof[a-z]|sol[ir]|rpf[a-z]|las[ir]|rhl[ir])$", r"\b(quorum|autoinducer)\b"),
    ("regulator", r"^(phc[a-z]|vsr[a-z]|rav[a-z]|fle[qr]|cys[a-z]|clp|glur|hpas|rsm[a-z]|rpo[a-z]|rcs[a-z])$",
     r"\b(regulator|regulatory|sensor kinase|histidine kinase|two-component|tcs |sigma factor|cap-like|"
     r"osmolarity response|transcription activation|rna-binding|small non-coding rna|cyclic di-gmp)\b"),
    ("iron_uptake", r"^(fur|pvd[a-z]|pch[a-z]|ent[a-z]|tonb|exbb|exbd)$", r"\b(siderophore|iron (uptake|transport))\b"),
    ("efflux", r"^(acr[a-z]|mex[a-z]|tol[c]|emr[a-z])$", r"\b(efflux|multidrug transport)\b"),
    ("metabolism_or_housekeeping", r"^(aro[a-z0-9]*|spe[a-z]|gyr[ab]|lon|rbfa|rsga|galu|lecm|pgll[a-z]*|ral[a-z])$",
     r"\b(aldolase|dehydroquinase|decarboxylase|oxidase|gyrase|protease|gtpase|ribosome|glycosyl ?transferase|"
     r"heptosyltransferase|chorismate|dehydrogenase|uridylyltransferase|lectin|glycosylation|cupin|"
     r"ralfuranone|iminopeptidase)\b"),
]

CAND_COLS = ["phibase_protein", "phi_ids", "genus", "phibase_species", "s12bh_species", "gene", "gene_cleaned",
             "function", "phenotypes", "host_type", "host_groups", "entries", "length_aa", "sequence_release",
             "decision", "class", "marker", "added_by_reduced_virulence", "baseline_decision",
             "changed_against_baseline", "reason"]
REF_COLS = ["marker", "family_id", "family", "specific", "decoy", "source", "reference", "accession", "organism",
            "length_aa", "sha256"]


def die(msg):
    sys.exit(f"plant_ext_candidates_37: {msg}")


def rd(path, comment=True):
    with open(path, newline="", encoding="utf-8-sig") as h:
        lines = (l for l in h if not l.startswith("#")) if comment else h
        return list(csv.DictReader(lines, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def fasta(path):
    out, name = {}, None
    with open(path) as h:
        for line in h:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split("#")[0].strip()
                out.setdefault(name, [])
            elif name is not None:
                out[name].append(line.strip())
    return {k: "".join(v) for k, v in out.items()}


# A bare locus tag, which PHI-base often writes instead of (or beside) the gene symbol. A marker is named after the
# symbol when the entry has one, because the same gene appears under both spellings (XC4273 and XopL are one gene).
LOCUS_TAG = re.compile(r"^(rs[cp]\d+|rs_rs\d+|xc_?\d+|aave_\d+|pxo_\d+|bglu_\w+|rrsl_\d+|ba\d{5}|pt\d{5}|"
                       r"[a-z]{2,4}_?\d{4,})$", re.I)


def clean_gene(name):
    """One gene name without the locus tag PHI-base writes after it in brackets."""
    return re.sub(r"\s*\(.*?\)\s*$", "", (name or "").strip()).strip()


def gene_names(names):
    """(the name a marker is built from, all cleaned names). The symbol wins over a bare locus tag."""
    cleaned = sorted({c for n in names for c in [clean_gene(p) for p in n.split("|")] if c})
    if not cleaned:
        return "", []
    symbols = [c for c in cleaned if not LOCUS_TAG.match(c)]
    return (symbols or cleaned)[0], cleaned


def phenotypes(row):
    return {x.strip() for x in (row["Phenotype_of_mutant"] or "").replace(";", ":").split(":") if x.strip()}


def classify(gene, function):
    """(decision, class, reason) of one candidate from the exclusion list and then the class list."""
    g, f = gene.lower(), function.lower()
    for reason, npat, fpat in EXCLUSIONS:
        if re.match(npat, g) or re.search(fpat, f):
            return "exclude", "NA", f"{reason}: not one of the classes the existing panel uses"
    for cid, _fam, npat, fpat in CLASSES:
        if re.match(npat, g) or re.search(fpat, f):
            return "include", cid, f"{cid}: the gene name or its PHI-base function is in this class of the panel"
    return "exclude", "NA", "not_in_panel_classes: neither the gene name nor the function is in a class of the panel"


def candidates(csv_path, meta_path, fas_path, species_path, overrides_path, out_dir, baseline_path=None):
    os.makedirs(out_dir, exist_ok=True)
    species = {r["phibase_species"]: r for r in rd(species_path)}
    genera = sorted({r["genus"] for r in species.values()} | {"Paracidovorax", "Acidovorax"})
    overrides = {r["phibase_protein"]: r for r in rd(overrides_path)}
    meta = {r["protein_id"]: r for r in rd(meta_path, comment=False)}
    seqs = fasta(fas_path)
    release = os.path.basename(fas_path)
    with open(csv_path, newline="", encoding="utf-8-sig") as h:
        rows = list(csv.DictReader(h))

    # Every entry of the five genera, so that a species name the species file does not list is visible, not silent.
    cover, pool = {}, {}
    for r in rows:
        sp = (r["Pathogen_species"] or "").strip()
        if not sp or sp.split()[0] not in genera:
            continue
        c = cover.setdefault(sp, {"phibase_species": sp, "genus": sp.split()[0], "entries": 0,
                                  "in_species_file": "yes" if sp in species else "no",
                                  "s12bh_species": species.get(sp, {}).get("s12bh_species", "NA")})
        c["entries"] += 1
        if sp not in species:
            continue
        pid = (r["ProteinID"] or "").strip()
        key = (pid, sp)
        p = pool.setdefault(key, {"phibase_protein": pid, "phibase_species": sp, "genus": species[sp]["genus"],
                                  "s12bh_species": species[sp]["s12bh_species"], "phi": set(), "genes": set(),
                                  "functions": set(), "phenotypes": set()})
        p["phi"].add((r["PHI_MolConn_ID"] or r["Record ID"] or "").strip())
        if (r["Gene_name"] or "").strip():
            p["genes"].add(r["Gene_name"].strip())
        if (r["Function"] or "").strip():
            p["functions"].add(r["Function"].strip())
        p["phenotypes"] |= phenotypes(r)

    out, used = [], set()
    for (pid, sp), p in sorted(pool.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        gene, _all_names = gene_names(p["genes"])
        function = "; ".join(sorted(p["functions"]))
        m = meta.get(pid, {})
        row = {"phibase_protein": pid or "NA", "phi_ids": ";".join(sorted(x for x in p["phi"] if x)),
               "genus": p["genus"], "phibase_species": sp, "s12bh_species": p["s12bh_species"],
               "gene": "|".join(sorted(p["genes"])) or "NA", "gene_cleaned": gene or "NA",
               "function": function or "NA", "phenotypes": ";".join(sorted(p["phenotypes"])),
               "host_type": m.get("host_type", "NA"), "host_groups": m.get("host_groups", "NA"),
               "entries": len(p["phi"]), "length_aa": len(seqs.get(pid, "")) or "NA", "marker": "NA",
               "sequence_release": release if pid in seqs else "NA", "added_by_reduced_virulence": "no",
               "baseline_decision": "NA", "changed_against_baseline": "NA"}
        # The class is decided before the phenotype, because which phenotypes the rule allows depends on the class.
        if not pid or pid.lower().startswith("no data"):
            row.update(decision="exclude", **{"class": "NA"},
                       reason="no_accession: PHI-base has no protein accession for this entry, so it cannot be pinned")
        elif row["host_type"] not in HOST_TYPES:
            row.update(decision="exclude", **{"class": "NA"},
                       reason=f"host_type_{row['host_type']}: the rule keeps host_type plant or both")
        elif pid not in seqs:
            row.update(decision="exclude", **{"class": "NA"},
                       reason="no_sequence: the accession has no protein sequence in the PHI-base FASTA")
        else:
            if pid in overrides:
                o = overrides[pid]
                d, cid, reason = o["decision"], o["class"], f"override: {o['reason']}"
            else:
                d, cid, reason = classify(gene, function)
            if d == "include":
                allowed = allowed_phenotypes(cid)
                if not (p["phenotypes"] & allowed):
                    d, reason = "exclude", (
                        f"phenotype_not_in_rule: class {cid} keeps " + ", ".join(sorted(allowed)))
                elif not (p["phenotypes"] & PHENOTYPES_STRICT):
                    row["added_by_reduced_virulence"] = "yes"
                    reason += "; kept by the reduced virulence phenotype, which the rule allows outside the " \
                              "effector classes"
            row.update(decision=d, **{"class": cid}, reason=reason)
        if row["decision"] == "include":
            if not gene:
                row.update(decision="exclude", **{"class": "NA"},
                           reason="no_gene_name: PHI-base gives no gene name to use as the marker name")
            else:
                row["marker"] = gene
                used.add(pid)
        out.append(row)

    # One spelling per marker: PHI-base writes XopL and xopL, RipB and ripB for the same gene. The spelling used
    # most often wins, the lexicographically first of them on a tie, so the name does not depend on the row order.
    spellings = {}
    for r in out:
        if r["marker"] != "NA":
            spellings.setdefault(r["marker"].lower(), {}).setdefault(r["marker"], 0)
            spellings[r["marker"].lower()][r["marker"]] += 1
    canonical = {k: sorted(v, key=lambda s: (-v[s], s))[0] for k, v in spellings.items()}
    for r in out:
        if r["marker"] != "NA":
            r["marker"] = canonical[r["marker"].lower()]

    # Against the pinned build: which rows differ, and which proteins only have a sequence in this release. This is
    # how a protein that was excluded `no_sequence` on the workstation and is filled in from the CSC FASTA shows up.
    if baseline_path and os.path.exists(baseline_path):
        base = {r["phibase_protein"]: r for r in rd(baseline_path, comment=False)}
        for r in out:
            b = base.get(r["phibase_protein"])
            if b is None:
                r["baseline_decision"], r["changed_against_baseline"] = "not_in_baseline", "new_row"
                continue
            r["baseline_decision"] = b["decision"]
            if b["decision"] == r["decision"] and b.get("marker", "NA") == r["marker"]:
                r["changed_against_baseline"] = "no"
            elif b["reason"].startswith("no_sequence") and r["decision"] == "include":
                r["changed_against_baseline"] = "sequence_filled_in_from_this_release"
            else:
                r["changed_against_baseline"] = f"{b['decision']} -> {r['decision']}"

    stale = sorted(set(overrides) - {r["phibase_protein"] for r in out})
    if stale:
        die(f"{overrides_path}: {len(stale)} proteins are not in the candidate pool, e.g. {stale[0]}")

    # Table S17j stays what it was: the proteins a class of the panel keeps and that the STRICT phenotype rule
    # (loss of pathogenicity / effector only, the rule as first written) rejects, so the table still shows what
    # allowing reduced virulence adds. `kept_by_current_rule` says whether the rule now in force keeps the row.
    cost = []
    for r in out:
        if r["class"] == "NA" or not (set(r["phenotypes"].split(";")) - PHENOTYPES_STRICT):
            continue
        if set(r["phenotypes"].split(";")) & PHENOTYPES_STRICT:
            continue
        cost.append(dict(r, kept_by_current_rule="yes" if r["decision"] == "include" else "no"))

    summary = {}
    for r in out:
        k = (r["genus"], r["decision"], r["reason"].split(":")[0])
        s = summary.setdefault(k, {"genus": r["genus"], "decision": r["decision"], "reason": r["reason"].split(":")[0],
                                   "proteins": 0, "markers": set()})
        s["proteins"] += 1
        if r["marker"] != "NA":
            s["markers"].add(r["marker"])
    srows = [dict(s, markers=len(s["markers"])) for s in
             sorted(summary.values(), key=lambda s: (s["genus"], s["decision"], s["reason"]))]

    wr(f"{out_dir}/candidates.tsv", CAND_COLS, out)
    wr(f"{out_dir}/candidates_summary.tsv", ["genus", "decision", "reason", "proteins", "markers"], srows)
    wr(f"{out_dir}/phenotype_cost.tsv", CAND_COLS + ["kept_by_current_rule"], cost)
    wr(f"{out_dir}/species_coverage.tsv",
       ["phibase_species", "genus", "entries", "in_species_file", "s12bh_species"],
       sorted(cover.values(), key=lambda c: (c["genus"], c["phibase_species"])))
    inc = [r for r in out if r["decision"] == "include"]
    added = [r for r in inc if r["added_by_reduced_virulence"] == "yes"]
    print(f"{len(out)} candidate proteins, {len(inc)} included, {len({r['marker'] for r in inc})} markers, "
          f"{len(added)} of them added by allowing reduced virulence outside the effector classes; "
          f"{len(cost)} proteins in a class carry no phenotype of the strict rule", file=sys.stderr)


def panel(out_dir, existing_faa, ref_tsv, out_faa, fas_path):
    """The included candidates as the extension panel, with the existing panel's decoys appended unchanged."""
    seqs = fasta(fas_path)
    rows = [r for r in rd(f"{out_dir}/candidates.tsv", comment=False) if r["decision"] == "include"]
    if not rows:
        die(f"{out_dir}/candidates.tsv: no included candidate, so there is no panel to build")
    fams = {cid: fam for cid, fam, _n, _f in CLASSES}
    out, faa, seen = [], [], set()
    for r in sorted(rows, key=lambda r: (r["class"], r["marker"], r["phibase_protein"])):
        key = f"{r['marker']}|{r['phibase_protein']}"
        if key in seen:
            continue
        seen.add(key)
        seq = seqs[r["phibase_protein"]]
        out.append({"marker": r["marker"], "family_id": r["class"], "family": fams[r["class"]], "specific": "false",
                    "decoy": "false", "source": "phibase", "reference": r["phi_ids"].split(";")[0],
                    "accession": r["phibase_protein"], "organism": r["phibase_species"], "length_aa": len(seq),
                    "sha256": hashlib.sha256(seq.encode()).hexdigest()})
        faa.append((key, seq))
    # Decoys: the related families of the existing panel, byte for byte, so both panels reject a hit the same way.
    existing = fasta(existing_faa)
    for r in rd(ref_tsv, comment=False):
        if r["decoy"] != "true":
            continue
        key = f"{r['marker']}|{r['accession']}"
        seq = existing[key]
        if hashlib.sha256(seq.encode()).hexdigest() != r["sha256"]:
            die(f"{existing_faa}: {key} does not match its sha256 in {ref_tsv}")
        out.append(dict(r))
        faa.append((key, seq))
    wr(f"{out_dir}/reference_proteins.tsv", REF_COLS, out)
    with open(out_faa, "w") as h:
        for key, seq in faa:
            h.write(f">{key}\n")
            for i in range(0, len(seq), 60):
                h.write(seq[i:i + 60] + "\n")
    markers = {r["marker"] for r in out if r["decoy"] != "true"}
    print(f"extension panel: {len(markers)} markers, {len(faa)} proteins "
          f"({sum(1 for r in out if r['decoy'] == 'true')} decoys)", file=sys.stderr)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "candidates":
        candidates(*sys.argv[2:9])
    elif mode == "panel":
        panel(*sys.argv[2:7])
    else:
        die(__doc__)
