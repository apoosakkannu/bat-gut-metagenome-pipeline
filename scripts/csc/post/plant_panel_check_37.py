"""Patch 37, items 1 and 2: how specific the plant-pathogen marker panel is, and which plant pathogens it covers.

usage: python3 -I plant_panel_check_37.py specificity <panel faa> <panel tsv> <hits tsv> <phibase faa>
                                                      <phibase meta tsv> <panel id> <out dir>
       python3 -I plant_panel_check_37.py bins <markers_by_bin.tsv> <S4_bins.tsv> <settings json> <out dir>
       python3 -I plant_panel_check_37.py coverage <pathogen_calls tsv> <tree members tsv> <species tsv>
                                                   <candidates tsv> <phibase csv> <phibase meta tsv>
                                                   <settings json> <out dir>

No screening run is needed for any of the three: `specificity` reads a DIAMOND run of the panel's own reference
proteins against the PHI-base protein set that the virulence screens already use
(results/public_bats_csc/stage3f_virulence/phibase/phibase_virulence.faa), `bins` reads the finished plant screens,
and `coverage` reads three checked-in tables.

specificity (Table S17f)
  One row per reference protein of the panel: marker, family (the panel's function class), source organism and
  accession, and the PHI-base protein the reference protein matches at >= 90 % identity over >= 80 % of its length,
  with that entry's pathogen species, host_type and phenotype. The phenotype is the last #-field of the PHI-base
  FASTA header, which joins several phenotypes of one entry with `__`. The header is looked up in the PHI-base FASTA
  the DIAMOND database was built from, by the subject id of the hit: DIAMOND's sseqid is only the first word of the
  header, so it is the whole header when the header has no space, the accession alone for `Q887C1 #PHI:...`, and a
  fragment for a space in the middle (`A0A034T0A1#PHI:123834#Trxh#1263550 #Edwardsiella_piscicida#...`).
  phibase_virulence.faa has all three; the CSC run stopped on the second (patch 37c). A reference protein with no
  match at that cut-off is a row with NA. Decoys are reported like any other reference protein, because the point of
  a decoy is that it matches an animal-pathogen entry.
  The last rows are the summary the request asks for: how many markers and how many reference proteins have a
  PHI-base entry at all, and how many have one of a plant pathogen (host_type plant or both).

bins (Table S17g)
  One row per GTDB genus: bins of that genus with at least one marker of the panel, out of all bins of that genus,
  for every tier, from the set's combined markers_by_bin.tsv and the set's bin table.

coverage (Table S17h)
  One row per species of Table S12bh with counts_as_pathogen yes (host_group plant, call established or emerging):
  covered by the existing panel, by the extension of item 3, or by neither, with the reason. The existing panel
  covers a species when a reference organism of the same genus is in Table S17c (the reference genomes of the plant
  marker gene trees, scripts/csc/post/plant_trees_10i.py); the extension covers it when its genus is in
  config/csc/post/plant_ext_species_37.tsv and at least one candidate of that genus is included.
  The reason of an uncovered species is not asserted but counted in PHI-base 4.19: how many entries the genus has
  at all, how many of them have host_type plant or both, and how many of those have a phenotype of the item 3 rule.
  For Enterobacter, Gibbsiella and Brenneria that count is zero entries; for Serratia ureilytica PHI-base has one
  entry, of type I fimbriae with increased virulence, which no rule of the panel would keep.
"""
import collections
import csv
import json
import os
import sys

SPEC_COLS = ["panel", "marker", "family_id", "family", "decoy", "source_organism", "accession", "length_aa",
             "phibase_protein", "phibase_phi_id", "phibase_gene", "phibase_species", "host_type", "phenotype",
             "identity", "query_cover", "bitscore"]
BINS_COLS = ["panel", "tier", "gtdb_genus", "bins_s4", "bins_hq_mq", "bins_with_marker",
             "bins_with_marker_pct_s4", "bins_with_marker_pct_hq_mq", "markers", "marker_list"]
COV_COLS = ["species", "call", "genus", "covered_by", "existing_panel_reference_organisms",
            "extension_phibase_species", "extension_markers", "phibase_entries_genus",
            "phibase_entries_genus_plant_host", "phibase_entries_species", "phibase_entries_species_in_rule",
            "reason"]
# The phenotypes the item 3 rule can keep, taken at its most generous: the effector classes keep the first two, the
# other classes keep reduced virulence as well (Anbu, 17 December). The column phibase_entries_species_in_rule is
# informational — "could this genus yield anything at all" — so it counts against this union.
PHENOTYPES = {"loss of pathogenicity", "effector (plant avirulence determinant)", "reduced virulence"}


def die(msg):
    sys.exit(f"plant_panel_check_37: {msg}")


def rd(path, comment=True):
    with open(path, newline="", encoding="utf-8-sig") as h:
        lines = (l for l in h if not l.startswith("#")) if comment else h
        return list(csv.DictReader(lines, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def pct(n, d):
    return f"{100.0 * n / d:.1f}" if d else "NA"


def header_fields(header):
    """<accession>#<PHI ids>#<gene>#<taxid>#<species>#<phenotype>, the phenotypes joined by `__`."""
    f = header.split("#")
    if len(f) < 6:
        die(f"PHI-base header with {len(f)} fields, 6 expected: {header}")
    f = [x.strip() for x in f]
    return {"phibase_protein": f[0], "phibase_phi_id": f[1], "phibase_gene": f[2],
            "phibase_species": f[4].replace("_", " "), "phenotype": f[-1]}


def phibase_titles(faa):
    """DIAMOND's sseqid (the first word of a header) -> the whole header, from the FASTA the database was built from."""
    out = {}
    for line in open(faa, encoding="utf-8"):
        if not line.startswith(">"):
            continue
        title = line[1:].rstrip("\n")
        if not title.strip():
            die(f"{faa}: empty header")
        key = title.split()[0]
        if key in out:
            die(f"{faa}: two headers start with {key!r}, so a DIAMOND hit against it cannot be told apart")
        out[key] = title
    return out


def specificity(panel_faa, panel_tsv, hits_path, phibase_faa, meta_path, panel_id, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    titles = phibase_titles(phibase_faa)
    refs = rd(panel_tsv, comment=False)
    meta = {r["protein_id"]: r for r in rd(meta_path, comment=False)}
    names = [l[1:].split()[0] for l in open(panel_faa) if l.startswith(">")]
    keys = [f"{r['marker']}|{r['accession']}" for r in refs]
    if names != keys:
        die(f"{panel_faa}: proteins or their order differ from {panel_tsv}")

    best = {}
    for line in open(hits_path):
        if line.startswith("qseqid\t"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            die(f"{hits_path}: {len(f)} columns, 12 expected (the outfmt of the rule)")
        q, s, bits = f[0], f[1], float(f[11])
        if s not in titles:
            die(f"{hits_path}: subject {s!r} is not the first word of any header of {phibase_faa} "
                f"(DIAMOND writes only that word into sseqid)")
        s = titles[s]
        if q not in best or bits > best[q][1]:
            best[q] = (s, bits, float(f[2]), 100.0 * int(f[3]) / int(f[4]))

    rows = []
    for r in refs:
        key = f"{r['marker']}|{r['accession']}"
        row = {"panel": panel_id, "marker": r["marker"], "family_id": r["family_id"], "family": r["family"],
               "decoy": r["decoy"], "source_organism": r["organism"], "accession": r["accession"],
               "length_aa": r["length_aa"], "phibase_protein": "NA", "phibase_phi_id": "NA", "phibase_gene": "NA",
               "phibase_species": "NA", "host_type": "NA", "phenotype": "NA", "identity": "NA",
               "query_cover": "NA", "bitscore": "NA"}
        if key in best:
            s, bits, pid, qcov = best[key]
            row.update(header_fields(s), identity=f"{pid:.1f}", query_cover=f"{qcov:.1f}", bitscore=f"{bits:.1f}")
            row["host_type"] = meta.get(row["phibase_protein"], {}).get("host_type", "NA")
        rows.append(row)

    def summary(label, sel, total):
        return {"panel": panel_id, "marker": "SUMMARY", "family_id": label, "family": "", "decoy": "",
                "source_organism": "", "accession": "", "length_aa": "", "phibase_protein": str(sel),
                "phibase_phi_id": str(total), "phibase_gene": pct(sel, total), "phibase_species": "",
                "host_type": "", "phenotype": "", "identity": "", "query_cover": "", "bitscore": ""}

    real = [r for r in rows if r["decoy"] != "true"]
    markers = collections.defaultdict(list)
    for r in real:
        markers[r["marker"]].append(r)
    plant = {"plant", "both"}
    sums = [
        summary("reference proteins with a PHI-base entry",
                sum(1 for r in real if r["phibase_protein"] != "NA"), len(real)),
        summary("reference proteins with a PHI-base entry of a plant pathogen (host_type plant or both)",
                sum(1 for r in real if r["host_type"] in plant), len(real)),
        summary("markers with a PHI-base entry",
                sum(1 for rr in markers.values() if any(r["phibase_protein"] != "NA" for r in rr)), len(markers)),
        summary("markers with a PHI-base entry of a plant pathogen (host_type plant or both)",
                sum(1 for rr in markers.values() if any(r["host_type"] in plant for r in rr)), len(markers)),
        summary("decoy proteins with a PHI-base entry",
                sum(1 for r in rows if r["decoy"] == "true" and r["phibase_protein"] != "NA"),
                sum(1 for r in rows if r["decoy"] == "true")),
        summary("decoy proteins with a PHI-base entry of an animal pathogen",
                sum(1 for r in rows if r["decoy"] == "true" and r["host_type"] == "animal"),
                sum(1 for r in rows if r["decoy"] == "true")),
    ]
    wr(f"{out_dir}/specificity.tsv", SPEC_COLS, rows + sums)
    print(f"{panel_id}: {sums[0]['phibase_protein']}/{len(real)} reference proteins and "
          f"{sums[2]['phibase_protein']}/{len(markers)} markers have a PHI-base entry; "
          f"{sums[3]['phibase_protein']} markers have one of a plant pathogen", file=sys.stderr)


def bins(by_bin_path, s4_path, settings, out_dir):
    """Bins with at least one marker, per GTDB genus, panel and tier, against two denominators.

    Anbu, 17 December: the denominator is given twice — every bin of the genus in Table S4 (`bins_s4`, 2,375 bins on
    the CSC set) and the high- and medium-quality bins of it (`bins_hq_mq`, 2,231) — so that a reviewer can see
    whether a genus is reached because of its low-quality bins. The numerator is the same in both: bins of the genus
    with at least one marker. Both totals are counted from S4_bins.tsv, never written in by hand.
    """
    os.makedirs(out_dir, exist_ok=True)
    st = json.loads(settings)
    qualities = set(st.get("qualities", ["high", "medium"]))
    allbins = rd(s4_path, comment=False)
    if not allbins:
        die(f"{s4_path}: no bin rows")
    genus = {b["bin_id"]: (b["gtdb_genus"] or "NA") or "NA" for b in allbins}
    good = {b["bin_id"] for b in allbins if b["quality"] in qualities}
    total_s4 = collections.Counter(genus.values())
    total_good = collections.Counter(genus[b] for b in good)

    hits = collections.defaultdict(lambda: {"bins": set(), "markers": set()})
    panels, tiers = set(), set()
    for r in rd(by_bin_path, comment=False):
        bin_id = f"{r['sample']}__{r['bin']}"
        if bin_id not in genus:            # a bin of another set
            continue
        panels.add(r["panel"])
        tiers.add(r["tier"])
        h = hits[(r["panel"], r["tier"], genus[bin_id])]
        h["bins"].add(bin_id)
        h["markers"].add(r["marker"])

    rows = []
    for panel in sorted(panels):
        for tier in sorted(tiers):
            for g in sorted(total_s4):
                h = hits.get((panel, tier, g), {"bins": set(), "markers": set()})
                n_good = len(h["bins"] & good)
                rows.append({"panel": panel, "tier": tier, "gtdb_genus": g, "bins_s4": total_s4[g],
                             "bins_hq_mq": total_good[g], "bins_with_marker": len(h["bins"]),
                             "bins_with_marker_pct_s4": pct(len(h["bins"]), total_s4[g]),
                             "bins_with_marker_pct_hq_mq": pct(n_good, total_good[g]),
                             "markers": len(h["markers"]),
                             "marker_list": ";".join(sorted(h["markers"])) or "NA"})
    wr(f"{out_dir}/bins_by_genus.tsv", BINS_COLS, rows)
    print(f"{len(total_s4)} GTDB genera, {sum(total_s4.values())} bins in Table S4 "
          f"({sum(total_good.values())} high or medium), "
          f"{len({r['gtdb_genus'] for r in rows if r['bins_with_marker']})} genera with a marker", file=sys.stderr)


def phibase_counts(csv_path, meta_path):
    """Per genus and per species: entries, entries of a plant host, and entries with a phenotype of the rule."""
    meta = {r["protein_id"]: r for r in rd(meta_path, comment=False)}
    genus, species = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter)
    with open(csv_path, newline="", encoding="utf-8-sig") as h:
        for r in csv.DictReader(h):
            sp = (r["Pathogen_species"] or "").strip()
            if not sp:
                continue
            ht = meta.get((r["ProteinID"] or "").strip(), {}).get("host_type", "")
            ph = {x.strip() for x in (r["Phenotype_of_mutant"] or "").replace(";", ":").split(":") if x.strip()}
            for d, k in ((genus, sp.split()[0]), (species, " ".join(sp.split()[:2]))):
                d[k]["entries"] += 1
                if ht in ("plant", "both"):
                    d[k]["plant_host"] += 1
                    if ph & PHENOTYPES:
                        d[k]["in_rule"] += 1
    return genus, species


def coverage(calls_path, tree_members_path, species_path, candidates_path, phibase_csv, phibase_meta,
             settings, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    st = json.loads(settings)
    pathogen_calls = set(st["pathogen_calls"])
    gcount, scount = phibase_counts(phibase_csv, phibase_meta)

    # The existing panel's reach: the genera of the reference organisms of Table S17c.
    organisms = collections.defaultdict(set)
    for r in rd(tree_members_path, comment=False):
        if r["role"] == "genome_reference" and r["organism"]:
            organisms[r["organism"].split()[0]].add(r["organism"])
    if not organisms:
        die(f"{tree_members_path}: no genome_reference row, so Table S17c's organisms cannot be read")

    # The extension's reach: the genera of the species file, with the candidates that were included.
    ext_species = collections.defaultdict(set)
    for r in rd(species_path):
        ext_species[r["genus"]].add(r["phibase_species"])
    ext_markers, ext_used = collections.defaultdict(set), collections.defaultdict(set)
    for r in rd(candidates_path, comment=False):
        if r["decision"] == "include":
            ext_markers[r["genus"]].add(r["marker"])
            ext_used[r["genus"]].add(r["phibase_species"])

    rows = []
    for r in sorted(rd(calls_path), key=lambda r: r["species"]):
        if r["host_group"] != "plant" or r["call"] not in pathogen_calls:
            continue
        g = r["species"].split()[0]
        row = {"species": r["species"], "call": r["call"], "genus": g,
               "existing_panel_reference_organisms": ";".join(sorted(organisms.get(g, ()))) or "NA",
               "extension_phibase_species": ";".join(sorted(ext_used.get(g, ()))) or "NA",
               "extension_markers": len(ext_markers.get(g, ())),
               "phibase_entries_genus": gcount[g]["entries"],
               "phibase_entries_genus_plant_host": gcount[g]["plant_host"],
               "phibase_entries_species": scount[r["species"]]["entries"],
               "phibase_entries_species_in_rule": scount[r["species"]]["in_rule"]}
        if g in organisms:
            row["covered_by"] = "existing_panel"
            row["reason"] = (f"Table S17c has {len(organisms[g])} reference organism(s) of the genus {g}, "
                             f"so the panel's markers are of this genus")
        elif ext_markers.get(g):
            row["covered_by"] = "extension"
            row["reason"] = (f"PHI-base 4.19 has entries of {g} that pass the rule of item 3: "
                             f"{len(ext_markers[g])} markers from {len(ext_used[g])} species")
        elif g in ext_species:
            row["covered_by"] = "neither"
            row["reason"] = (f"the extension asks for {g}, but no PHI-base entry of the genus passes the rule "
                             f"(see the candidate table), so the extension adds no marker of this genus")
        else:
            row["covered_by"] = "neither"
            n, p, s = gcount[g]["entries"], gcount[g]["plant_host"], scount[r["species"]]["entries"]
            row["reason"] = (f"neither panel reaches {g}: PHI-base 4.19 has {n} entries of the genus, "
                             f"{p} of them with a plant host and {gcount[g]['in_rule']} with a phenotype of the "
                             f"item 3 rule, and {s} entries of this species")
        rows.append(row)
    wr(f"{out_dir}/coverage.tsv", COV_COLS, rows)
    c = collections.Counter(r["covered_by"] for r in rows)
    print(f"{len(rows)} plant pathogens of Table S12bh: {c['existing_panel']} existing panel, "
          f"{c['extension']} extension, {c['neither']} neither", file=sys.stderr)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "specificity":
        specificity(*sys.argv[2:9])
    elif mode == "bins":
        bins(*sys.argv[2:6])
    elif mode == "coverage":
        coverage(*sys.argv[2:10])
    else:
        die(__doc__)
