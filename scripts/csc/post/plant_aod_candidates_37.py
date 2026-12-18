"""Patch 37b, addition 2: Gibbsiella and Brenneria candidates from the published acute oak decline genomes.

usage: python3 -I plant_aod_candidates_37.py <hits tsv> <genomes provenance tsv> <panel tsv> <ext panel tsv>
                                             <settings json> <out dir>

CANDIDATES ONLY. No screen is run on them and the extension panel is not changed: the output is a table for Anbu to
review, with the same decision and reason columns as Table S17i.

Why these two genera cannot be read out of PHI-base. The rule of item 3 picks PHI-base entries by host_type,
phenotype and function class. PHI-base 4.19 has **no entry at all** for Gibbsiella or Brenneria (Table S17h counts
it: 0 entries of either genus), so there is nothing to pick. The function-class half of the rule is applied instead
through the panel itself: a protein of one of the four acute oak decline genomes is a candidate when a reference
protein of the plant-pathogen panel or of its extension matches it, which places it in that reference protein's
family and therefore in one of the classes the panel uses (type III secretion, effectors, toxins, exopolysaccharide,
cell-wall-degrading enzymes). The host_type and phenotype halves have no counterpart here and are reported as
`not_applicable_genome_source`, not silently treated as passed.

The match rule is the one patch 10i uses to find a marker's copy in a reference genome (identity >= 60 %, query
cover >= 80 %, subject cover >= 80 %, best hit per genome and marker, one copy per genome), so a candidate here is
"the panel's own marker, found in this genome", not a loose similarity.

A decoy of the panel is never a candidate, and a genome protein whose best hit is a decoy is dropped and counted,
the same decoy rule the screens use.

Genomes: Brenneria goodwinii FRB141 and Gibbsiella quercinecans FRB97, FRB124 and N78 (Doonan et al. 2019,
Microbial Genomics 5:e000240). They are NOT in this repository. `scripts/csc/fetch_aod_genomes.sh --i-approve`
fetches their protein FASTAs by hand after approval (curl, NCBI E-utilities and the NCBI FTP; patch 37e); this
script stops with that instruction when the provenance file is missing.

Outputs in <out dir>:
  aod_candidates.tsv       (S17k) one row per genome protein that a panel marker matches: genome label, organism,
                           strain, assembly accession, protein, the marker and family it matches, identity and
                           covers, the decision (`candidate`) and the reason
  aod_summary.tsv          per genome and family: candidate proteins and distinct markers, and the panel markers of
                           that family that no protein of the genome matches
"""
import collections
import csv
import gzip
import json
import os
import sys

CAND_COLS = ["label", "organism", "strain", "accession", "protein", "marker", "family_id", "family", "specific",
             "panel", "reference_accession", "identity", "query_cover", "subject_cover", "evalue", "bitscore",
             "host_type", "phenotype", "decision", "reason"]
SUM_COLS = ["label", "organism", "strain", "family_id", "family", "specific", "candidate_proteins",
            "markers_matched", "panel_markers", "markers_not_matched"]


def die(msg):
    sys.exit(f"plant_aod_candidates_37: {msg}")


def rd(path, comment=True):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="",
                                                                            encoding="utf-8-sig")
    with op as h:
        lines = (l for l in h if not l.startswith("#")) if comment else h
        return list(csv.DictReader(lines, delimiter="\t"))


def wr(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def panel_rows(path, panel_id):
    out = {}
    for r in rd(path, comment=False):
        out[f"{r['marker']}|{r['accession']}"] = dict(r, panel=panel_id)
    return out


def main(hits_path, provenance_path, panel_path, ext_panel_path, settings, out_dir):
    st = json.loads(settings)
    if not os.path.exists(provenance_path):
        die(f"{provenance_path} is not there: run `scripts/csc/fetch_aod_genomes.sh --i-approve` by hand first "
            f"(it downloads the four published acute oak decline genomes; Anbu approves that separately)")
    os.makedirs(out_dir, exist_ok=True)
    genomes = {g["label"]: g for g in rd(provenance_path, comment=False)}
    if not genomes:
        die(f"{provenance_path}: no genome row")

    refs = {**panel_rows(panel_path, "plant_pathogen"), **panel_rows(ext_panel_path, "plant_pathogen_ext")}
    min_id = float(st.get("min_identity", 60))
    min_qc = float(st.get("min_query_cover", 80))
    min_sc = float(st.get("min_subject_cover", 80))
    max_e = float(st.get("max_evalue", 1e-10))

    # Best reference per genome protein, and the decoy rule: the best hit decides, and a protein whose best hit is a
    # decoy is dropped. The query is the genome protein (`<label>|<protein>`), the subject a panel reference.
    best, best_marker, rejected = {}, {}, 0
    for r in rd(hits_path, comment=False):
        key = r["sseqid"]
        ref = refs.get(key)
        if ref is None:
            die(f"hit against {key}, which is in neither panel table")
        pid, qc, sc, ev = float(r["pident"]), float(r["qcovhsp"]), float(r["scovhsp"]), float(r["evalue"])
        if ev > max_e or pid < min_id or qc < min_qc or sc < min_sc:
            rejected += 1
            continue
        q = r["qseqid"]
        rank = (ev, -float(r["bitscore"]))
        call = (ref, pid, qc, sc, ev, float(r["bitscore"]))
        if q not in best or rank < best[q][0]:
            best[q] = (rank, call)
        if ref["decoy"] != "true" and (q not in best_marker or rank < best_marker[q][0]):
            best_marker[q] = (rank, call)

    rows, dropped = [], 0
    for q, (_rank, call) in sorted(best.items()):
        ref, pid, qc, sc, ev, bits = call
        if ref["decoy"] == "true":
            dropped += 1
            continue
        if "|" not in q:
            die(f"query {q} is not `<label>|<protein>`; the fetch script writes that header")
        label, protein = q.split("|", 1)
        g = genomes.get(label)
        if g is None:
            die(f"query {q} is of genome {label}, which is not in {provenance_path}")
        rows.append({
            "label": label, "organism": g["organism"], "strain": g["strain"], "accession": g["accession_used"],
            "protein": protein, "marker": ref["marker"], "family_id": ref["family_id"], "family": ref["family"],
            "specific": ref["specific"], "panel": ref["panel"], "reference_accession": ref["accession"],
            "identity": f"{pid:.1f}", "query_cover": f"{qc:.1f}", "subject_cover": f"{sc:.1f}",
            "evalue": f"{ev:.3g}", "bitscore": f"{bits:.1f}",
            "host_type": "not_applicable_genome_source", "phenotype": "not_applicable_genome_source",
            "decision": "candidate",
            "reason": (f"the panel marker {ref['marker']} ({ref['family_id']}) matches this protein at "
                       f"{pid:.1f} % identity over {qc:.1f} % of it and {sc:.1f} % of the reference; PHI-base 4.19 "
                       f"has no entry for {g['organism'].split()[0]}, so host_type and phenotype do not apply")})

    # Per genome and family: what was matched, and which markers of the family were not.
    fam_markers = collections.defaultdict(set)
    for ref in refs.values():
        if ref["decoy"] != "true":
            fam_markers[ref["family_id"]].add(ref["marker"])
    got = collections.defaultdict(set)
    n_prot = collections.Counter()
    fam_name, fam_spec = {}, {}
    for r in rows:
        got[(r["label"], r["family_id"])].add(r["marker"])
        n_prot[(r["label"], r["family_id"])] += 1
        fam_name[r["family_id"]], fam_spec[r["family_id"]] = r["family"], r["specific"]
    srows = []
    for label in sorted(genomes):
        g = genomes[label]
        for fid in sorted({f for (l, f) in got if l == label}):
            miss = sorted(fam_markers[fid] - got[(label, fid)])
            srows.append({"label": label, "organism": g["organism"], "strain": g["strain"], "family_id": fid,
                          "family": fam_name[fid], "specific": fam_spec[fid],
                          "candidate_proteins": n_prot[(label, fid)],
                          "markers_matched": len(got[(label, fid)]), "panel_markers": len(fam_markers[fid]),
                          "markers_not_matched": ";".join(miss) or "none"})

    wr(f"{out_dir}/aod_candidates.tsv", CAND_COLS, rows)
    wr(f"{out_dir}/aod_summary.tsv", SUM_COLS, srows)
    print(f"{len(rows)} candidate proteins in {len(genomes)} acute oak decline genomes, "
          f"{len({r['marker'] for r in rows})} distinct panel markers; {dropped} proteins dropped because their "
          f"best hit is a decoy, {rejected} hits below the cut-off", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 7:
        die(__doc__)
    main(*sys.argv[1:7])
