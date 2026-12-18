"""Origin of the Nathusius bat culture-panel calls for the four panel genes that the panel reports present.

For every non-absent call of `genes` in results/culture_panel_<set>/ this puts the evidence that separates a gene
acquired on a mobile element from the native chromosomal homologue of a species that is in the sample anyway:

* the closest database reference of the call (the route the panel's own evidence used: the search template for a
  `search:` call, otherwise the panel's best supported hit), its accession, its identity and its coverage;
* the species that reference sequence comes from, and whether its record is a plasmid record, from the NCBI
  nuccore summary of its accession (mode `species` writes the lookup table, so the table rule needs no network);
* the Stage 3c contig of the same call where the contig route passes the panel's main rule, with the Kraken2 label
  of that contig, its length, and the geNomad chromosome / plasmid / virus scores of the contig;
* the geNomad mobile-element genes (`MOBILE_RE` of culture_panel.py) within `flank_bp` of the gene on that contig;
* whether the genus of the reference species is in the assembly at all (Kraken2 contig labels), which is what a
  read-only call turns on.

No new sequence call is made: identity, coverage and the pass flags are the culture panel's, the contig labels are
Stage 3c Kraken2, the scores are Stage 3c geNomad.

`origin_call` applies these rules in order, with the rule named in `origin_reason`:

1. `native` - the contig carrying the gene is labelled in the genus of the reference species, with no mobile-element
   gene in the flank and a plasmid score below `plasmid_score`: the gene sits in the chromosome of its own species.
2. `acquired` - the contig is labelled in another genus (or none) and the contig looks mobile: plasmid score at
   least `plasmid_score`, or a mobile-element gene within the flank.
3. `native` - no usable contig, but the genus of the reference species is in the assembly and either the call is
   below `full_identity` / `full_coverage` (a divergent homologue of a resident species rather than the named
   allele) or the reference record is not a plasmid record (the named allele is itself that species' chromosomal
   gene).
4. `acquired` - no usable contig, but the call reaches `full_identity` / `full_coverage` against an allele whose
   reference record is a plasmid.
5. `uncertain` - anything else, including a full-identity read call with no reference genus in the assembly.

A short contig cannot support rule 1 or 2: below `min_contig_bp` the geNomad scores and the Kraken2 label are read
as unreliable and the row falls through to the read-level rules, with `short_contig` in `origin_reason`.

usage: bat_panel_origin.py species <hits tsv> <settings json> <out tsv>
       bat_panel_origin.py table <hits tsv> <hits_all tsv> <assembly runs dir> <species tsv> <settings json> <out tsv>
"""
import csv
import gzip
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from culture_panel import MOBILE_RE  # noqa: E402

csv.field_size_limit(10**9)
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


def rd(path):
    return list(csv.DictReader(open(path, newline=""), delimiter="\t"))


def wr(path, fields, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def fnum(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def accession(reference):
    """The nucleotide accession of a reference name, for the four database naming styles of the panel."""
    ref = (reference or "").strip()
    if not ref:
        return ""
    if "|" in ref:  # AMRFinderPlus: WP_x|NG_y.1|...|gene|... NG_y.1:1-645
        parts = ref.split("|")
        if len(parts) > 1 and re.match(r"^N[GZ]_[\w.]+$", parts[1]):
            return parts[1]
    if "~~~" in ref:  # abricate: db~~~gene~~~ACCESSION[:range]~~~description
        parts = ref.split("~~~")
        if len(parts) > 2:
            return parts[2].split(":")[0]
    m = re.match(r"^.*_(\d+)_([A-Z]{1,4}\d{5,8}(?:\.\d+)?)$", ref)  # ResFinder: gene_variant_ACCESSION
    if m:
        return m.group(2)
    return ""


def calls(hits_path, genes):
    """One row per non-absent call of the panel genes, with the hit the call's own evidence route used."""
    out = []
    for r in rd(hits_path):
        if r["panel_gene"] not in genes or r["status"] in ("absent", "not_assessable"):
            continue
        route = (r["evidence"] or "").split(":")[0]
        if route == "search":
            hit = {"reference_route": "search", "closest_reference": r["search_template"],
                   "closest_reference_database": "resfinder", "closest_reference_gene": "",
                   "identity": r["search_identity"], "coverage": r["search_coverage"],
                   "panel_mobile_flag": r["search_mobile_flag"]}
        else:
            pre = "best_supported_" if r["best_supported_reference"] else "best_"
            hit = {"reference_route": r[pre + "level"], "closest_reference": r[pre + "reference"],
                   "closest_reference_database": r[pre + "database"], "closest_reference_gene": r[pre + "gene"],
                   "identity": r[pre + "identity"], "coverage": r[pre + "coverage"],
                   "panel_mobile_flag": r[pre + "mobile_flag"]}
        hit["closest_reference_accession"] = accession(hit["closest_reference"])
        out.append({"run_accession": r["run_accession"], "sample_id": r["sample_id"], "host": r["host"],
                    "panel_gene": r["panel_gene"], "status": r["status"], "evidence": r["evidence"],
                    "copies_per_cell": r.get("copies_per_cell", ""), **hit})
    return out


# ---------- mode species: accession -> source organism, from the NCBI nuccore summary
def fetch_species(accessions, email):
    rows = []
    batch = sorted(a for a in accessions if a)
    if not batch:
        return rows
    q = {"db": "nuccore", "id": ",".join(batch), "retmode": "json", "tool": "birds-bat-amr-metagenomics"}
    if email:
        q["email"] = email
    with urllib.request.urlopen(f"{ESUMMARY}?{urllib.parse.urlencode(q)}", timeout=120) as fh:
        res = json.load(fh)["result"]
    by_acc = {}
    for uid in res.get("uids", []):
        rec = res[uid]
        key = (rec.get("accessionversion") or rec.get("caption") or "").strip()
        by_acc[key] = rec
        by_acc[key.split(".")[0]] = rec
    for acc in batch:
        rec = by_acc.get(acc) or by_acc.get(acc.split(".")[0]) or {}
        title = rec.get("title", "")
        rows.append({"accession": acc, "accessionversion": rec.get("accessionversion", ""),
                     "species": rec.get("organism", ""), "plasmid_record": int("plasmid" in title.lower()),
                     "title": title})
        time.sleep(0.1)
    return rows


def mode_species(hits_path, settings, out):
    s = json.loads(settings)
    rows = fetch_species({c["closest_reference_accession"] for c in calls(hits_path, set(s["genes"]))},
                         s.get("ncbi_email", ""))
    missing = [r["accession"] for r in rows if not r["species"]]
    if missing:
        raise SystemExit(f"no organism for {missing}")
    wr(out, ["accession", "accessionversion", "species", "plasmid_record", "title"], rows)
    print(f"{len(rows)} reference accessions resolved")


# ---------- mode table
class Assembly:
    """Stage 3c Kraken2 contig labels and geNomad scores and gene annotations of one run."""

    def __init__(self, runs_dir):
        self.dir, self.cache = runs_dir, {}

    def _load(self, run):
        if run in self.cache:
            return self.cache[run]
        base = f"{self.dir}/{run}"
        labels, scores, mobile = {}, {}, {}
        path = f"{base}/kraken2/contigs.tsv.gz"
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) > 3:
                    labels[f[1]] = (re.sub(r"\s*\(taxid \d+\)\s*$", "", f[2]), int(f[3]))
        path = f"{base}/genomad/gn/{run}.contigs_aggregated_classification/" \
               f"{run}.contigs_aggregated_classification.tsv"
        for r in rd(path):
            scores[r["seq_name"]] = (r["chromosome_score"], r["plasmid_score"], r["virus_score"])
        path = f"{base}/genomad/gn/{run}.contigs_annotate/{run}.contigs_genes.tsv"
        for r in rd(path):
            desc = r.get("annotation_description") or ""
            if desc and desc != "NA" and MOBILE_RE.search(desc):
                mobile.setdefault(r["gene"].rsplit("_", 1)[0], []).append((int(r["start"]), int(r["end"]), desc))
        self.cache[run] = (labels, scores, mobile)
        return self.cache[run]

    def contig(self, run, contig):
        labels, scores, _ = self._load(run)
        label, length = labels.get(contig, ("", 0))
        return label, length, scores.get(contig, ("", "", ""))

    def genus_bp(self, run, genus):
        labels, _, _ = self._load(run)
        hit = [(n, bp) for n, bp in labels.values() if n.split(" ")[0] == genus]
        return len(hit), sum(bp for _, bp in hit)

    def mobile_near(self, run, contig, start, end, flank):
        _, _, mobile = self._load(run)
        lo, hi = min(start, end) - flank, max(start, end) + flank
        out = []
        for s, e, desc in sorted(mobile.get(contig, [])):
            if s <= hi and e >= lo:
                dist = 0 if (s <= end and e >= start) else min(abs(s - end), abs(start - e))
                out.append((dist, desc))
        return sorted(out)


def best_contig(hits_all, run, gene):
    """The Stage 3c contig hit of this call that passes the panel's main rule, longest aligned first."""
    rows = [r for r in hits_all if r["run_accession"] == run and r["panel_gene"] == gene
            and r["level"] == "contigs_3c" and r["main_pass"] == "1" and r["contig"]]
    if not rows:
        return None
    return max(rows, key=lambda r: (fnum(r["coverage"], 0.0), fnum(r["identity"], 0.0)))


def mode_table(hits_path, hits_all_path, runs_dir, species_path, settings, out):
    s = json.loads(settings)
    flank, min_bp = int(s["flank_bp"]), int(s["min_contig_bp"])
    plasmid_cut, full_id, full_cov = float(s["plasmid_score"]), float(s["full_identity"]), float(s["full_coverage"])
    refs = {r["accession"]: r for r in rd(species_path)}
    hits_all = rd(hits_all_path)
    asm = Assembly(runs_dir)
    rows = []
    for c in calls(hits_path, set(s["genes"])):
        run = c["run_accession"]
        ref = refs.get(c["closest_reference_accession"], {})
        ref_species = ref.get("species", "")
        ref_plasmid = ref.get("plasmid_record", "")
        ref_genus = ref_species.split(" ")[0] if ref_species else ""
        contigs, bp = asm.genus_bp(run, ref_genus) if ref_genus else (0, 0)
        row = dict(c, closest_reference_species=ref_species, reference_record_plasmid=ref_plasmid,
                   reference_genus_contigs=contigs, reference_genus_bp=bp)
        hit = best_contig(hits_all, run, c["panel_gene"])
        mobile, near = [], ""
        if hit:
            name, win = hit["contig"].split(":")
            start, end = (int(x) for x in win.split("-"))
            label, length, (chrom, plasmid, virus) = asm.contig(run, name)
            mobile = asm.mobile_near(run, name, start, end, flank)
            near = str(mobile[0][0]) if mobile else ""
            row.update(contig=name, contig_window=win, contig_identity=hit["identity"],
                       contig_coverage=hit["coverage"], contig_length_bp=length, contig_species=label,
                       contig_genus=label.split(" ")[0] if label else "", chromosome_score=chrom,
                       plasmid_score=plasmid, virus_score=virus,
                       mobile_element_genes="; ".join(f"{d} ({n} bp)" for n, d in mobile),
                       mobile_element_genes_n=len(mobile), nearest_mobile_element_bp=near)
        else:
            row.update(contig="", contig_window="", contig_identity="", contig_coverage="", contig_length_bp="",
                       contig_species="", contig_genus="", chromosome_score="", plasmid_score="", virus_score="",
                       mobile_element_genes="", mobile_element_genes_n="", nearest_mobile_element_bp="")

        plasmid = fnum(row["plasmid_score"])
        usable = bool(hit) and row["contig_length_bp"] and row["contig_length_bp"] >= min_bp
        looks_mobile = bool(mobile) or (plasmid is not None and plasmid >= plasmid_cut) or bool(c["panel_mobile_flag"])
        same_genus = bool(ref_genus) and row["contig_genus"] == ref_genus
        full = (fnum(c["identity"], 0.0) >= full_id and fnum(c["coverage"], 0.0) >= full_cov)
        row["full_identity_to_named_allele"] = int(full)
        lead = "" if usable else ("short_contig; " if hit else "no_contig_call; ")
        if usable and same_genus and not looks_mobile:
            call, why = "native", "contig_in_reference_genus_not_mobile"
        elif usable and not same_genus and looks_mobile:
            call, why = "acquired", "contig_outside_reference_genus_and_mobile"
        elif contigs and not full:
            call, why = "native", "read_level; divergent_from_named_allele; reference_genus_in_assembly"
        elif contigs and ref_plasmid == "0":
            call, why = "native", "read_level; reference_genus_in_assembly; reference_record_not_plasmid"
        elif full and ref_plasmid == "1":
            call, why = "acquired", "read_level; named_plasmid_allele_at_full_identity"
        else:
            call, why = "uncertain", "no_rule_matched"
        rows.append(dict(row, origin_call=call, origin_reason=lead + why))

    fields = ["run_accession", "sample_id", "host", "panel_gene", "status", "evidence", "copies_per_cell",
              "reference_route", "closest_reference", "closest_reference_gene", "closest_reference_database",
              "closest_reference_accession", "closest_reference_species", "reference_record_plasmid",
              "identity", "coverage", "full_identity_to_named_allele", "reference_genus_contigs", "reference_genus_bp", "contig", "contig_window", "contig_identity",
              "contig_coverage", "contig_length_bp", "contig_species", "contig_genus", "chromosome_score",
              "plasmid_score", "virus_score", "mobile_element_genes", "mobile_element_genes_n",
              "nearest_mobile_element_bp", "panel_mobile_flag", "origin_call", "origin_reason"]
    rows.sort(key=lambda r: (r["panel_gene"], r["sample_id"]))
    wr(out, fields, rows)
    seen = {}
    for r in rows:
        seen[r["origin_call"]] = seen.get(r["origin_call"], 0) + 1
    print(f"{len(rows)} calls: " + ", ".join(f"{k} {v}" for k, v in sorted(seen.items())))


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "species":
        mode_species(*sys.argv[2:5])
    elif mode == "table":
        mode_table(*sys.argv[2:8])
    else:
        raise SystemExit(__doc__)
