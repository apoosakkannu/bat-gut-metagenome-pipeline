"""Bacteria of the vertebrate-disease list detected in this project's existing results.

usage: host_disease_table.py <settings_json> <out_tsv>

Read-only on every input. Sources (paths from `host_disease:` in config/config.yaml):
  reads   Kraken2 confidence 0.1 reports + Bracken species of the host-free reads
  contigs Kraken2 on the Stage 3c contigs (clade counts and bp)
  bins    the Stage 3m binning ANALYSIS set (high- and medium-quality bins only)
  ANI     Stage 3h Campylobacter bins, Stage 3n Vibrio/Aeromonas, the plant-taxa bin screen
  VF      Stage 3f blastn on contigs + KMA on reads, PHI-base blastp on the gene calls

An inventory of detections against a literature taxon list, not a diagnosis: see
docs/host_disease_bacteria_existing.README.md.
"""

import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from host_disease_taxa import GENERA, SPECIES, KEY_MARKERS  # noqa: E402

S = json.loads(open(sys.argv[1]).read())
OUT = sys.argv[2]

BLANKS = S["blanks"]
TARGETS = {n: ("G", note) for n, note in GENERA}
TARGETS.update({n: ("S", note) for n, note in SPECIES})


def tsv(path):
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


samples = {r["run_accession"]: r for r in tsv(S["samples"])}
runs = list(samples)

REPORT_RE = re.compile(r"^\s*([\d.]+)\t(\d+)\t(\d+)\t(\S+)\t(\d+)\t(\s*)(.*)$")


def parse_report(path):
    """-> {(name, rank_letter): (clade_count, set_of_subtree_taxids)}, bacteria_clade_count."""
    rows = []
    with open(path) as fh:
        for line in fh:
            m = REPORT_RE.match(line.rstrip("\n"))
            if not m:
                continue
            _pct, clade, _direct, rank, taxid, indent, name = m.groups()
            rows.append((len(indent) // 2, rank, int(taxid), name.strip(), int(clade)))
    out, bacteria = {}, 0
    for i, (depth, rank, taxid, name, clade) in enumerate(rows):
        if taxid == 2:
            bacteria = clade
        key = (name, rank[0])
        if key in out:  # keep the first (highest) occurrence
            continue
        sub = {taxid}
        for depth2, _r2, taxid2, _n2, _c2 in rows[i + 1:]:
            if depth2 <= depth:
                break
            sub.add(taxid2)
        out[key] = (clade, sub)
    return out, bacteria


def wanted(report):
    hit = {}
    for name, (rank, _note) in TARGETS.items():
        key = (name, rank)
        if key in report and report[key][0] > 0:
            hit[name] = report[key]
    return hit


reads_hits, reads_total = {}, {}
bracken_species = defaultdict(dict)
for run in runs:
    rep = S["reads_report"].format(run=run)
    if not os.path.exists(rep):
        continue
    report, bacteria = parse_report(rep)
    reads_hits[run] = {k: v[0] for k, v in wanted(report).items()}
    reads_total[run] = bacteria
    bs = S["bracken_species"].format(run=run)
    if os.path.exists(bs):
        for r in tsv(bs):
            if r["name"] in TARGETS:
                bracken_species[run][r["name"]] = int(float(r["new_est_reads"]))

contig_hits, contig_bp, contig_total = {}, defaultdict(dict), {}
for run in runs:
    rep = S["contig_report"].format(run=run)
    if not os.path.exists(rep):
        continue
    report, bacteria = parse_report(rep)
    hits = wanted(report)
    contig_hits[run] = {k: v[0] for k, v in hits.items()}
    contig_total[run] = bacteria
    if hits:
        want = {}
        for name, (_c, sub) in hits.items():
            for t in sub:
                want.setdefault(t, []).append(name)
        bp = defaultdict(int)
        with gzip.open(S["contig_labels"].format(run=run), "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 4 or f[0] != "C":
                    continue
                m = re.search(r"\(taxid (\d+)\)", f[2])
                if not m:
                    continue
                names = want.get(int(m.group(1)))
                if names:
                    for n in names:
                        bp[n] += int(f[3])
        contig_bp[run] = dict(bp)

# Stage 3m bins: the analysis set only (high and medium quality).
bins_by_run_genus = defaultdict(list)
for r in tsv(S["bins"]):
    if r["kraken2_majority_genus"]:
        bins_by_run_genus[(r["run_accession"], r["kraken2_majority_genus"])].append(r)

campy_ani = defaultdict(list)
for r in tsv(S["campylobacter_bins"]):
    if r.get("best_anib"):
        campy_ani[r["run_accession"]].append(r)

jejuni = {r["run_accession"]: r for r in tsv(S["campylobacter_carriage"])}

vib_check, vib_sample = {}, {}
if os.path.exists(S["vibrio_contig_check"]):
    vib_check = {r["run"]: r for r in tsv(S["vibrio_contig_check"])}
if os.path.exists(S["vibrio_samples"]):
    vib_sample = {r["run"]: r for r in tsv(S["vibrio_samples"])}

plant_screen_rows = sum(1 for _ in tsv(S["plant_screen"])) if os.path.exists(S["plant_screen"]) else 0

VF_DBS = tuple(S["vf_databases"])
SPECIES_RE = re.compile(r"\[([A-Z][a-z]+ [a-z]+)[^\]]*\]")


def vf_taxon(db, stitle):
    """Reference organism a virulence-gene hit came from -> target taxon, or None."""
    if db == "ecoli_vf":
        sp, genus = "Escherichia coli", "Escherichia"
    else:
        m = SPECIES_RE.findall(stitle)
        if m:
            sp = m[-1]
        else:
            t = re.sub(r"^\w+~~~\S+~~~\S+~~~\s*", "", stitle).split()
            sp = " ".join(t[:2]) if len(t) >= 2 else ""
        genus = sp.split(" ")[0] if sp else ""
    if sp in TARGETS and TARGETS[sp][0] == "S":
        return sp, genus
    if genus in TARGETS and TARGETS[genus][0] == "G":
        return None, genus
    return None, None


def gene_name(template):
    template = template.strip()
    return template.split("~~~")[1] if "~~~" in template else template.split()[0]


vf_contig = defaultdict(lambda: defaultdict(set))
vf_reads = defaultdict(lambda: defaultdict(set))
for run in runs:
    for db in VF_DBS:
        hits = S["vf_contig_hits"].format(run=run, db=db)
        if os.path.exists(hits):
            with gzip.open(hits, "rt") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 13:
                        continue
                    slen = int(f[5])
                    if float(f[2]) < S["vf_min_identity"] or not slen \
                            or int(f[3]) / slen < S["vf_min_ref_coverage"]:
                        continue
                    sp, genus = vf_taxon(db, f[12])
                    g = gene_name(f[12])
                    for t in (sp, genus):
                        if t:
                            vf_contig[run][t].add(g)
        res = S["vf_read_hits"].format(run=run, db=db)
        if os.path.exists(res):
            for r in tsv(res):
                try:
                    if float(r["Template_Identity"]) < S["kma_min_identity"] \
                            or float(r["Template_Coverage"]) < S["kma_min_coverage"]:
                        continue
                except ValueError:
                    continue
                sp, genus = vf_taxon(db, r["#Template"])
                g = gene_name(r["#Template"])
                for t in (sp, genus):
                    if t:
                        vf_reads[run][t].add(g)

phi_meta = {r["protein_id"]: r for r in tsv(S["phibase_meta"])}
phi_hits = defaultdict(lambda: defaultdict(int))
for run in runs:
    g = S["phibase_hits"].format(run=run)
    if not os.path.exists(g):
        continue
    with gzip.open(g, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 12 or float(f[2]) < S["phibase_min_identity"] \
                    or int(f[3]) < S["phibase_min_length_aa"]:
                continue
            meta = phi_meta.get(f[1].split("#")[0])
            if not meta or meta["host_type"] not in ("animal", "both"):
                continue
            for sp in meta["pathogen_species"].split("__"):
                sp = sp.strip()
                genus = sp.split(" ")[0]
                if sp in TARGETS and TARGETS[sp][0] == "S":
                    phi_hits[run][sp] += 1
                if genus in TARGETS and TARGETS[genus][0] == "G":
                    phi_hits[run][genus] += 1

COLS = [
    "host_group", "sample_id", "run_accession", "country", "year", "sample_type",
    "taxon", "rank", "why_on_list", "evidence_types",
    "reads_kraken2_clade_reads", "reads_share_of_bacterial_reads", "bracken_species_est_reads",
    "contigs_kraken2_clade_contigs", "contigs_clade_bp",
    "bins_n", "bin_ids", "bin_best_checkm2_completeness", "bin_best_checkm2_contamination",
    "bin_best_mean_depth", "bin_ani_reference", "bin_ani", "bin_ani_aligned_fraction",
    "bin_ani_method", "bin_species_call", "bin_closest_named_species", "bin_closest_named_species_ani",
    "vf_contig_genes_n", "vf_contig_key_markers", "vf_contig_gene_examples",
    "vf_reads_genes_n", "phibase_animal_gene_hits",
    "blank2_reads", "blank3_reads", "blank2_contigs", "blank3_contigs",
    "in_blank", "blank_assessment", "max_blank_to_sample_read_ratio", "notes",
]

HOSTS = S["host_labels"]
BLANK2, BLANK3 = S["blank2_run"], S["blank3_run"]

rows = []
for run in runs:
    s = samples[run]
    blank = BLANKS.get(run)
    taxa = set(reads_hits.get(run, {})) | set(contig_hits.get(run, {})) | set(vf_contig[run]) \
        | set(vf_reads[run]) | set(phi_hits[run]) | set(bracken_species[run])
    for _rn, genus in list(bins_by_run_genus):
        if _rn == run and genus in TARGETS:
            taxa.add(genus)
    for taxon in sorted(taxa):
        rank, note = TARGETS[taxon]
        rd = reads_hits.get(run, {}).get(taxon, 0)
        ct = contig_hits.get(run, {}).get(taxon, 0)
        cbp = contig_bp.get(run, {}).get(taxon, 0)
        brk = bracken_species[run].get(taxon, "")
        bins = bins_by_run_genus.get((run, taxon), []) if rank == "G" else []
        vfc = sorted(vf_contig[run].get(taxon, ()))
        vfr = sorted(vf_reads[run].get(taxon, ()))
        phi = phi_hits[run].get(taxon, 0)

        ev = []
        if rd:
            ev.append("reads")
        if ct:
            ev.append("contigs")
        if bins:
            ev.append("bin")
        if vfc:
            ev.append("virulence genes (contigs)")
        if vfr:
            ev.append("virulence genes (reads)")
        if phi:
            ev.append("PHI-base animal-host genes")
        if not ev:
            continue

        best = max(bins, key=lambda b: float(b["checkm2_completeness"] or 0)) if bins else None
        ani_ref = ani = ani_af = ani_method = sp_call = named_sp = named_ani = ""
        notes = []
        if taxon == "Campylobacter":
            cand = campy_ani.get(run, [])
            if cand:
                a = max(cand, key=lambda x: float(x["best_anib"]))
                sp_call = a.get("species_call", "")
                ani_ref = a.get("best_anib_hit", "")
                ani = a.get("best_anib", "")
                ani_af = a.get("best_anib_aligned_fraction", "")
                ani_method = "ANIb vs Campylobacter references (Stage 3h)"
                notes.append(f"ANI is for Stage 3h bin {a['bin']} (completeness "
                             f"{a['checkm2_completeness']}, depth {a['mean_depth']}); Stage 3h used its own "
                             "binning run, so its bin numbers do not match the Stage 3m bin_ids column")
                named_sp = a.get("best_named_species", "")
                named_ani = a.get("best_named_species_anib", "")
        if taxon in ("Vibrio", "Vibrio cholerae") and run in vib_check:
            v = vib_check[run]
            ani_ref = f"{v['nearest_reference_species']} ({v['nearest_reference_accession']})"
            ani = v["ANI_pct"]
            ani_method = v["ani_method"] + " on Vibrionaceae contigs (Stage 3n)"
            sp_call = v["bin_or_genome_recovered"]
            notes.append(f"Stage 3n Vibrionaceae contig check: {v['vibrionaceae_contigs']} contigs, "
                         f"{v['vibrionaceae_bp']} bp, mean depth {v['vibrionaceae_mean_depth']}")
        if taxon == "Vibrio anguillarum":
            notes.append("Stage 3n: the Kraken2 'Vibrio anguillarum' contig label in these samples is an "
                         "arthropod 18S/28S rDNA artefact, not a Vibrio")
        if bins and not ani:
            notes.append("bin assigned by Kraken2 majority genus only; no ANI run for this genus")

        b2 = reads_hits.get(BLANK2, {}).get(taxon, 0)
        b3 = reads_hits.get(BLANK3, {}).get(taxon, 0)
        b2c = contig_hits.get(BLANK2, {}).get(taxon, 0)
        b3c = contig_hits.get(BLANK3, {}).get(taxon, 0)
        bt_blk2 = reads_total.get(BLANK2, 0) or 1
        bt_blk3 = reads_total.get(BLANK3, 0) or 1
        share = rd / reads_total.get(run, 1) if reads_total.get(run) else 0
        ratio = ""
        if share and not blank:
            r2 = (b2 / bt_blk2) / share if share else 0
            r3 = (b3 / bt_blk3) / share if share else 0
            ratio = f"{max(r2, r3):.3g}"
        in_blank = "this sample IS a blank" if blank else ("yes" if (b2 or b3 or b2c or b3c) else "no")
        if blank:
            assess = "this sample IS a blank extraction control"
        elif not (b2 or b3 or b2c or b3c):
            assess = "not in either blank"
        elif ratio and float(ratio) >= 1:
            assess = "blank share >= sample share: treat as contamination or index noise"
        elif max(b2, b3) <= 10 and not (b2c or b3c):
            assess = "trace in blanks (<= 10 reads, no contig)"
        else:
            assess = "present in a blank"

        if taxon in ("Campylobacter", "Campylobacter jejuni") and run in jejuni:
            j = jejuni[run]
            notes.append("Stage 3k C. jejuni read mapping: carriage call "
                         + ("yes" if j["carries_c_jejuni_mapq10"] == "1" else "no")
                         + f", NCTC 11168 breadth {j['breadth_1x_id90_pct_mapq10']}%")
        if taxon.startswith("Vibrio") and run in vib_sample:
            v = vib_sample[run]
            notes.append(f"Stage 3n: ctxA/ctxB/tcpA contig hits {v['ctxA_ctxB_tcpA_contig_hits']}, "
                         f"read templates {v['ctxA_ctxB_tcpA_read_templates']}")
        if rd and not ct and not bins and not vfc:
            notes.append("reads-only: Kraken2 read assignment, not confirmed by assembly")
        if vfc and taxon not in ("Escherichia", "Escherichia coli"):
            notes.append("virulence-gene hits name the reference organism the gene came from, "
                         "not necessarily the organism present")

        markers = sorted({f"{g} ({KEY_MARKERS[g]})" for g in vfc if g in KEY_MARKERS})
        rows.append({
            "host_group": HOSTS.get(s["host"], s["host"]),
            "sample_id": s["sample_id"], "run_accession": run, "country": s["country"],
            "year": s["year"], "sample_type": "blank extraction control" if blank else "faecal sample",
            "taxon": taxon, "rank": "genus" if rank == "G" else "species", "why_on_list": note,
            "evidence_types": "; ".join(ev),
            "reads_kraken2_clade_reads": rd,
            "reads_share_of_bacterial_reads": f"{share:.3g}" if share else "0",
            "bracken_species_est_reads": brk,
            "contigs_kraken2_clade_contigs": ct, "contigs_clade_bp": cbp,
            "bins_n": len(bins), "bin_ids": ";".join(f"{run}_{b['bin']}" for b in bins),
            "bin_best_checkm2_completeness": best["checkm2_completeness"] if best else "",
            "bin_best_checkm2_contamination": best["checkm2_contamination"] if best else "",
            "bin_best_mean_depth": best["mean_depth"] if best else "",
            "bin_ani_reference": ani_ref, "bin_ani": ani, "bin_ani_aligned_fraction": ani_af,
            "bin_ani_method": ani_method, "bin_species_call": sp_call,
            "bin_closest_named_species": named_sp, "bin_closest_named_species_ani": named_ani,
            "vf_contig_genes_n": len(vfc),
            "vf_contig_key_markers": "; ".join(markers),
            "vf_contig_gene_examples": ";".join(vfc[:12]),
            "vf_reads_genes_n": len(vfr), "phibase_animal_gene_hits": phi,
            "blank2_reads": b2, "blank3_reads": b3,
            "blank2_contigs": b2c, "blank3_contigs": b3c,
            "in_blank": in_blank, "blank_assessment": assess,
            "max_blank_to_sample_read_ratio": ratio,
            "notes": "; ".join(notes),
        })

order = {h: i for i, h in enumerate(S["host_order"])}
rows.sort(key=lambda r: (order.get(r["host_group"], 9), r["sample_id"], r["taxon"]))

os.makedirs(os.path.dirname(os.path.abspath(OUT)), exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, COLS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

print(f"{len(rows)} rows, {len({r['taxon'] for r in rows})} taxa, "
      f"{len({r['run_accession'] for r in rows})} runs -> {OUT}")
print("reads reports:", len(reads_hits), "contig reports:", len(contig_hits),
      "plant-screen rows:", plant_screen_rows)
