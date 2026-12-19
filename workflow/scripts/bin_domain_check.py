"""Bin domain check: one row per Stage 3m refined bin saying whether the bin is clearly bacterial, from outputs that
already exist (nothing is recomputed):
- GTDB-Tk 2.4.1 domain and classification, with the marker-set coverage (results/funcgen/gtdbtk/out);
- CheckM2 completeness / contamination, quality tier, size and Kraken2 majority genus (results/funcgen/funcgen_bins.tsv);
- the Stage 3c Kraken2 label of every bin contig (`<assembly>/<run>/kraken2/contigs.tsv.gz`, lineage from the run's
  report), counted by domain and, for eukaryotic contigs, by eukaryotic group;
- mitochondrial and plastid genome marker genes among the bin's eggNOG annotations (results/funcgen/eggnog), and the
  bin's genes whose eggNOG annotation level is eukaryotic (with the most common eukaryotic level).

usage: bin_domain_check.py <funcgen bins> <binning dir> <assembly dir> <gtdbtk out dir> <eggnog annotations>
                           <settings json> <out table>
"""
import csv
import glob
import gzip
import json
import os
import re
import sys
from collections import Counter, defaultdict

fg_bins, binw, asm, gtdb_dir, eggnog, settings_json, out = sys.argv[1:8]
S = json.loads(settings_json)
EUK_MIN = float(S["eukaryotic_contig_share_min"])
# CSC: a bin is flagged only when its eggNOG eukaryotic gene share also reaches this (0 = off, the first manuscript rule)
EGG_MIN = float(S.get("eukaryotic_gene_share_min", 0.0))
MITO = re.compile(S["mitochondrial_genes"], re.I)
PLASTID = re.compile(S["plastid_genes"], re.I)


def rd(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


bins = rd(fg_bins)
runs = sorted({r["run_accession"] for r in bins})

# --- contig membership -------------------------------------------------------------
bin_of = {}
for run in runs:
    for fa in sorted(glob.glob(f"{binw}/runs/{run}/refined_bins/*.fa")):
        label = os.path.basename(fa)[:-3]
        with open(fa) as handle:
            for line in handle:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = f"{run}__{label}"
if {b for b in bin_of.values()} != {r["bin_id"] for r in bins}:
    sys.exit("refined bin FASTAs and the funcgen bin table disagree")

# --- Kraken2 contig labels: domain and eukaryotic group from the report tree ------
DOMAINS = ("Bacteria", "Archaea", "Eukaryota", "Viruses")
contig_label = {}  # (run, contig) -> (domain, eukaryotic group, length)
for run in runs:
    lineage, stack = {}, []
    with open(f"{asm}/{run}/kraken2/report.txt") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            names = [n for _rank, n in stack]
            dom = next((d for d in DOMAINS if d in names), "other")
            group = ""
            if dom == "Eukaryota":
                # Kingdom (Metazoa, Fungi, Viridiplantae), else the first named rank below Eukaryota.
                kingdoms = [n for rank, n in stack if rank == "K"]
                below = names[names.index("Eukaryota") + 1:]
                group = kingdoms[0] if kingdoms else (below[0] if below else "Eukaryota")
            lineage[f[4]] = (dom, group)
    with gzip.open(f"{asm}/{run}/kraken2/contigs.tsv.gz", "rt") as handle:
        for line in handle:
            f = line.split("\t")
            if (run, f[1]) not in bin_of:
                continue
            m = re.search(r"taxid (\d+)\)", f[2])
            dom, group = ("unclassified", "") if f[0] == "U" or not m else lineage.get(m.group(1), ("other", ""))
            contig_label[(run, f[1])] = (dom, group, int(f[3]))
missing = set(bin_of) - set(contig_label)
if missing:
    sys.exit(f"{len(missing)} bin contigs have no Kraken2 label, e.g. {sorted(missing)[:3]}")

per_bin = defaultdict(lambda: {"n": Counter(), "bp": Counter(), "euk": Counter()})
for key, b in bin_of.items():
    dom, group, length = contig_label[key]
    per_bin[b]["n"][dom] += 1
    per_bin[b]["bp"][dom] += length
    if group:
        per_bin[b]["euk"][group] += 1

# --- GTDB-Tk marker coverage --------------------------------------------------------
gtdb = {}
for marker_set in ("bac120", "ar53"):
    path = f"{gtdb_dir}/gtdbtk.{marker_set}.summary.tsv"
    if os.path.exists(path):
        for r in rd(path):
            gtdb[r["user_genome"]] = {"gtdb_marker_set": marker_set, "gtdb_msa_percent": r["msa_percent"]}
markers = {}
for marker_set, total in (("bac120", 120), ("ar53", 53)):
    for r in rd(f"{gtdb_dir}/identify/gtdbtk.{marker_set}.markers_summary.tsv"):
        markers.setdefault(r["name"], {})[marker_set] = f"{r['number_unique_genes']}/{total}"

# --- organelle marker genes (eggNOG, eukaryotic annotation level only) -------------
organelle = defaultdict(lambda: {"mito": [], "plastid": [], "contigs": set()})
egg_genes, egg_euk = Counter(), defaultdict(Counter)
with open(eggnog) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        name, ogs, level = f[8], f[4], f[5]
        run, label, gene = f[0].split("__", 2)
        b = f"{run}__{label}"
        egg_genes[b] += 1
        # Eukaryotic annotation level: the OG list (root first) reaches 2759|Eukaryota at or before max_annot_lvl.
        levels = [og.split("@", 1)[1] for og in ogs.split(",") if "@" in og]
        if "2759|Eukaryota" not in levels or level not in levels[levels.index("2759|Eukaryota"):]:
            continue
        egg_euk[b][level.split("|")[1]] += 1
        kind = "mito" if MITO.fullmatch(name) else "plastid" if PLASTID.fullmatch(name) else None
        if kind is None:
            continue
        organelle[b][kind].append(f"{name}({level.split('|')[1]})")
        organelle[b]["contigs"].add((run, gene.rsplit("_", 1)[0]))

# --- per bin ------------------------------------------------------------------------
cols = ["bin_id", "host_group", "run_accession", "sample_id", "bin", "quality", "checkm2_completeness",
        "checkm2_contamination", "size_bp", "contigs", "gtdb_domain", "gtdb_classification", "gtdb_genus",
        "gtdb_marker_set", "gtdb_msa_percent", "gtdb_bac120_markers", "gtdb_ar53_markers", "kraken2_majority_genus",
        "kraken2_majority_genus_bp_share", "kraken2_majority_domain", "kraken2_majority_domain_bp_share",
        "kraken2_classified_majority_domain", "kraken2_classified_majority_domain_bp_share",
        "contigs_bacteria", "contigs_archaea", "contigs_eukaryota", "contigs_viruses", "contigs_other",
        "contigs_unclassified", "eukaryotic_contig_share", "eukaryotic_bp_share", "eukaryotic_flag",
        "eukaryotic_groups", "mitochondrial_markers", "mitochondrial_marker_list", "plastid_markers",
        "plastid_marker_list", "organelle_marker_contigs_kraken2", "eggnog_genes", "eggnog_eukaryotic_level_genes",
        "eggnog_eukaryotic_level_share", "eggnog_top_eukaryotic_levels", "domain_call", "domain_call_reasons"]
rows = []
for r in bins:
    b = r["bin_id"]
    pb = per_bin[b]
    n_total = sum(pb["n"].values())
    bp_total = sum(pb["bp"].values())
    dom, dom_bp = pb["bp"].most_common(1)[0]
    classified = Counter({k: v for k, v in pb["bp"].items() if k != "unclassified"})
    cdom, cdom_bp = classified.most_common(1)[0] if classified else ("", 0)
    euk_share = pb["n"]["Eukaryota"] / n_total
    mk = markers.get(b, {})
    org = organelle[b]
    # not_bacterial: the bin itself is placed outside Bacteria (GTDB) or its classified bp are mostly non-bacterial
    # (Kraken2); bacterial_with_eukaryotic_contigs: a bacterial bin carrying eukaryotic contigs (share at or above
    # the threshold) or organelle marker genes.
    core, extra = [], []
    if r["gtdb_domain"] != "Bacteria":
        core.append(f"gtdb_domain={r['gtdb_domain'] or 'unclassified'}")
    if cdom and cdom != "Bacteria":
        core.append(f"kraken2_classified_majority={cdom}")
    egg_n, egg_e = egg_genes[b], sum(egg_euk[b].values())
    euk_hit = euk_share >= EUK_MIN and (egg_e / egg_n if egg_n else 1.0) >= EGG_MIN
    if euk_hit:
        extra.append(f"eukaryotic_contigs={euk_share:.2f}")
    if org["mito"] or org["plastid"]:
        extra.append("organelle_markers")
    call = "not_bacterial" if core else "bacterial_with_eukaryotic_contigs" if extra else "bacterial"
    egg_n, egg_e = egg_genes[b], sum(egg_euk[b].values())
    row = {c: r.get(c, "") for c in cols}
    row.update({
        "gtdb_marker_set": gtdb.get(b, {}).get("gtdb_marker_set", ""),
        "gtdb_msa_percent": gtdb.get(b, {}).get("gtdb_msa_percent", ""),
        "gtdb_bac120_markers": mk.get("bac120", ""), "gtdb_ar53_markers": mk.get("ar53", ""),
        "kraken2_majority_domain": dom, "kraken2_majority_domain_bp_share": f"{dom_bp / bp_total:.3f}",
        "kraken2_classified_majority_domain": cdom,
        "kraken2_classified_majority_domain_bp_share": f"{cdom_bp / sum(classified.values()):.3f}" if classified else "",
        "contigs_bacteria": pb["n"]["Bacteria"], "contigs_archaea": pb["n"]["Archaea"],
        "contigs_eukaryota": pb["n"]["Eukaryota"], "contigs_viruses": pb["n"]["Viruses"],
        "contigs_other": pb["n"]["other"], "contigs_unclassified": pb["n"]["unclassified"],
        "eukaryotic_contig_share": f"{euk_share:.3f}",
        "eukaryotic_bp_share": f"{pb['bp']['Eukaryota'] / bp_total:.3f}", "eukaryotic_flag": "yes" if euk_hit else "no",
        "eukaryotic_groups": ",".join(f"{g}:{n}" for g, n in pb["euk"].most_common()),
        "mitochondrial_markers": len(org["mito"]), "mitochondrial_marker_list": ",".join(sorted(org["mito"])),
        "plastid_markers": len(org["plastid"]), "plastid_marker_list": ",".join(sorted(org["plastid"])),
        "organelle_marker_contigs_kraken2": ",".join(
            f"{d}:{n}" for d, n in Counter(contig_label[c][0] for c in sorted(org["contigs"])).most_common()),
        "eggnog_genes": egg_n, "eggnog_eukaryotic_level_genes": egg_e,
        "eggnog_eukaryotic_level_share": f"{egg_e / egg_n:.3f}" if egg_n else "",
        "eggnog_top_eukaryotic_levels": ",".join(f"{lv}:{n}" for lv, n in egg_euk[b].most_common(3)),
        "domain_call": call, "domain_call_reasons": ";".join(core + extra),
    })
    rows.append(row)

with open(out, "w", newline="") as handle:
    w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
