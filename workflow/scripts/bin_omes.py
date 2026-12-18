"""Bin resistome and virulome: one row per Stage 3m refined bin, and a per-host-group summary.

Joins, through the contig each gene sits on:
- the curated resistance layer (results/resistome_curated/hits.tsv, contig route; categories from
  config/megares_curation.tsv): headline acquired genes with the `native_on_mobile_element` mark, acquired genes left out
  of the headline (single-database MEGARes groups), intrinsic and species-intrinsic genes, and their classes;
- the Stage 3f host lens: per-lens diagnostic hits under the lens's own filter (`lens_filter`), the VFDB / Victors /
  E. coli set hits, distinct genes and the bin flags (virulence_lens_by_bin.tsv, virulence_lens_contigs.tsv);
- geNomad plasmid / virus calls of the contigs carrying those genes, from the Stage 3c assembly the bins were built on
  (the same call rule as the Stage 3c tables: chromosome unless the contig is in geNomad's plasmid or virus summary);
- the bin's host, sample, Kraken2 majority genus, CheckM2 completeness and contamination, quality class, size and depth.

Genes are counted as gene units (a ResFinder gene and the MEGARes group it maps to are one gene, `gene_unit`); they are
shown by their ResFinder name where ResFinder hit them, else by their MEGARes group.

Every resistance contig is checked against the binned assembly: its Stage 3c contig length must equal the length of the
contig of the same name in the assembly's Kraken2 table, otherwise the run stops (the bins and the gene calls must come
from the same MEGAHIT run).

Bacteria-only pass: with a contig domain label file (results/contig_domain) instead of `none`, every contig
Kraken2 labelled eukaryotic, archaeal or viral leaves its bin for the purpose of these counts, so the bin's
contigs, bases, plasmid and virus contigs, resistance and virulence genes are those of the kept contigs only.
The lens tables must come from the matching pass. `contigs` and `size_bp` are recomputed from the bin's contigs
in both passes; in the unfiltered pass the run stops if that does not reproduce the bin table exactly.
bacteria_only_merge.py puts the two passes side by side.

usage: bin_omes.py <bin table> <binning dir> <assembly dir> <curated hits> <lens by bin> <lens contigs> <settings json>
                   <runs file> <out dir> <contig domain labels | none> <stage3c hits_card_internal tables...>
"""
import csv
import glob
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import excluded_contigs  # noqa: E402

bins_table, binw, asm, cur_hits, lens_bins, lens_contigs, settings_json, runs_file, out, cd_labels = sys.argv[1:11]
s3c_tables = sys.argv[11:]
# Contigs the bacteria-only filter drops, empty in the unfiltered pass.
DROP = excluded_contigs(cd_labels) if cd_labels != "none" else {}
settings = json.loads(settings_json)
LENS_FILTER = settings["lens_filter"]
LENSES = ("human", "animal", "plant", "shared")
HOSTS = ("mallard", "blackbird", "nathusius_bat", "wood_pigeon")
csv.field_size_limit(10**9)
os.makedirs(out, exist_ok=True)
runs = [l.strip() for l in open(runs_file) if l.strip()]


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def opn(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def join(values):
    return ";".join(sorted(values))


def pct(n, d):
    return f"{100 * n / d:.1f}" if d else ""


# --- bins ----------------------------------------------------------------------

bins = {(r["run_accession"], r["bin"]): r for r in rd(bins_table)}
bin_of = {}
for run in runs:
    for fa in sorted(glob.glob(f"{binw}/runs/{run}/refined_bins/*.fa")):
        label = os.path.basename(fa)[:-3]
        with open(fa) as handle:
            for line in handle:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = label
fasta_bins = {(r, b) for (r, _c), b in bin_of.items()}
if fasta_bins != set(bins):
    sys.exit(f"refined bin FASTAs and {bins_table} disagree: {sorted(fasta_bins ^ set(bins))[:5]}")
run_host = {}
for run in runs:
    table = f"{binw}/runs/{run}/bins.tsv"
    for r in rd(table):
        run_host[run] = r["batch"]
summary = os.path.join(os.path.dirname(bins_table), "summary.tsv")
run_meta = {r["run_accession"]: r for r in rd(summary)}
for run in runs:
    run_host.setdefault(run, run_meta[run]["batch"])

# --- geNomad and contig lengths of the binned assembly ---------------------------

genomad = {}  # (run, contig) -> plasmid | virus (chromosome otherwise)
asm_len = {}
for run in runs:
    base = f"{asm}/{run}/genomad/gn"
    pref = f"{run}.contigs"
    agg = f"{base}/{pref}_aggregated_classification/{pref}_aggregated_classification.tsv"
    if not os.path.exists(agg):
        sys.exit(f"no geNomad classification for {run}: {agg}")
    for kind in ("plasmid", "virus"):
        for r in rd(f"{base}/{pref}_summary/{pref}_{kind}_summary.tsv"):
            genomad[(run, r["seq_name"])] = kind
    with opn(f"{asm}/{run}/kraken2/contigs.tsv.gz") as handle:
        for line in handle:
            f = line.split("\t")
            asm_len[(run, f[1])] = f[3]


def call(run, contig):
    return genomad.get((run, contig), "chromosome")


# --- curated resistance, contig route ------------------------------------------

s3c = {}  # (run, contig) -> (taxon, length)
for path in s3c_tables:
    for r in rd(path):
        s3c[(r["run_accession"], r["contig"])] = (r["taxon"], r["contig_length"])

RES_KINDS = ("acquired", "acquired_single_database", "intrinsic", "species_intrinsic")
res = {k: defaultdict(lambda: defaultdict(set)) for k in RES_KINDS}  # kind -> (run, contig) -> field -> set
unit_names = defaultdict(Counter)  # gene_unit -> displayed names (ResFinder first)
length_mismatch = []
for h in rd(cur_hits):
    if h["route"] != "contigs" or h["run_accession"] not in run_host:
        continue
    cat = h["curated_category"]
    if cat == "acquired":
        kind = "acquired" if h["curated_headline"] == "1" else "acquired_single_database"
    elif cat in ("intrinsic", "species_intrinsic"):
        kind = cat
    else:
        continue
    key = (h["run_accession"], h["contig"])
    if h["contig"] in DROP.get(h["run_accession"], ()):
        continue
    taxon, length = s3c.get(key, ("", ""))
    if asm_len.get(key) != length:
        length_mismatch.append((key, length, asm_len.get(key)))
    unit = h["gene_unit"]
    unit_names[unit][(0 if h["database"] == "resfinder" else 1, h["gene"])] += 1
    d = res[kind][key]
    d["genes"].add(unit)
    d["classes"].update(c for c in h["class"].split(";") if c)
    if h["native_on_mobile_element"] == "1":
        d["native_on_mobile"].add(unit)
if length_mismatch:
    sys.exit(f"{len(length_mismatch)} resistance contigs do not match the binned assembly, e.g. {length_mismatch[:3]}")
display = {u: min(c)[1] for u, c in unit_names.items()}
contig_taxon = {k: v[0] for k, v in s3c.items()}

# --- virulence -------------------------------------------------------------------

lens = {(r["run_accession"], r["bin"]): r for r in rd(lens_bins)}
vir_contigs = defaultdict(set)  # (run, bin) -> contigs carrying a lens-diagnostic PHI-base hit or a database gene
vir_genes = defaultdict(lambda: defaultdict(set))  # (run, bin) -> column -> gene names
GENE_COLS = ("phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names",
             "vfdb_genes", "victors_genes", "ecoli_vf_genes")
phibase_check = Counter()
for r in rd(lens_contigs):
    if not r["bin"] or r["run_accession"] not in run_host:
        continue
    key = (r["run_accession"], r["bin"])
    phibase_check[key] += int(r["phibase_hits"])
    for col in GENE_COLS:
        vir_genes[key][col].update(g for g in r[col].split(";") if g)
    if int(r["phibase_lens_diagnostic_hits"]) or any(r[c] for c in ("vfdb_genes", "victors_genes", "ecoli_vf_genes")):
        vir_contigs[key].add(r["contig"])
bad = [k for k in bins if phibase_check[k] != int(lens[k]["phibase_hits"])]
if bad:
    sys.exit(f"per-contig PHI-base hits do not add up to the per-bin table for {len(bad)} bins, e.g. {bad[:3]}")


def lens_hits(row, lens_name, sc=""):
    """Diagnostic hits of one lens under the filter that lens reads."""
    kind = "commensal_diagnostic" if LENS_FILTER.get(lens_name, "all") == "commensal" else "diagnostic"
    return int(row[f"{sc}{lens_name}_{kind}_hits"])


# --- per bin ---------------------------------------------------------------------

contigs_by_bin = defaultdict(set)
for (run, contig), b in bin_of.items():
    if contig in DROP.get(run, ()):
        continue
    contigs_by_bin[(run, b)].add(contig)

cols = ["host_group", "run_accession", "sample_id", "host", "bin", "kraken2_majority_genus",
        "kraken2_majority_genus_bp_share", "checkm2_completeness", "checkm2_contamination", "quality", "contigs",
        "size_bp", "mean_depth", "bin_plasmid_contigs", "bin_virus_contigs"]
cols += ["acquired_genes", "acquired_gene_list", "acquired_native_on_mobile_element", "acquired_classes",
         "acquired_contigs", "acquired_contigs_plasmid", "acquired_contigs_virus",
         "acquired_single_database_gene_list",
         "intrinsic_genes", "intrinsic_gene_list", "intrinsic_classes",
         "species_intrinsic_genes", "species_intrinsic_gene_list", "species_intrinsic_classes",
         "intrinsic_contigs", "intrinsic_contigs_plasmid", "intrinsic_contigs_virus"]
cols += [f"{l}_lens_diagnostic_hits" for l in LENSES] + [f"bacterial_{l}_lens_diagnostic_hits" for l in LENSES]
cols += ["vfdb_hits", "victors_hits", "ecoli_vf_hits", "vfdb_genes", "victors_genes", "ecoli_vf_genes",
         "phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names",
         "vfdb_gene_list", "phibase_bacterial_diagnostic_gene_list",
         "lens_flag", "lens_flag_hits", "bacterial_lens_flag", "bacterial_lens_flag_hits",
         "virulence_contigs", "virulence_contigs_plasmid", "virulence_contigs_virus",
         "acquired_and_flagged_virulence"]
rows = []
for key in sorted(bins, key=lambda k: (HOSTS.index(run_host[k[0]]), k[0], int(k[1].split(".")[1]))):
    run, b = key
    m, lv = bins[key], lens[key]
    members = contigs_by_bin[key]
    calls = Counter(call(run, c) for c in members)
    row = {"host_group": run_host[run], "run_accession": run, "sample_id": m["sample_id"], "host": m["host"],
           "bin": b, "bin_plasmid_contigs": calls["plasmid"], "bin_virus_contigs": calls["virus"]}
    for f in ("kraken2_majority_genus", "kraken2_majority_genus_bp_share", "checkm2_completeness",
              "checkm2_contamination", "quality", "mean_depth"):
        row[f] = m[f]
    # Contigs and bases of the bin, over the contigs this pass keeps. Without the filter they must be the bin
    # table's own numbers; the check is what lets the filtered pass recompute them.
    row["contigs"] = len(members)
    row["size_bp"] = sum(int(asm_len[(run, c)]) for c in members)
    if not DROP and (row["contigs"] != int(m["contigs"]) or row["size_bp"] != int(m["size_bp"])):
        sys.exit(f"{run} {b}: {row['contigs']} contigs / {row['size_bp']} bp from the bin FASTA, but "
                 f"{m['contigs']} / {m['size_bp']} in {bins_table}")

    def collect(kind):
        genes, classes, mob, contigs = set(), set(), set(), set()
        for c in members:
            d = res[kind].get((run, c))
            if d:
                genes |= d["genes"]
                classes |= d["classes"]
                mob |= d["native_on_mobile"]
                contigs.add(c)
        return genes, classes, mob, contigs

    acq, acq_cls, acq_mob, acq_ctg = collect("acquired")
    single, _c, _m, _g = collect("acquired_single_database")
    intr, intr_cls, _m, intr_ctg = collect("intrinsic")
    spec, spec_cls, _m, spec_ctg = collect("species_intrinsic")
    ictg = intr_ctg | spec_ctg
    row.update({
        "acquired_genes": len(acq), "acquired_gene_list": join(display[u] for u in acq),
        "acquired_native_on_mobile_element": join(display[u] for u in acq_mob), "acquired_classes": join(acq_cls),
        "acquired_contigs": len(acq_ctg),
        "acquired_contigs_plasmid": sum(call(run, c) == "plasmid" for c in acq_ctg),
        "acquired_contigs_virus": sum(call(run, c) == "virus" for c in acq_ctg),
        "acquired_single_database_gene_list": join(display[u] for u in single),
        "intrinsic_genes": len(intr), "intrinsic_gene_list": join(display[u] for u in intr),
        "intrinsic_classes": join(intr_cls),
        "species_intrinsic_genes": len(spec), "species_intrinsic_gene_list": join(display[u] for u in spec),
        "species_intrinsic_classes": join(spec_cls),
        "intrinsic_contigs": len(ictg),
        "intrinsic_contigs_plasmid": sum(call(run, c) == "plasmid" for c in ictg),
        "intrinsic_contigs_virus": sum(call(run, c) == "virus" for c in ictg),
    })
    for l in LENSES:
        row[f"{l}_lens_diagnostic_hits"] = lens_hits(lv, l)
        row[f"bacterial_{l}_lens_diagnostic_hits"] = lens_hits(lv, l, "bacterial_")
    for db in ("vfdb", "victors", "ecoli_vf"):
        row[f"{db}_hits"] = lv[f"{db}_hits"]
    g = vir_genes[key]
    for col in GENE_COLS:
        row[col] = len(g[col])
    row["vfdb_gene_list"] = join(g["vfdb_genes"])
    row["phibase_bacterial_diagnostic_gene_list"] = join(g["phibase_bacterial_diagnostic_gene_names"])
    for f in ("lens_flag", "lens_flag_hits", "bacterial_lens_flag", "bacterial_lens_flag_hits"):
        row[f] = lv[f]
    vc = vir_contigs[key]
    row.update({"virulence_contigs": len(vc),
                "virulence_contigs_plasmid": sum(call(run, c) == "plasmid" for c in vc),
                "virulence_contigs_virus": sum(call(run, c) == "virus" for c in vc)})
    flagged = bool(lv["lens_flag"] or lv["bacterial_lens_flag"])
    row["acquired_and_flagged_virulence"] = int(bool(acq) and flagged)
    rows.append(row)

with open(f"{out}/bin_omes.tsv", "w", newline="") as handle:
    w = csv.DictWriter(handle, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)

# --- per host group --------------------------------------------------------------
# Denominator of the binned shares: distinct contigs carrying >= 1 headline acquired gene (contig route) in the host
# group's binned runs (every non-control run of the group went through Stage 3m, bins or not).

gcols = ["host_group", "runs", "runs_with_bins", "bins", "high_quality_bins",
         "acquired_contigs", "acquired_contigs_in_any_bin", "acquired_contigs_in_any_bin_pct",
         "acquired_contigs_in_high_quality_bin", "acquired_contigs_in_high_quality_bin_pct",
         "acquired_genes", "acquired_genes_in_any_bin", "acquired_genes_in_high_quality_bin",
         "bins_with_acquired", "high_quality_bins_with_acquired",
         "acquired_taxa_bins", "acquired_taxa_unbinned_contigs",
         "flagged_virulence_bins", "bins_acquired_and_flagged_virulence", "bins_acquired_and_flagged_virulence_list"]
grows = []
for host in HOSTS:
    hruns = [r for r in runs if run_host[r] == host]
    hbins = [r for r in rows if r["host_group"] == host]
    acq_ctg = {k for k in res["acquired"] if run_host[k[0]] == host}
    in_bin = {k for k in acq_ctg if k in bin_of}
    in_hq = {k for k in in_bin if bins[(k[0], bin_of[k])]["quality"] == "high"}
    genes_of = lambda ks: set().union(*(res["acquired"][k]["genes"] for k in ks)) if ks else set()  # noqa: E731
    taxa = defaultdict(lambda: [0, set()])
    for r in hbins:
        if r["acquired_genes"]:
            t = taxa[r["kraken2_majority_genus"] or "unclassified"]
            t[0] += 1
            t[1].update(r["acquired_gene_list"].split(";"))
    unb = Counter(contig_taxon.get(k, "") or "unclassified" for k in acq_ctg - in_bin)
    both = [r for r in hbins if r["acquired_and_flagged_virulence"]]
    grows.append({
        "host_group": host, "runs": len(hruns), "runs_with_bins": len({r["run_accession"] for r in hbins}),
        "bins": len(hbins), "high_quality_bins": sum(r["quality"] == "high" for r in hbins),
        "acquired_contigs": len(acq_ctg), "acquired_contigs_in_any_bin": len(in_bin),
        "acquired_contigs_in_any_bin_pct": pct(len(in_bin), len(acq_ctg)),
        "acquired_contigs_in_high_quality_bin": len(in_hq),
        "acquired_contigs_in_high_quality_bin_pct": pct(len(in_hq), len(acq_ctg)),
        "acquired_genes": len(genes_of(acq_ctg)), "acquired_genes_in_any_bin": len(genes_of(in_bin)),
        "acquired_genes_in_high_quality_bin": len(genes_of(in_hq)),
        "bins_with_acquired": sum(1 for r in hbins if r["acquired_genes"]),
        "high_quality_bins_with_acquired": sum(1 for r in hbins if r["acquired_genes"] and r["quality"] == "high"),
        "acquired_taxa_bins": "; ".join(f"{t} ({n} bins: {','.join(sorted(g))})"
                                        for t, (n, g) in sorted(taxa.items(), key=lambda x: (-x[1][0], x[0]))),
        "acquired_taxa_unbinned_contigs": "; ".join(f"{t} ({n})" for t, n in sorted(unb.items(), key=lambda x: (-x[1], x[0]))),
        "flagged_virulence_bins": sum(1 for r in hbins if r["lens_flag"] or r["bacterial_lens_flag"]),
        "bins_acquired_and_flagged_virulence": len(both),
        "bins_acquired_and_flagged_virulence_list": "; ".join(
            f"{r['sample_id']} {r['bin']} {r['kraken2_majority_genus']} [{r['lens_flag'] or r['bacterial_lens_flag']}] "
            f"{r['acquired_gene_list']}" for r in both),
    })

with open(f"{out}/bin_omes_by_host_group.tsv", "w", newline="") as handle:
    w = csv.DictWriter(handle, gcols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(grows)

print(f"{len(rows)} bins from {len(runs)} runs -> {out}")
for g in grows:
    print(f"{g['host_group']}: {g['bins']} bins ({g['high_quality_bins']} high); acquired contigs {g['acquired_contigs']}, "
          f"in any bin {g['acquired_contigs_in_any_bin']} ({g['acquired_contigs_in_any_bin_pct']} %), in high-quality "
          f"{g['acquired_contigs_in_high_quality_bin']} ({g['acquired_contigs_in_high_quality_bin_pct']} %); "
          f"acquired + flagged virulence bins {g['bins_acquired_and_flagged_virulence']}")
