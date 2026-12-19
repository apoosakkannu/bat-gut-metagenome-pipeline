"""Negative-depth audit: which existing tables read the jgi_summarize contig depths, and did the negative ones matter.

usage: python -I negative_depth_audit.py <repo> <out dir>

Read-only. Nothing is recomputed from reads: every check re-reads tables that already exist.

jgi_summarize_bam_contig_depths (Stage 3m `depth.txt`) writes a negative totalAvgDepth (about -1e9, variance about
1e18) for 3-4 contigs per animal run. For every consumer of a contig or bin depth the script lists

- the depth source it uses: `jgi` (Stage 3m depth.txt) or `samtools` (Stage 3c `map/coverage.tsv.gz` meandepth, an
  independent computation on the same BAM) or `reads` (KMA / read mapping, no contig depth at all);
- how many negative-depth contigs entered it;
- whether any reported value changes when they are left out, and by how much. For jgi consumers the value is
  recomputed without them; for samtools consumers the value they used is the contig's samtools meandepth, so the
  audit reports that value and the contribution those contigs make to the depth-weighted sums.

Outputs: negative_depth_audit.tsv (one row per consumer), negative_depth_contigs.tsv (one row per negative contig).
"""
import collections
import csv
import glob
import gzip
import os
import sys

REPO, OUT = sys.argv[1], sys.argv[2]
R = f"{REPO}/results"
BIN_RUNS_DIR = f"{R}/stage3m_binning/runs"
ASM = "/home/resi/workspace/.resi/work/birds-bat-s3c-1117/out"
csv.field_size_limit(1 << 30)


def tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as h:
        yield from csv.DictReader(h, delimiter="\t")


runs = sorted(os.listdir(BIN_RUNS_DIR))
assert len(runs) == 60, len(runs)

# ---------- 1. jgi depths: the negative contigs, and every depth for the bin recomputations
jgi = {}       # (run, contig) -> (length, depth)
neg = {}       # (run, contig) -> (length, depth)
for run in runs:
    for r in tsv(f"{BIN_RUNS_DIR}/{run}/depth.txt"):
        L, d = int(r["contigLen"]), float(r["totalAvgDepth"])
        jgi[(run, r["contigName"])] = (L, d)
        if d < 0:
            neg[(run, r["contigName"])] = (L, d)
neg_runs = collections.Counter(r for r, _ in neg)
assert len(neg_runs) == 60

# ---------- 2. samtools meandepth of the same contigs, and any negative samtools depth anywhere
sam = {}
sam_negative_anywhere = 0
sam_rows = 0
for run in runs:
    for r in tsv(f"{ASM}/{run}/map/coverage.tsv.gz"):
        sam_rows += 1
        d = float(r["meandepth"])
        if d < 0:
            sam_negative_anywhere += 1
        if (run, r["#rname"]) in neg:
            sam[(run, r["#rname"])] = (d, float(r["coverage"]), int(r["numreads"]))
assert set(sam) == set(neg), "a negative-jgi contig has no samtools coverage row"

# ---------- 3. refined bins (the analysis bins and every bin-depth consumer) and standalone MetaBAT2 bins
bin_of = {}
for fa in glob.glob(f"{BIN_RUNS_DIR}/*/refined_bins/*.fa"):
    run = fa.split("/")[-3]
    label = os.path.basename(fa)[:-3]
    with open(fa) as h:
        for line in h:
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = label
mb2_of = {}
for fa in glob.glob(f"{BIN_RUNS_DIR}/*/metabat2/*.fa"):
    run = fa.split("/")[-3]
    with open(fa) as h:
        for line in h:
            if line.startswith(">"):
                mb2_of[(run, line[1:].split()[0])] = os.path.basename(fa)[:-3]
binner_inputs = {}  # contigs placed in any MaxBin2 or CONCOCT bin (their abundance input is not kept)
for fa in glob.glob(f"{BIN_RUNS_DIR}/*/maxbin2/*.fasta") + glob.glob(f"{BIN_RUNS_DIR}/*/concoct/bins/*.fa"):
    run = fa.split("/")[-3] if "/maxbin2/" in fa else fa.split("/")[-4]
    with open(fa) as h:
        for line in h:
            if line.startswith(">"):
                binner_inputs[(run, line[1:].split()[0])] = 1

# bin mean depth: published value vs recomputation from depth.txt with the negative contigs left out
bins_rows = list(tsv(f"{R}/stage3m_binning/all/bins.tsv"))
members = collections.defaultdict(list)
for (run, c), b in bin_of.items():
    members[(run, b)].append(c)
bin_changes, bins_with_neg, max_bin_delta = 0, 0, 0.0
luhanka = None
for b in bins_rows:
    cs = members[(b["run_accession"], b["bin"])]
    assert cs, f"no FASTA for {b['run_accession']} {b['bin']}"
    keep = [c for c in cs if jgi[(b["run_accession"], c)][1] >= 0]
    if len(keep) != len(cs):
        bins_with_neg += 1
    size = sum(jgi[(b["run_accession"], c)][0] for c in keep)
    md = sum(jgi[(b["run_accession"], c)][0] * jgi[(b["run_accession"], c)][1] for c in keep) / size
    if f"{md:.2f}" != b["mean_depth"]:
        bin_changes += 1
    max_bin_delta = max(max_bin_delta, abs(md - float(b["mean_depth"])))
    if b["run_accession"] == "SRR31861009" and b["bin"] == "bin.16":
        luhanka = (b["mean_depth"], f"{md:.2f}", len(cs), len(cs) - len(keep))
negative_bin_depths = sum(float(b["mean_depth"]) < 0 for b in bins_rows)

# ---------- 4. gene-carrying contig sets of the samtools consumers
fn_contigs = {}  # (run, contig) -> genes  (contig_function_annotation: S5e/S5f, S10c/e/f/g, function_b_clean_density)
for r in tsv(f"{R}/contig_function/contig_genes.tsv.gz"):
    k = (r["run_accession"], r["contig"])
    fn_contigs[k] = fn_contigs.get(k, 0) + 1
kept_contigs = set(fn_contigs)  # contigs with >= 1 gene; the kept set itself is >= 1.5 kb bacteria + unclassified

res_contigs = collections.defaultdict(set)  # database -> {(run, contig)} from Stage 3c hits (gene and contig depth)
for p in glob.glob(f"{R}/stage3c_assembly_*/hits.tsv"):
    for r in tsv(p):
        if r["run_accession"] in neg_runs:
            res_contigs[r["database"]].add((r["run_accession"], r["contig"]))
res_all = set().union(*res_contigs.values())

vf_contigs = set()
for r in tsv(f"{R}/stage3f_virulence_lens/virulence_lens_contigs.tsv"):
    if any(r[c] for c in ("vfdb_genes", "victors_genes", "ecoli_vf_genes", "phibase_hits") if r.get(c) not in ("", "0", None)):
        vf_contigs.add((r["run_accession"], r["contig"]))

s6_contigs = set()
for r in tsv(f"{REPO}/supplement/S6a_gene_calls_by_sample.tsv"):
    for c in (r["contig_list"] or "").split(";"):
        if c:
            s6_contigs.add((r["run_accession"], c))

s7f = {(r["run_accession"], r["contig"]): r["mean_depth"] for r in tsv(f"{REPO}/supplement/S7f_plant_taxa_contigs.tsv")}

# ---------- 5. tables that carry the jgi contig depth as a column
blank = {}
for r in tsv(f"{R}/blank_similar_contigs/contig_table.tsv.gz"):
    blank[(r["run_accession"], r["contig"])] = r
blank_neg = [k for k, r in blank.items() if r["depth"] not in ("", "NA") and float(r["depth"]) < 0]
blank_neg_flagged = [k for k in blank_neg if blank[k]["blank_similar"] in ("yes", "True", "1")]
assert set(blank_neg) <= set(neg)

dg = list(tsv(f"{REPO}/docs/contig_rules/density_grade_contigs.tsv"))
dg_neg = [r for r in dg if r["depth"] not in ("", "NA") and float(r["depth"]) < 0]
trace = list(tsv(f"{REPO}/docs/mallard_intrinsic_drop_trace/mallard_intrinsic_drop_trace.tsv"))
trace_neg = [r for r in trace if r["depth"] not in ("", "NA") and float(r["depth"]) < 0]
trace_depths = [float(r["depth"]) for r in trace if r["depth"] not in ("", "NA")]
oqx = {k: blank[k]["depth"] for k in [("SRR31860991", "k141_356525"), ("SRR31861002", "k141_31384")]}
dq = list(tsv(f"{REPO}/docs/taxonomy_b_clean_density/depth_quality.tsv"))

# ---------- 6. contribution of the negative contigs to the samtools depth-weighted function sums
fn_neg = [k for k in neg if k in kept_contigs]
tot_w = collections.Counter()
neg_w = collections.Counter()
for k, n in fn_contigs.items():
    pass  # depths of all gene contigs are needed only for runs that have a negative gene contig
need_runs = {r for r, _ in fn_neg}
all_depth = {}
for run in need_runs:
    for r in tsv(f"{ASM}/{run}/map/coverage.tsv.gz"):
        all_depth[(run, r["#rname"])] = float(r["meandepth"])
for k, n in fn_contigs.items():
    if k[0] in need_runs:
        tot_w[k[0]] += n * all_depth[k]
        if k in neg:
            neg_w[k[0]] += n * all_depth[k]
fn_share = max((neg_w[r] / tot_w[r] for r in need_runs), default=0.0)

# ---------- per-contig table
with open(f"{OUT}/negative_depth_contigs.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t", lineterminator="\n")
    w.writerow(["run_accession", "contig", "contig_bp", "jgi_total_avg_depth", "samtools_meandepth",
                "samtools_coverage_pct", "samtools_numreads", "length_tier", "in_refined_bin", "in_metabat2_bin",
                "in_maxbin2_or_concoct_bin", "in_blank_contig_table", "blank_similar", "function_genes",
                "resistome_hit_databases", "virulence_hit", "in_s6a_contig_list", "in_s7f_plant_contigs"])
    for k in sorted(neg):
        L, d = neg[k]
        sd, cov, nr = sam[k]
        w.writerow([k[0], k[1], L, f"{d:.6g}", f"{sd:.4f}", f"{cov:.2f}", nr, "primary" if L >= 1500 else "short",
                    bin_of.get(k, ""), mb2_of.get(k, ""), "yes" if k in binner_inputs else "no",
                    "yes" if k in blank else "no", blank[k]["blank_similar"] if k in blank else "",
                    fn_contigs.get(k, 0), ";".join(sorted(db for db, s in res_contigs.items() if k in s)),
                    "yes" if k in vf_contigs else "no", "yes" if k in s6_contigs else "no",
                    "yes" if k in s7f else "no"])

# ---------- per-consumer table
n_neg, n_primary = len(neg), sum(L >= 1500 for L, _ in neg.values())
bp_neg = sum(L for L, _ in neg.values())
fn_neg_genes = sum(fn_contigs[k] for k in fn_neg)
res_neg = [k for k in neg if k in res_all]
vf_neg = [k for k in neg if k in vf_contigs]
rows = []


def add(consumer, scripts, tables, source, entered, changes, size, note):
    rows.append({"consumer": consumer, "scripts": scripts, "tables": tables, "depth_source": source,
                 "negative_depth_contigs_entered": entered, "reported_value_changes_without_them": changes,
                 "size_of_change": size, "note": note})


add("Stage 3m depth files (the source)", "workflow/rules/binning.smk (jgi_summarize_bam_contig_depths)",
    "results/stage3m_binning/runs/<run>/depth.txt", "jgi", n_neg, "n/a", "n/a",
    f"{n_neg} contigs with a negative totalAvgDepth in all 60 runs ({min(neg_runs.values())}-{max(neg_runs.values())} "
    f"per run), {bp_neg:,} bp; {n_primary} are >= 1.5 kb. The samtools meandepth of the same {n_neg} contigs is "
    f"{min(v[0] for v in sam.values()):.2f}-{max(v[0] for v in sam.values()):.2f} (never negative); "
    f"{sam_negative_anywhere} negative meandepth in all {sam_rows:,} samtools rows")
add("Binning inputs (MetaBAT2, MaxBin2, CONCOCT, metaWRAP refinement)",
    "workflow/scripts/binning_contigs.py; workflow/rules/binning.smk; workflow/rules/metabat2_bins.smk",
    "results/stage3m_binning/runs/<run>/{metabat2,maxbin2,concoct,refined_bins}", "jgi",
    sum(k in binner_inputs for k in neg) + sum(k in bin_of for k in neg) + sum(k in mb2_of for k in neg), "no",
    "none",
    f"binning_contigs.py drops contigs with a negative depth before MaxBin2/CONCOCT and MetaBAT2 skips them: "
    f"{sum(k in binner_inputs for k in neg)} in a MaxBin2 or CONCOCT bin, {sum(k in mb2_of for k in neg)} in a "
    f"MetaBAT2 bin, {sum(k in bin_of for k in neg)} in a refined bin")
add("Bin mean depth (length-weighted jgi depth) and everything built on it",
    "workflow/scripts/binning_run_table.py, metabat2_bin_taxa.py, metabat2_bins_tables.py, bin_function_table.py, "
    "supplement_bins.py, supplement_s7.py, host_disease_table.py, escherichia_check.py, bin_omes.py, "
    "bin_phylogeny_host_structure.py, frugivore_*_table.py, docs/blank_similar_bins_check/scripts/depth.py",
    "results/stage3m_binning/all/bins.tsv; results/bin_function_table; S4_bins; S7b/S7d/S7j; "
    "docs/blank_similar_bins_check/{per_bin,depth_and_drop_rules_all_bins}.tsv; weighted UniFrac (Fig/S9)",
    "jgi", bins_with_neg, "yes" if bin_changes else "no",
    f"{bin_changes} of {len(bins_rows)} bins differ at 2 decimals; max |delta| {max_bin_delta:.4f}",
    f"all {len(bins_rows)} refined bins recomputed from depth.txt without negative contigs; "
    f"{negative_bin_depths} published bin depth is negative")
add("Mallard F2_Luhanka Escherichia bin depth (SRR31861009__bin.16, 'mean depth 26.8')",
    "workflow/scripts/binning_run_table.py -> bin_function_table.py; docs/mallard_intrinsic_drop_trace/README.md",
    "results/stage3m_binning/all/bins.tsv", "jgi", luhanka[3], "no" if luhanka[0] == luhanka[1] else "yes",
    f"published {luhanka[0]}, recomputed {luhanka[1]}",
    f"{luhanka[2]} contigs, {luhanka[3]} with a negative depth")
add("Blank-similar contig table, depth column",
    "workflow/scripts/blank_similar_contigs.py (contig_depth)", "results/blank_similar_contigs/contig_table.tsv.gz",
    "jgi", len(blank_neg), "yes (that column only)",
    f"{len(blank_neg)} of {len(blank):,} rows show about -1e9 instead of no depth; no summary uses the column",
    f"set B >= 1.5 kb only; {len(blank_neg_flagged)} of the {len(blank_neg)} are blank-similar (flagged). "
    "by_animal/by_grade/by_rule tables do not read depth, so no count, Mb or flag changes")
add("Density-grade tables (contig rules v4/v5)", "workflow/scripts/contig_rules_density_grade.py",
    "docs/contig_rules/density_grade_*.tsv", "jgi (copied column)", len(dg_neg), "no",
    "none",
    f"density = blank reads per kb, depth is only copied into density_grade_contigs.tsv ({len(dg)} rows, "
    f"{len(dg_neg)} negative); the thresholds, counts and Mb never use depth")
add("Mallard intrinsic drop trace (contig depth column, 'depth 5.3-46.6')",
    "workflow/scripts/mallard_intrinsic_drop_trace.py", "docs/mallard_intrinsic_drop_trace/mallard_intrinsic_drop_trace.tsv",
    "jgi (copied column)", len(trace_neg), "no", "none",
    f"{len(trace)} rows, depth range {min(trace_depths):.1f}-{max(trace_depths):.1f}")
add("The two oqxB contigs of the contig-rules work", "workflow/scripts/blank_similar_contigs.py; "
    "workflow/scripts/resistome_contig_rules.py", "contig_table.tsv.gz; docs/resistome_contig_rules",
    "jgi (copied column)", sum(k in neg for k in oqx), "no", "none",
    "; ".join(f"{r}/{c} jgi depth {d}" for (r, c), d in oqx.items()) + "; the README quotes blank reads per kb, "
    "not depth")
add("Taxonomy B vs B-clean-density (9083039), depth-weighted bases",
    "workflow/scripts/taxonomy_b_clean_density.py", "docs/taxonomy_b_clean_density/*",
    "jgi", int(dq[0]["depth_unusable_contigs"]), "no (already excluded)", "none",
    "negative depths are set to None and left out of every depth-weighted sum; depth_quality.tsv reports "
    + "; ".join(f"{r['length_tier']} {r['version']} {r['depth_unusable_contigs']}" for r in dq))
add("S5e/S5f contig marker counts (depth_weighted, depth_weighted_per_cell)",
    "workflow/scripts/contig_function_counts.py; function_b_clean_density.py",
    "results/contig_function_counts/*; docs/function_b_clean_density; S5e figure tables", "samtools",
    len(fn_neg), "no",
    f"none from the depth bug; their valid samtools depth is at most {100 * fn_share:.4f}% of any run's "
    "all-gene depth-weighted sum",
    f"{len(fn_neg)} negative-jgi contigs carry {fn_neg_genes} genes in the kept >= 1.5 kb set and enter with their "
    "samtools meandepth (non-negative)")
add("S10c/S10e/S10f/S10g depth per cell", "workflow/scripts/supplement_s10c.py, supplement_s10e.py, "
    "supplement_s10f.py, supplement_s10g.py", "supplement/S10c, S10e, S10f, S10g", "samtools",
    len(fn_neg), "no", "none from the depth bug", "same gene contigs and samtools depths as S5e")
add("Resistome contig depth columns (gene_depth, contig_depth, copies per cell)",
    "workflow/scripts/assembly_tables.py; supplement_s6.py; level_comparison.py",
    "results/stage3c_assembly_<group>/hits.tsv; S6a contig_coverage_per_cell_bacteria_only; level_comparison",
    "samtools (bedcov / coverage)", len(res_neg), "no", "none from the depth bug",
    f"{len(res_neg)} negative-jgi contigs carry a Stage 3c hit"
    + (f" ({';'.join(sorted({db for db, s in res_contigs.items() for k in res_neg if k in s}))})" if res_neg else "")
    + f"; {sum(k in s6_contigs for k in neg)} are in an S6a contig list")
add("Virulence contig depth (contig coverage per cell)", "workflow/scripts/level_comparison.py",
    "results/level_comparison/*; results/stage3f_virulence_lens/virulence_lens_contigs.tsv", "samtools",
    len(vf_neg), "no", "none from the depth bug", f"{len(vf_neg)} negative-jgi contigs carry a virulence hit")
add("Plant-taxa contigs mean_depth (S7f)", "workflow/scripts/plant_taxa_contigs.py", "supplement/S7f_plant_taxa_contigs.tsv",
    "samtools", sum(k in s7f for k in neg), "no", "none", "mean_depth is samtools meandepth")
add("Cell equivalents (S1, sample_qc)", "workflow/scripts/sample_done.py; sample_qc.py",
    "results/sample_qc/sample_qc.tsv; supplement/S1_samples.tsv", "reads (KMA marker-gene depth)", 0, "no", "none",
    "cell equivalents come from read-level marker-gene KMA depth; no contig depth enters")
# Campylobacter lineage bins: their own MetaBAT2 rebinning, depth from the same kind of jgi file restricted to
# the Campylobacter contigs (results/campylobacter_lineages bin table, mean_depth and copies_per_cell)
CW = "/home/resi/workspace/.resi/work/birds-bat-campylin-1118"
override = {"SRR31861000": "/home/resi/workspace/.resi/work/birds-bat-campy-1118/bin/SRR31861000.depth.txt"}
cneg_files = cneg_in_bins = cbins = 0
for bdir in sorted(glob.glob(f"{CW}/bins/*")):
    run = os.path.basename(bdir)
    f = override.get(run, f"{CW}/depth/{run}.campy.txt")
    if not os.path.exists(f):
        continue
    dep = {l.split("\t")[0]: float(l.split("\t")[2]) for l in open(f) if not l.startswith("contigName")}
    cneg_files += sum(v < 0 for v in dep.values())
    for fa in glob.glob(f"{bdir}/bin.*.fa"):
        cbins += 1
        with open(fa) as h:
            cneg_in_bins += sum(1 for line in h if line.startswith(">") and dep.get(line[1:].split()[0], 0) < 0)
add("Campylobacter lineage bins (mean_depth, copies_per_cell)", "workflow/scripts/campylobacter_lineages.py",
    "Campylobacter lineage bin table", "jgi (Campylobacter contigs only)", cneg_in_bins,
    "yes" if cneg_in_bins else "no", "none" if not cneg_in_bins else "see note",
    f"{cneg_files} negative depths in the Campylobacter-restricted depth files; {cneg_in_bins} in any of the "
    f"{cbins} Campylobacter MetaBAT2 bins")
add("Public bat run", "workflow/rules/public_bats.smk", "not audited", "jgi", "not audited", "not audited",
    "not audited", "left untouched as requested")

with open(f"{OUT}/negative_depth_audit.tsv", "w") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print("\t".join(str(v) for v in r.values()))
