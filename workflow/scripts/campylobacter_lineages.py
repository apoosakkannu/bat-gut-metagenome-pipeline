"""Stage 3h Campylobacter lineages: contig selection, MetaBAT2 input, bin quality, ANI job lists, 16S and tables.

Subcommands (all read-only on their inputs, each writes only the files named on the command line):

    contigs   <kraken2_report> <contigs_tsv_gz> <assembly_fa> <taxid> <out_ids> <out_fa>
    depth     <full_depth> <ids> <out_depth>
    quality   <checkm2_report> <settings_json> <out_tsv> <out_list>
    anijobs   <bins_list> <refs_tsv> <settings_json> <out_fastani> <out_anib>
    anitop    <bins_list> <refs_tsv> <ani_dir> <settings_json> <out_anib_top>
    s16fasta  <runs_tsv> <bin_dir> <s16_dir> <out_fasta>
    tables    <settings_json> <out_bins> <out_ani> <out_16s>

The port of the Stage 3h ad-hoc scripts (extract.py, bin.sh, ani_*.sh, s16_fa.py, tables.py). Only bins of the
quality classes in `campylobacter.analysis_qualities` take part in ANI and reach the bin table; low-quality bins
are listed in the quality table with their class and nothing else.
"""

import csv
import glob
import gzip
import json
import os
import re
import sys


def tsv(path, **kw):
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t", **kw)


def write(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")


def read_runs(path):
    return [l.rstrip("\n").split("\t") for l in open(path) if l.strip()]


def fasta_lengths(path):
    out, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = 0
        elif name:
            out[name] += len(line.strip())
    return out


# ------------------------------------------------------------------ contigs
def cmd_contigs(report, contigs_tsv, assembly, taxid, out_ids, out_fa):
    """Contigs Kraken2 places inside the <taxid> lineage (Campylobacter, taxid 194)."""
    inside, stack = set(), []
    for line in open(report):
        f = line.rstrip("\n").split("\t")
        name = f[5]
        depth = (len(name) - len(name.lstrip(" "))) // 2
        stack = stack[:depth] + [f[4]]
        if taxid in stack:
            inside.add(f[4])
    keep = []
    with gzip.open(contigs_tsv, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            m = re.search(r"taxid (\d+)\)", f[2])
            if m and m.group(1) in inside:
                keep.append(f[1])
    with open(out_ids, "w") as fh:
        fh.write("".join(c + "\n" for c in keep))
    want, keeping = set(keep), False
    with open(assembly) as src, open(out_fa, "w") as dst:
        for line in src:
            if line.startswith(">"):
                keeping = line[1:].split()[0] in want
            if keeping:
                dst.write(line)
    print(f"{out_ids}: {len(keep)} contigs")


def cmd_depth(full, ids, out):
    """The run's contig depth file restricted to the Campylobacter contigs (header kept)."""
    want = {l.strip() for l in open(ids) if l.strip()}
    n = 0
    with open(full) as src, open(out, "w") as dst:
        for i, line in enumerate(src):
            if i == 0 or line.split("\t")[0] in want:
                dst.write(line)
                n += 1
    print(f"{out}: {n - 1} contigs")


# ------------------------------------------------------------------ quality
def classify(completeness, contamination, classes):
    for name in ("high", "medium"):
        c = classes[name]
        if completeness >= c["completeness"] and contamination < c["contamination"]:
            return name
    return "low"


def cmd_quality(report, settings, out_tsv, out_list):
    """CheckM2 quality classes of the Stage 3h bins and the analysis-set bin list."""
    s = json.loads(settings)
    keep = set(s["analysis_qualities"])
    rows = []
    for r in tsv(report):
        q = classify(float(r["Completeness"]), float(r["Contamination"]), s["quality"])
        rows.append({"bin": r["Name"], "run_accession": r["Name"].split("_bin.")[0],
                     "checkm2_completeness": r["Completeness"], "checkm2_contamination": r["Contamination"],
                     "contig_n50": r["Contig_N50"], "gc": r["GC_Content"], "genome_size": r["Genome_Size"],
                     "quality": q, "in_analysis_set": int(q in keep)})
    rows.sort(key=lambda r: (r["run_accession"], int(r["bin"].split("bin.")[1])))
    write(out_tsv, list(rows[0]), rows)
    with open(out_list, "w") as fh:
        fh.write("".join(r["bin"] + "\n" for r in rows if r["in_analysis_set"]))
    kept = sum(r["in_analysis_set"] for r in rows)
    print(f"{out_list}: {kept} of {len(rows)} bins in classes {sorted(keep)}")


# ------------------------------------------------------------------ ANI jobs
def ani_refs(refs_tsv):
    return [r for r in tsv(refs_tsv) if r["accession"]]


def cmd_anijobs(bins_list, refs_tsv, settings, out_fastani, out_anib):
    """FastANI for every analysis-set bin x every reference; ANIb for the named species and the RM strains."""
    s = json.loads(settings)
    bins = [l.strip() for l in open(bins_list) if l.strip()]
    refs = ani_refs(refs_tsv)
    named = {r["accession"] for r in refs if r["class"] == "named species"}
    named |= {r["accession"] for r in refs if any(k in r["strain"] for k in s["anib_strains"])}
    with open(out_fastani, "w") as fa, open(out_anib, "w") as ab:
        for b in bins:
            for r in refs:
                fa.write(f"fastani {b} {r['accession']}\n")
                if r["accession"] in named:
                    ab.write(f"anib {b} {r['accession']}\n")
    print(f"{out_fastani}: {len(bins) * len(refs)} pairs; {out_anib}: {len(bins) * len(named)} pairs")


def cmd_anitop(bins_list, refs_tsv, ani_dir, settings, out):
    """ANIb for each bin's top-3 FastANI references that the named/RM list does not already cover."""
    s = json.loads(settings)
    bins = [l.strip() for l in open(bins_list) if l.strip()]
    refs = ani_refs(refs_tsv)
    named = {r["accession"] for r in refs if r["class"] == "named species"}
    named |= {r["accession"] for r in refs if any(k in r["strain"] for k in s["anib_strains"])}
    n = 0
    with open(out, "w") as fh:
        for b in bins:
            scored = []
            for r in refs:
                p = os.path.join(ani_dir, "fastani", f"{b}__{r['accession']}.tsv")
                if not os.path.exists(p):
                    continue
                f = open(p).read().rstrip("\n").split("\t")
                if len(f) > 2 and f[2]:
                    scored.append((float(f[2]), r["accession"]))
            for _v, acc in sorted(scored, reverse=True)[:s["anib_top_n"]]:
                if acc not in named:
                    fh.write(f"anib {b} {acc}\n")
                    n += 1
    print(f"{out}: {n} pairs")


# ------------------------------------------------------------------ 16S
def bin_of_contig(bin_dir, run):
    out = {}
    for f in sorted(glob.glob(f"{bin_dir}/{run}/bin.*.fa")):
        for line in open(f):
            if line.startswith(">"):
                out[line[1:].split()[0]] = os.path.basename(f)[:-3]
    return out


def cmd_s16fasta(runs_tsv, bin_dir, s16_dir, out):
    """16S sequences from the barrnap outputs, one header per locus."""
    n = 0
    with open(out, "w") as dst:
        for run, sample, _host in read_runs(runs_tsv):
            seqs, name = {}, None
            for line in open(f"{s16_dir}/{run}.rrna.fa"):
                if line.startswith(">"):
                    name = line[1:].strip()
                    seqs[name] = []
                else:
                    seqs[name].append(line.strip())
            binned = bin_of_contig(bin_dir, run)
            for line in open(f"{s16_dir}/{run}.gff"):
                if line.startswith("#") or "16S" not in line:
                    continue
                f = line.split("\t")
                contig, start, end, strand = f[0], int(f[3]), int(f[4]), f[6]
                m = re.search(r"aligned only (\d+) percent", f[8])
                part = f"partial {m.group(1)}%" if m else "full"
                key = f"16S_rRNA::{contig}:{start - 1}-{end}({strand})"
                dst.write(f">{sample}|{run}|{contig}:{start}-{end}({strand})|"
                          f"{binned.get(contig, 'unbinned')}|{part}\n{''.join(seqs[key])}\n")
                n += 1
    print(f"{out}: {n} 16S sequences")


# ------------------------------------------------------------------ tables
def cmd_tables(settings, out_bins, out_ani, out_16s):
    s = json.loads(settings)
    W = s["work_dir"]
    runs = read_runs(s["runs_tsv"])
    host = {r: h for r, _s, h in runs}
    samp = {r: n for r, n, _h in runs}
    analysis = {l.strip() for l in open(s["analysis_bins"]) if l.strip()}

    cells = {}
    for f in s["assembly_stats"]:
        for x in tsv(f):
            cells[x["run_accession"]] = float(x["cells"])
    share = {}
    for f in s["clade_shares"]:
        for x in tsv(f):
            if x["clade"] == "Campylobacter":
                share[x["run_accession"]] = x
    refs = {x["accession"]: x for x in tsv(s["refs_tsv"]) if x["accession"]}
    quality = {x["bin"]: x for x in tsv(s["quality_tsv"])}

    def depth_of(run):
        f = s["depth_override"].get(run, f"{W}/depth/{run}.campy.txt")
        return {l.split("\t")[0]: float(l.split("\t")[2]) for l in open(f) if not l.startswith("contigName")}

    # ---- ANI table (analysis-set bins only)
    ani = {}
    for method in ("fastani", "anib"):
        for f in glob.glob(f"{W}/ani/{method}/*.tsv"):
            b, a, v, x1, x2, st = open(f).read().rstrip("\n").split("\t")
            if b in analysis:
                ani.setdefault((b, a), {})[method] = (v, x1, x2, st)
    A = []
    for (b, a), d in sorted(ani.items()):
        fa = d.get("fastani", ("", "", "", "not run"))
        ab = d.get("anib", ("", "", "", "not run"))
        run = b.split("_bin.")[0]
        A.append({"sample": samp[run], "host": host[run], "bin": b, "reference_accession": a,
                  "reference_organism": refs[a]["organism"], "reference_strain": refs[a]["strain"],
                  "reference_class": refs[a]["class"], "reference_type_material": refs[a]["type_material"],
                  "fastani_ani": fa[0], "fastani_fragments_mapped": fa[1], "fastani_fragments_total": fa[2],
                  "fastani_status": fa[3], "anib_ani": ab[0], "anib_aligned_fraction": ab[1],
                  "anib_fragments": ab[2], "anib_status": ab[3]})

    def call(v):
        if v is None:
            return ""
        return ("same species (>=95%)" if v >= 95 else
                "novel (<90%)" if v < 90 else "below species threshold (90-95%)")

    def best(b, key):
        c = [(float(x[key]), x) for x in A if x["bin"] == b and x[key]]
        return max(c, key=lambda t: t[0]) if c else (None, None)

    # ---- 16S table
    hits = {}
    for line in open(s["silva_hits"]):
        f = line.rstrip("\n").split("\t")
        hits.setdefault(f[0], []).append(f)
    k2 = {}
    for run, _s, _h in runs:
        with gzip.open(s["contig_labels"].format(run=run), "rt") as fh:
            for line in fh:
                x = line.split("\t")
                k2[(run, x[1])] = x[2]
    S, s16 = [], {}
    for line in open(s["s16_fasta"]):
        if not line.startswith(">"):
            continue
        sid = line[1:].strip()
        sample, run, loc, b, part = sid.split("|")
        contig, rng = loc.split(":")
        start, end = re.match(r"(\d+)-(\d+)", rng).groups()
        hs = hits.get(sid, [])
        row = {"sequence_id": sid, "sample": sample, "host": host[run], "run_accession": run, "contig": contig,
               "start": start, "end": end, "strand": rng[-2], "length": int(end) - int(start) + 1,
               "bin": b if b == "unbinned" else f"{run}_{b}", "barrnap": part,
               "contig_kraken2_label": k2.get((run, contig), ""), "silva_top_hit": "", "silva_taxonomy": "",
               "identity_pct": "", "alignment_length": "", "query_coverage_pct": "", "subject_coverage_pct": "",
               "bitscore": "", "hits_tied_at_top_bitscore": "", "tied_hit_genera": ""}
        if hs:
            t = hs[0]
            top = float(t[11])
            tied = [x for x in hs if float(x[11]) == top]
            gen = sorted({";".join(x[14].split(" ", 1)[1].split(";")[5:6]) for x in tied})
            row.update({"silva_top_hit": t[1], "silva_taxonomy": t[14].split(" ", 1)[1], "identity_pct": t[2],
                        "alignment_length": t[3],
                        "query_coverage_pct": f"{100 * (int(t[7]) - int(t[6]) + 1) / int(t[12]):.1f}",
                        "subject_coverage_pct": f"{100 * (abs(int(t[9]) - int(t[8])) + 1) / int(t[13]):.1f}",
                        "bitscore": t[11], "hits_tied_at_top_bitscore": len(tied), "tied_hit_genera": ";".join(gen)})
        S.append(row)
        s16.setdefault(row["bin"], []).append(row)

    # ---- bin table
    B = []
    for run, sample, h in runs:
        bs = [f for f in sorted(glob.glob(f"{W}/bins/{run}/bin.*.fa"), key=lambda f: int(f.split(".")[-2]))
              if f"{run}_{os.path.basename(f)[:-3]}" in analysis]
        sh = share[run]
        dep = depth_of(run)
        allc = fasta_lengths(f"{W}/fa/{run}.fa")
        base = {"sample": sample, "host": h, "run_accession": run, "campylobacter_contigs": len(allc),
                "campylobacter_contig_bp": sum(allc.values()),
                "host_campylobacter_contig_base_share": sh["contig_base_share"],
                "host_campylobacter_read_share": sh["read_share"],
                "host_campylobacter_share_of_bacterial_reads": sh["share_of_bacterial_contig_reads"]}
        if not bs:
            n = sum(1 for v in allc.values() if v >= s["min_contig"])
            B.append({**base, "bin": f"none (no bin of classes {'/'.join(s['analysis_qualities'])}; "
                                     f"{n} contigs >= {s['min_contig']} bp)"})
            continue
        for f in bs:
            b = f"{run}_{os.path.basename(f)[:-3]}"
            L = fasta_lengths(f)
            qq = quality[b]
            md = sum(dep[c] * L[c] for c in L) / sum(L.values())
            row = {**base, "bin": b, "bin_contigs": len(L), "bin_size_bp": sum(L.values()),
                   "contig_N50": qq["contig_n50"], "gc": qq["gc"],
                   "checkm2_completeness": qq["checkm2_completeness"],
                   "checkm2_contamination": qq["checkm2_contamination"], "quality": qq["quality"],
                   "mean_depth": f"{md:.2f}", "cells": f"{cells[run]:.6g}",
                   "copies_per_cell": f"{md / cells[run]:.4g}",
                   "note": "mixed bin (contamination > 10%)" if float(qq["checkm2_contamination"]) > 10 else ""}
            vf, xf = best(b, "fastani_ani")
            va, xa = best(b, "anib_ani")
            row.update({"best_fastani_hit": f'{xf["reference_organism"]} ({xf["reference_accession"]})' if xf
                        else "none >= ~80%", "best_fastani": f"{vf:.2f}" if vf else "",
                        "best_anib_hit": f'{xa["reference_organism"]} ({xa["reference_accession"]})' if xa else "",
                        "best_anib": f"{va:.2f}" if va else "",
                        "best_anib_aligned_fraction": xa["anib_aligned_fraction"] if xa else "",
                        "species_call": call(va if va is not None else vf)})
            nb = [x for x in A if x["bin"] == b and x["reference_class"] == "named species" and x["anib_ani"]]
            if nb:
                y = max(nb, key=lambda x: float(x["anib_ani"]))
                row.update({"best_named_species": y["reference_organism"],
                            "best_named_species_anib": y["anib_ani"]})
            row["s16_on_bin"] = "; ".join(f'{x["silva_taxonomy"].split(";")[-1]} {x["identity_pct"]}%'
                                          for x in s16.get(b, []))
            B.append(row)

    BC = ["sample", "host", "run_accession", "bin", "bin_contigs", "bin_size_bp", "contig_N50", "gc",
          "checkm2_completeness", "checkm2_contamination", "quality", "mean_depth", "cells", "copies_per_cell",
          "best_anib_hit", "best_anib", "best_anib_aligned_fraction", "best_fastani_hit", "best_fastani",
          "species_call", "best_named_species", "best_named_species_anib", "s16_on_bin", "note",
          "campylobacter_contigs", "campylobacter_contig_bp", "host_campylobacter_contig_base_share",
          "host_campylobacter_read_share", "host_campylobacter_share_of_bacterial_reads"]
    write(out_bins, BC, B)
    write(out_ani, list(A[0]), A)
    write(out_16s, list(S[0]), S)


def cmd_amrtable(runs_tsv, bin_dir, out, note):
    """Merge the per-bin AMRFinderPlus tables, one row per hit and one line per bin with none."""
    samples = {r: n for r, n, _h in read_runs(runs_tsv)}
    rows, header = [], None
    for f in sorted(glob.glob(f"{bin_dir}/*.tsv")):
        b = os.path.basename(f)[:-4]
        run = b.split("_bin.")[0]
        lines = open(f).read().splitlines()
        if header is None and lines:
            header = lines[0].split("\t")
        hits = lines[1:]
        if hits:
            rows += [[samples[run], b] + h.split("\t") for h in hits]
        else:
            rows.append([samples[run], b, note])
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample_id", "bin"] + (header or []))
        w.writerows(rows)
    print(f"{out}: {len(rows)} rows")


CMDS = {"contigs": cmd_contigs, "depth": cmd_depth, "quality": cmd_quality, "anijobs": cmd_anijobs,
        "anitop": cmd_anitop, "s16fasta": cmd_s16fasta, "tables": cmd_tables,
        "amrtable": cmd_amrtable}

if __name__ == "__main__":
    CMDS[sys.argv[1]](*sys.argv[2:])
