"""Read-level blank removal (rules/blank_read_removal.smk). Subcommands:

  reference <settings> <table>
      Blank2.fa and Blank3.fa (the blank's MEGAHIT contigs and both mates of its host-free reads) and contigs.fa
      (both blanks' contigs only) under <work_dir>/reference, and one row per blank and source.
  kmer_index <settings> <blank fa> <out npy>
      Sorted unique canonical 31-mers of one blank reference (contigs and reads).
  kmer_match <settings> <run> <r1> <r2> <Blank2 npy> <Blank3 npy> <matches.tsv.gz>
      A mate matches a blank when every 31-mer window of the mate (no N) occurs in that blank's reference.
  split <settings> <run> <matches.tsv.gz> <r1> <r2> <kept1> <kept2> <removed1> <removed2> <counts.tsv>
      Pairs with a mate in <matches> (name, mate, blank) go to removed, the others to kept.
  methods <settings> <pilot dir> <out tsv>
      The pilot of both matching rules side by side, one row per animal and rule.
  cells <settings> <run> <ko30_structure> <stage2 cells.tsv> <hits1> <hits2> <cells.tsv>
      Cells of the removed reads by the cell_count.py rule; after = Stage 2 cells - removed.
  report <settings> pilot <source results> <out dir> <method>
  report <settings> all <source results> <out dir> <method> <S3a out> <S3a columns> <S3d out> <S3d columns>
                        <figure S1 out> <figure blank-like out> <taxonomy figure settings>
"""
import csv
import gzip
import json
import os
import sys
from collections import defaultdict

BACTERIA = "2"
RANKS = [("G", "genus"), ("S", "species")]


# ------------------------------------------------------------------------------------------------ helpers
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, columns, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, columns, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def write_columns(path, columns):
    write_tsv(path, ["column", "description"], [{"column": c, "description": d} for c, d in columns])


def fastq(path):
    with gzip.open(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s, p, q = fh.readline(), fh.readline(), fh.readline()
            if not q:
                sys.exit(f"{path}: truncated record {h.strip()}")
            yield h, s, p, q


def read_name(header):
    n = header[1:].split()[0]
    return n[:-2] if n.endswith(("/1", "/2")) else n


def kraken_report(path):
    """taxid -> (rank, name, clade pairs, lineage of taxids); plus total pairs (depth-0 lines)."""
    out, stack, total = {}, [], 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            depth = (len(f[5]) - len(f[5].lstrip(" "))) // 2
            if depth == 0:
                total += int(f[1])
            if f[4] == "0":
                out["0"] = ("U", "unclassified", int(f[1]), ["0"])
                continue
            stack = stack[:depth] + [f[4]]
            out[f[4]] = (f[3], f[5].strip(), int(f[1]), list(stack))
    return out, total


def bracken_bacterial(bracken_tsv, lineage):
    """taxid -> (name, kraken2 reads, bracken reads, share of bacterial Bracken reads), as supplement_s3.py."""
    rows = [r for r in read_tsv(bracken_tsv) if BACTERIA in lineage.get(r["taxonomy_id"], (0, 0, 0, []))[3]]
    total = sum(float(r["new_est_reads"]) for r in rows)
    return {r["taxonomy_id"]: (r["name"], int(r["kraken_assigned_reads"]), int(r["new_est_reads"]),
                               float(r["new_est_reads"]) / total if total else 0.0) for r in rows}


def pct(a, b):
    return f"{100 * a / b:.4f}" if b else "NA"


def fmt(x, nd=6):
    return f"{x:.{nd}g}"


# ------------------------------------------------------------------------------------------------ reference
def cmd_reference(S, table):
    ref = os.path.join(S["work_dir"], "reference")
    os.makedirs(ref, exist_ok=True)
    rows = []
    with open(os.path.join(ref, "contigs.fa"), "w") as both:
        for blank, run in sorted(S["blanks"].items()):
            n_c = bp_c = n_r = bp_r = 0
            with open(os.path.join(ref, f"{blank}.fa"), "w") as out:
                path = f"{S['assembly_dir']}/{run}/megahit/asm/{run}.contigs.fa"
                name, seq = None, []

                def flush():
                    nonlocal n_c, bp_c
                    if name is None:
                        return
                    s = "".join(seq)
                    out.write(f">contig|{name}\n{s}\n")
                    both.write(f">{blank}|{name}\n{s}\n")
                    n_c += 1
                    bp_c += len(s)

                with open(path) as fh:
                    for line in fh:
                        if line.startswith(">"):
                            flush()
                            name, seq = line[1:].split()[0], []
                        else:
                            seq.append(line.strip())
                flush()
                for m in (1, 2):
                    for h, s, _, _ in fastq(S["blank_reads"][run][m - 1]):
                        s = s.strip()
                        out.write(f">read{m}|{read_name(h)}\n{s}\n")
                        n_r += 1
                        bp_r += len(s)
            rows.append({"blank": blank, "run_accession": run, "source": "contigs", "sequences": n_c, "bp": bp_c})
            rows.append({"blank": blank, "run_accession": run, "source": "host-free reads (both mates)",
                         "sequences": n_r, "bp": bp_r})
            print(f"{blank}: {n_c} contigs {bp_c} bp, {n_r} reads {bp_r} bp")
    write_tsv(table, ["blank", "run_accession", "source", "sequences", "bp"], rows)



# ------------------------------------------------------------------------------------------------ k-mer rule
# 2-bit canonical k-mer encoder of blank_similar_contigs.py (_encode), k <= 31 so a k-mer fits in a uint64.
def _encode(np, k, seq_bytes):
    table = np.full(256, 255, dtype=np.uint8)
    for i, b in enumerate(b"ACGT"):
        table[b] = i
        table[b + 32] = i
    a = table[np.frombuffer(seq_bytes, dtype=np.uint8)]
    m = a.size - k + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    bad = (a == 255)
    av = np.where(bad, 0, a).astype(np.uint64)
    cv = np.uint64(3) - av
    two = np.uint64(2)
    fwd = np.zeros(m, dtype=np.uint64)
    rev = np.zeros(m, dtype=np.uint64)
    for j in range(k):
        fwd = (fwd << two) | av[j:j + m]
        rev |= cv[j:j + m] << np.uint64(2 * j)
    cum = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    ok = (cum[k:] - cum[:-k]) == 0
    return np.minimum(fwd, rev), ok


def cmd_kmer_index(S, fa, out):
    import numpy as np
    k, sep = S["kmer"], b"N" * (S["kmer"] - 1)
    parts, buf, bp = [], [], 0

    def flush():
        nonlocal buf, bp
        if buf:
            codes, ok = _encode(np, k, sep.join(buf))
            parts.append(np.unique(codes[ok]))
        buf, bp = [], 0

    with open(fa, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                continue
            buf.append(line.strip())
            bp += len(buf[-1])
            if bp >= S["kmer_batch_bp"]:
                flush()
    flush()
    idx = np.unique(np.concatenate(parts))
    np.save(out, idx)
    print(f"{fa}: {idx.size} distinct canonical {k}-mers")


def cmd_kmer_match(S, run, r1, r2, i2, i3, out):
    import numpy as np
    k, sep = S["kmer"], b"N" * (S["kmer"] - 1)
    idx = {"Blank2": np.load(i2), "Blank3": np.load(i3)}
    n = {"Blank2": 0, "Blank3": 0}
    with gzip.open(out, "wt", compresslevel=1) as o:
        for mate, path in (("1", r1), ("2", r2)):
            names, seqs, bp = [], [], 0

            def member(ix, codes):
                pos = np.minimum(np.searchsorted(ix, codes), ix.size - 1)
                return ix[pos] == codes

            def ends(pieces, nseq):
                """Code and validity of the single k-window of each k-long piece."""
                codes, ok = _encode(np, k, sep.join(pieces))
                at = np.arange(nseq, dtype=np.int64) * (2 * k - 1)
                return codes[at], ok[at]

            def flush():
                nonlocal names, seqs, bp
                if not seqs:
                    return
                # Pre-filter on the first and the last k-mer of each mate (both are necessary for a full match),
                # then test every window of the remaining mates. Mates shorter than k never match.
                long_ = np.array([len(x) >= k for x in seqs])
                hc, hok = ends([x[:k] if len(x) >= k else b"N" * k for x in seqs], len(seqs))
                tc, tok = ends([x[-k:] if len(x) >= k else b"N" * k for x in seqs], len(seqs))
                for blank, ix in idx.items():
                    cand = np.flatnonzero(long_ & hok & tok & member(ix, hc) & member(ix, tc))
                    if cand.size == 0:
                        continue
                    sub = [seqs[i] for i in cand]
                    codes, ok = _encode(np, k, sep.join(sub))
                    hit = ok & member(ix, codes)
                    lens = np.array([len(x) for x in sub], dtype=np.int64)
                    starts = np.concatenate(([0], np.cumsum(lens + k - 1)[:-1]))
                    nwin = lens - k + 1
                    cs = np.concatenate(([0], np.cumsum(hit, dtype=np.int64)))
                    full = (cs[starts + nwin] - cs[starts]) == nwin
                    for i in cand[full]:
                        o.write(f"{names[i]}\t{mate}\t{blank}\n")
                        n[blank] += 1
                names, seqs, bp = [], [], 0

            for h, sq, _, _ in fastq(path):
                names.append(read_name(h))
                seqs.append(sq.strip().encode())
                bp += len(seqs[-1]) + k
                if bp >= S["kmer_batch_bp"]:
                    flush()
            flush()
    print(f"{run}: mates matching by k-mers {n}")


# ------------------------------------------------------------------------------------------------ split
def cmd_split(S, run, matches, r1, r2, k1, k2, x1, x2, counts):
    hit = defaultdict(set)      # name -> {(mate, blank)}
    with gzip.open(matches, "rt") as fh:
        for line in fh:
            name, mate, blank = line.rstrip("\n").split("\t")
            hit[name].add((mate, blank))
    n = removed = 0
    c = defaultdict(int)
    outs = [gzip.open(p, "wt", compresslevel=1) for p in (k1, k2, x1, x2)]
    for a, b in zip(fastq(r1), fastq(r2)):
        na, nb = read_name(a[0]), read_name(b[0])
        if na != nb:
            sys.exit(f"{run}: mates out of step at pair {n + 1}: {na} vs {nb}")
        n += 1
        h = hit.get(na)
        if h:
            removed += 1
            outs[2].write("".join(a))
            outs[3].write("".join(b))
            blanks = {bl for _, bl in h}
            mates = {m for m, _ in h}
            c["pairs_matching_Blank2"] += "Blank2" in blanks
            c["pairs_matching_Blank3"] += "Blank3" in blanks
            c["pairs_matching_both_blanks"] += blanks == {"Blank2", "Blank3"}
            c["pairs_both_mates_matching"] += mates == {"1", "2"}
        else:
            outs[0].write("".join(a))
            outs[1].write("".join(b))
    for o in outs:
        o.close()
    if removed != len(hit):
        sys.exit(f"{run}: {len(hit)} matched names but {removed} pairs removed")
    row = {"run_accession": run, "pairs_before": n, "pairs_removed": removed, "pairs_kept": n - removed,
           **{k: c[k] for k in ("pairs_matching_Blank2", "pairs_matching_Blank3", "pairs_matching_both_blanks",
                                "pairs_both_mates_matching")}}
    write_tsv(counts, list(row), [row])
    print(row)


# ------------------------------------------------------------------------------------------------ cells
def ko30_cells(structure, hits_files):
    """cell_count.py: per file, first hit per read, share = aligned length / protein length, cells = sum / 30."""
    with open(structure) as fh:
        ko_of = dict(line.rstrip("\n").split("\t")[:2] for line in fh if line.strip())
    reads, cells = 0, 0.0
    for path in hits_files:
        seen, cov = set(), 0.0
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] in seen:
                    continue
                seen.add(f[0])
                if f[1] not in ko_of:
                    continue
                reads += 1
                cov += int(f[3]) / int(f[5])
        cells += cov / 30
    return reads, cells


def cmd_cells(S, run, structure, before, h1, h2, out):
    b = read_tsv(before)
    if len(b) != 1:
        sys.exit(f"{before}: expected one row")
    b = b[0]
    reads, cells = ko30_cells(structure, [h1, h2])
    row = {"run_accession": run, "marker_reads_before": b["marker_reads"], "marker_reads_removed": reads,
           "cells_before": b["cells"], "cells_removed": f"{cells:.6f}",
           "cells_after": f"{float(b['cells']) - cells:.6f}"}
    write_tsv(out, list(row), [row])
    print(row)



# ------------------------------------------------------------------------------------------------ cells: check, tiers
def tier(cells, S):
    for low, name in S["tiers"]:
        if cells >= low:
            return name
    return S["tiers"][-1][1]


def cmd_cells_check(S, structure, cells_tsv, h1, h2, out):
    c = read_tsv(cells_tsv)[0]
    reads, cells = ko30_cells(structure, [h1, h2])
    sub = float(c["cells_after"])
    row = {"run_accession": c["run_accession"], "cells_before": c["cells_before"],
           "cells_after_by_subtraction": c["cells_after"], "cells_after_by_full_diamond_run": f"{cells:.6f}",
           "marker_reads_after_full_run": reads,
           "marker_reads_before_minus_removed": int(c["marker_reads_before"]) - int(c["marker_reads_removed"]),
           "difference": f"{cells - sub:.6f}"}
    write_tsv(out, list(row), [row])
    print(row)
    # DIAMOND's seed heuristics work per query block, so a read can get a hit in one run of a file and none in another;
    # the full run and the subtraction agree when they differ by less than `cells_check_tolerance` (relative).
    rel = abs(cells - sub) / cells
    rel_reads = abs(reads - row["marker_reads_before_minus_removed"]) / reads
    row["relative_difference_cells"] = f"{rel:.2e}"
    row["relative_difference_marker_reads"] = f"{rel_reads:.2e}"
    write_tsv(out, list(row), [row])
    if rel > S["cells_check_tolerance"] or rel_reads > S["cells_check_tolerance"]:
        sys.exit("cell equivalents by subtraction differ from the full DIAMOND run beyond the tolerance")


def cmd_tiers(S, method, out, out_cleaned):
    meta = {r["run_accession"]: r for r in read_tsv(S["samples"])}
    order = list(S["pilot"]) + [r for r in S["animals"] if r not in S["pilot"]]
    rows, cl = [], []
    for r in order:
        w = f"{S['work_dir']}/runs/{method}/{r}"
        c, n = read_tsv(f"{w}/cells.tsv")[0], read_tsv(f"{w}/counts.tsv")[0]
        b, a = float(c["cells_before"]), float(c["cells_after"])
        rows.append({"run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"],
                     "pilot": "yes" if r in S["pilot"] else "no",
                     "cell_equivalents_before": f"{b:.2f}", "cell_equivalents_removed": f"{float(c['cells_removed']):.2f}",
                     "cell_equivalents_after": f"{a:.2f}", "pct_cells_removed": pct(b - a, b),
                     "tier_before": tier(b, S), "tier_after": tier(a, S),
                     "tier_changes": "yes" if tier(b, S) != tier(a, S) else "no"})
        files = [f"{S['cleaned_dir']}/{method}/{r}/{r}_cleaned_{m}.fastq.gz" for m in (1, 2)]
        cl.append({"run_accession": r, "sample_id": meta[r]["sample_id"], "pairs_before": n["pairs_before"],
                   "pairs_removed": n["pairs_removed"], "pairs_kept": n["pairs_kept"],
                   "cleaned_r1": files[0], "cleaned_r2": files[1],
                   "bytes": sum(os.path.getsize(f) for f in files)})
    write_tsv(out, list(rows[0]), rows)
    write_tsv(out_cleaned, list(cl[0]), cl)
    ch = [x for x in rows if x["tier_changes"] == "yes"]
    print(f"{len(rows)} animals; tier changes: {len(ch)} {[x['sample_id'] for x in ch]}; "
          f"cleaned reads {sum(x['bytes'] for x in cl) / 1e9:.1f} GB")



# ------------------------------------------------------------------------------------------------ resistance
def cmd_resistance_view(S, phase, view, runs_csv, cells_csv, src_rrw, my_runs, method):
    """View for reads_resistance_tables.py: out/<run> and stage2_runs/<run>/cells.tsv. `after`: the animals' cleaned
    KMA runs and cleaned cells (Stage 2 cells.tsv with `cells` = cells after removal); blanks always as they are."""
    import shutil
    shutil.rmtree(view, ignore_errors=True)
    os.makedirs(f"{view}/out")
    os.makedirs(f"{view}/stage2_runs")
    animals = set(S["animals"])
    for run, cells in zip(runs_csv.split(","), cells_csv.split(",")):
        cleaned = phase == "after" and run in animals
        os.symlink(os.path.abspath(f"{my_runs}/{run}" if cleaned else f"{src_rrw}/{run}"), f"{view}/out/{run}")
        if not cleaned:
            os.symlink(os.path.abspath(os.path.dirname(cells)), f"{view}/stage2_runs/{run}")
            continue
        after = read_tsv(f"{S['work_dir']}/runs/{method}/{run}/cells.tsv")[0]
        rows = read_tsv(cells)
        if len(rows) != 1 or abs(float(rows[0]["cells"]) - float(after["cells_before"])) > 1e-6:
            sys.exit(f"{run}: Stage 2 cells {rows[0]['cells']} differ from cells_before {after['cells_before']}")
        rows[0]["cells"] = after["cells_after"]
        os.makedirs(f"{view}/stage2_runs/{run}")
        write_tsv(f"{view}/stage2_runs/{run}/cells.tsv", list(rows[0]), rows)
    print(f"view {phase}: {len(runs_csv.split(','))} runs")


def cmd_resistance_compare(S, committed, before, after, before_groups, after_groups, out, out_groups, out_none):
    c, b = read_tsv(committed), read_tsv(before)
    if c != b:
        sys.exit("before: the read-supported table rebuilt from the uncleaned runs differs from the committed one")
    key = lambda r: (r["run_accession"], r["gene"])
    bd, ad = {key(r): r for r in b}, {key(r): r for r in read_tsv(after)}
    meta = {r["run_accession"]: r for r in read_tsv(S["samples"])}
    rows = []
    for k in sorted(set(bd) | set(ad), key=lambda k: (meta[k[0]]["host"], meta[k[0]]["sample_id"], k[1])):
        x, y = bd.get(k, {}), ad.get(k, {})
        rs_b, rs_a = x.get("read_supported", "0"), y.get("read_supported", "0")
        rows.append({"run_accession": k[0], "sample_id": meta[k[0]]["sample_id"], "host": meta[k[0]]["host"],
                     "gene": k[1], "read_supported_before": rs_b, "read_supported_after": rs_a,
                     "databases_before": x.get("databases", ""), "databases_after": y.get("databases", ""),
                     "reads_resfinder_before": x.get("reads_resfinder", ""), "reads_resfinder_after": y.get("reads_resfinder", ""),
                     "reads_megares_before": x.get("reads_megares", ""), "reads_megares_after": y.get("reads_megares", ""),
                     "copies_per_cell_before": x.get("copies_per_cell", ""), "copies_per_cell_after": y.get("copies_per_cell", ""),
                     "change": "lost" if rs_b == "1" and rs_a != "1" else "gained" if rs_a == "1" and rs_b != "1"
                     else "same call" if rs_b == rs_a == "1" else "single database only"})
    write_tsv(out, list(rows[0]), rows)
    gb = {r["host_group"]: r for r in read_tsv(before_groups)}
    ga = {r["host_group"]: r for r in read_tsv(after_groups)}
    groups = sorted(set(r["host_group"] for r in read_tsv(before_groups)) | set(ga))
    g_rows = []
    for g in groups:
        genes_b = sorted({r["gene"] for r in b if r["host_group"] == g and r["read_supported"] == "1"})
        genes_a = sorted({r["gene"] for r in read_tsv(after) if r["host_group"] == g and r["read_supported"] == "1"})
        g_rows.append({"host_group": g, "read_supported_genes_before": len(genes_b),
                       "read_supported_genes_after": len(genes_a), "genes_lost": ";".join(sorted(set(genes_b) - set(genes_a))),
                       "genes_gained": ";".join(sorted(set(genes_a) - set(genes_b))),
                       "gene_list_after": ";".join(genes_a)})
    write_tsv(out_groups, list(g_rows[0]), g_rows)
    with open(out_none, "w") as fh:
        fh.write("run_accession\tsample_id\n")
    ch = [r for r in rows if r["change"] in ("lost", "gained")]
    print(f"read-supported calls: {sum(r['read_supported_before'] == '1' for r in rows)} before, "
          f"{sum(r['read_supported_after'] == '1' for r in rows)} after; changed {[(r['sample_id'], r['gene'], r['change']) for r in ch]}")


def cmd_figure5_settings(S, fig_json, s8a, s1, animal_genes):
    """resistome_figure_set_b.py settings with the read count of panel B taken from the cleaned S8a (the contig and
    bin counts are the committed ones: read removal does not touch contigs or bins)."""
    F = json.loads(fig_json)
    host = {"mallard": "Mallard", "nathusius_bat": "Nathusius bat", "blackbird": "Black bird",
            "wood_pigeon": "Wood pigeon"}
    reads = defaultdict(set)
    for r in read_tsv(s8a):
        if r["read_supported"] == "1":
            reads[host[r["host_group"]]].add(r["gene"])
    for h, v in F["expected_counts"].items():
        F["expected_counts"][h] = [len(reads[h])] + v[1:]
    print(json.dumps(F, separators=(",", ":"), ensure_ascii=False))



# ------------------------------------------------------------------------------------------------ mapping checks
def cmd_campy_view(S, cm_json, view, out, method, mapdir):
    """Stage 3k work-folder view: refs as they are; bam/ and panel/ with the filtered (cleaned) BAMs of the animals
    and the committed BAMs of the blanks; cleaned cells for the animals (Stage 2 cells for the blanks)."""
    import shutil
    C = json.loads(cm_json)
    W0 = C["work_dir"]
    shutil.rmtree(view, ignore_errors=True)
    for d in ("bam", "panel", "cells"):
        os.makedirs(f"{view}/{d}")
    os.symlink(os.path.abspath(f"{W0}/refs"), f"{view}/refs")
    runs = [l.split("\t")[0] for l in open(C["runs_tsv"]) if l.strip()]
    refs = [r["reference"] for r in C["references"]]
    animals = set(S["animals"])
    for run in runs:
        for ref in refs:
            src = f"{mapdir}/campy/bam/{run}.{ref}.bam" if run in animals else f"{W0}/bam/{run}.{ref}.bam"
            for ext in ("", ".bai"):
                os.symlink(os.path.abspath(src + ext), f"{view}/bam/{run}.{ref}.bam{ext}")
        p = f"{W0}/panel/{run}.bam"
        if os.path.exists(p):
            src = f"{mapdir}/panel/bam/{run}.{C['panel_reference']}.bam" if run in animals else p
            for ext in ("", ".bai"):
                os.symlink(os.path.abspath(src + ext), f"{view}/panel/{run}.bam{ext}")
        if run in animals:
            c = read_tsv(f"{S['work_dir']}/runs/{method}/{run}/cells.tsv")[0]
            os.makedirs(f"{view}/cells/{run}")
            write_tsv(f"{view}/cells/{run}/cells.tsv", ["run_accession", "cells"],
                      [{"run_accession": run, "cells": c["cells_after"]}])
    C["work_dir"] = os.path.abspath(view)
    C["cells"] = [os.path.abspath(f"{view}/cells") + "/{run}/cells.tsv"] + C["cells"]
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/settings.json", "w") as fh:
        fh.write(json.dumps(C, separators=(",", ":")))
    print(f"view: {len(runs)} runs")


def cmd_mapping_compare(S, committed, out_dir, involved, out, pantoea_dir=None, pantoea_docs=None):
    meta = {r["run_accession"]: r for r in read_tsv(S["samples"])}
    rows = []
    for name, key, metrics in (
            ("campy_mapping_summary.tsv", ("run_accession", "reference", "mapq_filter"),
             ["reads_mapped", "reads_mapped_id90", "breadth_1x_pct", "breadth_1x_id90_pct", "mean_depth",
              "mean_depth_id90", "cells", "copies_per_cell_id90"]),
            ("campy_jejuni_carriage.tsv", ("run_accession",), None),
            ("campy_amr_targets.tsv", ("run_accession", "target", "mapq_filter"), None),
            ("campy_amr_alleles.tsv", None, None)):
        b, a = read_tsv(f"{committed}/{name}"), read_tsv(f"{out_dir}/{name}")
        if key is None:
            key = tuple(c for c in b[0] if not any(x in c for x in ("count", "reads", "depth", "share", "pct", "frac")))
        bk = {tuple(r.get(k, "") for k in key): r for r in b}
        ak = {tuple(r.get(k, "") for k in key): r for r in a}
        for k in sorted(set(bk) | set(ak)):
            x, y = bk.get(k, {}), ak.get(k, {})
            cols = metrics or [c for c in (list(x) or list(y)) if c not in key and c not in ("sample_id", "group")]
            for c in cols:
                if x.get(c, "") != y.get(c, ""):
                    rows.append({"check": "campylobacter", "table": name, "key": ";".join(k), "column": c,
                                 "before": x.get(c, ""), "after": y.get(c, "")})
    if pantoea_dir:
        for name in ("pananatis_genome_coverage.tsv", "pananatis_cluster_coverage.tsv",
                     "pananatis_identity_coverage.tsv", "pananatis_gene_coverage.tsv"):
            b, a = read_tsv(f"{pantoea_docs}/{name}"), read_tsv(f"{pantoea_dir}/{name}")
            if len(b) != len(a):
                sys.exit(f"{name}: {len(b)} rows before, {len(a)} after")
            for i, (x, y) in enumerate(zip(b, a)):
                k = ";".join(str(v) for c, v in x.items() if not any(t in c for t in (
                    "depth", "breadth", "reads", "covered", "mapped", "pct", "frac", "mean", "median")))
                for c in x:
                    if x[c] != y.get(c):
                        rows.append({"check": "pantoea_ananatis", "table": name, "key": k or str(i), "column": c,
                                     "before": x[c], "after": y.get(c, "")})
    for r in read_tsv(involved):
        if r["alignments_before"] != r["alignments_after"]:
            rows.append({"check": r["check"], "table": "alignments in the check BAM (KMA: targets hit by removed reads)",
                         "key": f"{r['run_accession']};{meta.get(r['run_accession'], {}).get('sample_id', '')};"
                                f"{r['reference']}", "column": "alignments", "before": r["alignments_before"],
                         "after": r["alignments_after"]})
    write_tsv(out, ["check", "table", "key", "column", "before", "after"], rows)
    print(f"{len(rows)} changed cells / involvement rows")



def cmd_s1_copy(S, method, s1_in, s1_out):
    """An S1 table with the animals' cell equivalents replaced by those of the cleaned reads (load_tier and the
    detection limit recomputed with them); the blanks unchanged."""
    rows = read_tsv(s1_in)
    for x in rows:
        p = f"{S['work_dir']}/runs/{method}/{x['run_accession']}/cells.tsv"
        if x["group"] != "sample":
            continue
        c = read_tsv(p)[0]
        if abs(float(c["cells_before"]) - float(x["cell_equivalents"])) > 0.01:
            sys.exit(f"{x['run_accession']}: S1 cells {x['cell_equivalents']} != Stage 2 {c['cells_before']}")
        a = float(c["cells_after"])
        x["cell_equivalents"] = f"{a:.2f}"
        if "load_tier" in x:
            x["load_tier"] = tier(a, S)
        if "detection_limit_cpc" in x:
            x["detection_limit_cpc"] = f"{1.5 / a:.4g}"
    write_tsv(s1_out, list(rows[0]), rows)



# ------------------------------------------------------------------------------------------------ manuscript numbers
def cmd_manuscript_numbers(S, s1_path, tiers_path, s3a_old, s3a_new, s3d_path, rs_before, rs_after, campy_before,
                           campy_after, out):
    """The numbers of Results 1, 2, 4-6 and Table 1 / 10 that read-level removal can move, before and after."""
    import statistics as st
    HOSTS = [("Mallard", "mallard"), ("Nathusius bat", "nathusius_bat"), ("Black bird", "blackbird"),
             ("Wood pigeon", "wood_pigeon")]
    s1 = {r["run_accession"]: r for r in read_tsv(s1_path) if r["group"] == "sample"}
    t = {r["run_accession"]: r for r in read_tsv(tiers_path)}
    d = {r["run_accession"]: r for r in read_tsv(s3d_path)}
    rows = []

    def add(section, quantity, host, b, a):
        rows.append({"section": section, "quantity": quantity, "host": host, "before": b, "after": a,
                     "changed": "yes" if str(b) != str(a) else "no"})

    def med_range(v, nd=1):
        v = sorted(v)
        return f"{st.median(v):,.{nd}f} ({v[0]:,.{nd}f} to {v[-1]:,.{nd}f})"

    groups = HOSTS + [("all", "all")]
    for h, _ in groups:
        runs = [r for r in s1 if h == "all" or s1[r]["host"] == h]
        cb = [float(t[r]["cell_equivalents_before"]) for r in runs]
        ca = [float(t[r]["cell_equivalents_after"]) for r in runs]
        add("Results 1 / Table 1", "bacterial cell equivalents, median (range)", h, med_range(cb), med_range(ca))
        for thr in (80, 350):
            add("Results 1 / Table 1", f"samples with at least {thr} cell equivalents", h,
                f"{sum(x >= thr for x in cb)} of {len(runs)}", f"{sum(x >= thr for x in ca)} of {len(runs)}")
        add("Results 1", "samples below Blank2 (42.06 cell equivalents)", h, sum(x < 42.06 for x in cb),
            sum(x < 42.06 for x in ca))
        bb = [100 * float(d[r]["bacterial_share_before"]) for r in runs]
        ba = [100 * float(d[r]["bacterial_share_after"]) for r in runs]
        add("Results 2 / Table 1", "Kraken2 bacterial share of host-free reads, % median (range)", h, med_range(bb),
            med_range(ba))
        add("Results 2", "blank-like animals (seven blank genera >= 50% of bacterial genus reads)", h,
            sum(d[r]["blank_like_before"] == "yes" for r in runs), sum(d[r]["blank_like_after"] == "yes" for r in runs))
        add("S3d", "read pairs removed, total", h, "", sum(int(d[r]["pairs_removed"]) for r in runs))
    # top genus of each animal (Results 2 quotes the dominant genera)
    def top(path):
        best = {}
        for r in read_tsv(path):
            if r["rank"] != "genus" or r["run_accession"] not in s1:
                continue
            v = float(r["share_of_bacterial_reads"])
            if r["run_accession"] not in best or v > best[r["run_accession"]][1]:
                best[r["run_accession"]] = (r["taxon"], v)
        return best
    tb, ta = top(s3a_old), top(s3a_new)
    for r in sorted(s1, key=lambda r: (s1[r]["host"], s1[r]["sample_id"])):
        add("Results 2", f"dominant genus and its share of bacterial reads: {s1[r]['sample_id']}", s1[r]["host"],
            f"{tb[r][0]} {100 * tb[r][1]:.0f}%", f"{ta[r][0]} {100 * ta[r][1]:.0f}%")
    # read-supported layer (Table 10 read column, copies per cell)
    for path_b, path_a in ((rs_before, rs_after),):
        b = {r["host_group"]: r for r in read_tsv(path_b)}
        a = {r["host_group"]: r for r in read_tsv(path_a)}
        for h, k in HOSTS:
            add("Results 4 and 6 / Table 10 / Figure 5B", "read-supported acquired genes", h, b[k]["genes"], a[k]["genes"])
            add("Results 4 and 6", "samples with a read-supported gene", h, b[k]["samples_with_read_supported_gene"],
                a[k]["samples_with_read_supported_gene"])
            add("Results 4 and 6", "read-supported gene list", h, b[k]["gene_list"], a[k]["gene_list"])
            add("Results 4 and 6", "copies per cell, sum over read-supported genes", h, b[k]["copies_per_cell_sum"],
                a[k]["copies_per_cell_sum"])
    # Campylobacter carriage
    cb = {r["run_accession"]: r for r in read_tsv(campy_before)}
    ca = {r["run_accession"]: r for r in read_tsv(campy_after)}
    for r in sorted(cb):
        if r not in s1:
            continue
        for col in ("carries_c_jejuni_mapq_none", "carries_c_jejuni_mapq10", "breadth_1x_id90_pct_mapq_none",
                    "copies_per_cell_id90_mapq_none"):
            if cb[r][col] != ca[r][col] or col.startswith("carries"):
                add("Results 5 (Campylobacter mapping)", f"{col}: {s1[r]['sample_id']}", s1[r]["host"], cb[r][col],
                    ca[r][col])
    write_tsv(out, ["section", "quantity", "host", "before", "after", "changed"], rows)
    print(f"{len(rows)} numbers, {sum(r['changed'] == 'yes' for r in rows)} changed")



# ------------------------------------------------------------------------------------------------ safe rule
def cmd_safe_reference(S, s1_path, s3a_path, out_table, out_species):
    """Safeguard 1. Carry-over species of a blank: species with a Bracken species row in the blank (S3a) whose share
    in any animal with >= carryover_min_cells cell equivalents (S1) is higher than in that blank. Blank read pairs
    whose Kraken2 call lies in such a species or in a never_in_reference taxon, and blank contigs whose Kraken2 label
    does, leave the reference."""
    ref = os.path.join(S["work_dir"], "reference")
    big = {r["run_accession"] for r in read_tsv(s1_path)
           if r["group"] == "sample" and float(r["cell_equivalents"]) >= S["carryover_min_cells"]}
    meta = {r["run_accession"]: r for r in read_tsv(S["samples"])}
    sp = [r for r in read_tsv(s3a_path) if r["rank"] == "species"]
    never = set(S["never_in_reference_taxa"])
    rows, srows = [], []
    with open(f"{ref}/contigs_safe.fa", "w") as both:
        for blank, run in sorted(S["blanks"].items()):
            bshare = {r["taxid"]: (r["taxon"], float(r["share_of_bacterial_reads"])) for r in sp
                      if r["run_accession"] == run}
            excl = {}
            for r in sp:
                if r["run_accession"] in big and r["taxid"] in bshare:
                    a = float(r["share_of_bacterial_reads"])
                    if a > bshare[r["taxid"]][1] and a > excl.get(r["taxid"], ("", 0))[1]:
                        excl[r["taxid"]] = (r["run_accession"], a)
            for t, (a_run, a) in sorted(excl.items(), key=lambda kv: bshare[kv[0]][0]):
                srows.append({"blank": blank, "species": bshare[t][0], "taxid": t,
                              "share_in_blank": fmt(bshare[t][1]), "max_share_in_animal_load_low": fmt(a),
                              "animal": meta[a_run]["sample_id"]})
            drop = set(excl) | never
            rep, _ = kraken_report(f"{ref}/{blank}.kraken2.report")
            bad_pairs = set()
            with gzip.open(f"{ref}/{blank}.kraken2.calls.gz", "rt") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if drop & set(rep.get(f[2], (0, 0, 0, [f[2]]))[3]):
                        bad_pairs.add(f[1])
            arep, _ = kraken_report(f"{S['assembly_dir']}/{run}/kraken2/report.txt")
            bad_contigs = set()
            with gzip.open(f"{S['assembly_dir']}/{run}/kraken2/contigs.tsv.gz", "rt") as fh:
                for line in fh:
                    f = line.split("\t")
                    t = f[2].rsplit("(taxid ", 1)[-1].rstrip(")") if "(taxid " in f[2] else "0"
                    if drop & set(arep.get(t, (0, 0, 0, [t]))[3]):
                        bad_contigs.add(f[1])
            n = defaultdict(int)
            with open(f"{ref}/{blank}.fa") as fin, open(f"{ref}/{blank}_safe.fa", "w") as out:
                for h in fin:
                    seq = fin.readline()
                    kind, name = h[1:].rstrip("\n").split("|", 1)
                    if kind == "contig":
                        keep = name not in bad_contigs
                        n["contigs_kept" if keep else "contigs_dropped"] += 1
                        if keep:
                            both.write(f">{blank}|{name}\n{seq}")
                    else:
                        keep = name not in bad_pairs
                        n["reads_kept" if keep else "reads_dropped"] += 1
                    if keep:
                        out.write(h + seq)
            rows.append({"blank": blank, "carryover_species": len(excl), **{k: n[k] for k in
                         ("contigs_kept", "contigs_dropped", "reads_kept", "reads_dropped")},
                         "pairs_called": len(bad_pairs) and "", "note": "reads = mates (both mates of a pair)"})
            print(blank, len(excl), dict(n))
    for r in rows:
        r.pop("pairs_called")
    write_tsv(out_table, list(rows[0]), rows)
    write_tsv(out_species, ["blank", "species", "taxid", "share_in_blank", "max_share_in_animal_load_low", "animal"], srows)


def cmd_safe_decision(S, src, run, candidates, bins, calls, removed_report, out, out_decision):
    cand = defaultdict(set)
    with gzip.open(candidates, "rt") as fh:
        for line in fh:
            name, mate, blank = line.rstrip("\n").split("\t")
            cand[name].add((mate, blank))
    own = set()
    with gzip.open(bins, "rt") as fh:
        for line in fh:
            own.add(line.split("\t")[0])
    final = {k: v for k, v in cand.items() if k not in own}
    rep, _ = kraken_report(removed_report)
    orig, _ = kraken_report(f"{src}/stage3d_reads_profile/runs/{run}/kraken2_main.report")
    call = {}
    with gzip.open(calls, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            call[f[1]] = f[2]
    loss = {}
    for t, name in S["gut_taxa"].items():
        before = orig.get(t, (0, 0, 0))[2]
        n = sum(1 for k in final if t in rep.get(call[k], (0, 0, 0, []))[3])
        loss[name] = (n, before)
    fails = [f"{k} {n} of {b}" for k, (n, b) in loss.items() if b and n / b >= S["gut_max_loss"]]
    cleaned = not fails
    with gzip.open(out, "wt", compresslevel=1) as o:
        if cleaned:
            for k in sorted(final):
                for mate, blank in sorted(final[k]):
                    o.write(f"{k}\t{mate}\t{blank}\n")
    row = {"run_accession": run, "candidate_pairs": len(cand),
           "candidate_pairs_matching_own_bins": len(set(cand) & own),
           "exact_rule_pairs_matching_own_bins": len(own),
           "pairs_removed": len(final) if cleaned else 0, "cleaned": "yes" if cleaned else "no",
           "reason_not_cleaned": "; ".join(fails),
           **{f"{k}_pairs_lost": n for k, (n, b) in loss.items()}}
    write_tsv(out_decision, list(row), [row])
    print(row)


# ------------------------------------------------------------------------------------------------ report
def load_run(S, src, run, method):
    w = f"{S['work_dir']}/runs/{method}/{run}"
    st3d = f"{src}/stage3d_reads_profile/runs/{run}"
    d = {"counts": read_tsv(f"{w}/counts.tsv")[0], "cells": read_tsv(f"{w}/cells.tsv")[0]}
    d["orig"], d["orig_total"] = kraken_report(f"{st3d}/kraken2_main.report")
    d["kept"], d["kept_total"] = kraken_report(f"{w}/kraken2_kept.report")
    d["rem"], d["rem_total"] = kraken_report(f"{w}/kraken2_removed.report")
    # Kraken2 classifies each pair on its own, so kept + removed must give the Stage 3d report taxon by taxon.
    pb, pr = int(d["counts"]["pairs_before"]), int(d["counts"]["pairs_removed"])
    if d["orig_total"] != pb or d["rem_total"] != pr or d["kept_total"] != pb - pr:
        sys.exit(f"{run}: pair totals differ: Stage 3d {d['orig_total']} vs {pb}, removed {d['rem_total']} vs {pr}")
    for t in set(d["orig"]) | set(d["kept"]) | set(d["rem"]):
        o = d["orig"].get(t, (0, 0, 0))[2]
        k = d["kept"].get(t, (0, 0, 0))[2]
        r = d["rem"].get(t, (0, 0, 0))[2]
        if o != k + r:
            sys.exit(f"{run}: taxid {t} Stage 3d {o} != kept {k} + removed {r}")
    d["bracken_orig"] = {lv: bracken_bacterial(f"{st3d}/bracken_main_{lv}.tsv", d["orig"]) for lv, _ in RANKS}
    d["bracken_kept"] = {lv: bracken_bacterial(f"{w}/bracken_kept_{lv}.tsv", d["kept"]) for lv, _ in RANKS}
    # pair -> blanks it matched; pair -> Kraken2 taxid of the removed pair
    match = defaultdict(set)
    with gzip.open(f"{w}/matches.tsv.gz", "rt") as fh:
        for line in fh:
            name, _, blank = line.rstrip("\n").split("\t")
            match[name].add(blank)
    contig = set()
    with gzip.open(f"{w}/contig_matches.tsv.gz", "rt") as fh:
        for line in fh:
            contig.add(line.split("\t")[0])
    d["pairs_contig"] = len(contig)
    calls = {}
    with gzip.open(f"{w}/kraken2_removed.calls.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            calls[f[1]] = f[2]
    if set(calls) != set(match):
        sys.exit(f"{run}: removed pairs in Kraken2 calls differ from matched pairs")
    d["match"], d["calls"] = match, calls
    dec = f"{w}/decision.tsv"
    d["decision"] = read_tsv(dec)[0] if os.path.exists(dec) else {}
    return d


def clade_removed_by_blank(d, taxid):
    """Removed pairs in the clade of taxid, split by the blank(s) they matched."""
    lin = d["rem"]
    out = defaultdict(int)
    for name, t in d["calls"].items():
        if taxid in lin.get(t, (0, 0, 0, []))[3]:
            bl = d["match"][name]
            out["Blank2"] += "Blank2" in bl
            out["Blank3"] += "Blank3" in bl
            out["Blank3_only"] += bl == {"Blank3"}
            out["Blank2_only"] += bl == {"Blank2"}
    return out


def blank_organisms(S, src):
    """Genera with >= blank_genus_min_share of a blank's bacterial Bracken genus reads: taxid -> (name, blanks)."""
    out = {}
    for blank, run in sorted(S["blanks"].items()):
        rep, _ = kraken_report(f"{src}/stage3d_reads_profile/runs/{run}/kraken2_main.report")
        prof = bracken_bacterial(f"{src}/stage3d_reads_profile/runs/{run}/bracken_main_G.tsv", rep)
        for t, (name, _, _, share) in prof.items():
            if share >= S["blank_genus_min_share"]:
                out.setdefault(t, [name, {}])[1][blank] = share
    return out


def cmd_report(S, which, src, outdir, method, extra):
    runs = S["pilot"] if which == "pilot" else S["animals"]
    if which == "all":
        # pilot animals first, then the others in sample-sheet order
        runs = list(S["pilot"]) + [r for r in S["animals"] if r not in S["pilot"]]
    meta = {r["run_accession"]: r for r in read_tsv(S["samples"])}
    data = {r: load_run(S, src, r, method) for r in runs}
    print(f"{len(runs)} runs loaded; Kraken2 kept + removed == Stage 3d for every taxon")

    # ---- by animal
    by_animal = []
    for r in runs:
        d, c, ce = data[r], data[r]["counts"], data[r]["cells"]
        pb, pr = int(c["pairs_before"]), int(c["pairs_removed"])
        bb = d["orig"].get(BACTERIA, (0, 0, 0))[2]
        br = d["rem"].get(BACTERIA, (0, 0, 0))[2]
        by_animal.append({
            "run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"],
            "pairs_before": pb, "pairs_removed": pr, "pairs_after": pb - pr, "pct_pairs_removed": pct(pr, pb),
            "pairs_matching_Blank2": c["pairs_matching_Blank2"], "pairs_matching_Blank3": c["pairs_matching_Blank3"],
            "pairs_matching_both_blanks": c["pairs_matching_both_blanks"],
            "pairs_matching_blank_contigs": d["pairs_contig"],
            "bacterial_pairs_before": bb, "bacterial_pairs_removed": br, "bacterial_pairs_after": bb - br,
            "pct_bacterial_pairs_removed": pct(br, bb),
            "bacterial_share_before": fmt(bb / pb if pb else 0), "bacterial_share_after":
                fmt((bb - br) / (pb - pr) if pb - pr else 0),
            "unclassified_pairs_removed": d["rem"].get("0", (0, 0, 0))[2],
            "cell_equivalents_before": f"{float(ce['cells_before']):.2f}",
            "cell_equivalents_removed": f"{float(ce['cells_removed']):.2f}",
            "cell_equivalents_after": f"{float(ce['cells_after']):.2f}",
            "marker_reads_removed": ce["marker_reads_removed"],
            "candidate_pairs": d["decision"].get("candidate_pairs", ""),
            "candidate_pairs_matching_own_bins": d["decision"].get("candidate_pairs_matching_own_bins", ""),
            "cleaned": d["decision"].get("cleaned", "yes"),
            "reason_not_cleaned": d["decision"].get("reason_not_cleaned", ""),
        })
    write_tsv(f"{outdir}/by_animal.tsv", list(by_animal[0]), by_animal)

    # ---- taxa losing most (Kraken2 clade pairs removed, and Bracken before/after)
    taxa = []
    for r in runs:
        d = data[r]
        for lv, rank in RANKS:
            rows = []
            for t, (rk, name, n_rem, lin) in d["rem"].items():
                if rk != lv or BACTERIA not in lin or n_rem == 0:
                    continue
                before = d["orig"][t][2]
                bo = d["bracken_orig"][lv].get(t, ("", 0, 0, 0.0))
                bk = d["bracken_kept"][lv].get(t, ("", 0, 0, 0.0))
                rows.append({"run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"],
                             "rank": rank, "taxon": name, "taxid": t, "kraken2_pairs_before": before,
                             "kraken2_pairs_removed": n_rem, "pct_kraken2_pairs_removed": pct(n_rem, before),
                             "bracken_reads_before": bo[2], "bracken_reads_after": bk[2],
                             "bracken_share_before": fmt(bo[3]), "bracken_share_after": fmt(bk[3])})
            rows.sort(key=lambda x: (-x["kraken2_pairs_removed"], x["taxon"]))
            for i, x in enumerate(rows, 1):
                x["rank_in_animal"] = i
            taxa += rows
    cols = ["run_accession", "sample_id", "host", "rank", "rank_in_animal", "taxon", "taxid", "kraken2_pairs_before",
            "kraken2_pairs_removed", "pct_kraken2_pairs_removed", "bracken_reads_before", "bracken_reads_after",
            "bracken_share_before", "bracken_share_after"]
    write_tsv(f"{outdir}/taxa_losing_most.tsv", cols, taxa)

    # ---- named gut taxa (Kraken2 clade pairs before and removed)
    gut = []
    for r in runs:
        d = data[r]
        for t, name in S["gut_taxa"].items():
            before = d["orig"].get(t, (0, 0, 0))[2]
            rem = d["rem"].get(t, (0, 0, 0))[2]
            by = clade_removed_by_blank(d, t)
            gut.append({"run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"],
                        "taxon": name, "taxid": t, "kraken2_pairs_before": before, "kraken2_pairs_removed": rem,
                        "pct_removed": pct(rem, before), "removed_matching_Blank2": by["Blank2"],
                        "removed_matching_Blank3": by["Blank3"],
                        "loses_over_1pct": "yes" if before and rem / before > S["loss_report_share"] else "no"})
    write_tsv(f"{outdir}/gut_taxa.tsv", list(gut[0]), gut)

    # ---- every bacterial taxon (order, family, genus, species) losing more than loss_report_share of its pairs
    over = []
    ranks = {"O": "order", "F": "family", "G": "genus", "S": "species"}
    for r in runs:
        d = data[r]
        rows = []
        for t, (rk, name, n_rem, lin) in d["rem"].items():
            if rk not in ranks or BACTERIA not in lin or n_rem == 0:
                continue
            before = d["orig"][t][2]
            if n_rem / before > S["loss_report_share"]:
                rows.append({"run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"],
                             "rank": ranks[rk], "taxon": name, "taxid": t, "kraken2_pairs_before": before,
                             "kraken2_pairs_removed": n_rem, "pct_removed": pct(n_rem, before),
                             "named_gut_taxon": "yes" if t in S["gut_taxa"] else "no"})
        rows.sort(key=lambda x: ("OFGS".index([k for k, v in ranks.items() if v == x["rank"]][0]),
                                 -x["kraken2_pairs_removed"], x["taxon"]))
        over += rows
    cols = ["run_accession", "sample_id", "host", "rank", "taxon", "taxid", "kraken2_pairs_before",
            "kraken2_pairs_removed", "pct_removed", "named_gut_taxon"]
    write_tsv(f"{outdir}/taxa_losing_over_1pct.tsv", cols, over)

    # ---- blank organisms
    org = blank_organisms(S, src)
    borg = []
    tot = defaultdict(lambda: defaultdict(int))
    for r in runs:
        d = data[r]
        for t, (name, bl) in sorted(org.items(), key=lambda kv: kv[1][0]):
            before = d["orig"].get(t, (0, 0, 0))[2]
            rem = d["rem"].get(t, (0, 0, 0))[2]
            by = clade_removed_by_blank(d, t)
            row = {"run_accession": r, "sample_id": meta[r]["sample_id"], "host": meta[r]["host"], "genus": name,
                   "taxid": t, "abundant_in": ";".join(sorted(bl)),
                   "Blank2_genus_share": fmt(bl.get("Blank2", 0.0)), "Blank3_genus_share": fmt(bl.get("Blank3", 0.0)),
                   "kraken2_pairs_before": before, "kraken2_pairs_removed": rem, "pct_removed": pct(rem, before),
                   "removed_matching_Blank2": by["Blank2"], "removed_matching_Blank3": by["Blank3"],
                   "removed_matching_Blank2_only": by["Blank2_only"], "removed_matching_Blank3_only": by["Blank3_only"]}
            borg.append(row)
            for k in ("kraken2_pairs_before", "kraken2_pairs_removed", "removed_matching_Blank2",
                      "removed_matching_Blank3", "removed_matching_Blank2_only", "removed_matching_Blank3_only"):
                tot[t][k] += row[k]
    for t, (name, bl) in sorted(org.items(), key=lambda kv: kv[1][0]):
        x = tot[t]
        borg.append({"run_accession": "all", "sample_id": f"all {len(runs)} animals", "host": "all", "genus": name,
                     "taxid": t, "abundant_in": ";".join(sorted(bl)),
                     "Blank2_genus_share": fmt(bl.get("Blank2", 0.0)), "Blank3_genus_share": fmt(bl.get("Blank3", 0.0)),
                     **x, "pct_removed": pct(x["kraken2_pairs_removed"], x["kraken2_pairs_before"])})
    write_tsv(f"{outdir}/blank_organisms.tsv", list(borg[0]), borg)

    if which == "all":
        build_all(S, src, runs, meta, data, by_animal, outdir, *extra)



def cmd_methods(S, pilot_dir, out):
    rows = []
    keep = ["pairs_before", "pairs_removed", "pct_pairs_removed", "pairs_matching_Blank2", "pairs_matching_Blank3",
            "bacterial_pairs_removed", "pct_bacterial_pairs_removed", "bacterial_share_before", "bacterial_share_after",
            "cell_equivalents_before", "cell_equivalents_after"]
    for m in S["methods"]:
        for x in read_tsv(f"{pilot_dir}/{m}/by_animal.tsv"):
            rows.append({"method": m, "run_accession": x["run_accession"], "sample_id": x["sample_id"],
                         "host": x["host"], **{k: x[k] for k in keep}})
    write_tsv(out, list(rows[0]), rows)


# ------------------------------------------------------------------------------------------------ step 2
S3A_SRC = "Kraken2 + Bracken of the kept read pairs (blank_read_removal), Stage 3d settings"


def build_s3a(S, src, runs, meta, data, ratio=0.1):
    """S3a rows (supplement_s3.py layout): animals from the kept pairs, blanks from their Stage 3d profiles."""
    prof = {}
    for blank, run in S["blanks"].items():
        rep, _ = kraken_report(f"{src}/stage3d_reads_profile/runs/{run}/kraken2_main.report")
        prof[run] = {lv: bracken_bacterial(f"{src}/stage3d_reads_profile/runs/{run}/bracken_main_{lv}.tsv", rep)
                     for lv, _ in RANKS}
    for r in runs:
        prof[r] = data[r]["bracken_kept"]
    blanks = {run: blank for blank, run in sorted(S["blanks"].items())}
    order = [r["run_accession"] for r in read_tsv(S["samples"])]
    rows = []
    for run in [r for r in order if r in prof]:
        for lv, rank in RANKS:
            p = prof[run][lv]
            for taxid, (name, k2, reads, share) in sorted(p.items(), key=lambda kv: (-kv[1][2], kv[1][0])):
                bshare = {lab: prof[b][lv].get(taxid, ("", 0, 0, 0.0))[3] for b, lab in blanks.items()}
                flag = "blank control" if run in blanks else (
                    ";".join(lab for lab, x in bshare.items() if share > 0 and x > ratio * share) or "no")
                rows.append({"run_accession": run, "sample_id": meta[run]["sample_id"],
                             "host": meta[run]["host"] or "missing", "rank": rank, "taxon": name, "taxid": taxid,
                             "kraken2_reads": k2, "reads": reads, "share_of_bacterial_reads": f"{share:.6g}",
                             **{f"{lab}_share": f"{x:.6g}" for lab, x in bshare.items()}, "blank_flag": flag})
    return rows, prof


def build_all(S, src, runs, meta, data, by_animal, outdir, s3a_out, s3a_cols, s3d_out, s3d_cols, fig_s1,
              fig_settings):
    import pandas as pd

    F = json.loads(fig_settings)
    supdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "supplement")
    s3a_old = read_tsv(f"{supdir}/S3a_read_profiles.tsv")
    host_of = {r["run_accession"]: r["host"] for r in s3a_old}
    rows, prof = build_s3a(S, src, runs, meta, data)
    for r in rows:
        r["host"] = host_of[r["run_accession"]]
    cols = list(s3a_old[0].keys())
    write_tsv(s3a_out, cols, rows)
    old_cols = read_tsv(f"{supdir}/S3a_read_profiles.columns.tsv")
    desc = []
    for c in old_cols:
        d = c["description"]
        if c["column"] in ("kraken2_reads", "reads", "share_of_bacterial_reads"):
            d += " Animals: after read-level blank removal (read pairs with a mate occurring at 100% identity over " \
                 "its full length in the Blank2 or Blank3 contigs or reads removed); the two blanks: their own " \
                 "Stage 3d profile, unchanged."
        if c["column"] == "blank_flag":
            d = d.replace("Stage 3d blank flag", "Blank flag of S3a, recomputed on the cleaned animal profile")
        desc.append((c["column"], d))
    write_columns(s3a_cols, desc)
    # The blanks' rows must be S3a's own rows.
    old_blank = [r for r in s3a_old if r["run_accession"] in S["blanks"].values()]
    new_blank = [{k: str(v) for k, v in r.items()} for r in rows if r["run_accession"] in S["blanks"].values()]
    if old_blank != new_blank:
        sys.exit("S3a blank rows not reproduced")
    print(f"S3a blank-removed: {len(rows)} rows; the {len(new_blank)} blank rows equal S3a")

    # Species found in a blank (any Bracken species row of Blank2 or Blank3).
    blank_species = set()
    for run in S["blanks"].values():
        blank_species |= set(prof[run]["S"])
    old_species = defaultdict(dict)
    for r in s3a_old:
        if r["rank"] == "species":
            old_species[r["run_accession"]][r["taxid"]] = float(r["share_of_bacterial_reads"])

    # Blank reads per megabase of the 508 analysis bins (blank_similar_contigs contig table, scored contigs).
    bins508 = {r["bin_id"] if "bin_id" in r else r["bin"] for r in read_tsv(f"{src}/bin_set_508/bin_function_table_508.tsv")}
    ct = pd.read_csv(f"{src}/blank_similar_contigs/contig_table.tsv.gz", sep="\t",
                     usecols=["run_accession", "contig_bp", "bin", "blank_read_total"])
    ct = ct[ct["bin"].isin(bins508)]
    bin_stats = ct.groupby("run_accession").agg(bp=("contig_bp", "sum"), blank=("blank_read_total", "sum"))

    bl_genera = F["blank_genera"]
    s3d = []
    for a in by_animal:
        r = a["run_accession"]
        before = old_species[r]
        after = {t: v[3] for t, v in prof[r]["S"].items()}
        g_before = sum(float(x["share_of_bacterial_reads"]) for x in s3a_old
                       if x["run_accession"] == r and x["rank"] == "genus" and x["taxon"] in bl_genera)
        g_after = sum(v[3] for t, v in prof[r]["G"].items() if v[0] in bl_genera)
        bs = bin_stats.loc[r] if r in bin_stats.index else None
        s3d.append({
            "run_accession": r, "sample_id": a["sample_id"], "host": host_of[r],
            "host_free_pairs": a["pairs_before"], "pairs_removed": a["pairs_removed"], "pairs_after": a["pairs_after"],
            "pct_pairs_removed": a["pct_pairs_removed"],
            "pairs_matching_Blank2": a["pairs_matching_Blank2"], "pairs_matching_Blank3": a["pairs_matching_Blank3"],
            "pairs_matching_blank_contigs": a["pairs_matching_blank_contigs"],
            "candidate_pairs": a["candidate_pairs"],
            "candidate_pairs_matching_own_bins": a["candidate_pairs_matching_own_bins"],
            "cleaned": a["cleaned"], "reason_not_cleaned": a["reason_not_cleaned"],
            "bacterial_pairs_before": a["bacterial_pairs_before"], "bacterial_pairs_removed": a["bacterial_pairs_removed"],
            "pct_bacterial_pairs_removed": a["pct_bacterial_pairs_removed"],
            "bacterial_share_before": a["bacterial_share_before"], "bacterial_share_after": a["bacterial_share_after"],
            "cell_equivalents_before": a["cell_equivalents_before"], "cell_equivalents_after": a["cell_equivalents_after"],
            "blank_species_share_before": fmt(sum(v for t, v in before.items() if t in blank_species)),
            "blank_species_share_after": fmt(sum(v for t, v in after.items() if t in blank_species)),
            "blank_genera_share_before": fmt(g_before), "blank_genera_share_after": fmt(g_after),
            "blank_like_before": "yes" if g_before >= F["blank_like_share"] else "no",
            "blank_like_after": "yes" if g_after >= F["blank_like_share"] else "no",
            "analysis_bins_mb": f"{bs['bp'] / 1e6:.3f}" if bs is not None else "0",
            "blank_reads_per_mb_bins": f"{bs['blank'] / bs['bp'] * 1e6:.2f}" if bs is not None and bs["bp"] else "NA",
        })
    s3d_desc = [
        ("run_accession", "SRA run accession (PRJNA1204523)."),
        ("sample_id", "Sample name of the SRA run."),
        ("host", "Host animal as in the sample sheet."),
        ("host_free_pairs", "Host-free read pairs (S1 `host_free_pairs`), the input of the removal."),
        ("pairs_removed", "Read pairs removed: at least one mate occurs at 100% identity over its full length in the "
                          "safe Blank2 or Blank3 reference (the blank's MEGAHIT contigs >= 500 bp and both mates of "
                          "its host-free reads, without carry-over species and Chordata; bowtie2 end-to-end, minimum "
                          "score 0, no N), and no mate aligns at >= 99% to a bin of the animal."),
        ("pairs_after", "host_free_pairs - pairs_removed: the input of the cleaned Kraken2/Bracken profile."),
        ("pct_pairs_removed", "100 x pairs_removed / host_free_pairs."),
        ("pairs_matching_Blank2", "Removed pairs with a mate in the Blank2 reference (a pair can match both blanks)."),
        ("pairs_matching_Blank3", "Removed pairs with a mate in the Blank3 reference."),
        ("pairs_matching_blank_contigs", "Removed pairs with a mate occurring exactly (same rule) in a contig of "
                                         "either blank's assembly, not only in its reads."),
        ("candidate_pairs", "Pairs with a mate occurring exactly in the safe blank reference (carry-over species and "
                            "Chordata left out of the reference), before the bin check."),
        ("candidate_pairs_matching_own_bins", "Candidate pairs with a mate aligning end to end at >= 99% identity to a "
                                              "refined bin of the same animal; these pairs are kept."),
        ("cleaned", "`yes` when the removal is applied to the animal; `no` when a named gut taxon (Escherichia, "
                    "Campylobacter, Bacteroidales, Lactobacillales) would lose 1% or more of its Kraken2 pairs."),
        ("reason_not_cleaned", "The gut taxa that would lose 1% or more (pairs lost of pairs), when not cleaned."),
        ("bacterial_pairs_before", "Pairs in the Kraken2 Bacteria clade of the Stage 3d report (confidence 0.1)."),
        ("bacterial_pairs_removed", "Removed pairs that Kraken2 (same index and settings) places in Bacteria."),
        ("pct_bacterial_pairs_removed", "100 x bacterial_pairs_removed / bacterial_pairs_before."),
        ("bacterial_share_before", "bacterial_pairs_before / host_free_pairs (S1 `kraken2_bacterial_share`)."),
        ("bacterial_share_after", "Bacterial pairs after removal / pairs_after."),
        ("cell_equivalents_before", "S1 `cell_equivalents` (ko30 marker genes, Stage 2)."),
        ("cell_equivalents_after", "cell_equivalents_before minus the ko30 cells of the removed reads (same DIAMOND "
                                   "settings and count rule)."),
        ("blank_species_share_before", "Share of the animal's bacterial Bracken species reads (S3a) in species that "
                                       "also have a Bracken species row in Blank2 or Blank3."),
        ("blank_species_share_after", "The same share on the cleaned species profile."),
        ("blank_genera_share_before", "Share of bacterial Bracken genus reads in the seven blank genera (the "
                                      "blank-like rule), S3a."),
        ("blank_genera_share_after", "The same share on the cleaned genus profile."),
        ("blank_like_before", "Blank-like by the seven-genus rule (>= 50%), S3a."),
        ("blank_like_after", "Blank-like by the same rule on the cleaned genus profile."),
        ("analysis_bins_mb", "Megabases of the animal's 508-analysis-set bins scored by blank_similar_contigs "
                             "(contig set B, >= 1.5 kb); 0 when the animal has no analysis bin."),
        ("blank_reads_per_mb_bins", "Blank reads aligned to those bin contigs (blank_similar_contigs `blank_read_total`"
                                    ", >= 99% identity over >= 90% of the read) per megabase; NA without bins."),
    ]
    if [c for c, _ in s3d_desc] != list(s3d[0]):
        sys.exit("S3d columns and dictionary differ")
    write_tsv(s3d_out, list(s3d[0]), s3d)
    write_columns(s3d_cols, s3d_desc)

    # Figure 2 input: S1 with the cleaned cell equivalents of the animals (blanks unchanged).
    cmd_s1_copy(S, S["final_method"], f"{supdir}/S1_samples.tsv", fig_s1)
    print(f"S3d {len(s3d)} rows; blank-like after: {sum(x['blank_like_after'] == 'yes' for x in s3d)}")


def main():
    cmd, S = sys.argv[1], json.loads(sys.argv[2])
    a = sys.argv[3:]
    if cmd == "reference":
        cmd_reference(S, *a)
    elif cmd == "kmer_index":
        cmd_kmer_index(S, *a)
    elif cmd == "kmer_match":
        cmd_kmer_match(S, *a)
    elif cmd == "split":
        cmd_split(S, *a)
    elif cmd == "cells":
        cmd_cells(S, *a)
    elif cmd == "report":
        cmd_report(S, a[0], a[1], a[2], a[3], a[4:])
    elif cmd == "cells_check":
        cmd_cells_check(S, *a)
    elif cmd == "tiers":
        cmd_tiers(S, *a)
    elif cmd == "resistance_view":
        cmd_resistance_view(S, *a)
    elif cmd == "resistance_compare":
        cmd_resistance_compare(S, *a)
    elif cmd == "figure5_settings":
        cmd_figure5_settings(S, *a)
    elif cmd == "campy_view":
        cmd_campy_view(S, *a)
    elif cmd == "mapping_compare":
        cmd_mapping_compare(S, *a)
    elif cmd == "s1_copy":
        cmd_s1_copy(S, *a)
    elif cmd == "manuscript_numbers":
        cmd_manuscript_numbers(S, *a)
    elif cmd == "safe_reference":
        cmd_safe_reference(S, *a)
    elif cmd == "safe_decision":
        cmd_safe_decision(S, *a)
    elif cmd == "methods":
        cmd_methods(S, *a)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
