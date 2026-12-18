"""Origin of the extraction blank reads in the animal assemblies (rule blank_read_origin).

Reads: the host-free reads of both blanks, each mate counted as one read (`<run>:<pair>:<mate>`). Denominators are
all host-free reads of the blank.
Match: a read matches an animal when one of its minimap2 alignments (`-x sr -c`, every primary, secondary and
supplementary line) to the animal's contigs >= `min_contig_bp` has identity = matching bases / alignment columns
>= `min_identity` and covers >= `min_query_cover` of the read length.
Blank genera: a read is a blank-genus read when its pair's Kraken2 call (Stage 3d index, `kraken2_confidence`) is the
genus or lies below one of `blank_genera` in the Kraken2 report tree. Unclassified pairs and calls above genus level
belong to no genus.

Outputs (shares are of the blank's reads, NA when the denominator is 0):
- blank_read_origin.tsv: one row per blank x animal (`scope` animal) plus one row per blank over all animals
  (`scope` all_animals: reads matching at least one animal, the share explained by the assemblies). Columns: reads
  and reads matched, share; the same for the blank-genus reads together.
- blank_read_origin_genera.tsv: the same per blank genus, one row per blank x genus x animal plus the all_animals row.

usage:
  blank_read_origin.py reads '<runs>' <fasta.gz out> <counts out> <r1 r2 per run ...>
  blank_read_origin.py contigs <settings json> <contigs.fa> <out fasta>
  blank_read_origin.py hits <settings json> <out tsv.gz>   (PAF on stdin)
  blank_read_origin.py tables <settings json> <table out> <genera out>
"""
import csv
import gzip
import json
import os
import sys
from collections import Counter, defaultdict


def write(path, rows, fields):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    op = gzip.open(path, "wt", newline="", compresslevel=6) if path.endswith(".gz") else open(path, "w", newline="")
    with op as h:
        w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)


def share(n, d):
    return "NA" if d == 0 else f"{n / d:.6f}"


def cmd_reads(runs, out_fa, out_counts, files):
    runs = runs.split()
    if len(files) != 2 * len(runs):
        sys.exit("need r1 and r2 per run")
    rows = []
    with gzip.open(out_fa, "wt", compresslevel=6) as out:
        for i, run in enumerate(runs):
            n = Counter()
            for mate, path in ((1, files[2 * i]), (2, files[2 * i + 1])):
                with gzip.open(path, "rt") as h:
                    for k, line in enumerate(h):
                        if k % 4 == 0:
                            pair = line[1:].split()[0]
                        elif k % 4 == 1:
                            out.write(f">{run}:{pair}:{mate}\n{line}")
                            n[mate] += 1
            if n[1] != n[2]:
                sys.exit(f"{run}: mate counts differ {n[1]} vs {n[2]}")
            rows.append({"run_accession": run, "read_pairs": n[1], "reads": n[1] + n[2]})
            print(run, dict(n))
    write(out_counts, rows, ["run_accession", "read_pairs", "reads"])


def cmd_contigs(settings, contigs, out_fa):
    s = json.loads(settings)
    min_bp = int(s["min_contig_bp"])
    kept = n = bp = 0

    def flush(name, seq):
        nonlocal kept, bp
        if name is not None and len(seq) >= min_bp:
            out.write(f">{name}\n{seq}\n")
            kept += 1
            bp += len(seq)

    with open(contigs) as h, open(out_fa, "w") as out:
        name, parts = None, []
        for line in h:
            if line.startswith(">"):
                flush(name, "".join(parts))
                name, parts = line[1:].split()[0], []
                n += 1
            else:
                parts.append(line.strip())
        flush(name, "".join(parts))
    print(f"contigs {n}, kept >= {min_bp} bp: {kept} ({bp} bp)")
    if kept == 0:
        sys.exit("no contig kept")


def cmd_hits(settings, out):
    s = json.loads(settings)
    min_id, min_cov = float(s["min_identity"]), float(s["min_query_cover"])
    best = {}
    lines = 0
    for line in sys.stdin:
        f = line.split("\t", 12)
        lines += 1
        qlen, qs, qe, matches, cols = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
        ident, cov = matches / cols, (qe - qs) / qlen
        if ident >= min_id and cov >= min_cov:
            if f[0] not in best or ident > best[f[0]][0]:
                best[f[0]] = (ident, cov)
    rows = [{"read": r, "identity": f"{i:.4f}", "read_cover": f"{c:.4f}"} for r, (i, c) in sorted(best.items())]
    write(out, rows, ["read", "identity", "read_cover"])
    print(f"alignment lines {lines}, reads matched {len(rows)}")


def genus_of_taxid(report):
    """taxid -> genus name for every taxon at or below a genus in a Kraken2 report."""
    out, stack = {}, []  # stack of (depth, rank, name)
    with open(report) as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            rank, taxid, raw = f[3], f[4], f[5]
            depth = (len(raw) - len(raw.lstrip(" "))) // 2
            while stack and stack[-1][0] >= depth:
                stack.pop()
            stack.append((depth, rank, raw.strip()))
            g = next((nm for _, rk, nm in reversed(stack) if rk == "G"), None)
            if g is not None:
                out[taxid] = g
    return out


def cmd_tables(settings, out_table, out_genera):
    S = json.loads(settings)
    genera = list(S["blank_genera"])
    s1 = {r["run_accession"]: r for r in csv.DictReader(open(S["s1"]), delimiter="\t")}
    blanks, animals = S["blanks"], S["animals"]
    blabel = {b: s1[b]["sample_id"].split("_")[0] for b in blanks}
    totals = {r["run_accession"]: int(r["reads"]) for r in csv.DictReader(open(S["counts"]), delimiter="\t")}

    # Kraken2 genus of every pair -> blank genus of every read (both mates)
    pair_genus = {}
    for calls, report in zip(S["calls"], S["reports"]):
        run = os.path.basename(calls).split(".")[0]
        g_of = genus_of_taxid(report)
        n, ng = 0, Counter()
        with gzip.open(calls, "rt") as h:
            for line in h:
                cu, pair, taxid = line.rstrip("\n").split("\t")[:3]
                n += 1
                g = g_of.get(taxid) if cu == "C" else None
                if g in genera:
                    pair_genus[f"{run}:{pair}"] = g
                    ng[g] += 1
        if 2 * n != totals[run]:
            sys.exit(f"{run}: Kraken2 pairs {n} x 2 != reads {totals[run]}")
        print(run, "pairs", n, "blank-genus pairs", dict(ng))

    def genus(read):
        return pair_genus.get(read.rsplit(":", 1)[0])

    gen_total = {b: Counter() for b in blanks}
    for key, g in pair_genus.items():
        gen_total[key.split(":")[0]][g] += 2

    matched = {}  # animal -> {blank: set(reads)}
    for path in S["hits"]:
        a = os.path.basename(path).split(".")[0]
        by = defaultdict(set)
        with gzip.open(path, "rt") as h:
            next(h)
            for line in h:
                read = line.split("\t", 1)[0]
                by[read.split(":", 1)[0]].add(read)
        matched[a] = by
    if sorted(matched) != sorted(animals):
        sys.exit("hits do not cover the animals")

    rows, grows = [], []
    order = sorted(animals, key=lambda r: (s1[r]["host"], s1[r]["sample_id"]))
    for b in blanks:
        union = set()
        scopes = []
        for a in order:
            union |= matched[a][b]
            scopes.append(("animal", a, matched[a][b]))
        scopes.append(("all_animals", "", union))
        gt = sum(gen_total[b].values())
        for scope, a, reads in scopes:
            gc = Counter(genus(r) for r in reads)
            gc.pop(None, None)
            gm = sum(gc.values())
            base = {"blank": blabel[b], "blank_run": b, "scope": scope, "run_accession": a,
                    "sample_id": s1[a]["sample_id"] if a else "all 60 animals" if len(animals) == 60 else "all animals",
                    "host": s1[a]["host"] if a else ""}
            rows.append({**base, "blank_reads": totals[b], "blank_reads_matched": len(reads),
                         "blank_reads_matched_share": share(len(reads), totals[b]),
                         "blank_genus_reads": gt, "blank_genus_reads_matched": gm,
                         "blank_genus_reads_matched_share": share(gm, gt)})
            for g in genera:
                grows.append({**base, "genus": g, "genus_reads": gen_total[b][g], "genus_reads_matched": gc[g],
                              "genus_reads_matched_share": share(gc[g], gen_total[b][g])})
        print(b, "reads", totals[b], "matched any animal", len(union), share(len(union), totals[b]),
              "blank-genus", gt)
    base_f = ["blank", "blank_run", "scope", "run_accession", "sample_id", "host"]
    write(out_table, rows, base_f + ["blank_reads", "blank_reads_matched", "blank_reads_matched_share",
                                     "blank_genus_reads", "blank_genus_reads_matched",
                                     "blank_genus_reads_matched_share"])
    write(out_genera, grows, base_f + ["genus", "genus_reads", "genus_reads_matched", "genus_reads_matched_share"])


if __name__ == "__main__":
    mode, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else (None, [])
    if mode == "reads" and len(args) >= 5:
        cmd_reads(args[0], args[1], args[2], args[3:])
    elif mode == "contigs" and len(args) == 3:
        cmd_contigs(*args)
    elif mode == "hits" and len(args) == 2:
        cmd_hits(*args)
    elif mode == "tables" and len(args) == 3:
        cmd_tables(*args)
    else:
        sys.exit(__doc__)
