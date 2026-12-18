"""Plant taxa contig hits: Stage 3c contigs of at least min_length against the reference genomes of
config/plant_pathogen_taxa.tsv.

Subcommands (one per rule in workflow/rules/plant_taxa_contigs.smk):

  refs   <ref_meta.tsv> <ref_dir> <refs.fa>
         All reference genomes in one FASTA, every sequence renamed <accession>|<sequence id>.
  long   <contigs.fa> '<settings json>' <long.fa>
         The run's contigs of at least min_length.
  pairs  <long.fa> <paf> '<settings json>' <pairs.tsv>
         Candidate contig x reference pairs from minimap2: the union of the contig covered by that reference's
         alignments reaches prefilter_min_cover, at alignment identity >= prefilter_min_identity.
  anib   <pairs.tsv> <long.fa> <ref_dir> <blastn> <threads> <tmp> <anib.tsv>
         ANIb (Goris et al. 2007) of each candidate contig against each candidate reference.
  table  <samples.tsv> <runs file> <asm_dir> <bin_all_dir> <bin_analysis_dir> <ref_meta.tsv> '<settings json>'
         <out.tsv> <anib.tsv ...>
         One row per contig whose best ANIb reaches species_ani over at least min_aligned_fraction.
"""

import collections
import csv
import gzip
import json
import os
import pathlib
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

FRAG = 1020
COLS = ["run_accession", "sample_id", "host", "batch", "group", "contig", "length_bp", "mean_depth",
        "kraken2_label", "kraken2_taxid", "bin", "bin_quality", "low_quality_bin",
        "best_accession", "best_genus", "best_species", "best_pathovar", "best_reported_plant_role",
        "anib_ani", "anib_aligned_fraction", "anib_fragments", "refs_ge_species_ani", "refs_compared"]


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def fasta(path):
    name, seq = None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif name is not None:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def cmd_refs(ref_meta, ref_dir, out_fa):
    n = 0
    with open(out_fa, "w") as out:
        for r in read_tsv(ref_meta):
            acc = r["refseq_accession"]
            for name, seq in fasta(os.path.join(ref_dir, f"{acc}.fna")):
                out.write(f">{acc}|{name}\n{seq}\n")
                n += 1
    print(f"refs: {n} sequences")


def cmd_long(contigs, settings, out_fa):
    s = json.loads(settings)
    kept = total = 0
    with open(out_fa, "w") as out:
        for name, seq in fasta(contigs):
            total += 1
            if len(seq) >= s["min_length"]:
                out.write(f">{name}\n{seq}\n")
                kept += 1
    print(f"long: {kept} of {total} contigs >= {s['min_length']} bp")


def union_len(intervals):
    total, end = 0, -1
    for a, b in sorted(intervals):
        if b > end:
            total += b - max(a, end)
            end = b
    return total


def cmd_pairs(long_fa, paf, settings, out_tsv):
    s = json.loads(settings)
    spans = collections.defaultdict(list)
    lengths = {}
    with open(paf) as handle:
        for line in handle:
            f = line.split("\t")
            qlen, qs, qe, matches, alen = int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
            if alen and matches / alen >= s["prefilter_min_identity"]:
                key = (f[0], f[5].split("|")[0])
                spans[key].append((qs, qe))
                lengths[f[0]] = qlen
    rows = [(c, acc) for (c, acc), iv in spans.items() if union_len(iv) >= s["prefilter_min_cover"] * lengths[c]]
    with open(out_tsv, "w") as out:
        out.write("contig\trefseq_accession\n")
        for c, acc in sorted(rows):
            out.write(f"{c}\t{acc}\n")
    print(f"pairs: {len(rows)} over {len({c for c, _ in rows})} contigs")


def anib_batch(contigs, seqs, ref, blastn, tmp):
    """ANIb for many contigs against one reference: every contig cut into 1020 bp fragments, one blastn run; a
    fragment counts when aligned over >= 70% of its length at >= 30% identity (as plant_taxa_screen.py)."""
    os.makedirs(tmp, exist_ok=True)
    frags = os.path.join(tmp, "frags.fa")
    n = collections.Counter()
    with open(frags, "w") as out:
        for c in contigs:
            s = seqs[c]
            for i in range(0, len(s) - FRAG + 1, FRAG):
                out.write(f">{c}@{i}\n{s[i:i + FRAG]}\n")
                n[c] += 1
    res = subprocess.run([blastn, "-query", frags, "-subject", ref, "-task", "blastn", "-xdrop_gap_final", "150",
                          "-penalty", "-1", "-reward", "1", "-dust", "no", "-max_target_seqs", "1", "-max_hsps", "1",
                          "-outfmt", "6 qseqid pident length gaps"], capture_output=True, text=True, check=True).stdout
    shutil.rmtree(tmp)
    best = {}
    for line in res.splitlines():
        f = line.split("\t")
        if f[0] not in best:
            best[f[0]] = (float(f[1]), int(f[2]) - int(f[3]))
    ok = collections.defaultdict(list)
    for q, (p, a) in best.items():
        if p >= 30 and a >= 0.7 * FRAG:
            ok[q.rsplit("@", 1)[0]].append(p)
    return [(c, sum(ok[c]) / len(ok[c]) if ok[c] else None, len(ok[c]) / n[c], n[c]) for c in contigs]


def cmd_anib(pairs_tsv, long_fa, ref_dir, blastn, threads, tmp, out_tsv):
    by_ref = collections.defaultdict(list)
    for r in read_tsv(pairs_tsv):
        by_ref[r["refseq_accession"]].append(r["contig"])
    need = {c for cs in by_ref.values() for c in cs}
    seqs = {k: v for k, v in fasta(long_fa) if k in need}

    def run(acc):
        return acc, anib_batch(by_ref[acc], seqs, os.path.join(ref_dir, f"{acc}.fna"), blastn,
                               os.path.join(tmp, acc))

    with ThreadPoolExecutor(int(threads)) as pool, open(out_tsv, "w") as out:
        out.write("contig\trefseq_accession\tani\taligned_fraction\tfragments\n")
        for acc, res in pool.map(run, sorted(by_ref)):
            for c, ani, af, n in res:
                out.write(f"{c}\t{acc}\t{'' if ani is None else f'{ani:.2f}'}\t{af:.4f}\t{n}\n")
    print(f"anib: {sum(map(len, by_ref.values()))} pairs, {len(by_ref)} references")


def bin_members(run_dir):
    """contig -> bin for the refined bins of one Stage 3m run directory (none when the run was not binned)."""
    out = {}
    d = pathlib.Path(run_dir) / "refined_bins"
    if d.is_dir():
        for fa in sorted(d.glob("*.fa")):
            for name, _ in fasta(fa):
                out[name] = fa.name[:-3]
    return out


def cmd_table(samples, runs_file, asm_dir, bin_all, bin_analysis, ref_meta, settings, out_tsv, *anib_files):
    s = json.loads(settings)
    sheet = {r["run_accession"]: r for r in read_tsv(samples)}
    meta = {r["refseq_accession"]: r for r in read_tsv(ref_meta)}
    runs = [x for x in open(runs_file).read().split() if x]
    assert len(runs) == len(anib_files), (len(runs), len(anib_files))
    rows = []
    for run, path in zip(runs, anib_files):
        assert f"/{run}/" in path, (run, path)
        hits = collections.defaultdict(list)
        for r in read_tsv(path):
            if r["ani"]:
                hits[r["contig"]].append((float(r["ani"]), float(r["aligned_fraction"]), int(r["fragments"]),
                                          r["refseq_accession"]))
        passing = {}
        for c, hs in hits.items():
            ok = [h for h in hs if h[0] >= s["species_ani"] and h[1] >= s["min_aligned_fraction"]]
            if ok:
                passing[c] = (max(ok, key=lambda h: (h[0], h[1])), ok, len(hs))
        if not passing:
            continue
        lengths, depth, kraken = {}, {}, {}
        with gzip.open(f"{asm_dir}/{run}/map/coverage.tsv.gz", "rt") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if f[0] in passing:
                    lengths[f[0]], depth[f[0]] = int(f[2]), f[6]
        with gzip.open(f"{asm_dir}/{run}/kraken2/contigs.tsv.gz", "rt") as handle:
            for line in handle:
                f = line.split("\t")
                if f[1] in passing:
                    kraken[f[1]] = f[2]
        all_bins, analysis_bins = bin_members(f"{bin_all}/runs/{run}"), bin_members(f"{bin_analysis}/runs/{run}")
        quality = {}
        if os.path.exists(f"{bin_analysis}/runs/{run}/bins.tsv"):
            quality = {r["bin"]: r["quality"] for r in read_tsv(f"{bin_analysis}/runs/{run}/bins.tsv")}
        sm = sheet[run]
        for c, (best, ok, compared) in passing.items():
            label = kraken.get(c, "")
            name, taxid = (label.rsplit(" (taxid ", 1) + [""])[:2] if label else ("", "")
            b = analysis_bins.get(c, "")
            m = meta[best[3]]
            rows.append(dict(
                run_accession=run, sample_id=sm["sample_id"], host=sm["host"], batch=sm["batch"], group=sm["group"],
                contig=c, length_bp=lengths[c], mean_depth=depth[c], kraken2_label=name,
                kraken2_taxid=taxid.rstrip(")"), bin=b, bin_quality=quality.get(b, ""),
                low_quality_bin="" if b else all_bins.get(c, ""),
                best_accession=best[3], best_genus=m["genus"], best_species=m["species"],
                best_pathovar=m["pathovar"], best_reported_plant_role=m["reported_plant_role"],
                anib_ani=f"{best[0]:.2f}", anib_aligned_fraction=f"{best[1]:.4f}", anib_fragments=best[2],
                refs_ge_species_ani=";".join(f"{h[3]}:{h[0]:.2f}" for h in sorted(ok, key=lambda h: -h[0])),
                refs_compared=compared))
    order = {h: i for i, h in enumerate(["Mallard", "Black bird", "Wood pigeon", "Nathusius bat"])}
    rows.sort(key=lambda r: (r["group"] != "sample", order.get(r["host"], 9), r["run_accession"],
                             -float(r["anib_ani"]), r["contig"]))
    with open(out_tsv, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"table: {len(rows)} contigs in {len({r['run_accession'] for r in rows})} runs")


if __name__ == "__main__":
    cmds = {"refs": cmd_refs, "long": cmd_long, "pairs": cmd_pairs, "anib": cmd_anib, "table": cmd_table}
    cmds[sys.argv[1]](*sys.argv[2:])
