"""pyrodigal single-genome gene calling of every refined bin of one run (funcgen).

Each bin trains its own model. Translation table 4 is used when its coding density beats table 11 by more than
`min_gain` while table 11 codes below `max_density` (the GTDB-Tk rule; Mycoplasmatota read TGA as Trp).
Protein ids: `<run>__<bin>__<contig>_<n>`. The gene table has one row per gene with the bin's chosen table.
usage: python -I funcgen_genes.py <run> <refined_bins dir> <run bins.tsv> <min_gain> <max_density> <out.faa>
       <out genes.tsv> <out.gff> <threads>
"""
import csv
import sys
from multiprocessing.pool import ThreadPool

import pyrodigal

run, bin_dir, table, min_gain, max_density, faa, genes_tsv, gff, threads = sys.argv[1:]
min_gain, max_density, threads = float(min_gain), float(max_density), int(threads)


def records(path):
    name, seq = None, []
    with open(path) as h:
        for line in h:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def coding_density(recs, genes):
    total = sum(len(s) for _, s in recs)
    coded = sum(g.end - g.begin + 1 for gs in genes for g in gs)
    return coded / total


def call(bin_name):
    recs = list(records(f"{bin_dir}/{bin_name}.fa"))
    seqs = [s.encode() for _, s in recs]
    results = {}
    for tt in (11, 4):
        finder = pyrodigal.GeneFinder(meta=False)
        finder.train(*seqs, translation_table=tt)
        genes = [finder.find_genes(s) for s in seqs]
        results[tt] = (genes, coding_density(recs, genes))
    d11, d4 = results[11][1], results[4][1]
    tt = 4 if (d4 - d11) > min_gain and d11 < max_density else 11
    return bin_name, recs, tt, d11, d4, results[tt][0]


with open(table) as h:
    bins = [r["bin"] for r in csv.DictReader(h, delimiter="\t")]
with ThreadPool(threads) as pool:
    called = pool.map(call, bins)

with open(faa, "w") as fp, open(genes_tsv, "w") as ft, open(gff, "w") as fg:
    ft.write("run_accession\tbin\tprotein\tcontig\tstart\tend\tstrand\tpartial\ttranslation_table\t"
             "coding_density_table11\tcoding_density_table4\n")
    fg.write("##gff-version  3\n")
    for bin_name, recs, tt, d11, d4, genes in called:
        n = 0
        for (contig, _), gs in zip(recs, genes):
            prefix = f"{run}__{bin_name}__{contig}"
            gs.write_translations(fp, sequence_id=prefix)
            for i, g in enumerate(gs, 1):
                pid = f"{prefix}_{i}"
                strand = "+" if g.strand == 1 else "-"
                partial = f"{int(g.partial_begin)}{int(g.partial_end)}"
                ft.write(f"{run}\t{bin_name}\t{pid}\t{contig}\t{g.begin}\t{g.end}\t{strand}\t{partial}\t{tt}\t"
                         f"{d11:.4f}\t{d4:.4f}\n")
                fg.write(f"{contig}\tpyrodigal_v{pyrodigal.__version__}\tCDS\t{g.begin}\t{g.end}\t{g.score:.1f}\t"
                         f"{strand}\t0\tID={pid};bin={bin_name};transl_table={tt};partial={partial}\n")
            n += len(gs)
        print(f"{bin_name}: {len(recs)} contigs, {n} genes, table {tt} (density 11 {d11:.3f}, 4 {d4:.3f})",
              file=sys.stderr)
