"""pyrodigal meta-mode gene calling on contigs -> <prefix>.faa / .fna / .gff (Prodigal-style ids <contig>_<n>), Stage 3c.
usage: python -I assembly_call_genes.py <contigs.fa> <prefix> <threads>"""
import sys
from multiprocessing.pool import ThreadPool
import pyrodigal

fa, prefix, threads = sys.argv[1], sys.argv[2], int(sys.argv[3])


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


finder = pyrodigal.GeneFinder(meta=True)
recs = list(records(fa))
with ThreadPool(threads) as pool:
    genes = pool.map(lambda r: finder.find_genes(r[1].encode()), recs, chunksize=256)
n = 0
with open(prefix + ".faa", "w") as fp, open(prefix + ".fna", "w") as fn, open(prefix + ".gff", "w") as fg:
    fg.write("##gff-version  3\n")
    for (name, _), g in zip(recs, genes):
        g.write_translations(fp, sequence_id=name)
        g.write_genes(fn, sequence_id=name)
        for i, x in enumerate(g, 1):  # GFF ID = protein id (AMRFinderPlus --annotation_format standard)
            fg.write(f"{name}\tpyrodigal_v{pyrodigal.__version__}\tCDS\t{x.begin}\t{x.end}\t{x.score:.1f}\t"
                     f"{'+' if x.strand == 1 else '-'}\t0\tID={name}_{i};Name={name}_{i};partial={int(x.partial_begin)}{int(x.partial_end)}\n")
        n += len(g)
print(f"{len(recs)} contigs, {n} genes", file=sys.stderr)
