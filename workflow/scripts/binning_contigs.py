"""Stage 3m: contigs >= the minimum length for binning, and the MaxBin2 abundance file.

Contig ids are cut to the first word. Contigs with a negative jgi totalAvgDepth (integer overflow in
jgi_summarize_bam_contig_depths on a few short contigs; MetaBAT2 skips them) are dropped, so all three binners see the
same contigs. The MaxBin2 abundance is the jgi totalAvgDepth, as metaWRAP's binning module writes it.
"""

min_len = int(snakemake.params.min_len)
depth = {}
with open(snakemake.input.depth) as handle:
    next(handle)
    for line in handle:
        f = line.split("\t")
        depth[f[0]] = float(f[2])

kept = []
with open(snakemake.input.contigs) as src, open(snakemake.output.contigs, "w") as out:
    name, seq = None, []

    def flush():
        if name is not None and depth.get(name, -1) >= 0 and sum(map(len, seq)) >= min_len:
            out.write(f">{name}\n{''.join(seq)}\n")
            kept.append(name)

    for line in src:
        if line.startswith(">"):
            flush()
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    flush()

with open(snakemake.output.abund, "w") as out:
    for name in kept:
        out.write(f"{name}\t{depth[name]}\n")
