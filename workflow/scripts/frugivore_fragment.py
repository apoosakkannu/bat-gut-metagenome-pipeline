"""Cut one genome into non-overlapping fragments for ANIb.

The trailing remainder of each sequence is dropped, so every fragment is
exactly `fragment_bp` long - that is what the pyani coverage filter
(alignment >= min_coverage * fragment_bp) is defined against. The fragment
count and the total (unfragmented) bp of the genome are written beside the
FASTA, because the aligned fraction of the ANIb table is taken over the whole
genome, not over the fragmented part of it.
"""

size = int(snakemake.params.fragment_bp)


def records(path):
    name, buf = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        yield name, "".join(buf)


n = 0
total = 0
with open(snakemake.output.fasta, "w") as out:
    for name, seq in records(snakemake.input.fasta):
        total += len(seq)
        for i in range(0, len(seq) // size * size, size):
            n += 1
            out.write(f">frag_{n}|{name}|{i}\n{seq[i:i + size]}\n")

with open(snakemake.output.stats, "w") as out:
    out.write("fragments\ttotal_bp\tfragment_bp\n")
    out.write(f"{n}\t{total}\t{size}\n")

with open(snakemake.log[0], "w") as out:
    out.write(f"fragments {n} total_bp {total}\n")
