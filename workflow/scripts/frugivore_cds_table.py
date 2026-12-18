"""One row per CDS of a RefSeq GFF, in file order.

Columns: contig, start, end, strand, locus_tag, gene, protein_id, product.
This is the input the secretion-component selection reads; keeping it as its
own file means the selection rule can be re-run without re-parsing the GFF.
"""

import gzip
from urllib.parse import unquote

n = 0
with gzip.open(snakemake.input.gff, "rt") as handle, open(
    snakemake.output.table, "w"
) as out:
    for line in handle:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        attributes = {}
        for item in f[8].split(";"):
            if "=" in item:
                field, value = item.split("=", 1)
                attributes[field] = unquote(value)
        out.write(
            "\t".join(
                [
                    f[0],
                    f[3],
                    f[4],
                    f[6],
                    attributes.get("locus_tag", ""),
                    attributes.get("gene", ""),
                    attributes.get("protein_id", ""),
                    attributes.get("product", ""),
                ]
            )
            + "\n"
        )
        n += 1

with open(snakemake.log[0], "w") as out:
    out.write(f"CDS {n}\n")
