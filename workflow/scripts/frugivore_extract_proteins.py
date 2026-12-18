"""Write the FASTA records of the proteins listed in a secretion table."""

import gzip

want = set()
with open(snakemake.input.table) as handle:
    for line in handle:
        f = line.rstrip("\n").split("\t")
        if len(f) >= 7 and f[6]:
            want.add(f[6])

kept = 0
keep = False
with gzip.open(snakemake.input.proteome, "rt") as handle, open(
    snakemake.output.faa, "w"
) as out:
    for line in handle:
        if line.startswith(">"):
            keep = line[1:].split()[0] in want
            kept += keep
        if keep:
            out.write(line)

if kept != len(want):
    raise SystemExit(f"{kept} of {len(want)} proteins found in the proteome")

with open(snakemake.log[0], "w") as out:
    out.write(f"proteins {kept}/{len(want)}\n")
