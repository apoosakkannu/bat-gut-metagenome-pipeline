"""Stream one public bat sample's set B contigs (>= 500 bp, Kraken2 domain bacteria or
unclassified) as FASTA on stdout, or just measure them with --count."""
import gzip, sys, os

REPO = "WORKDIR/birds-bat-s3b-1117/repo"
sys.path.insert(0, f"{REPO}/workflow/scripts")
from contig_domain_common import report_lineage

PUB = f"{REPO}/results/public_bats"
DOMAINS = {"bacteria", "unclassified"}
MINLEN = 500


def domains(sample):
    lineage = report_lineage(f"{PUB}/{sample}/kraken2/report.txt")
    out = {}
    with gzip.open(f"{PUB}/{sample}/kraken2/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            status, contig, taxid = f[0], f[1], f[2]
            out[contig] = ("unclassified" if status == "U" or taxid == "0"
                           else lineage.get(taxid, ("unclassified", ""))[0])
    return out


def records(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def main():
    sample = sys.argv[1]
    count_only = "--count" in sys.argv
    lab = domains(sample)
    n = bp = 0
    out = sys.stdout
    for contig, seq in records(f"{PUB}/{sample}/{sample}.contigs.fa"):
        if len(seq) < MINLEN:
            continue
        if lab.get(contig, "unclassified") not in DOMAINS:
            continue
        n += 1
        bp += len(seq)
        if not count_only:
            out.write(f">{contig}\n{seq}\n")
    print(f"{sample}\t{n}\t{bp}", file=sys.stderr)


main()
