"""Download one host assembly from the NCBI genomes FTP (over HTTPS) and, if the
assembly lacks it, the mitogenome from nuccore. Called by fetch_host_genome.

The .fna.gz is checked against the directory's md5checksums.txt and, when
databases.yaml has one, the recorded sha256.
"""

import os
import sys

sys.path.insert(0, "workflow/scripts")
from reference_common import (Log, check_expected, check_free_space, download,  # noqa: E402
                              fetch_text, file_digest, load_databases, today, write_record)

genome = snakemake.wildcards.genome
log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["host_genomes"][genome]
out = snakemake.output

check_free_space(out.fna, snakemake.params.min_free_gb, log)

accession = entry["accession"]
assembly = entry["assembly_name"].replace(" ", "_")
digits = accession.split("_")[1].split(".")[0]
directory = (
    f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{accession[:3]}/"
    f"{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/{accession}_{assembly}/"
)
file_name = f"{accession}_{assembly}_genomic.fna.gz"

md5_lines = fetch_text(directory + "md5checksums.txt", log).splitlines()
ncbi_md5 = {line.split()[1].lstrip("./"): line.split()[0] for line in md5_lines if line.strip()}
if file_name not in ncbi_md5:
    sys.exit(f"{file_name} is not listed in {directory}md5checksums.txt")

for attempt in range(3):
    download(directory + file_name, out.fna, log)
    md5 = file_digest(out.fna, "md5")
    if md5 == ncbi_md5[file_name]:
        break
    log(f"md5 {md5} differs from NCBI {ncbi_md5[file_name]}; retrying")
else:
    sys.exit(f"{file_name}: md5 mismatch after 3 downloads")
log(f"md5 matches NCBI md5checksums.txt: {md5}")

sha = file_digest(out.fna, "sha256")
rows = [{
    "name": genome, "item": "assembly", "accession": accession,
    "source": directory + file_name, "retrieved": today(),
    "size_bytes": os.path.getsize(out.fna), "sha256": sha, "ncbi_md5": md5,
    "status": check_expected(file_name, sha, entry.get("sha256"), log),
    "note": entry.get("database", ""),
}]

mito = entry.get("mitochondrion") or {}
if mito and not mito.get("in_assembly", True):
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
        f"&id={mito['accession']}&rettype=fasta&retmode=text"
    )
    download(url, out.mito, log)
    with open(out.mito) as handle:
        first = handle.readline()
    if not first.startswith(f">{mito['accession']}"):
        sys.exit(f"{out.mito}: expected a FASTA record for {mito['accession']}, got {first[:80]!r}")
    sha_mito = file_digest(out.mito, "sha256")
    rows.append({
        "name": genome, "item": "mitochondrion", "accession": mito["accession"],
        "source": url, "retrieved": today(), "size_bytes": os.path.getsize(out.mito),
        "sha256": sha_mito,
        "status": check_expected(mito["accession"], sha_mito, mito.get("sha256"), log),
        "note": "added: assembly has no mitochondrial sequence",
    })
else:
    # Mitogenome is part of the assembly; prepare_host_genome checks it is there.
    open(out.mito, "w").close()

write_record(out.record, rows)
