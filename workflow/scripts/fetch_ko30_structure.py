"""Extract ko30_structure.txt (marker protein id -> KEGG orthologue) from the
ARGs-OAP package archive that fetch_marker_genes downloaded. Called by
fetch_ko30_structure. The archive and the extracted file are checked against
config/databases.yaml (cell_count_markers.archive_sha256 / structure_checksum).
"""

import os
import sys
import tarfile

sys.path.insert(0, "workflow/scripts")
from reference_common import Log, check_expected, file_digest, load_databases  # noqa: E402

log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["cell_count_markers"]
archive = f"{os.path.dirname(snakemake.input.fasta)}/{os.path.basename(entry['source'])}"
archive_sha = file_digest(archive, "sha256")
if archive_sha != entry["archive_sha256"]:
    sys.exit(f"{archive}: sha256 {archive_sha} differs from databases.yaml {entry['archive_sha256']}")
log("package archive sha256 matches databases.yaml")

with tarfile.open(archive, "r:bz2") as tar:
    data = tar.extractfile(entry["structure_member"]).read()
rows = [line.split("\t") for line in data.decode().splitlines() if line.strip()]
kos = {row[1] for row in rows}
if len(kos) != 30:
    sys.exit(f"{entry['structure_member']}: {len(kos)} KEGG orthologues, expected 30")
with open(snakemake.output.structure, "wb") as handle:
    handle.write(data)
sha = file_digest(snakemake.output.structure, "sha256")
log(f"{entry['structure_member']}: {len(rows)} proteins, {len(kos)} KOs, {len(data)} bytes")
check_expected("ko30_structure.txt", sha, entry.get("structure_checksum"), log)
