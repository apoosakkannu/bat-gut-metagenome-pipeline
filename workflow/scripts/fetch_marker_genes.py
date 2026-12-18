"""Download the pinned args_oap package, verify it, and extract the ko30
single-copy marker protein FASTA. Called by fetch_marker_genes. The archive
member is read, never extracted to disk as a file tree, and nothing in the
package is run.
"""

import os
import sys
import tarfile

sys.path.insert(0, "workflow/scripts")
from reference_common import (Log, check_expected, check_free_space, download,  # noqa: E402
                              file_digest, load_databases, today, write_record)

log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["cell_count_markers"]
out = snakemake.output
check_free_space(out.fasta, snakemake.params.min_free_gb, log)

archive = f"{os.path.dirname(out.fasta)}/{os.path.basename(entry['source'])}"
download(entry["source"], archive, log)
archive_sha = file_digest(archive, "sha256")
if archive_sha != entry["archive_sha256"]:
    sys.exit(f"{archive}: sha256 {archive_sha} differs from databases.yaml {entry['archive_sha256']}")
log("package archive sha256 matches databases.yaml")

with tarfile.open(archive, "r:bz2") as tar:
    data = tar.extractfile(entry["member"]).read()
with open(out.fasta, "wb") as handle:
    handle.write(data)
sha = file_digest(out.fasta, "sha256")
sequences = data.count(b"\n>") + data.startswith(b">")
log(f"{entry['member']}: {sequences} sequences, {len(data)} bytes")

write_record(out.record, [{
    "name": "cell_count_markers", "item": entry["member"], "accession": entry["version"],
    "source": entry["source"], "retrieved": today(), "size_bytes": len(data), "sha256": sha,
    "status": check_expected("ko30.fasta", sha, entry.get("checksum"), log),
    "note": f"{sequences} sequences; archive sha256 {archive_sha}",
}])
