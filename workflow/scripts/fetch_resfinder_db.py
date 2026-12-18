"""Download the pinned ResFinder database commit from Bitbucket and join its
*.fsa files (top-level, file-name order) into one FASTA. Called by
fetch_resfinder_db. Archive members are read, never extracted.
"""

import hashlib
import os
import sys
import tarfile

sys.path.insert(0, "workflow/scripts")
from reference_common import (Log, check_expected, check_free_space, download,  # noqa: E402
                              file_digest, load_databases, today, write_record)

log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["resistance"]["resfinder"]
out = snakemake.output
check_free_space(out.fasta, snakemake.params.min_free_gb, log)

base = entry["source"].removesuffix(".git")
url = f"{base}/get/{entry['commit']}.tar.gz"
archive = f"{os.path.dirname(out.fasta)}/resfinder_db-{entry['commit']}.tar.gz"
download(url, archive, log)

with tarfile.open(archive, "r:gz") as tar:
    members = [m for m in tar.getmembers()
               if m.isfile() and m.name.count("/") == 1 and m.name.endswith(".fsa")]
    if not members:
        sys.exit(f"{archive}: no top-level .fsa files")
    members.sort(key=lambda m: os.path.basename(m.name))
    digest = hashlib.sha256()
    sequences = 0
    with open(out.fasta, "wb") as handle:
        for member in members:
            data = tar.extractfile(member).read()
            if not data.endswith(b"\n"):
                data += b"\n"
            digest.update(data)
            sequences += data.count(b"\n>") + data.startswith(b">")
            handle.write(data)
sha = digest.hexdigest()
log(f"{len(members)} .fsa files, {sequences} sequences, {os.path.getsize(out.fasta)} bytes")

write_record(out.record, [{
    "name": "resfinder", "item": f"{entry['version']} ({len(members)} .fsa files joined)",
    "accession": entry["commit"], "source": url, "retrieved": today(),
    "size_bytes": os.path.getsize(out.fasta), "sha256": sha,
    "status": check_expected("resfinder.fsa", sha, entry.get("checksum"), log),
    "note": f"{sequences} sequences; archive sha256 {file_digest(archive, 'sha256')}",
}])
