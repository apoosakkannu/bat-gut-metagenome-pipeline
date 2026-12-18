"""Record the ResFinder database used by KMA: tag, commit, the VERSION file and
the licence stated in the database README (both read from the pinned
archive), the FASTA sha256 and the sha256 of every KMA index file, plus the
KMA version. Called by record_resfinder_kma.
"""

import csv
import os
import re
import subprocess
import sys
import tarfile

sys.path.insert(0, "workflow/scripts")
from reference_common import Log, file_digest, load_databases, today  # noqa: E402

log = Log(snakemake.log[0])
entry = load_databases(snakemake.params.databases)["resistance"]["resfinder"]
archive = f"{snakemake.params.archive_dir}/resfinder_db-{entry['commit']}.tar.gz"

with tarfile.open(archive, "r:gz") as tar:
    files = {m.name.split("/", 1)[1]: m for m in tar.getmembers() if m.isfile() and m.name.count("/") == 1}
    version_file = tar.extractfile(files["VERSION"]).read().decode().strip()
    readme = tar.extractfile(files["README.md"]).read().decode()
match = re.search(r"^License\s*\n=+\s*\n+(.+?)(?:\n|$)", readme, flags=re.M)
licence_line = match.group(1).strip() if match else ""
licence = "Apache-2.0" if "Apache License, Version 2.0" in licence_line else licence_line
if licence != entry.get("licence"):
    sys.exit(f"ResFinder README licence {licence!r} differs from databases.yaml {entry.get('licence')!r}")
if version_file != str(entry.get("db_version")):
    sys.exit(f"ResFinder VERSION {version_file!r} differs from databases.yaml {entry.get('db_version')!r}")

fasta_sha = file_digest(snakemake.input.fasta, "sha256")
if fasta_sha != entry["checksum"]:
    sys.exit(f"resfinder.fsa sha256 {fasta_sha} differs from databases.yaml {entry['checksum']}")
kma = subprocess.run(["kma", "-v"], capture_output=True, text=True)
kma_version = (kma.stdout + kma.stderr).strip().split()[-1]

rows = [
    ("database", "ResFinder (resfinder_db)"),
    ("tag", entry["version"]),
    ("commit", entry["commit"]),
    ("version_file", version_file),
    ("licence", licence),
    ("licence_text", licence_line),
    ("source", entry["source"]),
    ("retrieved", entry["retrieved"]),
    ("fasta_sha256", fasta_sha),
    ("kma_version", kma_version),
    ("recorded", today()),
]
rows += [(f"index_sha256:{os.path.basename(p)}", file_digest(p, "sha256")) for p in snakemake.input.index]
with open(snakemake.output.record, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["field", "value"])
    writer.writerows(rows)
log(f"ResFinder {entry['version']} (VERSION {version_file}), licence {licence}, KMA {kma_version}")
