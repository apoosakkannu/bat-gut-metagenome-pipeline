"""Write provenance/run_<UTC timestamp>.yaml after every successful run."""

import datetime as dt
import glob
import hashlib
import json
import subprocess

import yaml


def _sha256(path):
    if not os.path.exists(path):
        return None
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _git(*args):
    try:
        return subprocess.run(
            ["git", *args], check=True, capture_output=True, text=True
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def write_run_provenance():
    now = dt.datetime.now(dt.timezone.utc)
    record = {
        "run_utc": now.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sample_set": SAMPLE_SET,
        "git_commit": _git("rev-parse", "HEAD"),
        "git_describe": _git("describe", "--always", "--dirty", "--tags"),
        "git_uncommitted_changes": bool(_git("status", "--porcelain")),
        "snakemake_version": snakemake.__version__,
        "python_version": platform.python_version(),
        "config_sha256": hashlib.sha256(
            json.dumps(config, sort_keys=True).encode()
        ).hexdigest(),
        "config_file_sha256": {
            path: _sha256(path)
            for path in ("config/config.yaml", "config/databases.yaml")
        },
        "env_lock_sha256": {
            os.path.basename(path): _sha256(path)
            for path in sorted(glob.glob("envs/*.linux-64.pin.txt"))
        },
        "sample_sheet": {"path": SAMPLE_SHEET, "sha256": _sha256(SAMPLE_SHEET)},
        "ena_file_report": {"path": ENA_REPORT, "sha256": _sha256(ENA_REPORT)},
        "read_manifest": {"path": MANIFEST, "sha256": _sha256(MANIFEST)},
    }
    os.makedirs(PROV, exist_ok=True)
    path = f"{PROV}/run_{now.strftime('%Y%m%dT%H%M%SZ')}.yaml"
    with open(path, "w") as handle:
        yaml.safe_dump(record, handle, sort_keys=False)
    print(f"Run provenance written to {path}")


onsuccess:
    write_run_provenance()
