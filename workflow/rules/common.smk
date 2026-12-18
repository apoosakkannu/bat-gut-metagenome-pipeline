"""Sample sheet loading, version pins, shared paths and the disk space check."""

import csv
import datetime as dt
import os
import platform
import shutil
import sys
from pathlib import Path

import snakemake

# Refuse to run under any Snakemake or Python other than the pinned ones, so a
# different driver on PATH cannot silently produce outputs.
_running = {
    "snakemake": snakemake.__version__,
    "python": platform.python_version(),
}
for _tool, _wanted in config["pins"].items():
    if _running[_tool] != _wanted:
        raise WorkflowError(
            f"{_tool} {_running[_tool]} is running but config pins {_tool} "
            f"{_wanted}. Activate the driver environment from envs/snakemake.yaml."
        )

SAMPLE_SET = config["sample_set"]
SAMPLE_SHEET = config["samples"][SAMPLE_SET]
ENA_REPORT = config["samples"]["ena_file_report"]

RAW = config["paths"]["raw_reads_dir"].rstrip("/")
RESULTS = config["paths"]["results_dir"].rstrip("/")
LOGS = config["paths"]["logs_dir"].rstrip("/")
BENCH = config["paths"]["benchmarks_dir"].rstrip("/")
PROV = config["paths"]["provenance_dir"].rstrip("/")

SAMPLE_COLUMNS = [
    "sample_id",
    "run_accession",
    "biosample_accession",
    "host",
    "country",
    "collection_date",
    "year",
    "group",
    "batch",
]


def read_sample_sheet(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        # Further columns (16S-derived attributes) may follow the required ones.
        if reader.fieldnames[: len(SAMPLE_COLUMNS)] != SAMPLE_COLUMNS:
            raise WorkflowError(
                f"{path}: columns {reader.fieldnames} do not start with {SAMPLE_COLUMNS}"
            )
        rows = list(reader)
    runs = [r["run_accession"] for r in rows]
    if len(set(runs)) != len(runs):
        raise WorkflowError(f"{path}: duplicate run_accession values")
    return rows


SAMPLES = read_sample_sheet(SAMPLE_SHEET)
RUNS = [r["run_accession"] for r in SAMPLES]

# Manifest names carry the sample set so the full and test sets never
# overwrite each other.
_suffix = "" if SAMPLE_SET == "full" else f".{SAMPLE_SET}"
MANIFEST = f"{RESULTS}/inventory/read_manifest{_suffix}.tsv"
MANIFEST_PROVENANCE = f"{PROV}/read_manifest{_suffix}.tsv"

wildcard_constraints:
    run=r"[EDS]RR[0-9]+",


def fastq(run, mate):
    return f"{RAW}/{run}/{run}_{mate}.fastq.gz"


def _existing_parent(path):
    path = os.path.abspath(path)
    while not os.path.exists(path):
        path = os.path.dirname(path)
    return path


def disk_guard_machine():
    """Name used to pick a per-machine disk guard setting."""
    guard = config["download"]["disk_guard"]
    return guard.get("machine") or os.environ.get("BIRDSBAT_MACHINE") or platform.node()


def disk_guard_settings():
    """The guard settings for this machine: defaults, overridden by `machines`."""
    guard = config["download"]["disk_guard"]
    settings = {
        "enabled": guard["enabled"],
        "min_free_tb": guard["min_free_tb"],
        "measure_path": guard.get("measure_path"),
    }
    machine = disk_guard_machine()
    override = (guard.get("machines") or {}).get(machine)
    if override:
        settings.update(override)
    settings["machine"] = machine
    settings["matched"] = bool(override)
    return settings


def check_free_space():
    """Fail before the first download if the target volume is too full.

    The threshold is per machine (config download.disk_guard); a machine whose
    reads live on a volume this check cannot speak for can switch it off. The
    guard only ever blocks the start of a download, so turning it off cannot
    change any output.
    """
    missing = [fastq(r, m) for r in RUNS for m in (1, 2) if not os.path.exists(fastq(r, m))]
    if not missing:
        return
    settings = disk_guard_settings()
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    target = _existing_parent(settings["measure_path"] or RAW)
    free_tb = shutil.disk_usage(target).free / 1e12
    need_tb = settings["min_free_tb"]
    ok = (not settings["enabled"]) or free_tb >= need_tb
    os.makedirs(f"{LOGS}/check_free_space", exist_ok=True)
    with open(f"{LOGS}/check_free_space/{stamp}.log", "w") as handle:
        handle.write(
            f"raw_reads_dir\t{RAW}\nmachine\t{settings['machine']}\n"
            f"machine_override\t{settings['matched']}\nenabled\t{settings['enabled']}\n"
            f"measured_at\t{target}\nfree_tb\t{free_tb:.3f}\n"
            f"min_free_tb\t{need_tb}\nmissing_fastq_files\t{len(missing)}\n"
            f"result\t{'pass' if ok else 'FAIL'}\n"
        )
    if not ok:
        raise WorkflowError(
            f"Not enough free disk space for the download: {free_tb:.3f} TB free at "
            f"{target}, config download.disk_guard requires {need_tb} TB on machine "
            f"{settings['machine']!r}. Free space, point paths.raw_reads_dir at a "
            f"larger volume, or add a download.disk_guard.machines entry for this "
            f"machine."
        )
    if not settings["enabled"]:
        print(f"Disk space check disabled for machine {settings['machine']}.")
        return
    print(
        f"Disk space check passed on {settings['machine']}: {free_tb:.3f} TB free at "
        f"{target} (need {need_tb} TB)."
    )
