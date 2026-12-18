"""Shared helpers for the Stage 2a reference scripts (standard library + PyYAML).

Scripts run from the repository root through Snakemake's `script:` directive,
so they import this module with `sys.path.insert(0, "workflow/scripts")`.
"""

import csv
import datetime as dt
import hashlib
import os
import shutil
import sys
import time
import urllib.request

import yaml

USER_AGENT = "birds-bat-amr-metagenomics (Resistomap; public data)"


class Log:
    def __init__(self, path):
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        self.handle = open(path, "a")

    def __call__(self, message):
        line = f"{dt.datetime.now(dt.timezone.utc):%Y-%m-%dT%H:%M:%SZ} {message}"
        print(line, file=self.handle, flush=True)
        print(line, file=sys.stderr, flush=True)


def today():
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d")


def load_databases(path):
    with open(path) as handle:
        return yaml.safe_load(handle)


def check_free_space(path, min_free_gb, log):
    """Stop before downloading if the volume holding `path` is too full."""
    target = os.path.abspath(path)
    while not os.path.exists(target):
        target = os.path.dirname(target)
    free_gb = shutil.disk_usage(target).free / 1e9
    log(f"free space at {target}: {free_gb:.1f} GB (minimum {min_free_gb} GB)")
    if free_gb < min_free_gb:
        sys.exit(
            f"Not enough free disk space: {free_gb:.1f} GB at {target}, "
            f"host_reference.min_free_gb requires {min_free_gb} GB."
        )


def file_digest(path, algorithm):
    digest = hashlib.new(algorithm)
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def download(url, dest, log, attempts=3):
    """Download url to dest through a .part file; retry with back-off."""
    part = f"{dest}.part"
    os.makedirs(os.path.dirname(dest) or ".", exist_ok=True)
    for attempt in range(1, attempts + 1):
        try:
            log(f"GET {url} (attempt {attempt}/{attempts})")
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=120) as response, open(part, "wb") as out:
                shutil.copyfileobj(response, out, 1 << 22)
            os.replace(part, dest)
            log(f"saved {dest} ({os.path.getsize(dest)} bytes)")
            return
        except OSError as error:
            log(f"download failed: {error}")
            if os.path.exists(part):
                os.remove(part)
            if attempt == attempts:
                raise
            time.sleep(30 * attempt)


def fetch_text(url, log, attempts=3):
    for attempt in range(1, attempts + 1):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read().decode()
        except OSError as error:
            log(f"GET {url} failed (attempt {attempt}/{attempts}): {error}")
            if attempt == attempts:
                raise
            time.sleep(30 * attempt)


def check_expected(name, observed, expected, log):
    """Compare a checksum with databases.yaml. Empty expected = first download."""
    if not expected:
        log(f"{name}: sha256 {observed} recorded (no value in databases.yaml yet)")
        return "recorded"
    if observed != expected:
        sys.exit(f"{name}: sha256 {observed} differs from databases.yaml {expected}")
    log(f"{name}: sha256 matches databases.yaml")
    return "verified"


RECORD_COLUMNS = ["name", "item", "accession", "source", "retrieved", "size_bytes",
                  "sha256", "ncbi_md5", "status", "note"]


def write_record(path, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RECORD_COLUMNS, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in RECORD_COLUMNS})
