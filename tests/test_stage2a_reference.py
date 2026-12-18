"""Checks on the Stage 2a host reference configuration. Run from the repository root:
    pytest tests
"""

import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from host_mask_regions import merge  # noqa: E402

CONFIG = yaml.safe_load((ROOT / "config/config.yaml").read_text())
DATABASES = yaml.safe_load((ROOT / "config/databases.yaml").read_text())
HOSTS = DATABASES["host_genomes"]
SHA256 = re.compile(r"^[0-9a-f]{64}$")
DATE = re.compile(r"^20[0-9]{2}-[01][0-9]-[0-3][0-9]$")


def test_every_configured_host_is_complete():
    genomes = CONFIG["host_reference"]["genomes"]
    assert set(genomes) == set(HOSTS)
    for name in genomes:
        entry = HOSTS[name]
        assert re.match(r"^GC[AF]_[0-9]{9}\.[0-9]+$", entry["accession"]), name
        assert entry["source"].startswith("https://ftp.ncbi.nlm.nih.gov/genomes/all/"), name
        assert entry["source"].endswith(f"{entry['accession']}_{entry['assembly_name']}_genomic.fna.gz")
        assert SHA256.match(entry["sha256"]), name
        assert DATE.match(entry["retrieved"]), name
        assert entry["size_bytes"] > 0 and entry["total_length_bp"] > 0, name
        mito = entry["mitochondrion"]
        assert re.match(r"^[A-Z]{1,2}_?[0-9]+\.[0-9]+$", mito["accession"]), name
        if not mito["in_assembly"]:
            assert SHA256.match(mito["sha256"]) and DATE.match(mito["retrieved"]), name
            assert mito["size_bytes"] > 0 and mito["length_bp"] > 0, name


def test_prefixes_are_unique_and_separable():
    prefixes = [h["prefix"] for h in HOSTS.values()]
    assert len(set(prefixes)) == len(prefixes)
    assert all(re.match(r"^[a-z][a-z0-9_]*$", p) and "__" not in p for p in prefixes)


def test_contamination_databases_are_pinned():
    resfinder = DATABASES["resistance"]["resfinder"]
    assert re.match(r"^[0-9a-f]{40}$", resfinder["commit"])
    assert SHA256.match(resfinder["checksum"]) and DATE.match(resfinder["retrieved"])
    markers = DATABASES["cell_count_markers"]
    assert SHA256.match(markers["archive_sha256"]) and SHA256.match(markers["checksum"])


def test_merge_joins_overlapping_and_touching_hits():
    hits = [
        ("s1", 100, 200, "resfinder", "a", 0.95),
        ("s1", 150, 300, "markers", "b", 0.92),
        ("s1", 300, 350, "markers", "c", 0.99),
        ("s1", 400, 500, "resfinder", "d", 0.91),
        ("s2", 0, 10, "resfinder", "e", 1.0),
    ]
    regions = merge(hits)
    assert [(r["sequence"], r["start"], r["end"], len(r["hits"])) for r in regions] == [
        ("s1", 100, 350, 3), ("s1", 400, 500, 1), ("s2", 0, 10, 1)]
