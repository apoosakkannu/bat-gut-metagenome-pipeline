"""Checks on the Stage 2b sample path configuration and helpers. Run from the
repository root:
    pytest tests
"""

import csv
import sys
from pathlib import Path

import jsonschema
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from build_sample_sheet import HOST_BATCH  # noqa: E402
from sample_path_common import gene_of  # noqa: E402

CONFIG = yaml.safe_load((ROOT / "config/config.yaml").read_text())
SCHEMA = yaml.safe_load((ROOT / "config/config.schema.yaml").read_text())
DATABASES = yaml.safe_load((ROOT / "config/databases.yaml").read_text())


def rows():
    with (ROOT / "resources/samples.tsv").open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_batches_are_host_keys_and_controls():
    labels = {h["host_label"]: key for key, h in DATABASES["host_genomes"].items()}
    for host, batch in HOST_BATCH.items():
        assert labels[host] == batch
    sheet = rows()
    for row in sheet:
        expected = "controls" if row["group"] == "control" else HOST_BATCH[row["host"]]
        assert row["batch"] == expected
    assert sorted(r["sample_id"] for r in sheet if r["batch"] == "controls") == [
        "Blank2_shotgun", "Blank3_shotgun"]
    assert sum(r["batch"] == "mallard" for r in sheet) == 13


def test_configured_batch_exists():
    assert CONFIG["sample_path"]["batch"] in {r["batch"] for r in rows()}


def test_default_threshold_is_empty_and_in_progress_is_two():
    assert CONFIG["sample_path"]["cell_count"]["min_marker_reads"] is None
    assert CONFIG["sample_path"]["max_in_progress"] == 2


def test_test_override_validates_and_selects_mallard_and_a_blank():
    override = yaml.safe_load((ROOT / "tests/config_stage2b_test.yaml").read_text())
    merged = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    for key, value in override["sample_path"].items():
        if isinstance(value, dict):
            merged["sample_path"][key].update(value)
        else:
            merged["sample_path"][key] = value
    jsonschema.validate(merged, SCHEMA)
    by_run = {r["run_accession"]: r for r in rows()}
    batches = sorted(by_run[r]["batch"] for r in merged["sample_path"]["runs"])
    assert batches == ["controls", "mallard"]


def test_resfinder_licence_and_marker_structure_are_pinned():
    resfinder = DATABASES["resistance"]["resfinder"]
    assert resfinder["licence"] == "Apache-2.0" and resfinder["db_version"]
    markers = DATABASES["cell_count_markers"]
    assert markers["structure_member"].endswith("ko30_structure.txt")


def test_resfinder_gene_names():
    assert gene_of("blaTEM-1B_1_AY458016") == "blaTEM-1B"
    assert gene_of("aph(3'')-Ib_5_AF321551") == "aph(3'')-Ib"
    assert gene_of("sul2_2_NC_005912") == "sul2"
