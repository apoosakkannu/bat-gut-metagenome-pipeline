"""Checks on the committed Stage 1 inputs. Run from the repository root:
    pytest tests
"""

import csv
import re
from pathlib import Path

import jsonschema
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
METADATA = ROOT / "metadata/prjna1204523_biosample_metadata.tsv"
SAMPLES = ROOT / "resources/samples.tsv"
TEST_SAMPLES = ROOT / "tests/test_samples.tsv"
META_16S = ROOT / "metadata/birds_bat_sample_metadata_16S.tsv"
COLUMNS = ["sample_id", "run_accession", "biosample_accession", "host", "country",
           "collection_date", "year", "group", "batch", "collection_date_biosample",
           "id_16S", "sex", "age", "site_16S", "season", "date_16S", "latitude_used",
           "longitude_used", "coordinate_source", "prop_pathogenic_16S", "bloomer_over_0.9"]
DATE_FROM_16S = ["A810982", "A810991", "A810992", "LV07", "LV09", "LV18", "LV45"]


def read(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def test_sample_sheet_copies_metadata_verbatim():
    _, meta = read(METADATA)
    columns, rows = read(SAMPLES)
    assert columns == COLUMNS
    assert len(rows) == len(meta) == 62
    by_run = {r["run_accession"]: r for r in rows}
    for rec in meta:
        row = by_run[rec["sra_run_accession"]]
        assert row["sample_id"] == rec["sample_name"]
        assert row["biosample_accession"] == rec["biosample_accession"]
        assert row["host"] == rec["host"]
        assert row["country"] == rec["geo_loc_name"]
        assert row["collection_date_biosample"] == rec["collection_date"]
        if row["sample_id"].removesuffix("_shotgun") in DATE_FROM_16S:
            continue
        assert row["collection_date"] == rec["collection_date"]
        assert row["year"] == rec["collection_date"][:4] or row["year"] == rec["collection_date"]


def test_16s_attributes_joined_on_sample_name():
    _, meta = read(META_16S)
    _, rows = read(SAMPLES)
    by_name = {r["shotgun_sample_name"]: r for r in meta}
    without = sorted(r["sample_id"] for r in rows
                     if r["sample_id"].removesuffix("_shotgun") not in by_name)
    assert without == ["Blank2_shotgun", "Blank3_shotgun"]
    for row in rows:
        rec = by_name.get(row["sample_id"].removesuffix("_shotgun"))
        for col in COLUMNS[10:]:
            assert row[col] == (rec[col] if rec else "")


def test_1905_biosample_dates_replaced_by_date_16s():
    _, rows = read(SAMPLES)
    fixed = sorted(r["sample_id"].removesuffix("_shotgun") for r in rows
                   if r["collection_date"] != r["collection_date_biosample"])
    assert fixed == DATE_FROM_16S
    for row in rows:
        if row["sample_id"].removesuffix("_shotgun") in DATE_FROM_16S:
            assert row["collection_date_biosample"].startswith("1905-")
            assert row["collection_date"] == row["date_16S"]
            assert row["year"] == row["date_16S"][:4]


def test_controls_are_the_two_blanks():
    _, rows = read(SAMPLES)
    controls = [r for r in rows if r["group"] == "control"]
    assert sorted(r["sample_id"] for r in controls) == ["Blank2_shotgun", "Blank3_shotgun"]
    assert all(r["host"] == "missing" for r in controls)
    assert {r["group"] for r in rows} == {"control", "sample"}


def test_test_set_is_one_sample_per_host():
    columns, test_rows = read(TEST_SAMPLES)
    _, rows = read(SAMPLES)
    assert columns == COLUMNS
    assert len(test_rows) == 4
    assert all(r["group"] == "sample" for r in test_rows)
    hosts = {r["host"] for r in rows if r["group"] == "sample"}
    assert sorted(r["host"] for r in test_rows) == sorted(hosts)
    full = {r["run_accession"]: r for r in rows}
    for row in test_rows:
        assert full[row["run_accession"]] == row


def test_config_matches_schema():
    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    schema = yaml.safe_load((ROOT / "config/config.schema.yaml").read_text())
    jsonschema.validate(config, schema)


@pytest.mark.parametrize("path", sorted((ROOT / "workflow/rules").glob("*.smk")), ids=lambda p: p.name)
def test_every_rule_has_log_and_benchmark(path):
    blocks = re.split(r"^rule ", path.read_text(), flags=re.M)[1:]
    for block in blocks:
        name = block.split(":", 1)[0]
        if name == "all":
            continue
        assert "\n    log:" in block, f"{name} has no log"
        assert "\n    benchmark:" in block, f"{name} has no benchmark"


def test_every_tool_env_has_exact_pins():
    for env_file in (ROOT / "envs").glob("*.yaml"):
        deps = yaml.safe_load(env_file.read_text())["dependencies"]
        assert all(re.match(r"^[A-Za-z0-9_.-]+==[0-9][^*]*$", d) for d in deps), env_file.name
