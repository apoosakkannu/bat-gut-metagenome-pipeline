#!/usr/bin/env python3
"""Build resources/samples.tsv from the committed BioSample metadata.

Values are copied verbatim: host names, countries and dates are not edited.
`year` is the first four characters of `collection_date` (or the date value
itself when it is not a date, e.g. `missing`). `group` is `control` for the
blank extraction controls (host = `missing`) and `sample` otherwise.
`batch` is the host name as used in config/databases.yaml (`blackbird`,
`mallard`, `wood_pigeon`, `nathusius_bat`) and `controls` for the two blanks;
the Stage 2b sample path runs one batch at a time.

With --metadata-16s, the 16S-derived attributes (supplementary tables of the
16S paper on the same animals, Poosakkannu et al. 2025, Microbiol Spectrum)
are joined on sample name (`sample_id` without `_shotgun`) as the
EXTRA_16S columns; samples without a 16S row get empty values. Where the
BioSample collection year is 1905 (a spreadsheet date error in 7 blackbird
submissions) `collection_date` and `year` come from `date_16S`; the BioSample
value is always kept verbatim in `collection_date_biosample`.

Writes the sheet plus a sidecar YAML with the source path, its git commit,
the build date and the row count, and prints host x country and host x year
counts.

Usage:
    python workflow/scripts/build_sample_sheet.py \
        --metadata metadata/prjna1204523_biosample_metadata.tsv \
        --metadata-16s metadata/birds_bat_sample_metadata_16S.tsv \
        --out resources/samples.tsv
"""

import argparse
import csv
import datetime as dt
import hashlib
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

COLUMNS = [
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
# Joined from --metadata-16s; names as in that file.
EXTRA_16S = [
    "id_16S",
    "sex",
    "age",
    "site_16S",
    "season",
    "date_16S",
    "latitude_used",
    "longitude_used",
    "coordinate_source",
    "prop_pathogenic_16S",
    "bloomer_over_0.9",
]
BIOSAMPLE_DATE_ERROR_YEAR = "1905"
CONTROL_HOST = "missing"
CONTROL_BATCH = "controls"
# Submitted host label -> batch (the host's key in config/databases.yaml).
HOST_BATCH = {
    "Black bird": "blackbird",
    "Mallard": "mallard",
    "Wood pigeon": "wood_pigeon",
    "Nathusius bat": "nathusius_bat",
}
DATE_YEAR = re.compile(r"^(\d{4})(-\d{2}(-\d{2})?)?$")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def git(*args: str) -> str:
    return subprocess.run(
        ["git", *args], check=True, capture_output=True, text=True
    ).stdout.strip()


def year_of(date: str) -> str:
    match = DATE_YEAR.match(date)
    return match.group(1) if match else date


def batch_of(host: str) -> str:
    if host == CONTROL_HOST:
        return CONTROL_BATCH
    if host not in HOST_BATCH:
        sys.exit(f"host {host!r} has no batch in HOST_BATCH")
    return HOST_BATCH[host]


def build_rows(metadata: Path) -> list[dict]:
    with metadata.open(newline="") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    rows = []
    for rec in records:
        rows.append(
            {
                "sample_id": rec["sample_name"],
                "run_accession": rec["sra_run_accession"],
                "biosample_accession": rec["biosample_accession"],
                "host": rec["host"],
                "country": rec["geo_loc_name"],
                "collection_date": rec["collection_date"],
                "year": year_of(rec["collection_date"]),
                "group": "control" if rec["host"] == CONTROL_HOST else "sample",
                "batch": batch_of(rec["host"]),
            }
        )
    for key in ("sample_id", "run_accession", "biosample_accession"):
        values = [row[key] for row in rows]
        duplicates = sorted(v for v, n in Counter(values).items() if n > 1)
        if duplicates:
            sys.exit(f"duplicate {key}: {', '.join(duplicates)}")
    return rows


def join_16s(rows: list[dict], path: Path) -> tuple[list[str], list[str]]:
    """Add EXTRA_16S in place; return (samples without a row, corrected samples)."""
    with path.open(newline="", encoding="utf-8") as handle:
        records = list(csv.DictReader(handle, delimiter="\t"))
    by_name = {}
    for rec in records:
        name = rec["shotgun_sample_name"]
        if name in by_name:
            sys.exit(f"duplicate shotgun_sample_name in {path}: {name}")
        by_name[name] = rec
    names = {row["sample_id"].removesuffix("_shotgun") for row in rows}
    unknown = sorted(set(by_name) - names)
    if unknown:
        sys.exit(f"16S rows match no sample: {', '.join(unknown)}")
    missing, corrected = [], []
    for row in rows:
        rec = by_name.get(row["sample_id"].removesuffix("_shotgun"))
        if rec is None:
            missing.append(row["sample_id"])
        row.update({col: rec[col] if rec else "" for col in EXTRA_16S})
        if row["year"] == BIOSAMPLE_DATE_ERROR_YEAR:
            if not row["date_16S"]:
                sys.exit(f"{row['sample_id']}: BioSample year 1905 and no date_16S")
            row["collection_date"] = row["date_16S"]
            row["year"] = year_of(row["date_16S"])
            corrected.append(row["sample_id"])
    return missing, corrected


def crosstab(rows: list[dict], col: str) -> str:
    hosts = sorted({r["host"] for r in rows})
    levels = sorted({r[col] for r in rows})
    counts = Counter((r["host"], r[col]) for r in rows)
    width = max(len(h) for h in hosts + ["host"])
    lines = ["\t".join(["host".ljust(width), *levels, "total"])]
    for host in hosts:
        cells = [str(counts[(host, lvl)]) for lvl in levels]
        total = sum(counts[(host, lvl)] for lvl in levels)
        lines.append("\t".join([host.ljust(width), *cells, str(total)]))
    totals = [str(sum(counts[(h, lvl)] for h in hosts)) for lvl in levels]
    lines.append("\t".join(["total".ljust(width), *totals, str(len(rows))]))
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--metadata-16s", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = build_rows(args.metadata)
    columns = COLUMNS
    for row in rows:
        row["collection_date_biosample"] = row["collection_date"]
    if args.metadata_16s:
        missing, corrected = join_16s(rows, args.metadata_16s)
        columns = COLUMNS + ["collection_date_biosample"] + EXTRA_16S
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)

    sidecar = args.out.with_name(args.out.name + ".provenance.yaml")
    source_commit = git("log", "-1", "--format=%H", "--", str(args.metadata))
    head = git("rev-parse", "HEAD")
    dirty = git("status", "--porcelain", "--", str(args.metadata)) != ""
    extra = []
    if args.metadata_16s:
        extra = [
            f"source_16s_path: {args.metadata_16s}",
            f"source_16s_sha256: {sha256(args.metadata_16s)}",
            f"source_16s_last_commit: {git('log', '-1', '--format=%H', '--', str(args.metadata_16s))}",
            "source_16s_uncommitted_changes: "
            + str(git("status", "--porcelain", "--", str(args.metadata_16s)) != "").lower(),
            f"rows_without_16s: {len(missing)}",
            f"collection_date_from_16s: {len(corrected)}",
        ]
    sidecar.write_text(
        "\n".join(
            [
                f"output: {args.out}",
                f"output_sha256: {sha256(args.out)}",
                f"source_path: {args.metadata}",
                f"source_sha256: {sha256(args.metadata)}",
                f"source_last_commit: {source_commit}",
                f"source_uncommitted_changes: {str(dirty).lower()}",
                *extra,
                f"repository_head_at_build: {head}",
                f"built_utc: {dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
                "builder: workflow/scripts/build_sample_sheet.py",
                f"row_count: {len(rows)}",
                f"control_rows: {sum(r['group'] == 'control' for r in rows)}",
                f"sample_rows: {sum(r['group'] == 'sample' for r in rows)}",
                "",
            ]
        )
    )

    print(f"wrote {args.out} ({len(rows)} rows) and {sidecar}")
    if args.metadata_16s:
        print(f"no 16S row ({len(missing)}): {', '.join(missing)}")
        print(f"collection_date from date_16S ({len(corrected)}): {', '.join(corrected)}")
    print("\nhost x country\n" + crosstab(rows, "country"))
    print("\nhost x year\n" + crosstab(rows, "year"))


if __name__ == "__main__":
    main()
