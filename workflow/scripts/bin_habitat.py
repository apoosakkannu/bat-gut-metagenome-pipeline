"""Isolation source and host of the nearest reference genomes of every bacterial analysis bin.

Four subcommands, one per step of workflow/rules/bin_habitat.smk:

  inventory  resolve the repository's pinned reference genomes to FASTA paths, downloading the
             pinned assemblies that no earlier rule left on disk (sha256 verified);
  ani        write the skani query and reference file lists (the search itself runs in the rule);
  metadata   isolation source, host and habitat group of every close relative, from the NCBI
             datasets v2 report with the GTDB R220 metadata as the fallback;
  tables     close relatives per bin, habitat shares per bin and per host group, flagged bins.

Standard library only; run with `python -I`.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request

ACCESSION_RE = re.compile(r"GC[AF]_\d+\.\d+")
# Values NCBI and submitters use for "this field was not filled in".
NULL_VALUES = {
    "",
    "-",
    "na",
    "n/a",
    "none",
    "null",
    "missing",
    "unknown",
    "not applicable",
    "not collected",
    "not provided",
    "not determined",
    "not available",
    "not reported",
    "unspecified",
    "restricted access",
}


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fieldnames, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def is_null(value):
    return value is None or str(value).strip().lower() in NULL_VALUES


def first_text(*values):
    for value in values:
        if not is_null(value):
            return str(value).strip()
    return ""


# --------------------------------------------------------------------------------------
# inventory
# --------------------------------------------------------------------------------------


def pinned_entries(settings, repo):
    """Every pinned reference assembly of the repository, with its download URL where one is pinned."""
    entries = {}

    def add(accession, panel, url="", sha256=""):
        accession = (accession or "").strip()
        if not ACCESSION_RE.fullmatch(accession):
            return
        entry = entries.setdefault(
            accession, {"accession": accession, "panels": set(), "url": "", "sha256": ""}
        )
        entry["panels"].add(panel)
        if url and not entry["url"]:
            entry["url"] = url
            entry["sha256"] = sha256

    for spec in settings["pinned_tables"]:
        path = os.path.join(repo, spec["path"])
        for row in read_tsv(path):
            url = ""
            sha256 = ""
            base = row.get(spec.get("base_url_column") or "", "")
            name = row.get(spec.get("file_column") or "", "")
            if base and name:
                url = base.rstrip("/") + "/" + name
                sha256 = row.get(spec.get("sha256_column") or "", "")
            add(row.get(spec["accession_column"], ""), spec["panel"], url, sha256)

    # The Erwiniaceae panel is a mapping in config/databases.yaml, not a table; read the three
    # fields this step needs without a YAML parser (standard library only).
    databases = open(os.path.join(repo, settings["databases_yaml"]), encoding="utf-8").read()
    block = databases.split(settings["erwiniaceae_key"] + ":", 1)
    if len(block) > 1:
        pattern = re.compile(
            r"accession:\s*(GC[AF]_\d+\.\d+)\n(?:.*\n)*?\s+base_url:\s*(\S+)\n"
            r"\s+genomic:\n\s+suffix:\s*(\S+)\n\s+sha256:\s*(\S+)"
        )
        for accession, base, suffix, sha256 in pattern.findall(block[1]):
            add(accession, "erwiniaceae", base + "_" + suffix, sha256)
    return entries


def locate_fastas(settings, repo):
    """Reference FASTA files earlier rules already downloaded, by accession."""
    found = {}
    for pattern in settings["reference_dirs"]:
        prefix, _, suffix = pattern.partition("*")
        root = os.path.join(repo, prefix)
        if not os.path.isdir(root):
            continue
        for name in sorted(os.listdir(root)):
            directory = os.path.join(root, name, suffix.lstrip("/"))
            if not os.path.isdir(directory):
                continue
            for filename in sorted(os.listdir(directory)):
                match = re.fullmatch(r"(GC[AF]_\d+\.\d+)\.fna", filename)
                if match:
                    found.setdefault(match.group(1), os.path.join(directory, filename))
    return found


def fetch_pinned(entry, destination, retries, pause):
    """Download one pinned assembly and verify its pinned sha256 before unpacking it."""
    last = ""
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(entry["url"], timeout=180) as response:
                blob = response.read()
        except (urllib.error.URLError, TimeoutError, OSError) as error:
            last = repr(error)
            time.sleep(pause * (attempt + 1))
            continue
        digest = hashlib.sha256(blob).hexdigest()
        if entry["sha256"] and digest != entry["sha256"]:
            return f"sha256 mismatch: pinned {entry['sha256']}, downloaded {digest}"
        with open(destination, "wb") as handle:
            handle.write(gzip.decompress(blob))
        return ""
    return last or "download failed"


def cmd_inventory(settings, repo, out_dir, out_table):
    entries = pinned_entries(settings, repo)
    found = locate_fastas(settings, repo)
    os.makedirs(out_dir, exist_ok=True)

    rows = []
    missing = []
    for accession in sorted(entries):
        entry = entries[accession]
        path = found.get(accession, "")
        note = "existing reference download" if path else ""
        if not path:
            path = os.path.join(out_dir, accession + ".fna")
            if os.path.exists(path) and os.path.getsize(path) > 0:
                note = "already fetched by this rule"
            elif entry["url"]:
                error = fetch_pinned(entry, path, settings["download_retries"], settings["download_pause_s"])
                if error:
                    missing.append((accession, error))
                    path, note = "", error
                else:
                    note = "fetched from the pinned URL, sha256 verified"
            else:
                missing.append((accession, "no FASTA on disk and no pinned URL"))
                path, note = "", "no FASTA on disk and no pinned URL"
        rows.append(
            {
                "accession": accession,
                "panels": ",".join(sorted(entry["panels"])),
                "fasta": path,
                "note": note,
            }
        )

    write_tsv(out_table, ["accession", "panels", "fasta", "note"], rows)
    usable = sum(1 for row in rows if row["fasta"])
    print(f"pinned references: {len(rows)}, with a FASTA: {usable}, unusable: {len(missing)}")
    for accession, error in missing[:20]:
        print(f"  unusable {accession}: {error}")


# --------------------------------------------------------------------------------------
# ani
# --------------------------------------------------------------------------------------


def analysis_bins(settings, repo):
    """The bacterial analysis bins, in the order of the bin function table."""
    rows = []
    for row in read_tsv(os.path.join(repo, settings["bin_table"])):
        rows.append(
            {
                "bin_id": row["bin_id"],
                "run_accession": row["run_accession"],
                "bin": row["bin"],
                "host": row["host"],
                "host_group": row["host_group"],
            }
        )
    return rows


def cmd_ani(settings, repo, inventory, out_queries, out_references):
    bins = analysis_bins(settings, repo)
    template = os.path.join(repo, settings["bin_fasta"])
    missing = []
    with open(out_queries, "w", encoding="utf-8") as handle:
        for row in bins:
            path = template.format(run=row["run_accession"], bin=row["bin"])
            if not os.path.exists(path):
                missing.append(row["bin_id"])
                continue
            handle.write(path + "\n")
    references = [row["fasta"] for row in read_tsv(inventory) if row["fasta"]]
    with open(out_references, "w", encoding="utf-8") as handle:
        for path in references:
            handle.write(path + "\n")
    print(f"bins: {len(bins)}, bin FASTAs missing: {len(missing)}, reference FASTAs: {len(references)}")
    if missing:
        raise SystemExit("missing bin FASTAs: " + ", ".join(missing[:10]))


# --------------------------------------------------------------------------------------
# metadata
# --------------------------------------------------------------------------------------


def ncbi_reports(accessions, settings):
    """NCBI datasets v2 assembly reports, in batches, keyed by the accession that was asked for."""
    url = settings["ncbi_report_url"]
    batch = settings["ncbi_batch_size"]
    out = {}
    ordered = sorted(accessions)
    for start in range(0, len(ordered), batch):
        chunk = ordered[start : start + batch]
        payload = json.dumps({"accessions": chunk, "returned_content": "COMPLETE", "page_size": batch})
        request = urllib.request.Request(
            url, data=payload.encode("utf-8"), headers={"Content-Type": "application/json"}
        )
        body = None
        for attempt in range(settings["download_retries"]):
            try:
                with urllib.request.urlopen(request, timeout=180) as response:
                    body = json.loads(response.read().decode("utf-8"))
                break
            except (urllib.error.URLError, TimeoutError, OSError, ValueError) as error:
                if attempt + 1 == settings["download_retries"]:
                    raise SystemExit(f"NCBI datasets request failed: {error!r}")
                time.sleep(settings["download_pause_s"] * (attempt + 1))
        for report in (body or {}).get("reports", []):
            for key in (report.get("accession"), report.get("current_accession"), report.get("paired_accession")):
                if key:
                    out.setdefault(key, report)
        time.sleep(settings["download_pause_s"])
        print(f"  NCBI reports {min(start + batch, len(ordered))}/{len(ordered)}", flush=True)
    return out


def gtdb_rows(path, accessions):
    """GTDB R220 metadata rows of the wanted accessions (the file prefixes them RS_ / GB_)."""
    wanted = set(accessions)
    out = {}
    for row in read_tsv(path):
        bare = row["accession"].split("_", 1)[1] if row["accession"][:3] in ("RS_", "GB_") else row["accession"]
        if bare in wanted:
            out[bare] = row
    return out


def match_groups(text, order, keywords):
    """Every group whose keyword list matches the text, in the given precedence order."""
    hay = " " + re.sub(r"[^a-z0-9]+", " ", text.lower()).strip() + " "
    matched = []
    for group in order:
        for keyword in keywords.get(group, []):
            # Keywords match whole words only, so `pea` does not fire inside `peat` and
            # `bee` does not fire inside `beech`.
            needle = " " + re.sub(r"[^a-z0-9]+", " ", keyword.lower()).strip() + " "
            if needle in hay:
                matched.append((group, keyword))
                break
    return matched


def classify(host, isolation_source, settings):
    """Habitat group of a reference, from its host first and its isolation source second.

    The host field names the organism the isolate came from and is the stronger evidence, so it is
    read first; the isolation source decides only when there is no usable host. Returns the group,
    the field and keyword that decided it, and the other groups the same text matched.
    """
    if not is_null(host):
        matched = match_groups(host, settings["host_group_order"], settings["host_keywords"])
        if matched:
            group, keyword = matched[0]
            return group, "ncbi_host", keyword, ";".join(name for name, _ in matched[1:])
    if not is_null(isolation_source):
        matched = match_groups(
            isolation_source, settings["source_group_order"], settings["source_keywords"]
        )
        if matched:
            group, keyword = matched[0]
            return group, "ncbi_isolation_source", keyword, ";".join(name for name, _ in matched[1:])
    return settings["unknown_group"], "", "", ""


def cmd_metadata(settings, repo, inventory, close_relatives, gtdb_metadata, out_table):
    accessions = sorted({row["reference"] for row in read_tsv(close_relatives)})
    print(f"close-relative accessions: {len(accessions)}")
    reports = ncbi_reports(accessions, settings)
    gtdb = gtdb_rows(gtdb_metadata, accessions)
    panels = {row["accession"]: row["panels"] for row in read_tsv(inventory)}

    rows = []
    for accession in accessions:
        report = reports.get(accession, {})
        info = report.get("assembly_info", {})
        biosample = info.get("biosample", {})
        attributes = {
            (attribute.get("name") or "").lower(): attribute.get("value")
            for attribute in biosample.get("attributes", [])
        }
        gtdb_row = gtdb.get(accession, {})

        isolation = first_text(
            biosample.get("isolation_source"),
            attributes.get("isolation_source"),
            attributes.get("isolation source"),
            attributes.get("env_medium"),
            attributes.get("env_local_scale"),
            attributes.get("env_broad_scale"),
            attributes.get("source_type"),
            gtdb_row.get("ncbi_isolation_source"),
        )
        host = first_text(
            biosample.get("host"),
            attributes.get("host"),
            attributes.get("specific_host"),
            attributes.get("host_scientific_name"),
            attributes.get("natural_host"),
        )
        organism = first_text(
            (report.get("organism") or {}).get("organism_name"),
            gtdb_row.get("ncbi_organism_name"),
        )
        category = first_text(gtdb_row.get("ncbi_genome_category"))

        source_fields = []
        if biosample.get("isolation_source") or attributes.get("isolation_source"):
            source_fields.append("ncbi_biosample")
        elif isolation and gtdb_row.get("ncbi_isolation_source"):
            source_fields.append("gtdb_r220")
        if host:
            source_fields.append("ncbi_host")
        metadata_source = "+".join(source_fields) or "none"

        group, decided_by, keyword, other = classify(host, isolation, settings)
        rows.append(
            {
                "reference": accession,
                "organism": organism,
                "pinned_panels": panels.get(accession, ""),
                "biosample": first_text(biosample.get("accession"), gtdb_row.get("ncbi_biosample")),
                "ncbi_host": host,
                "ncbi_isolation_source": isolation,
                "gtdb_genome_category": category,
                "habitat_group": group,
                "decided_by": decided_by,
                "matched_keyword": keyword,
                "other_groups_matched": other,
                "metadata_source": metadata_source,
                "ncbi_report": "yes" if report else "no",
                "gtdb_r220_row": "yes" if gtdb_row else "no",
            }
        )

    write_tsv(
        out_table,
        [
            "reference",
            "organism",
            "pinned_panels",
            "biosample",
            "ncbi_host",
            "ncbi_isolation_source",
            "gtdb_genome_category",
            "habitat_group",
            "decided_by",
            "matched_keyword",
            "other_groups_matched",
            "metadata_source",
            "ncbi_report",
            "gtdb_r220_row",
        ],
        rows,
    )
    unreached = [row["reference"] for row in rows if row["ncbi_report"] == "no" and row["gtdb_r220_row"] == "no"]
    print(f"references described: {len(rows) - len(unreached)}/{len(rows)}")
    if unreached:
        raise SystemExit(
            "metadata could not be reached for "
            f"{len(unreached)} references, e.g. {', '.join(unreached[:10])}"
        )


# --------------------------------------------------------------------------------------
# close relatives (shared by the metadata and tables steps)
# --------------------------------------------------------------------------------------


def gtdb_relatives(settings, repo, bins_by_id):
    """The GTDB-Tk named references of each bin that are within the ANI cut."""
    out = []
    for row in read_tsv(os.path.join(repo, settings["gtdb_table"])):
        bin_id = row["bin_id"]
        if bin_id not in bins_by_id:
            continue
        for reference_column, ani_column, af_column, kind in (
            ("closest_genome_reference", "closest_genome_ani", "closest_genome_af", "gtdb_species_representative"),
            ("closest_placement_reference", "closest_placement_ani", "closest_placement_af", "gtdb_closest_placement"),
        ):
            reference = (row.get(reference_column) or "").strip()
            if not ACCESSION_RE.fullmatch(reference):
                continue
            try:
                ani = float(row[ani_column])
            except (KeyError, TypeError, ValueError):
                continue
            if ani < settings["min_ani"]:
                continue
            try:
                af = float(row[af_column]) * 100.0
            except (KeyError, TypeError, ValueError):
                af = float("nan")
            out.append(
                {
                    "bin_id": bin_id,
                    "reference": reference,
                    "relative_source": kind,
                    "ani": round(ani, 3),
                    "alignment_fraction": "" if af != af else round(af, 2),
                }
            )
    return out


def skani_relatives(settings, skani_path, bins_by_path):
    """Pinned references within the ANI and alignment-fraction cuts, from the skani search."""
    out = []
    for row in read_tsv(skani_path):
        query = os.path.basename(row["Query_file"])
        reference = os.path.basename(row["Ref_file"])
        match = ACCESSION_RE.search(reference)
        bin_id = bins_by_path.get(row["Query_file"]) or bins_by_path.get(query)
        if not match or not bin_id:
            continue
        ani = float(row["ANI"])
        af = max(float(row["Align_fraction_query"]), float(row["Align_fraction_ref"]))
        if ani < settings["min_ani"] or af < settings["min_alignment_fraction"]:
            continue
        out.append(
            {
                "bin_id": bin_id,
                "reference": match.group(0),
                "relative_source": "pinned_reference",
                "ani": round(ani, 3),
                "alignment_fraction": round(af, 2),
            }
        )
    return out


def cmd_relatives(settings, repo, skani_path, out_table):
    bins = analysis_bins(settings, repo)
    bins_by_id = {row["bin_id"]: row for row in bins}
    template = os.path.join(repo, settings["bin_fasta"])
    # Bin FASTA basenames repeat across runs (bin.1.fa), so only the full path identifies a bin.
    bins_by_path = {
        template.format(run=row["run_accession"], bin=row["bin"]): row["bin_id"] for row in bins
    }

    rows = gtdb_relatives(settings, repo, bins_by_id) + skani_relatives(settings, skani_path, bins_by_path)
    # One row per bin and reference: the highest ANI wins, and every source that found it is kept.
    best = {}
    sources = {}
    for row in rows:
        key = (row["bin_id"], row["reference"])
        sources.setdefault(key, set()).add(row["relative_source"])
        if key not in best or row["ani"] > best[key]["ani"]:
            best[key] = row
    out = []
    for (bin_id, reference), row in sorted(best.items(), key=lambda item: (item[0][0], -item[1]["ani"])):
        info = bins_by_id[bin_id]
        out.append(
            {
                "bin_id": bin_id,
                "host": info["host"],
                "host_group": info["host_group"],
                "reference": reference,
                "relative_source": ";".join(sorted(sources[(bin_id, reference)])),
                "ani": row["ani"],
                "alignment_fraction": row["alignment_fraction"],
            }
        )
    write_tsv(
        out_table,
        ["bin_id", "host", "host_group", "reference", "relative_source", "ani", "alignment_fraction"],
        out,
    )
    covered = len({row["bin_id"] for row in out})
    print(f"close relatives: {len(out)} bin-reference pairs over {covered}/{len(bins)} bins")


# --------------------------------------------------------------------------------------
# tables
# --------------------------------------------------------------------------------------


def cmd_tables(settings, repo, close_relatives, metadata, out_bins, out_host_groups, out_flagged, out_summary):
    bins = analysis_bins(settings, repo)
    groups = list(settings["groups"])
    habitat = {row["reference"]: row["habitat_group"] for row in read_tsv(metadata)}
    organism = {row["reference"]: row["organism"] for row in read_tsv(metadata)}

    per_bin = {row["bin_id"]: [] for row in bins}
    for row in read_tsv(close_relatives):
        per_bin[row["bin_id"]].append(row)

    bin_rows = []
    for info in bins:
        relatives = per_bin[info["bin_id"]]
        counts = {group: 0 for group in groups}
        for relative in relatives:
            counts[habitat.get(relative["reference"], settings["unknown_group"])] += 1
        total = len(relatives)
        shares = {group: (counts[group] / total if total else "") for group in groups}
        described = total - counts[settings["unknown_group"]]
        plant_share = shares[settings["plant_group"]] if total else 0.0
        flagged = (
            total >= settings["plant_flag_min_relatives"]
            and described >= settings["plant_flag_min_relatives"]
            and plant_share >= settings["plant_flag_min_share"]
        )
        dominant = ""
        if total:
            best = max(groups, key=lambda group: (counts[group], group == settings["unknown_group"]))
            if counts[best]:
                dominant = best
        row = {
            "bin_id": info["bin_id"],
            "host": info["host"],
            "host_group": info["host_group"],
            "close_relatives": total,
            "close_relatives_with_metadata": described,
            "dominant_habitat_group": dominant,
            "plant_dominant": "yes" if flagged else "no",
            "nearest_reference": relatives[0]["reference"] if relatives else "",
            "nearest_reference_organism": organism.get(relatives[0]["reference"], "") if relatives else "",
            "nearest_reference_ani": relatives[0]["ani"] if relatives else "",
        }
        for group in groups:
            row["n_" + group] = counts[group]
        for group in groups:
            row["share_" + group] = "" if not total else round(shares[group], 4)
        bin_rows.append(row)

    fields = [
        "bin_id",
        "host",
        "host_group",
        "close_relatives",
        "close_relatives_with_metadata",
        "dominant_habitat_group",
        "plant_dominant",
        "nearest_reference",
        "nearest_reference_organism",
        "nearest_reference_ani",
    ]
    fields += ["n_" + group for group in groups] + ["share_" + group for group in groups]
    write_tsv(out_bins, fields, bin_rows)

    # Per host group: the pooled relatives of its bins, and the mean of the per-bin shares.
    host_rows = []
    for host_group in sorted({row["host_group"] for row in bins}):
        members = [row for row in bin_rows if row["host_group"] == host_group]
        with_relatives = [row for row in members if row["close_relatives"]]
        pooled = {group: sum(row["n_" + group] for row in members) for group in groups}
        total = sum(pooled.values())
        row = {
            "host_group": host_group,
            "host": next(info["host"] for info in bins if info["host_group"] == host_group),
            "bins": len(members),
            "bins_with_close_relatives": len(with_relatives),
            "close_relatives": total,
            "plant_dominant_bins": sum(1 for row in members if row["plant_dominant"] == "yes"),
        }
        for group in groups:
            row["n_" + group] = pooled[group]
            row["share_" + group] = round(pooled[group] / total, 4) if total else ""
            row["mean_bin_share_" + group] = (
                round(sum(member["share_" + group] for member in with_relatives) / len(with_relatives), 4)
                if with_relatives
                else ""
            )
        host_rows.append(row)
    host_fields = [
        "host_group",
        "host",
        "bins",
        "bins_with_close_relatives",
        "close_relatives",
        "plant_dominant_bins",
    ]
    host_fields += [
        prefix + group for group in groups for prefix in ("n_", "share_", "mean_bin_share_")
    ]
    write_tsv(out_host_groups, host_fields, host_rows)

    flagged_rows = [row for row in bin_rows if row["plant_dominant"] == "yes"]
    flagged_fields = [
        "bin_id",
        "host",
        "host_group",
        "close_relatives",
        "close_relatives_with_metadata",
        "share_" + settings["plant_group"],
        "nearest_reference",
        "nearest_reference_organism",
        "nearest_reference_ani",
        "relatives",
    ]
    flagged_out = []
    for row in sorted(flagged_rows, key=lambda item: (-item["share_" + settings["plant_group"]], item["bin_id"])):
        relatives = per_bin[row["bin_id"]]
        flagged_out.append(
            {
                key: row.get(key, "")
                for key in flagged_fields
                if key != "relatives"
            }
            | {
                "relatives": "; ".join(
                    f"{relative['reference']} ({habitat.get(relative['reference'], settings['unknown_group'])}, "
                    f"ANI {relative['ani']})"
                    for relative in relatives
                )
            }
        )
    write_tsv(out_flagged, flagged_fields, flagged_out)

    summary_rows = [
        {"quantity": "bacterial analysis bins", "value": len(bins)},
        {
            "quantity": "bins with at least one close relative",
            "value": sum(1 for row in bin_rows if row["close_relatives"]),
        },
        {
            "quantity": "bins with no reference within the ANI cut",
            "value": sum(1 for row in bin_rows if not row["close_relatives"]),
        },
        {"quantity": "bin-reference pairs", "value": sum(row["close_relatives"] for row in bin_rows)},
        {"quantity": "distinct reference genomes", "value": len(habitat)},
        {
            "quantity": "references with an isolation source or host",
            "value": sum(1 for group in habitat.values() if group != settings["unknown_group"]),
        },
        {"quantity": "plant-dominant bins", "value": len(flagged_rows)},
    ]
    for group in groups:
        summary_rows.append(
            {
                "quantity": f"bins whose dominant habitat group is {group}",
                "value": sum(1 for row in bin_rows if row["dominant_habitat_group"] == group),
            }
        )
    write_tsv(out_summary, ["quantity", "value"], summary_rows)
    print(
        f"bins: {len(bins)}, with close relatives: {sum(1 for row in bin_rows if row['close_relatives'])}, "
        f"plant-dominant: {len(flagged_rows)}"
    )


def main(argv):
    command = argv[1]
    settings = json.loads(argv[2])
    if command == "inventory":
        cmd_inventory(settings, argv[3], argv[4], argv[5])
    elif command == "ani":
        cmd_ani(settings, argv[3], argv[4], argv[5], argv[6])
    elif command == "relatives":
        cmd_relatives(settings, argv[3], argv[4], argv[5])
    elif command == "metadata":
        cmd_metadata(settings, argv[3], argv[4], argv[5], argv[6], argv[7])
    elif command == "tables":
        cmd_tables(settings, argv[3], argv[4], argv[5], argv[6], argv[7], argv[8], argv[9])
    else:
        raise SystemExit(f"unknown command {command!r}")


if __name__ == "__main__":
    main(sys.argv)
