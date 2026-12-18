"""Reference proteins of the reductive uric acid degradation cluster (rule `uric_acid_cluster_reference`).

usage: uric_acid_cluster_reference.py SETTINGS_JSON OUT_FAA OUT_TABLE

One FASTA per accession from UniProt REST, in the order the families are listed in the config, written as one
combined FASTA with ids `<family_id>|<accession>` so the DIAMOND subject id carries the family. The table beside
it records accession, family, UniProt entry name, gene names, organism, length and the sha256 of the sequence;
a `sha256` given in the config for an accession is verified instead of recorded, so a filled table pins the
download from then on.

Standard library only (envs/refpy.yaml). Downloads are retried; any failure stops the rule rather than writing a
partial reference.
"""

import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.request

ATTEMPTS = 5
BACKOFF_S = 3


def fetch(url):
    last = None
    for attempt in range(1, ATTEMPTS + 1):
        try:
            with urllib.request.urlopen(url, timeout=120) as fh:
                return fh.read().decode()
        except (urllib.error.URLError, TimeoutError, OSError) as exc:  # noqa: PERF203 - retry loop
            last = exc
            print(f"attempt {attempt}/{ATTEMPTS} failed for {url}: {exc}", file=sys.stderr)
            if attempt < ATTEMPTS:
                time.sleep(BACKOFF_S * attempt)
    sys.exit(f"could not download {url}: {last}")


def parse_fasta(text, accession):
    lines = [ln.strip() for ln in text.strip().split("\n") if ln.strip()]
    if not lines or not lines[0].startswith(">"):
        sys.exit(f"{accession}: UniProt did not return a FASTA record")
    header, seq = lines[0][1:], "".join(lines[1:])
    if not seq:
        sys.exit(f"{accession}: empty sequence")
    return header, seq


def header_fields(header, accession):
    """`sp|ACC|ENTRY Protein name OS=... OX=... GN=... PE=... SV=...` -> entry, name, organism, gene."""
    parts = header.split("|")
    if len(parts) != 3 or parts[1] != accession:
        sys.exit(f"{accession}: unexpected UniProt header {header!r}")
    rest = parts[2].split(" ", 1)
    entry = rest[0]
    body = rest[1] if len(rest) > 1 else ""
    # Cut the body at each ` XX=` tag in the order UniProt writes them; everything before the first is the name.
    marks = [(m.start(), m.group(1)) for m in re.finditer(r" (OS|OX|GN|PE|SV)=", body)]
    name = body[: marks[0][0]] if marks else body
    tags = {}
    for i, (pos, tag) in enumerate(marks):
        end = marks[i + 1][0] if i + 1 < len(marks) else len(body)
        tags[tag] = body[pos + len(tag) + 2 : end].strip()
    return entry, name.strip(), tags.get("OS", ""), tags.get("GN", "")


def main(settings, out_faa, out_table):
    cfg = json.loads(settings)
    url_template = cfg["uniprot_url"]
    expected = cfg.get("sha256", {})

    rows, records, seen = [], [], set()
    for family in cfg["families"]:
        fid = family["family_id"]
        for accession in family["accessions"]:
            if accession in seen:
                sys.exit(f"accession {accession} is listed in more than one family")
            seen.add(accession)
            header, seq = parse_fasta(fetch(url_template.format(accession=accession)), accession)
            entry, name, organism, gene = header_fields(header, accession)
            digest = hashlib.sha256(seq.encode()).hexdigest()
            want = expected.get(accession)
            if want and want != digest:
                sys.exit(f"{accession}: sha256 {digest} does not match the pinned {want}")
            records.append((f"{fid}|{accession}", seq))
            rows.append([fid, family["name"], str(family["specific"]).lower(), accession, entry, gene,
                         organism, str(len(seq)), digest])
            print(f"{fid}\t{accession}\t{entry}\t{len(seq)} aa", file=sys.stderr)

    with open(out_faa, "w") as fh:
        for subject, seq in records:
            fh.write(f">{subject}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    with open(out_table, "w") as fh:
        fh.write("family_id\tfamily\tspecific\taccession\tuniprot_entry\tgene_names\torganism\tlength_aa\tsha256\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    print(f"{len(records)} reference proteins in {len(cfg['families'])} families", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
