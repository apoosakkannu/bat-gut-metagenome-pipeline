"""Reference proteins of the plant-pathogen marker panel (rule `plant_pathogen_markers_reference`).

usage: plant_pathogen_markers_reference.py SETTINGS_JSON PROTEOME_DIR OUT_FAA OUT_TABLE

Two sources, both pinned by the sha256 of the sequence in config/config.yaml:

  uniprot  one FASTA per accession from UniProt REST;
  refseq   one protein of a RefSeq reference proteome the workflow already holds, taken out of the
           checksummed `<reference>.protein.gz` in PROTEOME_DIR by its protein accession.

The combined FASTA carries the subject ids `<marker>|<accession>`, so the DIAMOND subject id names the
marker a hit belongs to and several references of one marker (an Erwinia and a Pseudomonas copy of the same
hrc gene, for instance) collapse onto it. The table beside it records marker, family, source, accession,
organism, length and sha256.

A sha256 mismatch stops the rule: references are pinned, and a silently changed sequence would move every
identity in the tables. Standard library only (envs/refpy.yaml).
"""

import gzip
import hashlib
import json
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


def uniprot_sequence(url_template, accession):
    text = fetch(url_template.format(accession=accession))
    lines = [ln.strip() for ln in text.strip().split("\n") if ln.strip()]
    if not lines or not lines[0].startswith(">"):
        sys.exit(f"{accession}: UniProt did not return a FASTA record")
    seq = "".join(lines[1:])
    if not seq:
        sys.exit(f"{accession}: empty sequence")
    return seq


def read_proteome(path):
    """RefSeq protein FASTA -> {protein accession: sequence}."""
    seqs, name, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def main(settings, proteome_dir, out_faa, out_table):
    cfg = json.loads(settings)
    families = {f["family_id"]: f for f in cfg["families"]}
    proteomes = {}

    rows, records, seen = [], [], set()
    for ref in cfg["references"]:
        marker, family, source, accession = ref["marker"], ref["family"], ref["source"], ref["accession"]
        if family not in families:
            sys.exit(f"{marker}/{accession}: family {family!r} is not in plant_pathogen_markers.families")
        if accession in seen:
            sys.exit(f"accession {accession} is listed twice")
        seen.add(accession)

        if source == "uniprot":
            seq = uniprot_sequence(cfg["uniprot_url"], accession)
        elif source == "refseq":
            label = ref["reference"]
            if label not in proteomes:
                proteomes[label] = read_proteome(f"{proteome_dir}/{label}.protein.gz")
            if accession not in proteomes[label]:
                sys.exit(f"{accession} is not in the {label} proteome")
            seq = proteomes[label][accession]
        else:
            sys.exit(f"{accession}: unknown source {source!r}")

        digest = hashlib.sha256(seq.encode()).hexdigest()
        if digest != ref["sha256"]:
            sys.exit(f"{accession}: sha256 {digest} does not match the pinned {ref['sha256']}")
        if len(seq) != int(ref["length_aa"]):
            sys.exit(f"{accession}: {len(seq)} aa, pinned as {ref['length_aa']}")

        records.append((f"{marker}|{accession}", seq))
        rows.append([marker, family, families[family]["name"], str(families[family]["specific"]).lower(),
                     str(families[family]["decoy"]).lower(), source, ref.get("reference", ""), accession,
                     ref["organism"], str(len(seq)), digest])
        print(f"{marker}\t{family}\t{source}\t{accession}\t{len(seq)} aa", file=sys.stderr)

    with open(out_faa, "w") as fh:
        for subject, seq in records:
            fh.write(f">{subject}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    with open(out_table, "w") as fh:
        fh.write("marker\tfamily_id\tfamily\tspecific\tdecoy\tsource\treference\taccession\t"
                 "organism\tlength_aa\tsha256\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    markers = {r[0] for r in rows}
    print(f"{len(records)} reference proteins for {len(markers)} markers in {len(families)} families",
          file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:])
