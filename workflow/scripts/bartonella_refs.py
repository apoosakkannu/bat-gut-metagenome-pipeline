"""Build config/bartonella_references.tsv: a Bartonella reference panel pinned by accession,
assembly name and checksum, for the taxonomic comparison of the two bat Bartonella bins
SRR31860991__bin.20 and SRR31860986__bin.6.

Usage: bartonella_refs.py <panel.tsv> <download_dir> <out.tsv> [threads]

Each selected RefSeq assembly is resolved through NCBI Datasets v2, its genomic FASTA is
downloaded from the NCBI FTP mirror, the published md5 from the assembly's
md5checksums.txt is verified, and sha256 and size are recorded.
"""

import concurrent.futures as cf
import csv
import hashlib
import json
import os
import sys
import time
import urllib.request

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
UA = "birds-bat-amr-metagenomics (Resistomap; public data)"


def get(url, as_json=True, attempts=5, timeout=300):
    err = None
    for i in range(attempts):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                body = r.read()
            return json.loads(body) if as_json else body
        except Exception as e:  # noqa: BLE001 - retried, then raised
            err = e
            time.sleep(5 * (i + 1))
    raise err


def ftp_dir(acc, asm_name):
    p = acc.split("_")[1].split(".")[0]
    return (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/"
            f"{p[0:3]}/{p[3:6]}/{p[6:9]}/{acc}_{asm_name.replace(' ', '_')}")


def digest(path, algo):
    h = hashlib.new(algo)
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def fetch_one(row, dl_dir):
    acc = row["assembly_accession"]
    rep = get(f"{API}/genome/accession/{acc}/dataset_report")["reports"][0]
    info, org = rep["assembly_info"], rep["organism"]
    asm_name = info["assembly_name"]
    if row.get("assembly_name") and row["assembly_name"] != asm_name:
        raise SystemExit(f"{acc}: assembly name drifted {row['assembly_name']} -> {asm_name}")
    base = ftp_dir(acc, asm_name)
    fname = f"{os.path.basename(base)}_genomic.fna.gz"

    sums = get(f"{base}/md5checksums.txt", as_json=False).decode()
    want = {}
    for line in sums.splitlines():
        md5, name = line.split(None, 1)
        want[os.path.basename(name.strip())] = md5
    if fname not in want:
        raise SystemExit(f"{acc}: {fname} absent from md5checksums.txt")

    dest = os.path.join(dl_dir, fname)
    if not os.path.exists(dest) or digest(dest, "md5") != want[fname]:
        body = get(f"{base}/{fname}", as_json=False)
        with open(dest + ".part", "wb") as fh:
            fh.write(body)
        os.replace(dest + ".part", dest)
    got = digest(dest, "md5")
    if got != want[fname]:
        raise SystemExit(f"{acc}: md5 mismatch {got} != {want[fname]}")

    bs = info.get("biosample") or {}
    attrs = {a["name"]: a.get("value", "") for a in bs.get("attributes") or []}
    return {
        "assembly_accession": acc,
        "assembly_name": asm_name,
        "species": org["organism_name"],
        "strain": (org.get("infraspecific_names") or {}).get("strain", ""),
        "assembly_level": info["assembly_level"],
        "refseq_category": info.get("refseq_category", ""),
        "group": row["group"],
        "source": row["source"],
        "host": attrs.get("host", ""),
        "isolation_source": attrs.get("isolation_source", ""),
        "geo_loc_name": attrs.get("geo_loc_name", ""),
        "collection_date": attrs.get("collection_date", ""),
        "biosample_accession": bs.get("accession", ""),
        "base_url": base,
        "genomic_file": fname,
        "md5": got,
        "sha256": digest(dest, "sha256"),
        "bytes": os.path.getsize(dest),
        "note": row["note"],
    }


def main():
    panel, dl_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]
    threads = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    os.makedirs(dl_dir, exist_ok=True)
    with open(panel) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    order = {r["assembly_accession"]: i for i, r in enumerate(rows)}
    with cf.ThreadPoolExecutor(max_workers=threads) as pool:
        done = list(pool.map(lambda r: fetch_one(r, dl_dir), rows))
    done.sort(key=lambda r: (order[r["assembly_accession"]]))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(done[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(done)
    print(f"{len(done)} assemblies verified -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
