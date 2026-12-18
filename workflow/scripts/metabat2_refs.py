"""Stage 3g: one NCBI reference genome per species taxid named by the ANIb jobs (the ad-hoc Stage 3g fetch_refs.py).

Per taxid, the first NCBI Datasets v2 genome report found with: reference only; complete RefSeq genome; any RefSeq;
any. Taxa already in the cache folder (the genomes the ad-hoc Stage 3g runs downloaded, same rule) are hard-linked
from there, so the earlier picks are kept; the rest are downloaded.

usage: python -I metabat2_refs.py <cache dir or ""> <out dir> <ani_jobs.tsv> [...]
out dir: <taxid>.fna + refs.tsv (taxid, name, accession, organism, assembly level, query; accession empty = none found)
"""
import io
import json
import os
import shutil
import sys
import time
import urllib.request
import zipfile

CACHE, OUT = sys.argv[1:3]
taxa = {}
for p in sys.argv[3:]:
    for line in open(p):
        b, t, n, _ = line.rstrip("\n").split("\t")
        if t:
            taxa.setdefault(t, n)
API = "https://api.ncbi.nlm.nih.gov/datasets/v2"


def get(url):
    err = None
    for i in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001 - retried, then raised
            time.sleep(3 * (i + 1))
            err = e
    raise err


cache = {}
if CACHE and os.path.exists(f"{CACHE}/refs.tsv"):
    for line in open(f"{CACHE}/refs.tsv"):
        f = line.rstrip("\n").split("\t")
        fna = f"{CACHE}/{f[0]}.fna"
        if f[2] == "" or (os.path.exists(fna) and os.path.getsize(fna) > 0):
            cache[f[0]] = f
os.makedirs(OUT, exist_ok=True)
rows, fetched = [], 0
for t in sorted(taxa, key=int):
    n = taxa[t]
    if t in cache:
        f = cache[t]
        if f[2]:
            dst = f"{OUT}/{t}.fna"
            if os.path.exists(dst):
                os.remove(dst)
            try:
                os.link(f"{CACHE}/{t}.fna", dst)
            except OSError:
                shutil.copyfile(f"{CACHE}/{t}.fna", dst)
        rows.append([t, n] + f[2:6])
        continue
    acc = None
    for q in ("filters.reference_only=true", "filters.assembly_level=complete_genome&filters.assembly_source=refseq",
              "filters.assembly_source=refseq", ""):
        rep = json.loads(get(f"{API}/genome/taxon/{t}/dataset_report?page_size=1&{q}"))
        if rep.get("reports"):
            r = rep["reports"][0]
            acc = (r["accession"], r["organism"]["organism_name"], r["assembly_info"].get("assembly_level", ""), q or "any")
            break
        time.sleep(0.4)
    if not acc:
        rows.append([t, n, "", "", "", "none"])
        continue
    z = zipfile.ZipFile(io.BytesIO(get(f"{API}/genome/accession/{acc[0]}/download?include_annotation_type=GENOME_FASTA")))
    with open(f"{OUT}/{t}.fna.part", "wb") as o:
        for x in z.namelist():
            if x.endswith(".fna"):
                o.write(z.read(x))
    os.replace(f"{OUT}/{t}.fna.part", f"{OUT}/{t}.fna")
    rows.append([t, n, *acc])
    fetched += 1
    time.sleep(0.4)
with open(f"{OUT}/refs.tsv", "w") as h:
    for r in rows:
        h.write("\t".join(r) + "\n")
print(len(rows), "taxa;", len(rows) - fetched, "from the cache;", fetched, "downloaded")
