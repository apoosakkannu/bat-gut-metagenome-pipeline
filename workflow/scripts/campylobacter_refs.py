"""Campylobacter reference set from NCBI Datasets v2.

    species <refs_dir> <genus_taxid> -> subtree.json, species.tsv
    fetch   <refs_dir> <unclassified_taxid> -> genomes/<accession>.fna, refs.tsv

`species` lists the children of the genus plus the members of its "unclassified Campylobacter" node.
`fetch` downloads one representative per NCBI-named species (reference genome > type material > complete
genome > best contig N50) and every RefSeq assembly of the unclassified node.
"""

import csv
import io
import json
import os
import sys
import time
import urllib.request
import zipfile

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"
EXCLUDE = ("-like bacterium", " cf. ", "Candidatus")
LEVEL = {"Complete Genome": 3, "Chromosome": 2, "Scaffold": 1, "Contig": 0}


def get(url, as_json=True, attempts=5, timeout=300):
    err = None
    for i in range(attempts):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                body = r.read()
                return json.loads(body) if as_json else body
        except Exception as e:  # noqa: BLE001 - retried, then raised
            err = e
            time.sleep(5 * (i + 1))
    raise err


def cmd_species(refs_dir, genus_taxid):
    os.makedirs(refs_dir, exist_ok=True)
    subtree = get(f"{API}/taxonomy/taxon/{genus_taxid}/filtered_subtree")
    with open(f"{refs_dir}/subtree.json", "w") as fh:
        json.dump(subtree, fh)
    kids = subtree["edges"][str(genus_taxid)]["visible_children"]

    def names(ids):
        out = []
        for i in range(0, len(ids), 50):
            for t in get(f"{API}/taxonomy/taxon/{','.join(map(str, ids[i:i + 50]))}")["taxonomy_nodes"]:
                x = t["taxonomy"]
                out.append((x["tax_id"], x["organism_name"], x.get("rank", ""), x.get("children", [])))
            time.sleep(0.4)
        return out

    rows = []
    for tid, nm, rank, children in names(kids):
        if nm.startswith("unclassified") or rank != "SPECIES":
            for t2, n2, r2, _c in names(children):
                rows.append((t2, n2, r2, "unclassified/" + nm))
        else:
            unnamed = " sp." in nm or nm.startswith("Candidatus") or "[" in nm
            rows.append((tid, nm, rank, "unnamed" if unnamed else "named"))
    with open(f"{refs_dir}/species.tsv", "w") as fh:
        fh.write("taxid\tname\trank\tclass\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{refs_dir}/species.tsv: {len(rows)} taxa")


def record(r, cls, selection):
    info = r["assembly_info"]
    stats = r.get("assembly_stats", {})
    return {"accession": r["accession"], "organism": r["organism"]["organism_name"],
            "strain": r["organism"].get("infraspecific_names", {}).get("strain", ""),
            "taxid": r["organism"]["tax_id"], "class": cls,
            "refseq_category": info.get("refseq_category", ""),
            "type_material": r.get("type_material", {}).get("type_display_text", ""),
            "assembly_level": info.get("assembly_level", ""), "contig_n50": stats.get("contig_n50", ""),
            "genome_size": stats.get("total_sequence_length", ""), "selection": selection}


def score(r):
    return (r["assembly_info"].get("refseq_category") == "reference genome", bool(r.get("type_material")),
            LEVEL.get(r["assembly_info"].get("assembly_level"), 0),
            int(r.get("assembly_stats", {}).get("contig_n50", 0)))


def cmd_fetch(refs_dir, unclassified_taxid):
    os.makedirs(f"{refs_dir}/genomes", exist_ok=True)
    rows = []
    with open(f"{refs_dir}/species.tsv", newline="") as fh:
        species = [x for x in csv.DictReader(fh, delimiter="\t")]
    for x in species:
        if x["class"] != "named" or any(e in x["name"] for e in EXCLUDE):
            continue
        best = None
        for q in ("filters.reference_only=true&filters.assembly_source=refseq",
                  "filters.has_type_material=true&filters.assembly_source=refseq",
                  "filters.assembly_level=complete_genome&filters.assembly_source=refseq",
                  "filters.assembly_source=refseq"):
            rep = get(f"{API}/genome/taxon/{x['taxid']}/dataset_report?page_size=100&{q}").get("reports", [])
            if rep:
                best = record(max(rep, key=score), "named species", q.split("&")[0].replace("filters.", ""))
                break
            time.sleep(0.35)
        rows.append(best or {"accession": "", "organism": x["name"], "taxid": x["taxid"],
                             "class": "named species", "selection": "no RefSeq genome"})
    token = ""
    while True:
        rep = get(f"{API}/genome/taxon/{unclassified_taxid}/dataset_report?page_size=500"
                  "&filters.assembly_source=refseq" + (f"&page_token={token}" if token else ""))
        for r in rep.get("reports", []):
            rows.append(record(r, "unnamed (unclassified Campylobacter)", "all RefSeq"))
        token = rep.get("next_page_token")
        if not token:
            break
    for r in rows:
        acc = r["accession"]
        if not acc or os.path.exists(f"{refs_dir}/genomes/{acc}.fna"):
            continue
        z = zipfile.ZipFile(io.BytesIO(get(
            f"{API}/genome/accession/{acc}/download?include_annotation_type=GENOME_FASTA", False)))
        with open(f"{refs_dir}/genomes/{acc}.fna.tmp", "wb") as out:
            for n in z.namelist():
                if n.endswith(".fna"):
                    out.write(z.read(n))
        os.rename(f"{refs_dir}/genomes/{acc}.fna.tmp", f"{refs_dir}/genomes/{acc}.fna")
        time.sleep(0.35)
    cols = ["accession", "organism", "strain", "taxid", "class", "refseq_category", "type_material",
            "assembly_level", "contig_n50", "genome_size", "selection"]
    with open(f"{refs_dir}/refs.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"{refs_dir}/refs.tsv: {len(rows)} references")


if __name__ == "__main__":
    {"species": cmd_species, "fetch": cmd_fetch}[sys.argv[1]](*sys.argv[2:])
