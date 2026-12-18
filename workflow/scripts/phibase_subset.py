"""PHI-base virulence subset and its protein metadata (Stage 3f).

Keeps the proteins whose phenotype is a virulence phenotype (reduced virulence, loss of pathogenicity, effector /
plant avirulence determinant, increased virulence) and drops the unaffected-pathogenicity-only entries, then writes
one metadata row per protein: pathogen species, host groups, host type (plant / animal / both) and diseases.

The FASTA header is protein#PHI_ids#gene#taxid#species#phenotype and the gene / species / phenotype fields are
`__`-joined when one protein carries several PHI entries, so both are split on `__`.

usage: phibase_subset.py <phi-base fasta> <phi-base csv> <out faa> <out metadata tsv>
"""
import csv
import re
import sys
from collections import defaultdict

KEEP = ("reduced_virulence", "loss_of_pathogenicity", "effector_", "increased_virulence")
PLANT = {"Eudicots", "Monocots", "Monocot", "Eudicot", "Gymnosperms", "Liverworts", "Mosses", "Ferns",
         "Green algae", "Angiosperms"}
fasta, table, out_faa, out_meta = sys.argv[1:5]

kept = total = 0
with open(out_faa, "w") as out:
    for block in open(fasta).read().split("\n>"):
        header, _, seq = block.lstrip(">").partition("\n")
        if not seq.strip():
            continue
        total += 1
        fields = header.split("#")
        phenotypes = [p for p in re.split(r"__", fields[5] if len(fields) > 5 else "") if p]
        if not any(p.startswith(KEEP) for p in phenotypes):
            continue
        kept += 1
        out.write(">" + header + "\n" + seq.rstrip("\n") + "\n")

csv.field_size_limit(10 ** 8)
rows = csv.reader(open(table, encoding="utf-8-sig", errors="replace"))
head = next(rows)
i_protein, i_host = head.index("ProteinID"), head.index("Host_descripton")
i_species, i_disease = head.index("Pathogen_species"), head.index("Disease_name")
meta = defaultdict(lambda: {"hosts": set(), "species": set(), "diseases": set()})
for row in rows:
    if len(row) <= max(i_protein, i_host, i_species, i_disease):
        continue
    for protein in row[i_protein].replace(";", ",").split(","):
        protein = protein.strip()
        if not protein:
            continue
        entry = meta[protein]
        for value, key in ((row[i_host], "hosts"), (row[i_species], "species"), (row[i_disease], "diseases")):
            for part in re.split(r"__", value.strip()):
                if part.strip():
                    entry[key].add(part.strip())

with open(out_meta, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(["protein_id", "pathogen_species", "host_groups", "host_type", "diseases"])
    for protein, entry in sorted(meta.items()):
        hosts = sorted(entry["hosts"])
        plant = any(h in PLANT for h in hosts)
        animal = any(h not in PLANT for h in hosts)
        host_type = "plant" if plant and not animal else "animal" if animal and not plant else "both" if plant else "unknown"
        writer.writerow([protein, ";".join(sorted(entry["species"])), ";".join(hosts), host_type,
                         ";".join(sorted(entry["diseases"])[:5])])
print(f"{kept} of {total} proteins kept; {len(meta)} proteins with metadata")
