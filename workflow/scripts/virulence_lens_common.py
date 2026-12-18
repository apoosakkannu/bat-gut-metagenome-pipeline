"""The host-lens pieces shared by the lens tables (virulence_lens.py) and the reads / contigs / bins comparison
(level_comparison.py): the PHI-base host label of a protein, the species-to-lens table of the VFDB / Victors /
E. coli set references, the gut-relative homolog sets behind the two diagnostic filters, and the gene name of a
virulence reference header. The rules are the ones documented in virulence_lens.py.
"""
import csv
import re
import sys

LABELS = ("human", "animal", "plant", "shared", "generic")
DB_LABELS = ("human", "animal", "shared", "unknown")  # the species-lens labels; `not_bacterial` is excluded
DB_LABEL_VALUES = set(DB_LABELS) | {"not_bacterial"}

# PHI-base host-group vocabulary -> what kind of host it is. Groups not listed fall back to the host_type field;
# `generic` groups are the entries that record no host (a phenotype note, a bare "Eukaryotes", a missing test) and
# the eukaryote hosts that are neither plant nor animal.
PLANT_GROUPS = {"monocot", "monocots", "eudicot", "eudicots", "seed plants", "flowering plants"}
HUMAN_GROUPS = {"primates"}  # PHI-base files human hosts under Primates; there is no separate human group.
GENERIC_GROUPS = {
    "host description", "no host tests done", "lethal pathogen phenotype", "eukaryotes",
    "basidiomycetes", "cellular slime molds",
}


def host_label(row):
    """One of LABELS for a PHI-base protein: the host range its reference entry was characterised in."""
    groups = set()
    for part in (row.get("host_groups") or "").replace("__", ";").split(";"):
        part = part.strip().lower()
        if part:
            groups.add(part)
    informative = groups - GENERIC_GROUPS
    plant = bool(informative & PLANT_GROUPS)
    human = bool(informative & HUMAN_GROUPS)
    animal = bool(informative - PLANT_GROUPS - HUMAN_GROUPS)
    if not informative:
        # No host group: keep whatever the host_type column says, otherwise the hit is host-unspecific.
        host_type = (row.get("host_type") or "").strip().lower()
        return {"plant": "plant", "animal": "animal", "both": "shared"}.get(host_type, "generic")
    if plant and (animal or human):
        return "shared"
    if plant:
        return "plant"
    if human:
        return "human"
    return "animal"


def species_lens(path):
    """lower-case species -> lens, from the species-to-lens table.

    A `species` cell can list several names separated by `;`, later ones abbreviated (`S. flexneri`); the
    abbreviation is expanded with the row's genus.
    """
    lens = {}
    for row in csv.DictReader(open(path), delimiter="\t"):
        label = row["proposed_lens"].strip()
        if label not in DB_LABEL_VALUES:
            sys.exit(f"{path}: lens {label!r} for {row['species']!r} is not one of {sorted(DB_LABEL_VALUES)}")
        for name in row["species"].split(";"):
            name = re.sub(r"^[A-Z]\.\s*", row["genus"].strip() + " ", name.strip())
            lens[name.lower()] = label
    return lens


def gut_homologs(path, commensals):
    """(proteins with a gut-relative homolog, proteins with a commensal-proteome homolog) from the DIAMOND table.

    The DIAMOND run already applied the identity and e-value cut-offs, so every query id present is non-diagnostic.
    The query ids are whole PHI-base headers (`protein#PHI_ids#gene#taxid#species#phenotype`, and a few carry a space
    before the first `#`), so cut them back to the protein id the hit tables use. The subject ids are
    `<organism>|<protein>` (rule gut_relative_db), which is what splits the one table into the two filters.
    """
    has_gut, has_commensal = set(), set()
    for line in open(path):
        if not line.strip():
            continue
        fields = line.split("\t")
        protein = fields[0].split("#")[0].strip()
        has_gut.add(protein)
        if len(fields) > 1 and fields[1].split("|", 1)[0] in commensals:
            has_commensal.add(protein)
    return has_gut, has_commensal


def gene_name(template):
    template = template.strip()
    return template.split("~~~")[1] if "~~~" in template else template.split()[0]
