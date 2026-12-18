"""Domain of PHI-base source organisms: the bacterial/eukaryote split shared by the source-species table and the lens.

A PHI-base protein's header is `protein#PHI_ids#gene#taxid#species#phenotype`; the gene / taxid / species /
phenotype fields are `__`-joined when one protein carries several PHI entries, and the lists line up entry by entry.
Each source species is placed by its header taxid in an NCBI taxonomy dump (nodes.dmp / names.dmp); a taxid the dump
does not know falls back to the species name, then the genus name. Used by
docs/phibase_source_species/phibase_source_species.py and workflow/scripts/virulence_lens.py, so the two agree.
"""
from collections import defaultdict

FUNGI, OOMYCETE = 4751, 4762  # Fungi kingdom, Oomycetes (Oomycota in the dump)


class Taxonomy:
    def __init__(self, nodes_dmp, names_dmp):
        self.parent, self.rank = {}, {}
        for line in open(nodes_dmp):
            f = line.split("\t|\t")
            if len(f) > 2:
                t = int(f[0])
                self.parent[t] = int(f[1])
                self.rank[t] = f[2]
        self.sci_name, self.name_to_taxid = {}, {}
        for line in open(names_dmp):
            f = line.split("\t|\t")
            if len(f) > 3 and f[3].startswith("scientific name"):
                t = int(f[0])
                self.sci_name[t] = f[1]
                self.name_to_taxid.setdefault(f[1], t)

    def lineage(self, taxid):
        seen, t = [], taxid
        while t in self.parent and t != 1 and len(seen) < 60:
            seen.append(t)
            t = self.parent[t]
        return seen

    def classify(self, taxid, species):
        """(domain, basis). domain is Bacteria / Fungi / Oomycete / other eukaryote / Archaea / Viruses / unknown."""
        basis = "taxid"
        if taxid not in self.parent:
            taxid = self.name_to_taxid.get(species.replace("_", " "))
            basis = "species name"
            if taxid is None:
                genus = species.replace("_", " ").split()[0]
                taxid = self.name_to_taxid.get(genus)
                basis = "genus name"
            if taxid is None:
                return "unknown", "not in taxonomy"
        line = set(self.lineage(taxid))
        if 2 in line:
            return "Bacteria", basis
        if 2157 in line:
            return "Archaea", basis
        if 10239 in line:
            return "Viruses", basis
        if FUNGI in line:
            return "Fungi", basis
        if OOMYCETE in line:
            return "Oomycete", basis
        if 2759 in line:
            return "other eukaryote", basis
        return "unknown", basis


def read_phibase_headers(faa):
    """(species_of, taxid_of, phenotypes_of) from the PHI-base virulence subset FASTA.

    species_of: protein -> {species}; taxid_of: species -> taxid (first seen);
    phenotypes_of: (protein, species) -> {phenotype}.
    """
    species_of = defaultdict(set)
    taxid_of = {}
    phenotypes_of = defaultdict(set)
    for line in open(faa):
        if not line.startswith(">"):
            continue
        header = line[1:].rstrip("\n")
        protein = header.split("#")[0].strip()
        f = header.split("#")
        if len(f) < 6:
            continue
        taxids, names, phenos = f[3].split("__"), f[4].split("__"), f[5].split("__")
        for i, name in enumerate(names):
            name = name.strip()
            if not name:
                continue
            species_of[protein].add(name)
            if i < len(taxids) and taxids[i].strip().isdigit():
                taxid_of.setdefault(name, int(taxids[i]))
            # Phenotypes line up with the entries; when the lists are ragged, every phenotype is kept for the species.
            pick = [phenos[i]] if len(phenos) == len(names) else phenos
            for p in pick:
                if p.strip():
                    phenotypes_of[(protein, name)].add(p.strip())
    return species_of, taxid_of, phenotypes_of


def protein_domains(faa, nodes_dmp, names_dmp, tax=None):
    """protein -> set of domains of its source species (empty when the header names no source organism)."""
    tax = tax or Taxonomy(nodes_dmp, names_dmp)
    species_of, taxid_of, _ = read_phibase_headers(faa)
    return {p: {tax.classify(taxid_of.get(n, -1), n)[0] for n in names} for p, names in species_of.items()}


def read_phibase_gene_species(faa):
    """protein -> {(gene, species)} over the PHI entries its header lists.

    The gene and species lists are `__`-joined and line up entry by entry; when they are ragged (one protein, one
    gene field, several organisms) every species keeps the gene it can be paired with, otherwise the empty string.
    An entry with no gene name keeps the empty string too, so it never merges with a named gene.
    """
    pairs = defaultdict(set)
    for line in open(faa):
        if not line.startswith(">"):
            continue
        header = line[1:].rstrip("\n")
        f = header.split("#")
        if len(f) < 6:
            continue
        protein = f[0].strip()
        genes, names = f[2].split("__"), f[4].split("__")
        for i, name in enumerate(names):
            name = name.strip()
            if not name:
                continue
            if len(genes) == len(names):
                gene = genes[i].strip()
            elif len(genes) == 1:
                gene = genes[0].strip()
            else:
                gene = ""
            pairs[protein].add((gene, name))
    return pairs


def protein_gene_species(faa, nodes_dmp, names_dmp, tax=None):
    """protein -> {(gene, species, domain)}: each PHI entry's gene name with the source species it was seen in.

    The domain is that species' own domain, so a protein whose header names both a bacterium and a fungus
    contributes one pair to each; `protein_domains` keeps such a protein in both sets as well.
    """
    tax = tax or Taxonomy(nodes_dmp, names_dmp)
    _species_of, taxid_of, _ = read_phibase_headers(faa)
    return {p: {(gene, name, tax.classify(taxid_of.get(name, -1), name)[0]) for gene, name in pairs}
            for p, pairs in read_phibase_gene_species(faa).items()}
