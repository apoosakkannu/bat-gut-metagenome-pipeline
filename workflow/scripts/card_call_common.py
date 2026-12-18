"""The native / acquired call of a single CARD-referenced gene call on a contig, shared by card_acquired.py
(card_acquired_v2_selected_genes.tsv) and acquired_v3_calls.py (acquired_v3_selected_calls.tsv), so both tables use
one implementation of the rule.

The rule reads three things about the call: its protein identity to the CARD reference allele, the geNomad call of the
contig it sits on, and the Kraken2 genus of that contig against the genus of the reference allele's source species.
"""


def genus_of(taxon, rank):
    """Genus of a Kraken2 contig taxon at species or genus rank, else '' (rank above genus or unclassified)."""
    return taxon.split()[0] if taxon and rank[:1] in ("S", "G") else ""


def call_of(identity, genomad, contig_genus, ref_genus, floor):
    """(call, basis): the first rule that applies.
    1 identity below the floor: native, a distant homologue of the CARD reference, not the acquired gene;
    2 geNomad calls the contig a plasmid: acquired;
    3 the contig's Kraken2 genus is the genus of the CARD reference allele's species: native;
    4 the contig's genus differs and identity >= 95%: acquired (a near-identical allele in another genus);
    5 otherwise undetermined (different genus at floor-95% identity, or contig not classified to genus)."""
    if identity < floor:
        return "native", f"distant homologue: {identity:.1f}% < {floor:g}% identity to the CARD reference"
    if genomad == "plasmid":
        return "acquired", "contig is a geNomad plasmid"
    if contig_genus and contig_genus == ref_genus:
        return "native", f"chromosomal contig of the reference allele's genus ({ref_genus})"
    if contig_genus and ref_genus and identity >= 95:
        return "acquired", f"{identity:.1f}% identical allele on a {contig_genus} contig, reference is {ref_genus}"
    if contig_genus and ref_genus:
        return "undetermined", f"chromosomal {contig_genus} contig at {identity:.1f}%, reference is {ref_genus}"
    if contig_genus:
        return "undetermined", f"chromosomal {contig_genus} contig at {identity:.1f}%, reference allele has no " \
                               "named source genus"
    return "undetermined", "chromosomal contig not classified to genus by Kraken2"
