"""The curation-table lookup shared by the acquired-gene tables (resistome_curated.py) and the reads / contigs / bins
comparison (level_comparison.py): which category, headline flag and gene unit a ResFinder or MEGARes hit takes under
config/megares_curation.tsv. The rules are the ones documented in resistome_curated.py.
"""
import csv
from collections import defaultdict


def megares_fields(reference):
    """(accession, group, needs a mutation) of a MEGARes reference header `MEG_n|type|class|mechanism|group|...`."""
    p = reference.split("|")
    return p[0], p[4], "RequiresSNPConfirmation" in p[5:]


class Curation:
    def __init__(self, path):
        cur = list(csv.DictReader(open(path, newline=""), delimiter="\t"))
        self.grp_row = {r["megares_group"]: r for r in cur if not r["megares_accession"]}
        self.acc_row = {r["megares_accession"]: r for r in cur if r["megares_accession"]}
        self.by_key_override = {r["gene_key"]: r for r in cur if r["megares_accession"]}
        self.by_name_override = {r["other_database_name"]: r for r in cur
                                 if r["megares_accession"] and r["other_database_name"]}
        self.by_key_exact = {r["gene_key"]: r for r in self.grp_row.values()}
        self.by_key_match = defaultdict(list)
        for r in self.grp_row.values():
            for k in r["matched_gene_keys"].split(","):
                if k:
                    self.by_key_match[k].append(r)

    def resfinder_row(self, gk, gene):
        if gene in self.by_name_override:
            return self.by_name_override[gene]
        if gk in self.by_key_override:
            return self.by_key_override[gk]
        if gk in self.by_key_exact:
            return self.by_key_exact[gk]
        m = sorted(self.by_key_match.get(gk, []), key=lambda r: r["megares_group"])
        return m[0] if m else None

    def megares(self, meg, grp, snp):
        """Curation fields of a MEGARes hit, or None when its group has no row in the table."""
        row = self.acc_row.get(meg) or self.grp_row.get(grp)
        if row is None:
            return None
        cat, rule = row["category"], ("accession " + meg) if meg in self.acc_row else ("group " + grp)
        if snp and meg not in self.acc_row and row["mutation_confirmed"] != "1" and cat not in ("biocide_metal", "not_resistance"):
            cat, rule = "requires_mutation", rule + "; hit accession needs a mutation, none confirmed"
        return {"native_on_mobile_element": int(row.get("native_on_mobile_element") == "1"),
                "megares_group": grp, "megares_accession": meg, "curated_category": cat,
                "curated_headline": int(cat == "acquired" and row["headline"] == "1"),
                "curated_single_database": int(cat == "acquired" and row["flag_single_database"] == "1"),
                "gene_unit": row["gene_key"], "curation_rule": rule}

    def resfinder(self, gene_key, gene):
        """Curation fields of a ResFinder hit; a gene with no MEGARes row stays acquired (`resfinder_only`)."""
        row = self.resfinder_row(gene_key, gene)
        h = {"native_on_mobile_element": int(row is not None and row.get("native_on_mobile_element") == "1")}
        if row is None:
            h.update({"megares_group": "", "megares_accession": "", "curated_category": "acquired", "curated_headline": 1,
                      "curated_single_database": 0, "gene_unit": gene_key,
                      "curation_rule": "resfinder_only: no MEGARes curation row for this gene"})
        else:
            cat = row["category"]
            h.update({"megares_group": row["megares_group"], "megares_accession": row["megares_accession"],
                      "curated_category": cat, "curated_headline": int(cat == "acquired" and row["headline"] == "1"),
                      "curated_single_database": int(cat == "acquired" and row["flag_single_database"] == "1"),
                      "gene_unit": row["gene_key"],
                      "curation_rule": f"ResFinder gene mapped to {'accession ' + row['megares_accession'] if row['megares_accession'] else 'group ' + row['megares_group']}"})
        return h
