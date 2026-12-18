"""Supplementary Table S7, virulence genes by host lens and the plant-taxa screen.

Outputs (all under supplement/):
- S7a_lens_by_sample.tsv, S7b_lens_by_bin.tsv, S7c_lens_by_host_group.tsv: the Stage 3f host-lens tables
  (results/stage3f_virulence_lens) restricted to bacterial source organisms: the PHI-base `bacterial_` /
  `phibase_bacterial_` scope (references whose PHI-base header names a bacterial source species) and the VFDB,
  Victors and E. coli virulence-set species lens, whose non-bacterial references are already not counted. The
  all-source PHI-base columns, `hits_in_bins` / `hits_unbinned` / `other_db_contig_genes` (all sources) and the
  `_all_lengths` columns (before the minimum reference length cut) are left out. Every count column keeps its
  `_bacteria_only` twin (the same count over the bacteria-only contigs) beside it; identifier columns keep one copy
  and the script checks that the twin agrees. S7b gains `bin_id` and `bacterial_analysis_bin` (the bin is one of
  the bacterial analysis bins of results/bin_function_table).
- S7d_host_disease_bins.tsv: the rows of docs/host_disease_bacteria_existing.tsv with at least `host_disease_min_bins`
  high- or medium-quality bins, all columns.
- S7e_plant_taxa_bin_screen.tsv: results/plant_taxa_screen/plant_taxa_bin_screen.tsv unchanged.
- S7f_plant_taxa_contigs.tsv: results/plant_taxa_contigs/plant_taxa_contig_hits.tsv unchanged.
- S7g_pananatis_contigs.tsv: results/pananatis_contigs/pananatis_contigs.tsv unchanged.
- S7h_pananatis_13_1_mapping.tsv: genome coverage of the 13_1 reads against P. ananatis PA13, all reads and reads
  at the identity cut-off, one row per reference sequence plus ALL (pananatis_genome_coverage joined with
  pananatis_identity_coverage on `sequence`).
- S7i_pananatis_13_1_clusters.tsv: results/pananatis_mapping/pananatis_cluster_coverage.tsv unchanged.
- S7_columns.tsv: column dictionary of all nine.

Joins existing tables only; nothing is recomputed.

usage: supplement_s7.py @<settings file> <out dir>
"""
import csv
import json
import os
import re
import sys

arg = sys.argv[1]
S = json.load(open(arg[1:])) if arg.startswith("@") else json.loads(arg)
OUT = sys.argv[2]
TWIN = "_bacteria_only"
DBS = {"vfdb": "VFDB", "victors": "Victors", "ecoli_vf": "the E. coli virulence set"}
LENSES = ("human", "animal", "plant", "shared", "generic")
DB_LENSES = ("human", "animal", "shared", "unknown")
LENS_DIR = S["lens_dir"]


def read(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        return reader.fieldnames, list(reader)


def write(name, fields, rows):
    with open(f"{OUT}/{name}", "w", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# --- descriptions ---------------------------------------------------------------------------------------------

ID_DESC = {
    "run_accession": "SRA run accession of the sample.",
    "sample_id": "Sample name of the run.",
    "host_group": "Host group as written in the lens tables (Mallard, Nathusius bat, Black bird, Wood pigeon; "
                  "Blank2 and Blank3 are the extraction blanks).",
    "batch": "Sequencing batch of the run.",
    "samples": "Runs in the host group.",
    "bin": "Stage 3m refined bin of the run (high- and medium-quality analysis set).",
    "kraken2_majority_genus": "Genus holding the largest share of the bin's bases by Kraken2 contig labels.",
    "checkm2_completeness": "CheckM2 completeness of the bin, %.",
    "checkm2_contamination": "CheckM2 contamination of the bin, %.",
    "quality": "Bin quality class (high or medium).",
    "contigs": "Contigs in the bin.",
    "size_bp": "Bin size, bp.",
}
FILTER = {
    "": "",
    "diagnostic_": " that are diagnostic under the strict (`all`) filter: the PHI-base protein has no DIAMOND blastp "
                   "homolog at >= 70 % identity in any of six gut-relative proteomes (E. coli K-12 MG1655, E. coli "
                   "E2348/69, S. Typhimurium LT2, K. pneumoniae HS11286, E. cloacae ATCC 13047, C. rodentium ICC168)",
    "commensal_diagnostic_": " that are diagnostic under the commensal filter: no homolog at >= 70 % identity in the "
                             "three commensal gut relatives (E. coli K-12 MG1655, K. pneumoniae HS11286, E. cloacae "
                             "ATCC 13047)",
}
PHI_HIT = ("PHI-base contig hits (DIAMOND blastp of Stage 3c gene calls, identity >= 80 % over >= 60 aa) on reference "
           "proteins whose source organism is a bacterium")
LENS_DESC = {
    "human": "human (PHI-base Primates host group, no plant host)",
    "animal": "animal (non-human animal hosts only)",
    "plant": "plant (plant hosts only)",
    "shared": "shared (at least one plant and one animal or human host)",
    "generic": "generic (no host group that identifies a host)",
}
DB_LENS_DESC = {"human": "human", "animal": "animal", "shared": "shared (human and animal)",
                "unknown": "unknown"}


def lens_description(col, table):
    """Description of one lens-table column, without the bacteria-only twin suffix."""
    if col in ID_DESC:
        return ID_DESC[col]
    if col == "bin_id":
        return "Bin identifier, `<run accession>__<bin>`, as in S4 and S5."
    if col == "bacterial_analysis_bin":
        return ("yes when the bin is one of the bacterial analysis bins (GTDB domain Bacteria) of "
                "results/bin_function_table; no for the analysis-set bins GTDB places outside Bacteria.")
    m = re.fullmatch(r"phibase_bacterial_((?:commensal_)?(?:diagnostic_)?)hits", col)
    if m:
        return f"{PHI_HIT}{FILTER[m.group(1)]}; one hit is one gene call."
    m = re.fullmatch(r"bacterial_(\w+?)_((?:commensal_)?(?:diagnostic_)?)(hits|pct)", col)
    if m and m.group(1) in LENSES:
        lens, filt, kind = m.groups()
        base = f"{PHI_HIT}{FILTER[filt]}, labelled {LENS_DESC[lens]} by the host groups of the PHI-base entry"
        if kind == "hits":
            return base + "."
        return (f"Share, %, of the bacterial-source {'all' if not filt else filt.rstrip('_').replace('_', ' ')} "
                f"hits of the group labelled {lens}; the five lens labels sum to 100 % within one filter. "
                f"Numerator: bacterial_{lens}_{filt}hits.")
    if col == "phibase_bacterial_genes":
        return ("Distinct PHI-base genes hit on bacterial source organisms, a gene name counted within its source "
                "species (the same name in two organisms is two genes)" + (
                    "; union over the group's samples." if table == "c" else "."))
    if col == "phibase_bacterial_gene_names":
        return "Distinct PHI-base gene names hit on bacterial source organisms, the name alone" + (
            "; union over the group's samples." if table == "c" else ".")
    if col == "phibase_bacterial_diagnostic_genes":
        return "As phibase_bacterial_genes, diagnostic hits only (strict `all` filter)."
    if col == "phibase_bacterial_diagnostic_gene_names":
        return "As phibase_bacterial_gene_names, diagnostic hits only (strict `all` filter)."
    if col == "bacterial_lens_flag":
        return ("Lens(es) the bin is flagged for: >= 3 bacterial-source diagnostic hits of that lens under the "
                "lens's own filter (plant: strict; human, animal: commensal) and a Kraken2 majority genus in the "
                "lens's genus list (virulence_lens.bin_flag in config/config.yaml). A shortlist, not a presence call.")
    if col == "bacterial_lens_flag_hits":
        return "Diagnostic hit count behind each lens of bacterial_lens_flag, in the same order."
    for db, name in DBS.items():
        if not col.startswith(db + "_"):
            continue
        rest = col[len(db) + 1:]
        hit = (f"{name} contig hits (blastn identity >= 90 %, reference coverage >= 80 %, references >= the database's "
               f"minimum length); one hit is one (contig, reference) pair")
        if rest == "hits":
            return hit + "."
        if rest == "genes":
            return (f"Distinct gene names the {name} hits fall on (alleles grouped by the gene name in the reference "
                    "header)" + ("; union over the group's samples." if table == "c" else "."))
        m = re.fullmatch(r"(\w+)_(hits|pct)", rest)
        if m and m.group(1) in DB_LENSES:
            lens, kind = m.groups()
            if kind == "hits":
                return (f"{hit}, on references whose source species is labelled {DB_LENS_DESC[lens]} in "
                        "config/virulence_species_lens.tsv.")
            return f"Share, %, of the group's {db}_hits on {lens}-labelled source species."
    sys.exit(f"no description for lens column {col!r}")


def describe_lens(fields, table):
    out = []
    for col in fields:
        if col.endswith(TWIN):
            base = lens_description(col[:-len(TWIN)], table).rstrip(".")
            out.append((col, f"{base}; counted over the bacteria-only contigs (contigs Kraken2 labelled eukaryotic, "
                             "archaeal or viral removed, unclassified kept)."))
        else:
            out.append((col, lens_description(col, table)))
    return out


# --- S7a-c: the lens tables -----------------------------------------------------------------------------------

def keep_lens(col):
    return (col.startswith(("phibase_bacterial_", "bacterial_"))
            or (col.split("_")[0] in ("vfdb", "victors") or col.startswith("ecoli_vf_")) and "_all_lengths" not in col)


bacterial_bins = {r["bin_id"] for r in read(S["bin_function_table"])[1]}
lens_out = {}
for key, name, out_name in (("a", "virulence_lens_by_sample.tsv", "S7a_lens_by_sample.tsv"),
                            ("b", "virulence_lens_by_bin.tsv", "S7b_lens_by_bin.tsv"),
                            ("c", "virulence_lens_by_host_group.tsv", "S7c_lens_by_host_group.tsv")):
    fields, rows = read(f"{LENS_DIR}/{name}")
    ids = [c for c in fields if c in ID_DESC]
    for c in ids:
        if c + TWIN in fields:
            bad = [r for r in rows if r[c] != r[c + TWIN]]
            if bad:
                sys.exit(f"{name}: {c} differs from {c}{TWIN} in {len(bad)} rows")
    data = [c for c in fields if not c.endswith(TWIN) and c not in ids and keep_lens(c)]
    missing = [c for c in data if c + TWIN not in fields]
    if missing:
        sys.exit(f"{name}: no bacteria-only twin for {missing}")
    out_fields = list(ids)
    if key == "b":
        out_fields = ["bin_id"] + out_fields + ["bacterial_analysis_bin"]
        for r in rows:
            r["bin_id"] = f"{r['run_accession']}__{r['bin']}"
            r["bacterial_analysis_bin"] = "yes" if r["bin_id"] in bacterial_bins else "no"
        n_bac = sum(r["bacterial_analysis_bin"] == "yes" for r in rows)
        if n_bac != S["expected_bacterial_bins"] or len(rows) != S["expected_analysis_bins"]:
            sys.exit(f"{name}: {len(rows)} bins, {n_bac} bacterial; expected {S['expected_analysis_bins']} / "
                     f"{S['expected_bacterial_bins']}")
    for c in data:
        out_fields += [c, c + TWIN]
    write(out_name, out_fields, rows)
    lens_out[out_name] = (out_fields, rows, key)

# --- S7d: host-disease rows backed by a bin -------------------------------------------------------------------

hd_fields, hd_rows = read(S["host_disease"])
hd_rows = [r for r in hd_rows if int(r["bins_n"] or 0) >= S["host_disease_min_bins"]]
write("S7d_host_disease_bins.tsv", hd_fields, hd_rows)
HD = S["host_disease"]
HD_DESC = {
    "host_group": "Host group (mallard, Nathusius' bat, blackbird, wood pigeon; blank control for the extraction "
                  "blanks).",
    "sample_id": "Sample name of the run.",
    "run_accession": "SRA run accession.",
    "country": "Country of sampling.",
    "year": "Year of sampling.",
    "sample_type": "faecal sample or blank extraction control.",
    "taxon": "Taxon of the vertebrate-disease literature list (workflow/scripts/host_disease_taxa.py).",
    "rank": "Rank of the taxon (genus or species).",
    "why_on_list": "Why the taxon is on the list: the disease it is reported to cause, and in which hosts.",
    "evidence_types": "Semicolon list of the evidence routes that detected the taxon in this sample, strongest first "
                      "(ANI-backed bin, bin, contigs, reads).",
    "reads_kraken2_clade_reads": "Reads Kraken2 assigned to the taxon's clade (confidence 0.1).",
    "reads_share_of_bacterial_reads": "reads_kraken2_clade_reads over the sample's bacterial Kraken2 reads.",
    "bracken_species_est_reads": "Bracken species-level read estimate summed over the taxon's species.",
    "contigs_kraken2_clade_contigs": "Stage 3c contigs Kraken2 assigned to the taxon's clade.",
    "contigs_clade_bp": "Total length of those contigs, bp.",
    "bins_n": "High- or medium-quality bins of the sample whose Kraken2 majority genus is the taxon.",
    "bin_ids": "Those bins, semicolon separated.",
    "bin_best_checkm2_completeness": "Highest CheckM2 completeness among those bins, %.",
    "bin_best_checkm2_contamination": "CheckM2 contamination of that best bin, %.",
    "bin_best_mean_depth": "Mean read depth of that best bin.",
    "bin_ani_reference": "Reference genome the bin was compared to by ANI (Stage 3h Campylobacter or Stage 3n Vibrio), "
                         "where that comparison exists.",
    "bin_ani": "ANI of the bin against bin_ani_reference, %.",
    "bin_ani_aligned_fraction": "Aligned fraction of that ANI comparison.",
    "bin_ani_method": "ANI tool of that comparison.",
    "bin_species_call": "Species call from that ANI (>= 95 % ANI).",
    "bin_closest_named_species": "Closest named species among the ANI references.",
    "bin_closest_named_species_ani": "ANI to bin_closest_named_species, %.",
    "vf_contig_genes_n": "Distinct virulence genes (VFDB, Victors, E. coli set) on contigs whose reference comes from "
                         "the taxon.",
    "vf_contig_key_markers": "Recognised pathotype or toxin genes among them (LEE, bfp, stx, elt/est, aggR, ipa, ColV "
                             "set, C. perfringens toxins, SPI, ctx/tcp, listeriolysin, cdt).",
    "vf_contig_gene_examples": "Up to 12 of the contig virulence genes.",
    "vf_reads_genes_n": "Distinct virulence genes of the taxon found by the read route.",
    "phibase_animal_gene_hits": "PHI-base contig hits labelled animal whose source organism is the taxon.",
    "blank2_reads": "Kraken2 clade reads of the taxon in extraction blank Blank2.",
    "blank3_reads": "Kraken2 clade reads of the taxon in extraction blank Blank3.",
    "blank2_contigs": "Kraken2 clade contigs of the taxon in Blank2.",
    "blank3_contigs": "Kraken2 clade contigs of the taxon in Blank3.",
    "in_blank": "yes when either blank carries the taxon by reads or contigs.",
    "blank_assessment": "Blank comparison: whether the blank share of bacterial reads reaches this sample's share.",
    "max_blank_to_sample_read_ratio": "Highest blank share of bacterial reads over this sample's share; >= 1 means a "
                                      "blank carries the taxon at least as strongly as the sample.",
    "notes": "Route-specific caveats for the row.",
}

# --- S7e-g: unchanged tables ----------------------------------------------------------------------------------

BIN_DESC = {
    "run_accession": "SRA run accession.", "sample_id": "Sample name of the run.", "host": "Host species.",
    "batch": "Sequencing batch.", "bin": "Stage 3m refined bin of the run.", "contigs": "Contigs in the bin.",
    "size_bp": "Bin size, bp.", "mean_depth": "Mean read depth of the bin.",
    "checkm2_completeness": "CheckM2 completeness, %.", "checkm2_contamination": "CheckM2 contamination, %.",
    "checkm1_completeness": "CheckM completeness, %.", "checkm1_contamination": "CheckM contamination, %.",
    "quality": "Bin quality class (high or medium; the 517-bin analysis set).",
    "kraken2_majority_genus": "Genus with the largest share of the bin's bases by Kraken2 contig labels.",
    "kraken2_majority_genus_bp_share": "That genus's share of the bin's bases.",
    "skani_n_refs_reported": "Plant-taxa references (config/plant_pathogen_taxa.tsv) skani reported for the bin.",
    "skani_best_accession": "Highest-ANI reference by skani: accession.",
    "skani_best_genus": "Genus of skani_best_accession.", "skani_best_species": "Species of skani_best_accession.",
    "skani_best_pathovar": "Pathovar of skani_best_accession, where given.",
    "skani_best_ani": "skani ANI to the best reference, %.",
    "skani_best_af_query": "Aligned fraction of the bin in that comparison; read with skani_best_ani, the ANI alone "
                           "misleads below about 10 %.",
    "skani_best_af_ref": "Aligned fraction of the reference in that comparison.",
    "skani_best_reported_plant_role": "reported_plant_role of the best reference, verbatim from the taxa table.",
    "skani_best_role_class": "skani_best_reported_plant_role collapsed to pathogen / other / NOT_SOURCED.",
    "skani_flag_ge88": "yes when the best skani ANI is >= 88 %.",
    "skani_refs_ge88": "Every reference at >= 88 % skani ANI with its ANI.",
    "species_level_match_ge95": "yes when the best skani ANI is >= 95 %.",
    "anib_species_accession": "Reference of the best skani species re-measured with ANIb (flagged bins only).",
    "anib_species_ani": "ANIb to that reference, %.", "anib_species_af": "Aligned fraction of that ANIb.",
    "anib_species_frags": "Aligned 1,020 bp fragments of that ANIb.",
    "anib_skani_offset_species": "skani ANI minus ANIb for that pair.",
    "anib_best_in_genus_accession": "Best ANIb reference over every reference of that genus.",
    "anib_best_in_genus_species": "Species of that reference.", "anib_best_in_genus_ani": "Its ANIb, %.",
    "anib_best_in_genus_af": "Its aligned fraction.",
    "anib_genus_refs_compared": "References of the genus compared by ANIb.",
    "anib_confirms_ge95": "yes when anib_best_in_genus_ani is >= 95 %.",
}
CONTIG_DESC = {
    "run_accession": "SRA run accession.", "sample_id": "Sample name of the run.", "host": "Host species.",
    "batch": "Sequencing batch.", "group": "sample or blank control.",
    "contig": "Stage 3c MEGAHIT contig of the run (>= 3,000 bp screened).",
    "length_bp": "Contig length, bp.",
    "mean_depth": "Mean read depth of the contig (samtools coverage on the Stage 3c read mapping).",
    "kraken2_label": "Kraken2 label of the contig.", "kraken2_taxid": "NCBI taxid of that label.",
    "bin": "High- or medium-quality Stage 3m bin holding the contig; empty when none.",
    "bin_quality": "Quality class of that bin.",
    "low_quality_bin": "Low-quality bin holding the contig when it is in no analysis-set bin.",
    "best_accession": "Plant-taxa reference with the best ANIb to the contig.",
    "best_genus": "Genus of best_accession.", "best_species": "Species of best_accession.",
    "best_pathovar": "Pathovar of best_accession, where given.",
    "best_reported_plant_role": "reported_plant_role of best_accession, verbatim from config/plant_pathogen_taxa.tsv.",
    "anib_ani": "ANIb of the contig to best_accession, %; rows are kept at >= 95 % over >= 50 % of the fragments.",
    "anib_aligned_fraction": "Fraction of the contig's 1,020 bp fragments aligned in that ANIb.",
    "anib_fragments": "Fragments of the contig.",
    "refs_ge_species_ani": "Every reference at >= 95 % ANIb, `<accession>:<ANI>`, best first.",
    "refs_compared": "References compared by ANIb (minimap2 candidates).",
}
PAN_DESC = {k: CONTIG_DESC[k] for k in ("run_accession", "sample_id", "host", "batch", "group", "contig",
                                        "length_bp", "mean_depth", "kraken2_label", "kraken2_taxid", "bin",
                                        "bin_quality", "low_quality_bin")}
PAN_DESC.update({
    "bin_gtdb_classification": "GTDB-Tk classification of the bin holding the contig (analysis-set or low-quality).",
    "bin_relation": "in_pantoea_bin, next_to_pantoea_bin (the run has a Pantoea bin that does not hold the contig) "
                    "or no_pantoea_bin_in_run.",
    "genus_bins_in_run": "The run's Pantoea bins with their GTDB species, `<bin> [<species>]`.",
    "best_accession": "Plant-taxa reference with the best ANIb to the contig (a P. ananatis reference on every row).",
    "best_anib_ani": "ANIb to best_accession, %.",
    "best_anib_aligned_fraction": "Aligned fraction of that ANIb.",
    "genes_n": "Genes called on the contig (pyrodigal, metagenomic mode).",
    "genes_named_n": "Genes with an eggNOG-mapper preferred name.",
    "genes": "Per gene `<n>:<start>-<end><strand>:<preferred name>:<KEGG KO>`, `-` when absent.",
    "gene_products": "Per gene `<n>:<eggNOG description>`.",
    "genomad_plasmid_score": "geNomad aggregated plasmid score of the contig (Stage 3c).",
    "genomad_virus_score": "geNomad aggregated virus score of the contig (Stage 3c).",
})

# --- S7h/i: 13_1 mapping --------------------------------------------------------------------------------------

g_fields, g_rows = read(S["pananatis_genome"])
i_fields, i_rows = read(S["pananatis_identity"])
ident = {r["sequence"]: r for r in i_rows}
if set(ident) != {r["sequence"] for r in g_rows}:
    sys.exit("pananatis genome and identity tables list different sequences")
map_fields = ["run_accession", "sample_id", "host", "reference", "accession", "sequence", "length_bp",
              "primary_mapped_reads", "min_mapq", "min_depth", "breadth_pct", "mean_depth", "mean_depth_covered",
              "reads_mapq", "reads_identity_pass", "share_pass_of_mapq", "min_identity", "identity_breadth_pct",
              "identity_mean_depth"]
map_rows = []
for g in g_rows:
    i = ident[g["sequence"]]
    if i["length_bp"] != g["length_bp"]:
        sys.exit(f"length differs for {g['sequence']}")
    if g["sequence"] == "ALL" and i["primary_mapped_reads"] != g["primary_mapped_reads"]:
        sys.exit("primary mapped reads of ALL differ between the genome and identity tables")
    map_rows.append({**{k: g[k] for k in ("run_accession", "sample_id", "host", "reference", "accession",
                                          "sequence", "length_bp", "min_depth", "breadth_pct", "mean_depth",
                                          "mean_depth_covered")},
                     "primary_mapped_reads": i["primary_mapped_reads"], "min_mapq": S["mapq"],
                     "reads_mapq": i["reads_mapq10"], "reads_identity_pass": i["reads_identity_pass"],
                     "share_pass_of_mapq": i["share_pass_of_mapq10"], "min_identity": S["min_identity"],
                     "identity_breadth_pct": i["breadth_pct"], "identity_mean_depth": i["mean_depth"]})
write("S7h_pananatis_13_1_mapping.tsv", map_fields, map_rows)
MAP_DESC = {
    "run_accession": "SRA run accession (13_1, Nathusius' bat).", "sample_id": "Sample name.", "host": "Host.",
    "reference": "Reference genome label.", "accession": "Assembly accession (P. ananatis PA13).",
    "sequence": "Reference sequence (NC_017554.1 chromosome, NC_017553.1 plasmid) or ALL.",
    "length_bp": "Sequence length, bp.",
    "primary_mapped_reads": "Primary alignments of host-free reads on the sequence (bowtie2 --end-to-end "
                            "--very-sensitive); not a mapping rate.",
    "min_mapq": "MAPQ floor for depth and breadth.",
    "min_depth": "Depth at which a position counts towards breadth.",
    "breadth_pct": "Positions covered at >= min_depth, all reads at >= min_mapq, %.",
    "mean_depth": "Mean depth over all positions, all reads at >= min_mapq.",
    "mean_depth_covered": "Mean depth over the covered positions only.",
    "reads_mapq": "Primary reads at >= min_mapq.",
    "reads_identity_pass": "Of those, reads at >= min_identity (1 - NM / aligned columns of the CIGAR).",
    "share_pass_of_mapq": "reads_identity_pass over reads_mapq.",
    "min_identity": "Read identity cut-off of the identity columns.",
    "identity_breadth_pct": "Breadth, %, from the identity-passing reads only (depth >= 1).",
    "identity_mean_depth": "Mean depth from the identity-passing reads only.",
}
c_fields, c_rows = read(S["pananatis_clusters"])
write("S7i_pananatis_13_1_clusters.tsv", c_fields, c_rows)
CLU_DESC = {
    "run_accession": "SRA run accession (13_1).", "sample_id": "Sample name.",
    "cluster": "Gene cluster asked about.",
    "status": "annotated in PA13, or not_annotated_in_reference (no coverage columns by construction).",
    "sequence": "Reference sequence holding the cluster.", "genes_n": "Genes of the cluster.",
    "start": "Cluster start on the sequence, bp.", "end": "Cluster end, bp.", "length_bp": "Covered span, bp.",
    "breadth_pct": "Cluster positions covered at depth >= 1, %.", "mean_depth": "Mean depth over the cluster.",
    "mean_depth_covered": "Mean depth over the covered cluster positions; empty when none is covered.",
    "note": "How the cluster was located, or why it is not annotated.",
}

# --- copies and the dictionary --------------------------------------------------------------------------------

copies = (("S7e_plant_taxa_bin_screen.tsv", S["plant_taxa_bin_screen"], BIN_DESC),
          ("S7f_plant_taxa_contigs.tsv", S["plant_taxa_contigs"], CONTIG_DESC),
          ("S7g_pananatis_contigs.tsv", S["pananatis_contigs"], PAN_DESC))
for out_name, path, _ in copies:
    fields, rows = read(path)
    write(out_name, fields, rows)


def pan_ref(col):
    m = re.fullmatch(r"(ani|aligned_fraction|fragments)_(\w+?)_(GC[FA]_\d+\.\d+)", col)
    if not m:
        return None
    what = {"ani": "ANIb, %", "aligned_fraction": "aligned fraction", "fragments": "aligned fragments"}[m.group(1)]
    return (f"{what} of the contig against P. {m.group(2)} {m.group(3)}; empty when minimap2 found no candidate "
            "pair, so no ANIb was run.")


def described(table, fields, desc, extra=None):
    out = []
    for c in fields:
        d = desc.get(c) or (extra(c) if extra else None)
        if not d:
            sys.exit(f"no description for {table} column {c!r}")
        out.append((c, d))
    return out


SRC = {
    "S7a_lens_by_sample.tsv": f"{LENS_DIR}/virulence_lens_by_sample.tsv",
    "S7b_lens_by_bin.tsv": f"{LENS_DIR}/virulence_lens_by_bin.tsv; results/bin_function_table/bin_function_table.tsv",
    "S7c_lens_by_host_group.tsv": f"{LENS_DIR}/virulence_lens_by_host_group.tsv",
}
dictionary = []
for out_name, (fields, rows, key) in lens_out.items():
    dictionary += [(out_name, c, d, SRC[out_name]) for c, d in describe_lens(fields, key)]
dictionary += [("S7d_host_disease_bins.tsv", c, d, HD) for c, d in described("S7d", hd_fields, HD_DESC)]
for out_name, path, desc in copies:
    fields = read(path)[0]
    dictionary += [(out_name, c, d, path) for c, d in described(out_name, fields, desc, pan_ref)]
dictionary += [("S7h_pananatis_13_1_mapping.tsv", c, d, f"{S['pananatis_genome']}; {S['pananatis_identity']}")
               for c, d in described("S7h", map_fields, MAP_DESC)]
dictionary += [("S7i_pananatis_13_1_clusters.tsv", c, d, S["pananatis_clusters"])
               for c, d in described("S7i", c_fields, CLU_DESC)]
with open(f"{OUT}/S7_columns.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["table", "column", "description", "source"])
    w.writerows(dictionary)

for name in sorted(os.listdir(OUT)):
    if name.startswith("S7"):
        with open(f"{OUT}/{name}") as fh:
            n = sum(1 for _ in fh) - 1
        print(f"{name}: {n} rows")
