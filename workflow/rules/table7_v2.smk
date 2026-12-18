"""Table 7 version 2 of the manuscript, target `table7_v2`.

One row per Erwinia, Pantoea or Lonsdalea bin of the analysis set (GTDB genus; GTDB r220 has no family
Erwiniaceae and places these genera in Enterobacteriaceae, so the genus is read off `gtdb_genus` and never off
`gtdb_family`). Built from three existing tables - supplement/S4_bins.tsv (target `supplement_bins`), the per-bin
function table (`bin_function_table`) and the Erwiniaceae ANIb/ams table (`frugivore_bins`). Nothing is re-called
or re-aligned; the script joins them, checks the two quality columns agree and writes the table next to the
Table 1 outputs.

Against Table 7 the change is the ANI block. Version 1 reported the single closest plant-pathogen panel reference
from the plant taxa bin screen. Version 2 drops the screen and reports three fixed ANI figures straight from the
Stage 3n ANIb panel, so that every bin is comparable on the same references: the best of the two E. amylovora
genomes, P. ananatis PA13 on its own, and the best of the rhapontici/persicina/stewartii group. The plant-screen
flag, the species-level match, the ams gene list, the per-polymer CAZyme counts and the per-system secretion gene
counts are not carried over; they stay in Table 7.

Column -> existing result it is read from (no new calls):
  bin                         supplement/S4_bins.tsv bin_id (<run_accession>__<bin>)
  sample                      S4_bins.tsv sample_id
  host                        S4_bins.tsv host
  quality                     S4_bins.tsv quality (CheckM2 class, high or medium in the analysis set)
  completeness_pct            S4_bins.tsv checkm2_completeness
  contamination_pct           S4_bins.tsv checkm2_contamination
  gtdb_species                S4_bins.tsv gtdb_species
  gtdb_ani_pct                S4_bins.tsv gtdb_closest_ani (ANI to gtdb_closest_reference, GTDB-Tk)
  best_ani_erwinia_amylovora_references
                              frugivore_bins/bat_erwiniaceae_bins_ani.tsv, the highest ani_* column over
                              T7V2_AMYLOVORA (ANIb, bin as query); equals that table's ani_to_amylovora_best,
                              which the script asserts
  ani_pantoea_ananatis_PA13   the same table, ani_pantoea_ananatis_PA13
  best_ani_erwinia_rhapontici_persicina_pantoea_stewartii_references
                              the same table, the highest ani_* column over T7V2_RHAPONTICI_GROUP
  ams_genes_present_of_12     the same table, ams_genes_present_n of the twelve pinned ams genes of the
                              E. amylovora operon (ams_genes_present holds the names)
  amsD_present                the same table, amsD_present
  amsE_present                the same table, amsE_present
  plant_cell_wall_cazyme_genes
                              bin_function_table/bin_function_table.tsv plant_polymer_genes (cellulose +
                              hemicellulose + pectin CAZyme genes, from eggNOG KOs)
  secretion_systems_present   the same table, the systems of T7V2_SECRETION whose gene count reaches
                              T7V2_SECRETION_MIN_GENES; `none` when no system does

The third ANI column needs a Pantoea stewartii genome in the ANIb panel. P. stewartii ZJ-FGZX1
(GCF_011044475.1, the assembly the plant taxa screen already uses) was added to `erwiniaceae_references` of
config/databases.yaml and to `frugivore_bins.ani_references` on 2026-11-22, which added one blastn job per bin
and the `ani_pantoea_stewartii_ZJ_FGZX1` column; the Stage 3n comparison panel (`erwiniaceae.references`) was
left unchanged. The script still exits with the reference named if a column of a group is ever missing, rather
than reporting a maximum over fewer genomes than the column heading promises.
"""

# ANIb reference labels of `frugivore_bins.ani_references`, grouped as the two ANI columns need them. Kept here
# rather than derived from the organism strings so that adding a panel genome cannot silently move a column.
T7V2_AMYLOVORA = ["erwinia_amylovora_CFBP1430", "erwinia_amylovora_ATCC49946"]
T7V2_RHAPONTICI_GROUP = ["erwinia_rhapontici_BY21311", "erwinia_persicina_Cp2", "pantoea_stewartii_ZJ_FGZX1"]
# GTDB genera of the table. Duffyella and the other Erwiniaceae genera of Table 7 are out of scope here.
T7V2_GENERA = ["Erwinia", "Pantoea", "Lonsdalea"]
# Secretion systems and their gene-count columns of the per-bin function table.
T7V2_SECRETION = {
    "T2SS": "fn_t2ss_general_secretion_count",
    "T3SS": "fn_t3ss_injectisome_count",
    "T4SS": "fn_t4ss_virb_vird4_count",
    "T6SS": "fn_t6ss_secretion_count",
}
# Genes a system needs before `secretion_systems_present` names it. Same floor as Table 7.
T7V2_SECRETION_MIN_GENES = 3


rule table7_v2:
    """table7_v2.tsv (make_table7_v2.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table7_v2` builds from the existing tables.
        s4=f"{SUPBW}/S4_bins.tsv",
        function=f"{RESULTS}/bin_function_table/bin_function_table.tsv",
        erwani=f"{RESULTS}/frugivore_bins/bat_erwiniaceae_bins_ani.tsv",
        script=f"{workflow.basedir}/scripts/make_table7_v2.py",
    output:
        table=f"{T1F1_DIR}/table7_v2.tsv",
    params:
        genera=",".join(T7V2_GENERA),
        amylovora=",".join(T7V2_AMYLOVORA),
        rhapontici_group=",".join(T7V2_RHAPONTICI_GROUP),
        secretion=",".join(f"{name}:{col}" for name, col in T7V2_SECRETION.items()),
        secretion_min_genes=T7V2_SECRETION_MIN_GENES,
    log:
        f"{LOGS}/manuscript/table7_v2.log",
    benchmark:
        f"{LOGS}/manuscript/table7_v2.benchmark.tsv"
    shell:
        "python -I {input.script} {input.s4} {input.function} {input.erwani} {params.genera} "
        "{params.amylovora} {params.rhapontici_group} {params.secretion} {params.secretion_min_genes} "
        "{output.table} > {log} 2>&1"
