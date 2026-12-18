# Plant pathogens in the Stage 3f PHI-base screen

Read-only inventory of the plant-pathogen hits already produced by Stage 3f
(`WORKDIR/birds-bat-s3f-vf-1119`). No new data was downloaded and no running
job was touched. This is a one-off query, not yet a Snakemake rule; port it into
the workflow before it becomes part of the analysis.

## Inputs

- PHI-base v4.19 virulence subset used by Stage 3f (7,636 proteins,
  `db/phibase/phibase_virulence.faa`), with `phibase_protein_meta.tsv` for host type.
- Plant subset = proteins whose PHI-base `host_type` is `plant` (3,824 in the screened
  DB) plus `both` (75). 3,903 sequences in total.
- Stage 3f PHI-base outputs, both routes, all 62 runs:
  - reads route: DIAMOND blastx of host-free reads (`phibase_reads/*.tsv`)
  - contig route: DIAMOND blastp of Stage 3c gene calls (`phibase_genes/hits.tsv.gz`)
- Sample/host mapping from `metadata/prjna1204523_biosample_metadata.tsv`.

## Cut-offs

Stage 3f cut-offs unchanged (DIAMOND `--id 50 --evalue 1e-5 --max-target-seqs 1
--max-hsps 1`). A "strong hit" here is an existing Stage 3f hit with
`pident >= 80`. No top-N cut-off is applied: every plant-pathogen species with at
least one strong hit is listed.

## Completeness

60 of 62 runs have both routes. `SRR31860986` and `SRR31860991`, both Nathusius'
bat, have the reads route only: Stage 3c produced no assembly for them, so their
contig-route columns are necessarily zero. All 18 bat, 21 blackbird, 13 mallard
and 8 wood pigeon samples are covered on the reads route, as are Blank2
(`SRR31860990`) and Blank3 (`SRR31860989`).

## `pathogen-diagnostic` is provisional

The intended gut-relative set was E. coli K-12 and EPEC E2348/69, S. Typhimurium
LT2, K. pneumoniae, E. cloacae and C. rodentium. Only the K-12 proteome is present
in this container (`birds-bat-s3a-1117/tests/k12_proteins.faa`, 4,319 Prodigal
calls) and fetching new data was out of scope for this task, so the diagnostic
columns are named `*_provisional` and mean exactly: no DIAMOND blastp homolog at
>= 70% identity in E. coli K-12 alone. Adding the other five references will only
remove genes from these counts, never add any. 104 of the 3,903 plant PHI-base
proteins have a K-12 homolog at that threshold.

## Interpreting the two routes

Read-route counts are very large (~1.8M strong hits for Erwinia amylovora) because
a ~40 aa blastx hit at 80% identity to a conserved protein is not species evidence,
and the enterobacterial plant pathogens (Erwinia, Dickeya, Pectobacterium, Pantoea)
share core proteins with the gut Enterobacteriaceae that dominate these samples.
`strong_hits_contigs` and `n_samples_with_contig_hit` are the more informative
columns; 73 of the 153 species have no contig-route hit at all. 60 of 153 species
also appear in Blank2 or Blank3.

Some PHI-base proteins carry several PHI entries and therefore several pathogen
species, gene names or phenotypes, joined by `__` in the FASTA header. Such a
protein is counted once under each of its species, so species columns are not
mutually exclusive. PHI-base also annotates some Salmonella enterica and
Escherichia coli entries against plant hosts; they are retained here and flagged
by this note rather than silently dropped.

## Files

- `plant_pathogens_summary.tsv` - one row per pathogen species.
- `plant_pathogens_per_sample.tsv` - one row per species x host group x sample.
- `scripts/scan.sh`, `scripts/build_tables.py` - what produced them.
