# MEGARes curation draft

`config/megares_curation_draft.tsv` has one row for every MEGARes group hit in any of the 62 runs (60 samples and 2
blanks), on reads (Stage 3b) or contigs (Stage 3c), with a *proposed* category. It is a draft for review. Nothing in
the pipeline reads it and no result has been changed.

Built by the rule `megares_curation_draft` (workflow/rules/megares_curation.smk, script
workflow/scripts/megares_curation_draft.py) from the committed Stage 3b/3c `hits_card_internal.tsv` tables and the
MEGARes v4 annotation and provenance files. No new runs.

## Scope and counting

- 782 MEGARes groups were hit at any threshold. 282 have at least one hit that passes the pipeline's main rule.
- Reads: Stage 3b `strict_v1` (template identity >= 90 %, coverage >= 60 %). Contigs: Stage 3c `main` (identity >= 90 %,
  coverage >= 80 %). The `reads_*` and `contigs_*` columns count those hits and their samples per host group.
  `hits_any` and `samples_any` count every hit row, whatever its threshold.
- Host groups: mallard (13), blackbird (21), nathusius_bat (18), wood_pigeon (8), blank (2). Contigs exist for 18 of
  the 21 blackbird samples.
- MEGARes 3 and 4 are joined by group name. Counts come from MEGARes 4 when it hit the group, otherwise from
  MEGARes 3 (`megares_versions`), so the two releases are never added together.
- Mallard and blackbird use the committed ad-hoc Stage 3b/3c tables until the clean full run.

## Columns

- `megares_type`, `megares_class`, `megares_mechanism`: MEGARes header fields of the hit accessions (most hits).
- `flag_mobile_element`: most hits are accessions whose NCBI product is a transposase/integrase/IS element.
- `flag_regulator`: MEGARes v4 `Gene_role` = regulator, or a regulator mechanism.
- `flag_requires_snp`: `yes` when every hit accession carries `RequiresSNPConfirmation`, `some` when some do.
- `flag_biocide_metal_only`: MEGARes type Metals or Biocides, or class "Biocide and metal resistance".
- `flag_single_database`: no ResFinder, AMRFinderPlus or CARD hit for the same gene anywhere in the 62 runs, at any
  threshold. AMRFinderPlus covers the `amrfinderplus`, `amrfinderplus_tool` and `abricate_ncbi` databases (the same
  NCBI catalog). CARD support is internal only (licence).
- `supporting_databases_strict` / `_any`: the core databases that hit the same gene at the main rule / at any
  threshold. `other_databases_any`: the other databases (ARGs-OAP/SARG, DeepARG, BacMet, ResFinderFG, ARG-ANNOT).
- `matched_gene_keys`: the gene names compared, from the group name plus the names its hit accessions carry in
  ResFinder, CARD and the NCBI catalog (MEGARes v4 identity report and header mapping), normalised with the Stage 3b
  `gene_key` rule.
- `samples_with_core_support`: samples with a main-rule MEGARes hit and a core-database hit of the same gene.
- `megares_origin`, `megares_gene_role`, `ncbi_top_genera`, `ncbi_plasmid_chromosome`, `megares_cluster_other_groups`:
  MEGARes v4 extended annotations and NCBI provenance of the hit accessions (weighted by hits).
- `contig_top_genera`, `contig_plasmid_virus_chromosome`: Kraken2 genus and geNomad call of the main-rule contig hits.
  geNomad calls contigs under 2.5 kb without a hallmark gene "chromosome" by default.
- `in_resfinder_db`: some accession of the group comes from or is identical to a ResFinder sequence.
- `proposed_category`, `confidence`, `reason`, `source`, `review_note`, `review_rank` (1 = least sure).

## How the category is proposed (first rule that applies)

1. Curated call (`source` names the evidence): earlier birds-bat findings (CTX = IS903 transposase; ACC, RAHN, FONA,
   SRT, cphA, tet(41) on their native host's chromosome contigs) and the Anbu-reviewed gene layer of 2026-11-18
   (cfxA, tet(Q), mef(E), mph(B), lsa(A), dfrE, Enterococcus/Lactococcus/Brachyspira chromosomal genes, qacEdelta1 as
   acquired, the E. coli chromosomal set as intrinsic).
2. Mobile-element gene -> `not_resistance`.
3. Requires SNP confirmation on a drug-target gene -> `not_resistance` (the mutation was not checked). Where MEGARes
   only infers the SNP flag on an enzyme (catB), the flag is kept but ignored for the category.
4. Biocide or metal only -> `biocide_metal`.
5. Regulator -> `acquired` when MEGARes calls it acquired (operon partner, e.g. vanR/S), otherwise `intrinsic`.
6. MEGARes v4 Origin `acquired` -> `acquired`; `intrinsic` -> `intrinsic` for efflux, envelope and housekeeping genes,
   `species_intrinsic` for named enzymes native to one genus.
7. Origin `mixed`/`undetermined` (low confidence): ResFinder notes saying intrinsic -> `species_intrinsic`; in ResFinder
   -> `acquired`; efflux/envelope/housekeeping -> `intrinsic`; identical copies in 3+ genera or mostly plasmid ->
   `acquired`; otherwise `species_intrinsic`.

Confidence drops when contigs contradict the call (an intrinsic gene mostly on plasmid/virus contigs, an acquired gene
always on one genus's chromosome), when an acquired call has no core-database support, or when MEGARes' own Origin
disagrees.

## Draft results

Groups (with a main-rule hit) / main-rule hits / all hits:

- biocide_metal: 241 (111) / 1,493 / 5,298
- intrinsic: 213 (85) / 844 / 3,987
- not_resistance: 112 (40) / 783 / 16,133 (mostly 16S/23S rRNA and other SNP targets)
- species_intrinsic: 80 (27) / 114 / 695
- acquired: 136 (19) / 83 / 939

Flags: requires SNP 116 groups (788 / 16,050 hits); regulator 115 (709 / 2,369); biocide or metal only 245
(1,541 / 5,432); single database 341 (2,391 / 19,786; 168 are biocide/metal and 111 not_resistance); mobile element 1
(CTX, 8 / 134).

`acquired_changes.tsv`: acquired-gene calls per host group that would change if the proposal were applied, against
the current acquired layer (ResFinder main-rule calls).

## Applied curation (Anbu review 2026-11-20)

`config/megares_curation.tsv` (rule `megares_curation`, script workflow/scripts/megares_curation_apply.py) is the draft
with the review decisions applied: final `category`, `headline` (counts in headline acquired-gene numbers),
`mutation_confirmed`, the `decision` that set the category and the draft category beside it. Two accession rows
override their group: TETA MEG_7023 = tet(41) and CATB MEG_1621 = catB9, both species-intrinsic. The decisions and
the catB9 and mef(E)/lnu(A)/mph(B) checks are listed in the script docstring.

The rule `resistome_curated` (workflow/scripts/resistome_curated.py) reads the curation table and the Stage 3b/3c hit
tables and writes `results/resistome_curated/`: `hits.tsv` (old ResFinder flag and curated category per hit),
`samples.tsv`, `hosts.tsv`, `class_adequate.tsv` (adequate samples, cells >= 80), `class_adequate_350.tsv` (cells >= 350), `gene_changes.tsv` and
`single_database.tsv`, old and curated columns side by side, per route (reads, contigs, either). Editing the
curation script or table rebuilds them.

## Final decisions (Anbu, 2026-11-21)

Each was checked against its sources first (details and sources in the script docstring and the rows' `reason` and
`source` columns):

- blaOXA-54 (OXA MEG_4852, Shewanella), ampS (OXA MEG_8413 = OXA-956, Aeromonas) and aac(6')-Ic (AAC6-PRIME MEG_101,
  Serratia chromosome contig in bat 96): species-intrinsic accession override rows. A ResFinder hit maps to the override
  row that names it in `other_database_name` (blaOXA-54) or carries its gene key (ampS, aac(6')-Ic).
- qacL (QACL): `biocide_metal`. It is a mobile gene (plasmid and integron copies across genera) but has no antibiotic
  class.

## Final decisions 2 and 3 (Anbu, 2026-11-21)

- blaOXA-449 (OXA MEG_4666 = OXA-636, Campylobacter jejuni) and blaDHA-16 (DHA MEG_9314 = DHA-30, Morganella
  morganii): species-intrinsic accession override rows (ResFinder notes "Natural in ..."; sources in the rows).
- cfxA3/cfxA6 (CFX): ResFinder note "Chromosomal", kept acquired (mobilizable transposon Tn4555, several genera).
- blaOXA-85 (OXA MEG_4741, native to Fusobacterium): acquired, `native_on_mobile_element` = 1. Reason: native
  Fusobacterium gene, but here on a 5.3 kb circular plasmid with replication and mobilisation genes (mobile in this
  sample; 20_Saintes contig k141_83119).

**Rule: a native (species-intrinsic) gene counts as acquired only when its own contig carries replication or
mobilisation genes.** Such genes keep category `acquired` and are marked `native_on_mobile_element` = 1 in
`config/megares_curation.tsv`, and in `hits.tsv`, `gene_changes.tsv` and `samples.tsv` (`native_on_mobile_genes_*`).
The mark is set per curation row after checking the carrying contigs (geNomad gene annotation of the contig), so it
also applies to that gene's read hits. `hosts.tsv` and both class tables carry a second set of columns,
`native_intrinsic_*`, that counts these genes as intrinsic instead.

## Bacteria-only contig filter

`results/resistome_curated/hits.tsv` carries two new columns per hit, `contig_domain` and `bacteria_only`;
no hit is deleted. Every count built on those hits (samples, hosts, the class tables, the gene changes) has a
`..._bacteria_only` counterpart beside it: the same number over the contigs the bacteria-only filter keeps.
The read route has no contig, so its bacteria-only columns equal the old ones.

The filter drops every contig Kraken2 labelled eukaryotic, archaeal or viral and keeps the unclassified ones,
flagged; `docs/contig_domain/README.md` has the labels and
`docs/bacteria_only/README.md` says which results cannot be filtered per read.

No old number moves. `bacteria_only_changes.tsv` beside the tables says per host group how many contigs, hits
and distinct gene units the filter drops and which genes are lost, and
`results/contig_domain/bacteria_only_by_host_group.tsv` aggregates the drops per host group.
