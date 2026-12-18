# Both plant marker panels over all 23 public bat samples

Rule `public_bat_plant_markers_23`, results in `results/public_bat_plant_markers_23`.

The two earlier public bat marker runs each cover part of the 23 public bat diet metagenomes of
Supplementary Table S11 (commit `9542d4c`):

| panel | commit | run | samples | missing |
| --- | --- | --- | --- | --- |
| plant pathogen markers | `a429c2e` | `399f947` | 18 | DL2202, DL2205, KM1927, SZ2201, SZ2203 |
| plant association markers | `db03ee3` | `6c0f0e2` | 21 | DL2205, SZ2201 |

This rule extends both to all 23 and merges them with the earlier results. `results/public_bats`,
`results/plant_pathogen_markers`, `results/plant_pathogen_markers_public` and
`results/plant_association_markers`, their logs and their configs are only read, never written.

## What is recomputed

Only what is genuinely missing:

- **proteins** - DL2205 and SZ2201 have no proteins anywhere, so both of their length classes are called
  here, with the same pyrodigal meta-mode settings (`plant_association_markers.public_genes`). Every other
  sample's proteins are read from the run that already wrote them; `work/protein_sources.tsv` records the
  source of every sample and length class.
- **plant-pathogen search** - the >= 1.5 kb proteins of the five samples that panel never saw, and the
  500-1499 bp proteins of all 23, because that panel had only ever been searched at >= 1.5 kb.
- **plant-association search** - the two new samples only.

Every other hit is reused from the two existing `hits.tsv.gz` files. Panels, DIAMOND settings, acceptance
thresholds, the decoy rule (a gene whose best accepted hit is a decoy is not a marker gene) and the bin
assignment are those of commits `a429c2e` and `db03ee3`, read from their configs and panel tables.

## Contigs and tiers

Set B, unfiltered: at least 500 bp and Kraken2 domain bacteria **or** unclassified, with no blank-derived
filter, because the public bats have no blanks of their own. Four tiers on one hit file per panel:

| tier | contigs | identity | query cover | subject cover | genes |
| --- | --- | --- | --- | --- | --- |
| `primary` | >= 1.5 kb | 80 % | 80 % | 80 % | complete |
| `sens60` | >= 1.5 kb | 60 % | 80 % | 80 % | complete |
| `sens40` | >= 1.5 kb | 40 % | 50 % | 50 % | complete |
| `short` | 500-1499 bp | 40 % | 50 % | 50 % | partial, reported separately |

Every hit carries the metaWRAP refined bin of its contig with that bin's GTDB-Tk name from S11b, the
Kraken2 genus of its own contig (read off the sample's report tree), and the sample's cohort, host species,
diet, diet group and study. Rates are genes and markers per megabase of that sample's set B contigs of the
tier's length class. A sample with less than `low_yield_mb` Mb of set B primary contigs is flagged
(`low_set_b_yield`); F_1378 is the one that has 12.4 Mb.

## Diet comparison

The plant-eating public bats against the insect-eating public bats together with this study's 18 Nathusius
bats as a second insect-eating group, animal as the unit, Mann-Whitney with Cliff's delta and its
confidence interval, at the three primary-length tiers, once with every marker of the panel and once
without `hrpR`, `hrpS` and the amylovoran `ams` genes. Holm runs over every row of the table, the
convention of run `6c0f0e2`. The same code is run again on the earlier 18- and 21-sample sets
(`sample_set = prior_run`, with their own Holm family) and `comparison_changes.tsv` is the difference, so
what moved is the sample addition alone.

## Files

| file | contents |
| --- | --- |
| `markers_by_contig_<panel>_<tier>.tsv.gz` | one row per marker gene, with contig, genus, bin, GTDB name |
| `markers_by_sample.tsv` | per sample, panel, tier and marker set: genes, markers and both rates |
| `markers_by_bin.tsv` | per bin and marker, with CheckM2 and GTDB-Tk from S11b |
| `tier_summary.tsv` | per panel and tier: genes, bacteria/unclassified split, decoy drops, rejected hits |
| `protein_sources.tsv` | where every sample's proteins of each length class came from |
| `comparisons.tsv` | the diet comparison, 23 samples and the earlier sample sets |
| `comparison_changes.tsv` | 23 samples against the earlier sets, side by side |
| `hits_pathogen.tsv.gz`, `hits_association.tsv.gz` | this rule's own DIAMOND output, looser than any tier |
