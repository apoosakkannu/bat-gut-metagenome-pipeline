# The plant-pathogen marker panel at the published loose cover

The tier the manuscript text quotes and `docs/plant_markers_b_clean_density/tier_summary.tsv` has no row
for: 40 % identity with **both covers at 50 %**. Rule `plant_markers_loose_tier`, script
`workflow/scripts/plant_markers_loose_tier.py`. See `docs/text_number_followups/README.md` section 3.

The cover threshold is not a guess and is not typed in. It is the acceptance of the published
plant-pathogen run itself, which `config/config.yaml plant_pathogen_markers` still carries
(`min_identity` 40, `min_query_cover` 50, `min_subject_cover` 50); the three committed tiers all use the
contig-rules covers (80 %), which is why none of them is this one.

Nothing is re-searched. Every hit comes from the DIAMOND hit table the `a429c2e` run already wrote
(`results/plant_pathogen_markers/hits.tsv.gz`), with the gene -> contig table of the same run. The
acceptance rule, the decoy rule and the panel are reached through
`workflow/scripts/plant_markers_b_clean_density.py`, so no threshold and no marker list is restated.
Public-bat genes are read only and nothing under `results/public_bats` is written.

| version | genes | markers | contigs | animals | bins | analysis bins |
| --- | --- | --- | --- | --- | --- | --- |
| B | 713 | 52 | 486 | 37 | 145 | 140 |
| B_clean_density | 706 | 52 | 480 | 37 | 145 | 140 |

Version B is the published acceptance over contig set B unfiltered, and it reproduces the text.

| table | what it holds |
| --- | --- |
| `loose_tier_summary.tsv` | the tier row for both versions |
| `loose_tier_genes.tsv` | every accepted marker gene: contig, bin, identity, both covers, e-value |
| `loose_tier_by_bin_marker.tsv` | per bin and marker: genes, contigs, identity range, reference accessions |
| `loose_tier_by_marker.tsv` | per marker and version: genes, contigs, animals, bins, identity range |
| `loose_tier_decoy_losses.tsv` | the genes the decoy rule removes, per decoy marker, with the candidate total |
| `loose_tier_panel.tsv` | the panel: 111 markers with 125 reference proteins, and 36 decoys |
| `loose_tier_checks.tsv` | the two published counts, reproduced |

`loose_tier_by_bin_marker.tsv` is the per-bin detail no committed table holds at any tier.
