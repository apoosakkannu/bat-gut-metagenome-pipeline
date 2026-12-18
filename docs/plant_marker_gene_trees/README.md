# Plant marker gene trees

A maximum-likelihood gene tree for each of the **16 tree candidates** of the plant marker tree
inventory (commit `17e0656`): the amylovoran genes `amsA amsB amsC amsF amsG amsH amsI amsJ amsK
amsL`, the hrc core `hrcJ hrcN hrcR hrcS hrcV`, and levansucrase `lsc` — the markers that reach at
least four sequences from at least two samples at identity >= 60 % with both covers >= 80 %.

**Nothing is re-searched for the samples.** Every hit protein comes from the DIAMOND tables the
plant-pathogen marker runs already wrote; this analysis only re-filters them, pulls the protein
sequences, aligns, trims and builds trees. The two small searches it does run are both
reference-against-reference or hit-against-reference: picking the decoy outgroups, and naming the
nearest reference species of every hit.

## What goes into one tree

| role | what it is | source |
| --- | --- | --- |
| hit, our 60 animals | marker genes on contig set B **without** the `strong_by_density` contigs and without the contigs of the one bin the v5 bin rule drops (`B_clean_density`, contig rules v5 `634b9b6`), primary length tier (>= 1500 bp) only | `results/plant_pathogen_markers/hits.tsv.gz` + `contig_genes.tsv.gz` (`a429c2e`), proteins from the Stage 3c pyrodigal calls |
| hit, 23 public bats | marker genes on contig set B, **unfiltered** (contig rules definition 7) | `results/public_bat_plant_markers_23/markers_by_contig_plant_pathogen_sens60.tsv.gz` (`eb1d38c`) |
| reference | the pinned panel reference proteins of the marker | `results/plant_pathogen_markers/reference/` |
| reference | every protein of the **59 pinned plant reference genomes** accepted for the marker under the same 60/80/80 rule | the pyrodigal calls and DIAMOND search of the tree inventory run |
| outgroup | the panel's own **decoy** proteins homologous to the marker — flagellar, capsule, SPI-1, SPI-2 and LEE paralogues — chosen by DIAMOND blastp of the marker's reference proteins against the 36 decoys at e-value <= 1e-5 | `results/plant_pathogen_markers/reference/` |

Acceptance for a hit is identity >= 60 %, query cover >= 80 % and subject cover >= 80 %, with the
panel's decoy rule unchanged: the best hit of a gene decides, and a gene whose best hit is a decoy
is not a marker gene however well it also hits a marker.

The 60-animal set holds **258** accepted marker genes over the whole panel, which reproduces the
`60/80/80` cell of the inventory; `B_clean_density` removes **4** of them, which reproduces the
258 -> 254 of `docs/plant_markers_b_clean_density/`. **219** of the survivors are in these 16
markers, beside **117** from the public bats: **336** hit sequences in all.

## Method

1. **MAFFT** v7.526, `--auto --anysymbol`, the repository's alignment setting.
2. **Trim** — a column is kept when at most 50 % of its residues are gaps, which is what
   `trimal -gt 0.5` does. This machine has no package manager to install trimAl, so the trim is
   implemented in `scripts/trees.py`; it is the only step that is not the tool the repository
   already ships. **No sequence is ever dropped**, so every accepted hit is in its tree and the
   per-marker sequence count is the count of the collected set.
3. **IQ-TREE** v2.3.6, `-m MFP` (ModelFinder), `-B 1000` ultrafast bootstrap, `-alrt 1000`,
   `-T 8`, `-seed 20261125`.

Every command ran at `nice -n 19 ionice -c 3` on at most 8 threads.

Each tree is rooted on its outgroup clade. Four amylovoran markers (`amsC amsF amsJ amsL`) and
`lsc` have **no decoy homologue** at e-value 1e-5 and are therefore midpoint-rooted; the figure and
`marker_summary.tsv` say which.

## Tables

* `marker_summary.tsv` — per marker: sequences in the tree, hits split by cohort, carrying animals,
  carrying public samples, bins, and how many panel references, genome references and outgroups.
* `tree_build.tsv` — per marker: sequences, aligned columns, columns after the trim, and the
  substitution model ModelFinder chose.
* `tree_members.tsv` — every reference and outgroup sequence in every tree, with its organism.
* `nearest_reference.tsv` — **one row per hit sequence**: marker, cohort, sample, host, diet group,
  contig, bin, Kraken2 genus, gene, the panel reference it was called on, and the **nearest
  reference species and identity** — the best DIAMOND hit against that marker's own reference set in
  the tree (the decoy outgroups are excluded from that search, so the nearest reference is always a
  real plant-associated protein).
* `heatmap_marker_by_animal.tsv` — the heat map grid, marker x animal, with the nearest reference
  species and the identity of that animal's best hit of the marker, and the genus and bin it sits
  in. 16 markers x the 15 animals that carry at least one of them.
* `bat_diet_comparison.tsv` — plant-eating against insect-eating public bats, per marker.
* `trees/<marker>.treefile` — the ML tree, Newick, with SH-aLRT / ultrafast bootstrap support.
* `trees/<marker>.contree` — the bootstrap consensus tree, Newick.
* `plant_marker_gene_trees.pdf` — the figure of the `amsH` tree and the five `hrc` trees.

## What the trees show

**The marker genes of our animals are a Nathusius bat story.** Of the 219 accepted hits, **215** are
in Nathusius bats, 2 in a blackbird and 2 in a mallard, over 15 animals in all. Five bats
(`3551`, `10_7`, `4550`, `13_1`, `96`) carry 14-16 of the 16 markers; the other ten carry 1-3.

**The amylovoran genes sit at essentially reference identity to commensal Erwiniaceae, not to the
fire blight pathogen.** The commonest nearest reference over all 336 hits is *Erwinia aphidicola*
(79 hits), then *Pantoea agglomerans* (33); in the heat map the ams genes of the five
high-carrying bats are 98-100 % identical to *E. aphidicola*. The carrying contigs are Kraken2
*Erwinia* (108), *Pantoea* (40), *Serratia* (27), *Gibbsiella* (11), *Lonsdalea* (8). This is the
inventory's own caveat made visible: `ams` is an Erwiniaceae group-1 capsule locus that commensal
Erwiniaceae carry too, and the trees place our sequences inside those commensals rather than with
*Erwinia amylovora*.

**The hrc core is the thin marker.** Only 4-5 animals carry any one hrc gene, and the public bat
hrc sequences fall near *Pseudomonas savastanoi* / *P. syringae* rather than in the Erwiniaceae
clade. The hrc core is the conserved part of **every** type III secretion system, so a tree
position inside it is a secretion-system call, not a plant-pathogen call.

**Among the public bats, one sample carries the signal.** `RAE_6` (*Rousettus aegyptiacus*,
plant-eating) carries 15 of the 16 markers and `RAE_8` 7; the other 11 carrying samples have 1-3.
Of the 13 public samples with any hit, 6 are plant-eating and 7 insect-eating.

## Plant-eating against insect-eating bats

`bat_diet_comparison.tsv`, per marker: the identity of each sample's **best** hit to the nearest
reference, the sample as the unit, Mann-Whitney U two-sided, uncorrected beside Holm. A sample
enters a marker only when it carries that marker, so the comparison asks how close a carried copy
is to a plant-associated reference — **not** how often the marker is carried.

Only **3 of the 16 markers can be tested at all**: for the other 13, no insect-eating sample carries
the marker: nine of them (`amsA amsB amsC amsF amsJ amsK amsL lsc hrcJ`) have a single
plant-eating carrier (`RAE_6`, except `hrcJ`, whose one carrier is `RAE_8`), and the four `hrc` markers `hrcN hrcR hrcS hrcV` have two, `RAE_6` and
`RAE_8`. The three:

| marker | plant-eating | insect-eating | median identity, plant vs insect | Cliff's delta | p | p Holm |
| --- | --- | --- | --- | --- | --- | --- |
| amsG | 2 | 4 | 84.8 vs 67.5 | 0.750 | 0.2667 | 0.8000 |
| amsH | 6 | 7 | 73.9 vs 78.8 | -0.095 | 0.8357 | 1.0000 |
| amsI | 4 | 4 | 68.7 vs 73.1 | -0.188 | 0.7715 | 1.0000 |

**Nothing separates the two diet groups.** The `p_holm` column corrects over the 3 markers a test
exists for; `p_holm_over_16` corrects over all 16 candidates with a placeholder p of 1 for the
untestable ones, as the request asked, and every value there is 1.0000. The only marker with a
visible effect, `amsG`, rests on 2 plant-eating samples against 4 insect-eating, and its 95 %
interval on Cliff's delta runs from 0.009 to 0.959 — the direction is not established. The result
is **descriptive and negative**: at this sample size the identity of a carried plant marker does
not tell a plant-eating bat from an insect-eating one.

## Caveats

* The committed searches ran DIAMOND with `--max-target-seqs 5`, so a gene kept at most five
  subjects. A marker hit that lost its slot to a decoy or a better marker cannot reappear at a
  stricter cut-off, so these counts are a **lower bound** — the inventory's caveat, unchanged.
* `hrcS` is a short protein: its alignment trims to 87 columns, the shortest of the 16, and its
  tree is correspondingly weakly resolved.
* Branch lengths to the decoy outgroups are long by construction — a flagellar or SPI-1 paralogue
  is a distant relative, not a close one. They root the tree; they are not a scale for the
  in-group.
* The nearest reference species is the nearest **in this reference set** (the pinned panel
  references and the 59 pinned plant reference genomes). It is not a database-wide best match, and
  a commensal relative outside the set could be nearer still.

## Scripts

`scripts/make_settings.py` resolves every input path; `scripts/collect.py` builds the per-marker
sequence sets; `scripts/trees.py` aligns, trims and runs IQ-TREE; `scripts/tables.py` writes the
nearest-reference, heat map and comparison tables; `scripts/figure.py` draws the figure. The
comparison uses the repository's own `workflow/scripts/supplement_s10.py` for Mann-Whitney, Cliff's
delta and Holm, and the contig versions come from `workflow/scripts/contig_rules_common.py`.
