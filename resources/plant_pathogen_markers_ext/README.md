# Plant-pathogen marker panel, extension (patch 37, item 3)

The markers of Xanthomonas, Ralstonia, Burkholderia, Paracidovorax and Acidovorax that patch 37 adds beside the
existing plant-pathogen panel of `resources/plant_pathogen_markers/`. Nothing of that panel is read here except its
decoys, and nothing of it is changed.

Built once by `scripts/csc/post/plant_ext_candidates_37.py` and pinned, as the existing panel is, so that no screen
fetches a sequence: every protein of `marker_proteins.faa` is listed in `reference_proteins.tsv` with its sha256,
and `scripts/csc/post/plant_ext_screen_37.py` checks all of them before it writes a table.

| file | what it is |
| --- | --- |
| `candidates.tsv` | Table S17i: every PHI-base protein of the species of `config/csc/post/plant_ext_species_37.tsv`, with the decision and its reason |
| `candidates_summary.tsv` | the decisions counted per genus and reason |
| `phenotype_cost.tsv` | Table S17j: the proteins a class of the panel would keep and that only the phenotype rule rejects |
| `species_coverage.tsv` | every PHI-base entry of the five genera against the species file, so a species name it does not list is visible |
| `reference_proteins.tsv` | the panel: 168 reference proteins of 154 markers, plus the existing panel's 36 decoy proteins, each with its sha256 |
| `marker_proteins.faa` | the same 204 proteins, headers `<marker>\|<accession>`, in the order of the table |

## The rule (Anbu, 17 December)

PHI-base 4.19 entries of Xanthomonas (campestris, hortorum, oryzae), Ralstonia (solanacearum, pseudosolanacearum),
Burkholderia (glumae, contaminans), Paracidovorax (avenae, citrulli) and Acidovorax sacchari, with host_type plant
or both, phenotype `loss of pathogenicity` or `effector (plant avirulence determinant)`, and a function in one of
the classes the existing panel uses: type III secretion (hrp, hrc), effectors (xop, avr, rip, pth and the like),
toxins, exopolysaccharide and cell-wall-degrading enzymes. Regulators, metabolism, iron uptake, efflux and quorum
sensing are left out. The class rules are in the script; the single entries whose PHI-base function text would be
read the wrong way are decided in `config/csc/post/plant_ext_overrides_37.tsv`.

## The phenotype rule, after Anbu's decision of 17 December

The rule has two halves, because the first version (loss of pathogenicity or effector, for everything) left
*Burkholderia* without a single marker:

* **effector classes** (`effector`, `effector_tal`) — `loss of pathogenicity` or
  `effector (plant avirulence determinant)`, as first written;
* **every other class** (`t3ss_hrc`, `t3ss_hrp`, `toxin`, `eps`, `cwde`) — `reduced virulence` as well.

Every row the second half adds carries `added_by_reduced_virulence = yes`, so the group can be reviewed on its own.
There are **16 of them, 15 markers**: toxoflavin `toxA` and `toxK` of *B. glumae*; the `gum` exopolysaccharide genes
`gumF`, `gumG`, `gumI`, `gumL` and `xpsE` of *Xanthomonas*; `EpsB` of *Ralstonia*; and the type III secretion genes
`hrcQ`, `hrcV`, `HrpF`, `hrpE` (*Xanthomonas*), `hrcV`, `hpaB`, `hrpJ` (*Ralstonia*) and `hrpW` (*Acidovorax*).

**Correction to the first cut of this patch.** The polygalacturonases `pehA` and `pehB` of *B. glumae* are **not**
recorded as *reduced virulence*: PHI-base 4.19 gives both as `unaffected pathogenicity`. They are therefore still
rejected, and rightly so — a knockout with unaffected pathogenicity is no evidence for a virulence marker. The
toxoflavin genes are the two that the change brings in for *Burkholderia*.

`phenotype_cost.tsv` (Table S17j) keeps the strict definition — proteins in a class of the panel with no phenotype
of the strict rule — and gains `kept_by_current_rule`, which is `yes` for the 16 rows above and `no` for the other
55, among them `pehA` and `pehB`.

## PHI-base release

The candidates and the sequences were taken from `phi-base_v4-19_2026-03-25.csv` (sha256
`ddef5db169a91a432831f51a88b1042209ee46717e39546a6258399496d32ffc`, the file `scripts/csc/setup_databases.sh`
fetches) and the protein FASTA release available on this workstation, `phi-base_v4-19_2026-03-01.fas`.
`setup_databases.sh` fetches a later FASTA of the same release, `phi-base_v4-19_2026-11-23.fas`. Ten proteins that
the class rules keep have no sequence in the March FASTA and are excluded with the reason `no_sequence`, among them
`AvrBs1` and `AvrBsT` of *Xanthomonas campestris*; they may have one in the November file. The rule
`post_plant_ext_candidates_37` rebuilds the candidate table on CSC from whichever FASTA is there, with this file
as the baseline: every row carries `sequence_release` (the FASTA its sequence came from), `baseline_decision` and
`changed_against_baseline`, and a protein that was excluded `no_sequence` here and is filled in from the CSC file
reads `sequence_filled_in_from_this_release`. The pinned panel is not rebuilt by that rule.
