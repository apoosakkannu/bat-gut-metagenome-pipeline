# Plant-association marker panel

`resources/plant_association_markers/` - a definition only. The folder holds the panel
(`plant_association_panel.tsv`), the reference proteins it names (`plant_association_panel.faa`), the
spec it was built from (`panel_spec.tsv`) and the builder (`build_panel.py`). **No search was run**:
nothing in this folder has been compared against the contigs, bins or proteins of any run, and no
workflow rule, config key or result file was added or touched. It is the panel that a later search
would use.

The format follows the plant-pathogen marker panel of commit `a429c2e`
(`docs/plant_pathogen_markers/README.md`): named families, one or more reference proteins per marker,
every protein pinned by the sha256 of its sequence, and decoy families beside the markers so that a
gene whose best hit is a paralogue is not counted as a marker.

Where that panel asks "is this a plant pathogen", this one asks "does this organism live with
plants": nitrogen fixation, the plant hormone pathways, mineral and organic phosphorus release, plant
phenolics and organic acids, plant cell-wall polysaccharides, attachment, and the quorum sensing of
plant-associated bacteria.

## Contents

85 reference proteins: 47 for 34 markers in 10 marker families, and 38 decoys in 13 decoy families.
All 85 come from UniProtKB (82 reviewed Swiss-Prot, 3 unreviewed, named below); none comes from
PLaBAse, which was the reference source of the earlier plant-association checks and is neither
versioned nor accession-pinned.

### Marker families

| family_id | markers | references from |
| --- | --- | --- |
| `nitrogen_fixation` | nifH, nifD, nifK | *Azospirillum brasilense*, *Bradyrhizobium diazoefficiens* USDA 110, *Azotobacter vinelandii*, *Klebsiella pneumoniae* M5al |
| `acc_deaminase` | acdS | *Pseudomonas fluorescens*, *Rhizobium leguminosarum* bv. viciae |
| `auxin_ipdc` | ipdC | *Azospirillum brasilense*, *Enterobacter cloacae* |
| `pqq_gluconate` | gcd, pqqA, pqqB, pqqC, pqqD, pqqE | *Gluconobacter oxydans* 621H (the whole operon), *Pseudomonas protegens* CHA0, *Pseudomonas putida* W619, *Bradyrhizobium diazoefficiens*, *Rahnella aquatilis*, *Acinetobacter calcoaceticus* |
| `phenolic_acids` | padC, padA, feruloyl_esterase, tannase | *Bacillus subtilis* 168, *Lactiplantibacillus plantarum* WCFS1 |
| `oxalate` | oxdC, frc | *Bacillus subtilis* 168, *Rhodopseudomonas palustris* CGA009 |
| `phytase` | phy, phyC | *Bacillus subtilis* |
| `plant_cell_wall` | pelB, pehA, pglA, pgl, celZ, eglS, xynA, xyn10C, xyn11B | *Dickeya chrysanthemi*, *Dickeya dadantii* 3937, *Pectobacterium parmentieri*, *Ralstonia solanacearum*, *Agrobacterium tumefaciens*, *Bacillus subtilis* 168, *Cellvibrio japonicus* |
| `cellulose_synthase` | bcsAB, bcsA | *Komagataeibacter xylinus* |
| `quorum_sensing` | traI, traR, esaI, esaR | *Agrobacterium tumefaciens* Ti plasmid, *Pantoea stewartii* subsp. *stewartii* |

(The table above is the overview; `plant_association_panel.tsv` carries the per-protein detail -
family, marker, protein name, organism, accession, entry name, reviewed status, length, sha256, the
reason the protein is in the panel, and the decoy family that guards it.)

### Decoy families

A decoy is a look-alike that is **not** evidence of a plant niche. Each decoy family names in its
`guards` column the marker family it protects.

| decoy family | guards | what it catches |
| --- | --- | --- |
| `decoy_nitrogenase_like` | `nitrogen_fixation` | BchL/BchN/BchB (light-independent protochlorophyllide reductase) and BchX/BchY/BchZ (chlorophyllide reductase) of *Rhodobacter capsulatus* - the nitrogenase-fold reductases of bacteriochlorophyll synthesis |
| `decoy_plp_fold_type_ii` | `acc_deaminase` | D-cysteine desulfhydrase DcyD and D-serine dehydratase DsdA of *E. coli* K-12 |
| `decoy_thdp_decarboxylase` | `auxin_ipdc` | pyruvate decarboxylase of *Zymomonas mobilis*, benzoylformate decarboxylase MdlC, acetolactate synthase AlsS |
| `decoy_pqq_dehydrogenase` | `pqq_gluconate` | methanol dehydrogenase MxaF, quinoprotein ethanol dehydrogenase ExaA, soluble s-GDH, quinate dehydrogenase QuiA |
| `decoy_ubid_decarboxylase` | `phenolic_acids` | UbiD, UbiX, BsdC, and the *Vibrio cholerae* phenolic acid decarboxylase |
| `decoy_carboxylesterase` | `phenolic_acids` | acetyl esterase Aes, para-nitrobenzyl esterase PnbA |
| `decoy_cupin` | `oxalate` | quercetinases QdoI and YhhW, RmlC-like cupin RfbC |
| `decoy_coa_transferase` | `oxalate` | L-carnitine CoA-transferase CaiB and the *E. coli* Frc |
| `decoy_phosphatase` | `phytase` | alkaline phosphatase PhoA, non-specific acid phosphatase PhoN, *E. coli* phytase AppA |
| `decoy_glycoside_hydrolase` | `plant_cell_wall` | lytic transglycosylase MltA, beta-mannanase GmuG |
| `decoy_polysaccharide_lyase` | `plant_cell_wall` | hyaluronate/chondroitin lyases of *Enterococcus faecalis* and *Streptococcus pneumoniae* |
| `decoy_gt2_synthase` | `cellulose_synthase` | PGA synthase PgaC, alginate synthase Alg8 |
| `decoy_ahl_quorum_sensing` | `quorum_sensing` | LasI/LasR of *P. aeruginosa* and the LuxR-solo SdiA of *E. coli* |

Three decoys are deliberately the **same enzyme in a non-plant organism** rather than a paralogue:
the *Vibrio cholerae* phenolic acid decarboxylase, the *E. coli* formyl-CoA transferase and the
*E. coli* phytase AppA. They are the reason the families they guard carry `specific: false`.

## `specific`

As in `a429c2e`, `specific: true` marks a family that a gut or environmental bacterium does not
normally carry without a plant connection, and `specific: false` a family that it can. Only
`nitrogen_fixation`, `acc_deaminase`, `auxin_ipdc` and `quorum_sensing` are `specific: true`. The
rest are ordinary metabolism: PQQ-dependent glucose oxidation, phenolic and oxalate catabolism,
phytases and the plant-polysaccharide hydrolases all occur in gut and soil bacteria with no plant
niche, and bacterial cellulose is made by *E. coli* too. Those families count for presence, never for
a plant-association claim on their own.

## How it was built

1. The candidate gene list is the request's: nifH/nifD/nifK, acdS, ipdC, gcd and pqqA-pqqE, phenolic
   acid decarboxylase, feruloyl esterase and tannase, oxalate decarboxylase and formyl-CoA
   transferase, phytase, pectate lyase, polygalacturonase, cellulase and xylanase, cellulose synthase
   and an AHL synthase/receptor pair of plant-associated bacteria.
2. For each gene, a reference was chosen from a **named, well-characterised** plant-associated or
   plant-beneficial organism, preferring reviewed Swiss-Prot entries with a published enzyme
   characterisation, and preferring two references from different lineages (one Proteobacteria, one
   Firmicutes, or one free-living and one symbiotic) where both exist.
3. `panel_spec.tsv` pins family, marker, accession, reason and guard relation. `build_panel.py`
   fetches each accession from UniProt REST one at a time and takes the protein name, organism,
   entry name, reviewed status and length **from the fetched record**, not from the spec, so a wrong
   accession shows up as a wrong organism rather than a silently wrong sequence.
4. Each sequence is pinned by the sha256 of its uppercase one-line form. Re-running `build_panel.py`
   must reproduce `plant_association_panel.tsv` byte for byte; a changed sha256 means UniProt changed
   the sequence and every identity computed against it would move.

```
python3 resources/plant_association_markers/build_panel.py
```

## Choices worth knowing

- **The nif decoys are the point of the nif family.** `nifH` is the most-used functional marker in
  environmental sequencing and also the one with the closest non-nitrogen-fixing homologues: BchL is
  a nitrogenase-fold ATPase and BchN/BchB are the nifD/nifK-like subunits of protochlorophyllide
  reduction. The request named BchX/BchN/BchB; BchN and BchB are in fact subunits of the
  light-independent protochlorophyllide reductase (DPOR, with BchL), while chlorophyllide reductase
  is BchX/BchY/BchZ. Both complexes are in the panel in full - BchL, BchN, BchB, BchX, BchY, BchZ -
  because both are nitrogenase-fold look-alikes and splitting them would leave a gap.
- **`gcd` is not by itself a plant marker.** The membrane-bound quinoprotein glucose dehydrogenase is
  carried by *E. coli* too; what the family tests is the gluconic-acid route to mineral phosphate
  solubilisation, and it is only informative together with a complete `pqqA-pqqE` operon, because
  *E. coli* K-12 has `gcd` but no PQQ biosynthesis and must import the cofactor.
- **PqqC of *Pseudomonas protegens* CHA0 is not in the panel.** Its Swiss-Prot entry (`P55173`) is an
  11-residue fragment; the second `pqqC` reference is the poplar endophyte *P. putida* W619 instead.
- **Three unreviewed entries** are used where no reviewed entry of a plant-associated organism
  exists: `F9UM18` (the *L. plantarum* WCFS1 Lp_0796 carboxylesterase, characterised as its
  cinnamoyl/feruloyl esterase), `B3Y018` (*L. plantarum* tannase TanLpl) and `A0A2Z5U248`
  (*Gluconobacter oxydans* quinate dehydrogenase, a decoy). The reviewed bacterial feruloyl esterases
  in Swiss-Prot are rumen *Xylanibacter* and the reviewed `Bacillus subtilis` tannase entry is a
  15-residue fragment, so neither could be used.
- **Plant cell-wall enzymes are the weakest family and are kept deliberately broad.** Cellulases and
  xylanases are common in gut and litter bacteria on the same substrates; only the pectin enzymes
  point at living plant tissue, and even those are `specific: false`. The animal-glycosaminoglycan
  lyases are there so that a polysaccharide-lyase domain hit does not pass as a pectate lyase.
- **The quorum-sensing pair is a pair on purpose.** A LuxR-family hit alone is the commonest false
  positive in this area (LuxR solos such as SdiA have no synthase at all), so the panel carries the
  synthase and the receptor of two plant-associated systems, Ti-plasmid TraI/TraR and stewartan
  EsaI/EsaR, and the *P. aeruginosa* LasI/LasR pair as the non-plant control.

## If this panel is ever searched

Nothing here prescribes a search, but the thresholds the plant-pathogen panel settled on are the
sensible starting point: DIAMOND blastp, e-value <= 1e-10, >= 40% identity and >= 50% coverage of both
query and subject, one marker per gene by lowest e-value, and a gene whose best hit is a decoy
dropped. The short references need care - PqqA is 24-26 residues and would need a relaxed
`min_subject_cover` or an exact-match rule of its own - and the 1550-residue fused AcsAB will only
reach 50% subject coverage against a comparably fused protein, which is why the separate 745-residue
catalytic subunit is in the panel beside it.
