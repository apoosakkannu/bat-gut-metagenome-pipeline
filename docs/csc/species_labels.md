# Species labels of config/csc/samples.tsv (review of 2026-12-04)

Requested by Anbu (2026-12-04): tidy the species labels, check for spelling slips, counts for the paper.
Before: 37 species labels; after: 36. Changed: the `species` cell of 5 rows. Sample names, runs, row order and every
other column are unchanged; the sheet is still produced by `scripts/csc/make_samples.py`, which now maps recorded
labels through `config/csc/species_spelling.tsv`.

## 1. Megaderma lyr -> Megaderma lyra

The 4 bats of batch A (PRJNA1185808, China: Hunan) whose ENA sample title reads `Megaderma lyr` (ENA host is only
"Bat"): YZ1902 SRR31341453, YZ1903 SRR31341452, YZ1907 SRR31341451, YZ1908 SRR31341449. Same species as F_202626
(batch B, PRJNA954561, SRR24146888, `Megaderma lyra`). `ncbi_species` was already *Lyroderma lyra* for all 5 (NCBI
taxid 3371112; *Megaderma lyra* is its synonym), so only `species` changed. In `docs/csc/host_genomes.tsv` the two rows
are merged into one (5 bats, batches A,B); both rows had the same nuclear genome GCA_004026885.1, index id
GCA_004026885.1 and mitogenome NC_057635.1 (*Macroderma gigas*, same family). The list of indexes of the sheet, the
mitogenomes per index and the genome URLs (`scripts/csc/host_genomes.sh`) are identical before and after (25 indexes),
so no index is built twice and every sample keeps its index.

## 2. Murina aurata/feae -> Murina aurata (F_1378, old23, PRJNA954561, SRR24146882, SAMN34152247)

What the records say:
- ENA run record: host `Murina aurata`; experiment title "Metagenome of bat: Murina_aurata".
- BioSample SAMN34152247: isolate `Murina_aurata`; host `Murina feae`.
- NCBI taxonomy (names.dmp of the local Kraken2 and BLAST taxonomy, 2026): *Murina aurata* is a synonym of
  *Murina feae*, taxid 1453894. So the BioSample host is NCBI's name for what the study calls *Murina aurata*.
- The batch check table (`docs/csc/batches_DG_check/records/old_PRJNA954561.tsv`) has host `Murina aurata`.
- `Murina aurata/feae` was our label (base pipeline, `docs/bat_diet_selection/select.py` CANON), not the study's.

The study names one species, *Murina aurata*; the sheet now uses it, as for the other study names (`ncbi_species`
stays *Murina feae*). The base pipeline's tables keep `Murina aurata/feae`.

Host genome: GCA_004026665.1 (MurFea_v1_BIUU, *Murina feae*, scaffold level; the only *Murina* genome found in the
host genome search, also used for *Murina huttoni* at genus level) + mitogenome NC_025949.1 (*M. leucogaster*,
genus level). Under NCBI's taxonomy it is the same species. If the bats are *M. aurata* in the narrower sense (some
authors keep *M. aurata* and *M. feae* apart; not checked here, no web access), the genome is a congener: the same
closeness as for *Murina huttoni* (`same genus`). Bowtie2 end-to-end `--sensitive` against a same-genus genome still
removes most host reads, so the genome is suitable for host removal in either case; only `host_closeness` would read
`same genus` instead of `same species`. It is left as `same species` (NCBI's view).

`species_suspected` is not used for this doubt: it holds the submitter's own flag (G host subject ids starting with
"Suspected", 10 bats, checked by `check_samples.py`). Here the submitter names the species without doubt; the open
point is the taxonomy of the name.

## 3. Label review (species, ncbi_species, diet)

| Labels | Column | Batch, sample, run | What it is | Action |
|---|---|---|---|---|
| `Megaderma lyr` / `Megaderma lyra` | species | A YZ1902 SRR31341453, YZ1903 SRR31341452, YZ1907 SRR31341451, YZ1908 SRR31341449 / B F_202626 SRR24146888 | one-letter slip, same species | corrected |
| `Murina aurata/feae` | species | old23 F_1378 SRR24146882 | two names in one label | `Murina aurata` |
| `Murina huttoni` / `Murina huttonii` | species / ncbi_species | B F_1383 SRR24146879 | study spelling / NCBI spelling (NCBI keeps `huttoni` as synonym, taxid 2933636) | kept (one row's own pair) |
| `Megaderma lyra` / `Lyroderma lyra` | species / ncbi_species | A YZ1902, YZ1903, YZ1907, YZ1908; B F_202626 | same species, two names | kept (study vs NCBI) |
| `Myotis ricketti` / `Myotis pilosus` | species / ncbi_species | A BJ1920 SRR31341458, BJ1921 SRR31341457, BJ1933 SRR31341456, BJ2166 SRR31341455, BJ2172 SRR31341454; B F_1368, F_201338, F_201433, F_201918, F_202599, F_202787, F_203130, F_203544 | same species, two names | kept |
| `Eptesicus serotinus` / `Cnephaeus serotinus` | species / ncbi_species | old23 F_2936 SRR24146901 | same species, two names | kept |
| `Murina aurata` / `Murina feae` | species / ncbi_species | old23 F_1378 SRR24146882 | same species, two names (NCBI) | kept |

No other case, space or one-letter differences in species (36 labels), ncbi_species (36) or diet (6: insect, fruit,
meat, blood, fish, nectar). Every species label has one diet and one NCBI name. `diet_recorded` (free text from the
source records, not used in analyses) has 10 values with the same diet written differently (`insect`, `insectivory`,
`insectivory (species; not recorded per animal)`, `blood` / `blood (species; ...)`); `diet` is the column the scripts read.

New checks in `scripts/csc/check_samples.py`: in species, ncbi_species, diet and `host_genomes.tsv` species_in_study,
no two labels may differ only by case, spaces or one letter (one substitution, insertion or deletion), and no label
may hold extra spaces; across species and ncbi_species such a pair is allowed only as one row's own study/NCBI pair
(Murina huttoni / huttonii); one species label per NCBI species; no recorded spelling of `species_spelling.tsv` left.
Tested: the old sheet fails (Megaderma lyr / lyra), and so do a capital letter, a double space, a one-letter slip in
ncbi_species and `insects` in diet.

## 4. Counts (corrected sheet; `docs/csc/species_counts.tsv`, `python3 -I scripts/csc/species_counts.py`)

271 bats, 36 species labels. Species labels per diet group: insect 28, fruit 3, meat 2, blood 1, fish 1, nectar 1
(before: meat 3, because `Megaderma lyr` and `Megaderma lyra` were counted twice). Bats per diet: insect 138, fruit 12,
meat 11, blood 96, fish 13, nectar 1.
