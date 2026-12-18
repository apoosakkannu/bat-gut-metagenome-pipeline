# External pathogen lists of patch 27 (not in git)

Patch 27 cross-checks its animal and plant calls against two published 16S pathogen lists. The lists themselves are
**not committed**: this folder is git-ignored apart from this README. `config/csc/post/external_pathogen_lists.tsv`
names them, cites them and says which column each one fills.

Put these files here before running `post_pubmed_screen_27`:

| file | list | where it comes from |
| --- | --- | --- |
| `mbpd_species_types.tsv` | MBPD | `pathogen.tax` of `github.com/LorMeBioAI/MBPD`, reduced to the columns `genus`, `species`, `mbpd_type` (Animal / Zoonotic / Plant) |
| `Human_sp_pathogens_list.txt` | NEMESISdb | Zenodo doi:10.5281/zenodo.16992968 (Tran et al. 2025, Data in Brief 63:112135) |
| `Fish_sp_pathogens_list.txt` | NEMESISdb | the same deposit |
| `Crustacean_sp_pathogens_list.txt` | NEMESISdb | the same deposit |

Any file that is missing leaves its column empty; `external_lists_status.tsv` beside the numbered tables says which
were read. The step never stops over a missing list.

**Licence.** The MBPD repository carries no licence file. The lists are cited and compared by name only, and no list
is copied into this repository or into any table of the manuscript. Read the licence off each deposit before anything
derived from them is redistributed outside the manuscript.
