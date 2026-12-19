# Pipeline for gut metagenomes of bats

Code, settings and small reference files used to analyse 270 gut metagenomes of bats from 8 studies
(five diets: plant-eating, insect-eating, meat-eating, fish-eating and blood-feeding bats). Each animal is
assembled and binned separately. The pipeline then screens contigs and genomes for pathogen-related bacteria,
plant-pathogen markers, antibiotic resistance genes, virulence genes and diet-related functions.

This repository accompanies the article *(Pathogens, resistance genes and function across bat diets in gut metagenomes, journal and DOI to add)*. The Methods and the Supplementary
Methods of the article describe each step and its settings; this repository holds the code that ran them.
The archived release with its DOI is at *10.5281/zenodo.25398245*.

## What is here

| Folder or file | Content |
|---|---|
| `config/csc/samples.tsv` | The sample sheet: every animal with its run accessions, study, bat species, diet, country and host genome |
| `config/csc/csc.yaml`, `route.env`, `databases_csc.yaml`, `tool_modules.tsv` | Settings of the run on CSC Roihu (Slurm): folders, job sizes, database versions and checksums, tool modules |
| `config/config.yaml` | Shared settings (thresholds, panels, database options) |
| `config/megares_curation.tsv` | The curation of the MEGARes resistance layer (which groups count as acquired genes, with the reason for each decision) |
| `scripts/csc/` | Entry files of the workflow (`Snakefile`, `Snakefile_post`), job scripts (`submit_*.sh`, `run_*.sh`), checks and the post-processing steps (`post/`) |
| `workflow/` | Snakemake rules and scripts shared by the workflow |
| `envs/` | Environment files and exact package locks (`*.pin.txt`) |
| `resources/` | Small reference files: plant-pathogen marker proteins, panels, pathogen lists |
| `docs/csc/methods_software.md` | Software list with versions |
| `tests/`, `scripts/csc/tests/` | Small tests of the helper scripts |

## Run in short

The workflow was run on the CSC Roihu supercomputer with Snakemake. Tools come from CSC modules and from
Tykky container environments built from `envs/csc/`.

1. Set the project, folders and approved sample batches in `config/csc/route.env`.
2. Build the tools that CSC does not provide: `bash scripts/csc/build_software.sh`.
3. Check the sample sheet: `python scripts/csc/check_samples.py` must print `ALL CHECKS PASS`.
4. Download the databases listed in `config/csc/databases_csc.yaml` with `scripts/csc/setup_databases.sh`.
5. Submit the per-sample jobs and the set-level jobs with the `scripts/csc/submit_*.sh` scripts. Each script
   starts with a comment that says what it does and which options it takes; most take `--dry` to list the jobs
   without submitting them.
6. Post-processing of the combined results (`scripts/csc/Snakefile_post`, `scripts/csc/post/`) writes the tables
   and figures of the article.

Sequencing reads are not part of this repository. They are public; the run accessions are in
`config/csc/samples.tsv`. Databases are downloaded by the setup script and are not redistributed here.

## Licence

The code is released under the MIT licence (`LICENSE`). The small reference files in `resources/` and `docs/`
are derived from public sources (for example UniProt, NCBI, PHI-base and the MBPD pathogen list); their own
terms apply to them.

## Citation

See `CITATION.cff`.
