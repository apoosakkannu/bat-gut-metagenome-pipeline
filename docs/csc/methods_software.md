# Software of the CSC route (second paper): versions for the Methods

CSC modules: confirmed on Roihu by Anbu on 2026-12-03 (`module purge; module load bio-apps/v202603 <module>`, one
module at a time, every command found); the same names and versions are in `config/csc/tool_modules.tsv`. Tykky
environments: the exact build from the lock in `envs/csc/<name>.linux-64.pin.txt`. kma, genomad and metabat2: locks
made on Roihu with `scripts/csc/lock_aged.py` on 2026-12-03 (7-day package-age gate) and committed; RGI and ARGs-OAP:
the base pipeline's locks unchanged. Every sample job also writes
the versions it actually ran to `results/public_bats_csc/versions.tsv`; use that file to check this list after the
runs. Base pipeline = `supplement/S12_tools_databases.tsv`.

## CSC modules (bio-apps/v202603)

| Tool | Version | CSC module | Used for | Base pipeline |
|---|---|---|---|---|
| SRA Toolkit (prefetch, vdb-validate, fasterq-dump) | 3.3.0 | `sra-tools` (only version on Roihu) | read download | 3.1.1 (public bats); ENA FASTQ for the Nathusius' bats |
| fastp | 1.3.6 | `fastp` | quality filtering | 0.24.0 |
| Bowtie2 | 2.5.4 | `bowtie2` | host read removal, read mapping for binning | 2.5.4 |
| SAMtools | 1.24 | `samtools` | BAM handling | 1.21 |
| MEGAHIT | 1.2.9 | `megahit` | assembly | 1.2.9 |
| Kraken2 | 2.17.2 | `kraken2` | contig labels, database PlusPF 2026-02-26 (`k2_pluspf_20260226`, CSC copy `/dataset/project_2020345/kraken2/k2_pluspf_20260226`; host label = taxa under Chordata; `--memory-mapping` with the hash read into the page cache of a 128 GiB job) | 2.1.3, Standard-16 (`k2_standard_16_GB_20261022`; a different database) |
| CONCOCT | 1.1.0 | `py-concoct/1.1.0` | binning | 1.1.0 |
| CheckM2 | 1.1.0 | `checkm2` | bin quality (database v3) | 1.0.2 (database v2) |
| GTDB-Tk | 2.7.2 | `py-gtdbtk/2.7.2` | bin taxonomy (GTDB release 232) | 2.4.1 (release 220) |
| BLAST+ | 2.17.0 | `blast` | database building, contig screens | 2.17.0 |
| DIAMOND | 2.2.5 | `diamond` | database building, protein screens | 2.1.10 |
| Prodigal | 2.6.3 | `prodigal` | gene calling in the screens | 2.6.3 |
| eggNOG-mapper | 2.1.15 | `eggnog-mapper` | functional annotation (database 5.0.2) | 2.1.13 |
| SeqKit | 2.13.0 | `seqkit` | sequence handling in the screens | 2.8.2 |
| HMMER | 3.4 | `hmmer` | profile searches in the screens | 3.4 |

## Tykky environments (tools CSC does not provide, or provides older)

| Tool | Version | Environment | Used for | Base pipeline |
|---|---|---|---|---|
| Snakemake | 8.30.0 | `snakemake` | workflow | 8.30.0 |
| MetaBAT2 (incl. jgi_summarize_bam_contig_depths) | 2.18 (bioconda `metabat2-2.18-h38e344b_2`; Roihu lock, 36 packages) | `metabat2` (CSC module 2.15 is older) | binning | 2.17 (h6f16272_1) |
| MaxBin2 | 2.2.7 | `maxbin2` | binning | 2.2.7 |
| metaWRAP-refinement | 1.3.0 (CheckM 1.0.12) | `metawrap` | bin refinement, 50 % / 10 % | 1.3.0 (CheckM 1.0.12) |
| Pyrodigal | 3.7.1 | `pyrodigal` | gene calling | 3.7.1 |
| kegg-pathways-completeness | 1.4.4 (the base pipeline's lock, `envs/csc/kegg_completeness.linux-64.pin.txt`) | `kegg_completeness` | KEGG module completeness of the bins | 1.4.4 |
| AMRFinderPlus | 4.2.7 | `amrfinderplus` | resistance genes | 4.2.7 |
| ABRicate | 1.4.0 | `abricate` | resistance and virulence screens | 1.4.0 |
| KMA | 1.7.1 (bioconda `kma-1.7.1-h118bc1c_0`; Roihu lock, 5 packages) | `kma` | read-based screens (ResFinder and the other KMA databases) | 1.4.15 |
| RGI | 6.0.3 (bioconda pyha8f3691_1; Python 3.7.8, its own DIAMOND 0.8.36, BLAST 2.16.0, Prodigal 2.6.3) | `rgi` = the base pipeline's lock `envs/rgi.linux-64.pin.txt` as it is | CARD screen, CARD 4.0.2 (`rgi load --local`) | 6.0.3, same lock, CARD 4.0.2 |
| geNomad | 1.13.0 (bioconda `genomad-1.13.0-pyhdfd78af_0`; Python 3.12.13 `hd63d673_0_cpython`, MMseqs2 18.8cc5c, Keras 3.11.2, TensorFlow 2.17.0 cpu, aragorn 1.2.41, pyrodigal 3.7.1; Roihu lock, 140 packages), database v1.9. On trial: RAE_8 first; fallback 1.8.1 + v1.7 (`docs/csc/genomad_1.8.1_db_v1.7.patch`) | `genomad` | plasmid and virus labels | 1.8.1 (Python 3.11.9, MMseqs2 14.7e284, Keras 2.15.0), database v1.7 |
| ARGs-OAP | 3.2.4 (bioconda `args_oap-3.2.4-pyhdfd78af_0`; Python 3.14.10, its own DIAMOND 2.1.10, BWA 0.7.19, SAMtools 1.25, BLAST 2.17.0) with its bundled SARG, structure files and ko30 | `args_oap` = the base pipeline's lock `envs/args_oap.linux-64.pin.txt` as it is | read-based ARG screen, SARG | 3.2.4, same lock, same SARG (sha256 checked at setup) |

| VirulenceFinder (CGE) | 3.2.1 (built on Roihu by Anbu on 2026-12-04, `envs/csc/virulencefinder.yaml`, BLAST+ 2.17.0 pinned; exact builds: from the lock, not yet committed; run as `python -m virulencefinder` with `-b` = the environment's blastn), database virulencefinder_db 2.1.0 (tag virulencefinder-3.2.1, commit 065b8d1e, 5,631 sequences in 8 databases) | `virulencefinder` | fifth virulence database, contigs >= 500 bp (identity >= 90 %, coverage >= 60 %, the tool's defaults) | not used (checked on the 23 bats with a BLAST stand-in, `docs/virulencefinder_check/`) |

Differences from the base pipeline among these environments: MetaBAT2 (2.17 -> 2.18), KMA (1.4.15 -> 1.7.1) and
geNomad (1.8.1 -> 1.13.0, database v1.7 -> v1.9). Unchanged: Snakemake, MaxBin2, metaWRAP-refinement, Pyrodigal,
AMRFinderPlus, ABRicate, RGI and ARGs-OAP (ARGs-OAP pinned to 3.2.4 on 2026-12-03 so that its results stay comparable).

## Methods sentence (draft)

Reads were downloaded from the SRA with the SRA Toolkit 3.3.0, quality filtered with fastp 1.3.6, cleared of host
reads with Bowtie2 2.5.4 and SAMtools 1.24, and assembled with MEGAHIT 1.2.9; contigs were labelled with Kraken2
2.17.2 (PlusPF database of 2026-02-26). Contigs were binned with MetaBAT2 2.18, MaxBin2 2.2.7 and CONCOCT 1.1.0, refined with metaWRAP 1.3.0, and
the bins were assessed with CheckM2 1.1.0 and classified with GTDB-Tk 2.7.2 (GTDB release 232). Screens used BLAST+
2.17.0, DIAMOND 2.2.5, Prodigal 2.6.3, Pyrodigal 3.7.1, HMMER 3.4, SeqKit 2.13.0, eggNOG-mapper 2.1.15,
AMRFinderPlus 4.2.7, ABRicate 1.4.0, KMA 1.7.1, RGI 6.0.3 (CARD 4.0.2), geNomad 1.13.0 (database v1.9), ARGs-OAP 3.2.4
and VirulenceFinder 3.2.1 (database 2.1.0; identity >= 90 %, coverage >= 60 %) [version to confirm from the Roihu lock]. The workflow ran with
Snakemake 8.30.0 on CSC's Roihu supercomputer (CSC modules of bio-apps/v202603 and Tykky 0.6.0 environments).
