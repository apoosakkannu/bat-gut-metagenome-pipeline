# VirulenceFinder database check on the 23 public bats

Read-only check requested by Anbu on 2026-12-04 for the second bat paper. Nothing was downloaded, no job
was started on CSC, and `results/public_bats_all` (the running batch A) was neither read nor written.
Everything here comes from files that were already on the workstation.

## Item 1 - is VirulenceFinder available?

**The CGE VirulenceFinder tool is not installed on this workstation.** No `virulencefinder` executable is on
any PATH, and none of the 89 conda environments on the machine contains a `virulencefinder`, `cgecore` or
`cgelib` package. What does exist here is:

| What | Where | What it is |
|---|---|---|
| VirulenceFinder **database** | `bench/run/vfdb_cge` | A git clone of `bitbucket.org/genomicepidemiology/virulencefinder_db`, checked out at tag `virulencefinder-3.2.1`, database `VERSION` 2.1.0, last commit 065b8d1 of 2026-06-18. 8 FASTA files, 5,631 sequences: `virulence_ecoli` 4,942, `stx` 160, `virulence_ent` 104, `listeria` 92, `virulence_entfm_entls` 70, `s.aureus_toxin` 209, `s.aureus_exoenzyme` 35, `s.aureus_hostimm` 19. |
| The same data, repackaged | `db/abricate/ecoli_vf/sequences` (2,701 sequences) | abricate's `ecoli_vf` database **is** the CGE VirulenceFinder *E. coli* database repackaged for abricate. This is the pipeline's "E. coli set" in `config/config.yaml: virulence.sequence_databases.ecoli_vf`. It is an older and smaller snapshot than the clone above (2,701 vs 4,942 sequences). |
| KMA and BLAST+ | Tykky/conda environments of this project | VirulenceFinder's two possible aligners are both present (KMA 1.4.15/1.7.1, BLAST+ 2.17.0). |

**CSC.** `virulencefinder` is not in `config/csc/tool_modules.tsv` nor in `docs/csc/methods_software.md`, i.e.
it is not among the `bio-apps/v202603` modules Anbu confirmed on Roihu on 2026-12-03. This check could not
query Roihu's module system (no CSC job was started); the authoritative test is
`module spider virulencefinder` on Roihu.

**Where it would come from, and the licence.** Tool: `bitbucket.org/genomicepidemiology/virulencefinder`,
also packaged on Bioconda as `virulencefinder`. Database: `bitbucket.org/genomicepidemiology/virulencefinder_db`
(already cloned here). The database repository **carries no licence file at all** - verified in the working
tree and in the full git history of the clone, so there is nothing on disk stating its terms. The CGE tools
are generally released under the Apache License 2.0, but that could not be verified from this workstation
(no web access in this run) and the database terms are a separate question from the tool's. **Confirm both
with CGE before the paper uses the tool or redistributes the database.** Nothing was downloaded for this
check.

## Item 2 - what was actually run

The tool is not installed, so running "VirulenceFinder with its default settings" was not possible without
installing it, which would have meant downloading. Instead the **VirulenceFinder database that is already on
disk** was screened with BLAST+ 2.17.0 using VirulenceFinder's default calling thresholds:

- a hit is called at **>= 90 % nucleotide identity** over **>= 60 % of the database sequence**
  (VirulenceFinder's default identity and coverage); multiple HSPs are merged on the database sequence
  before the coverage is taken;
- `blastn -perc_identity 90 -evalue 1e-20`, all 8 database files searched together.

**This is not the CGE tool.** VirulenceFinder itself calls through KMA (reads) or its own BLAST wrapper
(assemblies) and reports a best allele per gene with its own tie-breaking, so individual allele labels and
borderline calls may differ from what the tool would print. Gene-level presence/absence at 90 %/60 % should
be close. Treat the tables as "the VirulenceFinder database screened at VirulenceFinder's thresholds", and
re-run the real tool before anything goes in the manuscript.

**Scope.** Exactly what was asked:

- **Contigs**: set B of each of the 23 bats - contigs of **>= 500 bp** whose Kraken2 domain is **bacteria or
  unclassified**, the same definition the plant marker screens use (`plant_association_markers.public_domains`
  plus `contig_domain_common.report_lineage` on each sample's own Kraken2 report). 13,708,890 contigs,
  15.81 Gbp over the 23 bats; per sample in `set_b_sizes.tsv`.
- **Bins**: all 245 metaWRAP refined bins of the 23 bats (`results/public_bats/<sample>/bins/refined_bins/*.fa`),
  searched separately so that bin membership is exact.

## Item 3 - results

**Per bat**: `per_bat_table.tsv` (one row per bat: diet, host species, number of genes, number of genes new
against the four reference databases, bins, bins with hits, and the gene list) and `genes_by_bat.tsv` (one
row per bat and gene, with best identity, best database coverage and an example contig).

Of the 23 bats, **18 carry at least one call** and 5 carry none (DL2202, KM1902, SZ2201, SZ2202, SZ2203);
seven more have exactly one gene. The totals are driven by a handful of animals:
F_200659 (nectarivorous *Eonycteris spelaea*) 122 genes, F_203146 57, F_1 56, F_2914 36, DL2205 34.
185 distinct genes were called in all: 164 from `virulence_ecoli`, 20 from `virulence_ent`, 1 from
`s.aureus_toxin`. Nothing was called from `stx`, `listeria`, `virulence_entfm_entls`, `s.aureus_exoenzyme` or
`s.aureus_hostimm`.

**What the other four databases do not have**: `gene_novelty.tsv`. Each called database sequence was searched
back against VFDB, Victors and the E. coli set (`blastn`, >= 90 % identity over >= 60 % of the VirulenceFinder
sequence) and against PHI-base (`blastx` against `phi-base_v4-19_2026-03-01.fas`, >= 80 % amino-acid identity
over >= 60 % of the sequence). A gene counts as new only when **none** of its called sequences has a match in
**any** of the four.

- **32 of the 185 genes are new by sequence**: 26 from `virulence_ecoli` - `anr`, `ccI`, `cdt-IB`, `clpK1`,
  `clpK2`, `colE2`, `colE2-like`, `colE4`, `colE5`, `colE6`, `colE7`, `colE8`, `colE9`, `dhaK`, `faeH2`,
  `gad`, `lys`, `mchC`, `shiA`, `shiB`, `terC`, `yehA`, `yehB`, `yehC`, `yehD`, `yfcV` - and 6 from
  `virulence_ent`: `ElrA`, `cCF10`, `cOB1`, `cad`, `camE`, `tpx`.
- 69 of the 185 are in all four; 26 are in the E. coli set only, which is expected because that set is the
  same CGE source.
- A name-level comparison is also in the file (`*_name` columns, 118 gene names absent from all four
  vocabularies). It overstates novelty, because the databases disagree on naming - prefer `new_by_sequence`.
- Caveat worth keeping: the pipeline's own VFDB/Victors/E. coli-set/PHI-base screens (Stage 3f) have
  **never been run on these 23 public bats** - `results/stage3f_virulence/runs` holds only the 62 runs of the
  base pipeline. So this is a comparison of **databases**, not of screen results. A result-level
  comparison needs the Stage 3f screens on the 23 bats first.

**Per diet group**: `counts_by_diet.tsv`.

| diet | bats | bats with hits | distinct genes | new vs the four | bins | bins with hits |
|---|---|---|---|---|---|---|
| frugivory | 12 | 8 | 80 | 28 | 83 | 3 |
| insectivory | 10 | 9 | 81 | 19 | 156 | 9 |
| nectarivory | 1 | 1 | 122 | 19 | 6 | 2 |

Nectarivory is a single animal (F_200659), so its column is one bat, not a group.

**Per host species**: `counts_by_species.tsv`, 11 species. The three *Cynopterus sphinx* bats have no calls at
all; *Rousettus leschenaultii* (6 bats) has 77 genes and *Eonycteris spelaea* (1 bat) 122.

**Bins**: `genes_by_bin.tsv` (one row per bin, contig and gene) and `bins_with_hits.tsv` (one row per bin).
**14 of the 245 bins carry hits**, in 9 of the 23 bats. 11 of the 14 are in the analysis set; three are
low-quality bins outside it (F_202789__bin.12, RAE_6__bin.6, RAE_6__bin.7). The carriers are the expected
taxa: *Enterococcus faecalis* (3 bins, 10-20 genes), *Escherichia albertii* and *E. coli* (F_200659, 12 and 5
genes), *Yokenella regensburgei* (3 bins, 1 gene each), *Enterobacter*, *Citrobacter_A*, *Apibacter*,
*Pseudomonas_E* and *Rahnella*.

## Reproducing

`scripts/` holds exactly what was run, in order: `run_contigs.sh` (set B contigs of each bat, streamed by
`setb.py`, into blastn), `run_bins.sh` (all 245 bins), `analyse.py` (the 90 %/60 % call and the per-bat and
per-bin tables), `novelty.py` (the four-database comparison) and `counts.py` (diet, species and bin counts).
The combined BLAST database was built from the 8 `.fsa` files of `bench/run/vfdb_cge` with the file name as a
`<file>|<header>` prefix; md5 of the combined FASTA `58c0855fbf4a862ef40c4ca40858df17`. The run used the
project's own BLAST+ 2.17.0 (`WORKDIR/birds-bat-s3a-1117/envs/blast`), 6 threads at `nice 19`, about
50 minutes for the contigs and 4 minutes for the bins. Work directory `WORKDIR/vfcheck-1204`.
