# Public bat BioProjects: title, submitter, release date, publication

`bioprojects.tsv` gives one row per BioProject of `public_bats` (looked up 2026-11-27/28). S11a joins it on `project`.

- `study_title`: BioProject title (`ProjectDescr/Title`, NCBI BioProject).
- `submitter`: owner organisation of the BioProject submission; a participant organisation is added in brackets.
  SRA `CenterName` agrees for all three.
- `release_date`: NCBI SRA public release date (`ReleaseDate` in SRA RunInfo) of the project's runs; all runs of
  a project share it. `bioproject_registered` is the BioProject submission date and `ena_first_public` the ENA
  mirror date of the study, kept for reference.
- `linked_publication`: PMID and DOI of the article that reports the data. None of the three BioProject or SRA
  records links a publication (NCBI elink bioproject->pubmed and sra->pubmed both empty); `linked_publication_basis`
  states how each article was matched instead.

Raw records in `bioproject_records/`: `<project>_bioproject.xml` (efetch db=bioproject), `<project>_sra_runinfo.tsv`
(SRA RunInfo, selected columns), `<project>_ena_study.tsv` (ENA portal study search) and `<project>_ena_xref.tsv`
(ENA cross-reference service; empty for PRJNA1185808).
