# Reference proteins of the plant marker gene trees

The protein FASTA of the 40 reference genomes of the plant marker gene trees (patch 10i,
`docs/csc/post/p10i_plant_trees.md`). Downloaded once, by hand, with
`bash scripts/csc/fetch_plant_tree_references.sh --i-approve`; no rule and no job downloads anything.

* `accessions.tsv` — the accessions of `docs/plant_marker_gene_trees/tree_members.tsv` (its `accession` column), with the organism and the
  source list each one comes from.
* `genomes/<accession>/protein.faa` — the proteins as NCBI Datasets served them, unchanged.
* `provenance.tsv` — one row per genome with the protein count, sha256 and size. Patch 10i reads this file and
  stops when it is missing.
* `download.json` — the request, the UTC times, and the zip's sha256 and size.

To refresh the folder, run the script again with `--i-approve --force`.
