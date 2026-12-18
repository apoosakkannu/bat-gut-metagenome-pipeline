# Kraken2 of the screen contigs from the sample job (optional, 2026-12-07)

The screens job ran Kraken2 PlusPF a second time on the contigs >= 500 bp (`public_bat_assembly_kraken2`, ~19 min per
sample, and the reason the screens job needs 128 GiB). On RAE_8 (CSC) all 80,237 contigs got the same taxon as in the
sample job's run on all contigs. Kraken2 classifies each sequence on its own, so with the same database and confidence
(0.0 in both rules) the line of a contig does not depend on the other contigs in the file.

With `SCREENS_KRAKEN2=sample` in `config/csc/route.env`, `run_screens.sh` sets `public_bat_screens.kraken2_from_sample`
and rule `public_bat_screen_kraken2` (`workflow/rules/public_bat_screens.smk`) replaces `public_bat_assembly_kraken2`:
`scripts/csc/kraken2_subset.py` keeps the sample job's lines (`samples/<s>/kraken2/contigs.tsv.gz`) of the screen
contigs and writes `stage3c_assembly/runs/<s>/kraken2/contigs.tsv.gz` (with the `--use-names` name column) and
`report.txt` (the sample report's tree with these contigs' counts). `submit_screens.sh` then asks for
`SCREENS_MEM_SAMPLE_K2` GiB (48 by default; set it from the RAE_8 screens job's peak without the Kraken2 step).
The default stays `rerun` (as tested on RAE_8). The rule stops if `public_bats.kraken2_confidence` is not 0.0.

## Check on the workstation (RAE_8, Standard-16, Kraken2 2.1.3)

- Input: the first run's `results/public_bats/RAE_8/kraken2/` (Kraken2 on all 191,092 contigs, `--confidence 0.0`).
- Reference: `kraken2 --use-names --report` on the 80,273 contigs >= 500 bp, as `assembly_kraken2` runs it.
- `contigs.tsv`: identical, byte for byte (80,273 lines, 71,120 classified).
- `report.txt`: the same 3,054 lines (taxa, clade and direct counts, percentages, ranks, indentation) and the same tree;
  only the order of siblings with equal counts differs (Kraken2 sorts children by count and leaves ties in no fixed
  order). The readers (`contig_domain_common.report_lineage`, the post steps) read the tree, not the line order.
- Time: 10 s, 30 MB, instead of a Kraken2 run with the 103.4 GiB PlusPF hash.
