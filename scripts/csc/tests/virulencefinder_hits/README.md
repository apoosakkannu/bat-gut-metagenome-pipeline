# Fixtures for scripts/csc/virulencefinder_hits.py (test: scripts/csc/tests/test_virulencefinder_hits.sh)

- `one_hit/virulence_ecoli/data.json`: the real data.json of VirulenceFinder 3.2.1 (database virulencefinder_db 2.1.0),
  run by Anbu on a Roihu login node on 2026-12-04 on the first entry of virulence_ecoli.fsa (AslA, 1,656 bp), copied
  from the Slack message (one line). `results_tab.tsv` beside it: the same run's table, rebuilt from the header and row
  in that message (tab separated, Protein function empty); not a byte copy of the file.
- Made from that real file (not seen from the tool): `no_hit_empty` ("results": {}), `no_hit_missing` (no "results"
  key), `no_hit_string` (a database whose value is the text "No hit found", as older VirulenceFinder versions wrote),
  `colon_contig` (contig_name "k141_7:x:2 flag=1 multi=2.0", positions 1501..3156, hit id to match) and `no_json`
  (a run folder without data.json: the step must stop).
