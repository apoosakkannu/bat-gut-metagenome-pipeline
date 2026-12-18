"""One table of CGE VirulenceFinder hits of one sample (all databases), from the tool's data.json.

usage: python3 -I scripts/csc/virulencefinder_hits.py <out hits.tsv> <run dir>...
Each <run dir> is one run_virulencefinder.sh output (one database). Read: <run dir>/data.json of VirulenceFinder 3.2.1
(format seen on Roihu by Anbu, 2026-12-04; fixtures in scripts/csc/tests/virulencefinder_hits/):
  {"__main__": {"user_input": ..., "run_info": ..., "results": {<species group>: {<database>: {<hit id>: {
      "virulence_gene", "identity", "coverage" (per cent), "HSP_length", "template_length", "contig_name",
      "positions_in_contig" ("start..end"), "accession", "protein_function", ...}}}}}}
A run with no hit: "results" empty or missing, or a database whose value is not a hit dict (e.g. "No hit found").
The contig is the hit's "contig_name" (first word), never cut out of the hit id, so names with colons stay whole.
Columns: contig, start, end, database, species_group (the key under results, e.g. Escherichia coli), gene,
identity_pct, coverage_pct, accession, protein_function, passes_identity90_coverage80 (the Stage 3c main rule of the
other virulence contig screens; the tool's own call is identity >= 90 % and coverage >= 60 %). A run dir without
data.json, or a data.json without the "__main__" block, stops the step. Standard library.
"""
import csv
import json
import os
import re
import sys

COLS = ["contig", "start", "end", "database", "species_group", "gene", "identity_pct", "coverage_pct", "accession",
        "protein_function", "passes_identity90_coverage80"]


def num(x):
    try:
        return float(str(x).strip().rstrip("%"))
    except ValueError:
        return None


def hits_of_run(run):
    """Rows of one run dir (one database) from its data.json; [] for a run with no hit."""
    path = os.path.join(run, "data.json")
    if not os.path.exists(path):
        sys.exit(f"{run}: no data.json (VirulenceFinder did not finish, or its output changed)")
    with open(path) as h:
        d = json.load(h)
    main = d.get("__main__") if isinstance(d, dict) else None
    if not isinstance(main, dict):
        sys.exit(f"{path}: no \"__main__\" block (VirulenceFinder output format changed?)")
    results = main.get("results") or {}
    rows = []
    for group, dbs in (results.items() if isinstance(results, dict) else []):
        for db, hits in (dbs.items() if isinstance(dbs, dict) else []):
            for hit_id, r in (hits.items() if isinstance(hits, dict) else []):
                if not isinstance(r, dict):
                    continue
                pos = re.findall(r"\d+", str(r.get("positions_in_contig", "")))
                contig = str(r.get("contig_name", "")).strip()
                i, c = num(r.get("identity")), num(r.get("coverage"))
                rows.append({"contig": contig.split()[0] if contig else "", "start": pos[0] if pos else "",
                             "end": pos[1] if len(pos) > 1 else "", "database": db, "species_group": group,
                             "gene": r.get("virulence_gene") or hit_id, "identity_pct": i, "coverage_pct": c,
                             "accession": r.get("accession", ""), "protein_function": r.get("protein_function", ""),
                             "passes_identity90_coverage80": int(i is not None and c is not None and i >= 90 and c >= 80)})
    return rows


def main(out, runs):
    rows = [r for run in runs for r in hits_of_run(run)]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["database"], r["gene"], r["contig"], str(r["start"]))):
            w.writerow({k: ("" if r[k] is None else r[k]) for k in COLS})
    os.replace(out + ".part", out)
    print(f"{len(rows)} VirulenceFinder hits from {len(runs)} database runs -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit("usage: virulencefinder_hits.py <out hits.tsv> <run dir>...")
    main(sys.argv[1], sys.argv[2:])
