"""Join a KMA .res and .mapstat (-ef) into one table per run and read set.
Called by kma_hits. `gene` is the template name up to the first `_<number>_`
(ResFinder names are <gene>_<variant>_<accession>). `pass` is 1 when template
identity >= min_identity and template coverage >= min_coverage. `depth` is
KMA's depth (aligned bases / template length), i.e. gene copies.
`read_count` and `fragment_count` are reads and pairs in the final alignment
(mapstat readCountAln / fragmentCountAln); `candidate_read_count` is mapstat
readCount, reads that only shared k-mers with the template (host reads
included), kept for reference.
"""

import csv
import sys

sys.path.insert(0, "workflow/scripts")
from reference_common import Log  # noqa: E402
from sample_path_common import gene_of  # noqa: E402

COLUMNS = ["run_accession", "reads", "template", "gene", "template_length", "template_identity",
           "template_coverage", "depth", "read_count", "fragment_count", "candidate_read_count", "pass"]

log = Log(snakemake.log[0])


res = {}
with open(snakemake.input.res) as handle:
    header = handle.readline().lstrip("#").rstrip("\n").split("\t")
    header = [h.strip() for h in header]
    for line in handle:
        values = [v.strip() for v in line.rstrip("\n").split("\t")]
        row = dict(zip(header, values))
        res[row["Template"]] = row

mapstat = {}
with open(snakemake.input.mapstat) as handle:
    header = None
    for line in handle:
        if line.startswith("# refSequence"):
            header = line[2:].rstrip("\n").split("\t")
            continue
        if line.startswith("#") or not line.strip():
            continue
        values = line.rstrip("\n").split("\t")
        row = dict(zip(header, values))
        mapstat[row["refSequence"].strip()] = row
if header is None:
    sys.exit(f"{snakemake.input.mapstat}: no '# refSequence' header (run kma with -ef)")

missing = sorted(set(res) - set(mapstat))
if missing:
    sys.exit(f"templates in .res but not in .mapstat: {missing[:5]}")

min_id, min_cov = snakemake.params.min_identity, snakemake.params.min_coverage
with open(snakemake.output.hits, "w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    passed = 0
    for template in sorted(res):
        r, m = res[template], mapstat[template]
        identity, coverage = float(r["Template_Identity"]), float(r["Template_Coverage"])
        ok = identity >= min_id and coverage >= min_cov
        passed += ok
        writer.writerow([snakemake.wildcards.run, snakemake.wildcards.reads, template, gene_of(template),
                         r["Template_length"], identity, coverage, r["Depth"], m["readCountAln"],
                         m["fragmentCountAln"], m["readCount"], int(ok)])
log(f"{len(res)} templates reported by KMA, {passed} pass identity >= {min_id} and coverage >= {min_cov}")
