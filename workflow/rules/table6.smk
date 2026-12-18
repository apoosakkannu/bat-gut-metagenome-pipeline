"""Table 6 of the manuscript, target `table6`.

The Stage 3f host lens by host group, the 60 animals only: the human, animal and plant lens shares among the
diagnostic PHI-base contig hits, the distinct diagnostic genes at contig and at bin level, and how many bins are
flagged for each lens. Bacteria-only contig filter throughout, and the analysis-set bins (high and medium quality).
Built from the host-lens tables of `results/stage3f_virulence_lens` only (target `virulence_lens`); no hit is
re-called. Written next to the Table 1 outputs.

Each lens reads the diagnostic filter the config gives it (`virulence_lens.lens_filter`, passed to the script, so
the table follows the config rather than a second copy of it): `plant` the `all` filter, `human` and `animal` the
`commensal` one. The three shares therefore rest on two different denominators and do not sum to 100 %; the column
headers name each lens's filter. `results/stage3f_virulence_lens/README.md` says why one reference set cannot serve
all three lenses, and that a lens label describes the PHI-base reference entry, not the sample.
"""

import json

T6_LENS_FILTER = json.dumps(config["virulence_lens"]["lens_filter"], separators=(",", ":"))


rule table6:
    """table6_host_lens.tsv (make_table6.py)."""
    input:
        # Paths, not rules.<rule>.output, so `--allowed-rules table6` builds from the existing lens tables.
        groups=f"{VLW}/virulence_lens_by_host_group.tsv",
        samples=f"{VLW}/virulence_lens_by_sample.tsv",
        bins=f"{VLW}/virulence_lens_by_bin.tsv",
        contigs=f"{VLW}/virulence_lens_contigs.tsv",
        script=f"{workflow.basedir}/scripts/make_table6.py",
    output:
        table=f"{T1F1_DIR}/table6_host_lens.tsv",
    params:
        lens_filter=T6_LENS_FILTER,
    log:
        f"{LOGS}/manuscript/table6.log",
    benchmark:
        f"{LOGS}/manuscript/table6.benchmark.tsv"
    shell:
        "python -I {input.script} {input.groups} {input.samples} {input.bins} {input.contigs} "
        "'{params.lens_filter}' {output.table} > {log} 2>&1"
