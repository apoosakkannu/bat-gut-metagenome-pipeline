"""Bacteria reported to cause disease in birds, bats or other vertebrates, as detected in this project.

One row per (sample, taxon) with at least one non-zero evidence route, joined from the Kraken2 read and contig
reports, the Stage 3m binning analysis set (high- and medium-quality bins only), the Stage 3h Campylobacter and
Stage 3n Vibrio ANI results and the Stage 3f virulence routes. The taxon list is
workflow/scripts/host_disease_taxa.py; settings are `host_disease:` in config/config.yaml and the column
meanings and caveats are in docs/host_disease_bacteria_existing.README.md.

An inventory of detections against a literature taxon list, not a diagnosis. Target: `host_disease_bacteria`.
"""

import json
import os

HD = config["host_disease"]
HD_SCRIPT = f"{workflow.basedir}/scripts/host_disease_table.py"
HD_TAXA = f"{workflow.basedir}/scripts/host_disease_taxa.py"
HD_SETTINGS = json.dumps({k: v for k, v in HD.items() if k != "out"}, separators=(",", ":"))


rule host_disease_bacteria:
    """The vertebrate-disease bacteria table."""
    input:
        samples=HD["samples"],
        bins=HD["bins"],
        campylobacter_bins=HD["campylobacter_bins"],
        campylobacter_carriage=HD["campylobacter_carriage"],
        phibase=HD["phibase_meta"],
        taxa=HD_TAXA,
        script=HD_SCRIPT,
    output:
        HD["out"],
    params:
        settings=lambda w: HD_SETTINGS,
        json=f"{RESULTS}/host_disease/settings.json",
    log:
        f"{LOGS}/host_disease/table.log",
    run:
        # The settings carry apostrophes ("Nathusius' bat"), so they go to a file, never through the shell.
        os.makedirs(os.path.dirname(params.json), exist_ok=True)
        with open(params.json, "w") as fh:
            fh.write(params.settings)
        shell("python -I {input.script} {params.json} {output} > {log} 2>&1")
