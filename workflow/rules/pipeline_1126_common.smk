"""Shared loader for the rules added by the commit `pipeline: pathogen taxa, set-B tables, level comparison and S3f`.

Those rules were asked for as new files only, so their settings live in config/pipeline_1126.yaml instead of
config/config.yaml. This module reads that file once and exposes it as `P1126`. When the blocks are later moved
into config/config.yaml (see docs/pipeline_1126/proposals/snakefile_config_manifest.md), the only change needed
here is to read `config` instead of the file.
"""

import os

P1126_FILE = f"{workflow.basedir}/../config/pipeline_1126.yaml"
with open(P1126_FILE) as _fh:
    P1126 = yaml.safe_load(_fh)

# The single contig-rules definition of config/config.yaml, not a second copy.
P1126_CONTIG_RULES = config["contig_rules"]

P1126_SUP = f"{workflow.basedir}/../supplement"
P1126_DOCS = f"{workflow.basedir}/../docs"


def p1126_settings(block, **extra):
    """The named block as a compact JSON string, with `extra` merged over it."""
    return json.dumps({**P1126[block], **extra}, separators=(",", ":"))


def p1126_settings_file(path, text):
    """Settings go to a file, as in the supplement rules, so no quoting of the shell line is needed."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    return path
