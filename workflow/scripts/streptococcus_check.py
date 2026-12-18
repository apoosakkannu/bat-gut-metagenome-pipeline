"""Streptococcus genome check: the six mallard bins called Streptococcus faecavium and the blackbird
Streptococcus pasteurianus bin SRR31861030__bin.2, against the pinned reference panel of
config/streptococcus_references.tsv.

The check is the Escherichia, Campylobacter, Vibrio and Bartonella method with a Streptococcus
bovis-complex panel, and no step of it is written a second time here. Every subcommand is the one
already written:

  refs, ani, tips                   workflow/scripts/vibrio_check.py
  bins, genomes                     workflow/scripts/campylobacter_check.py (via vibrio_check)
  proteins, core, supermatrix       workflow/scripts/escherichia_pathotype.py (via campylobacter_check)

What is specific to this check lives in config, not in code: the panel and its group counts, the
target bins with the GTDB genus each is taken for, the seed genome and how the tree is rooted.

Run it through the rules, not directly: workflow/rules/streptococcus_check.smk, target
`streptococcus_check`.
"""

import pathlib
import sys

# Same sibling-import note as vibrio_check.py: the rules run this under `python -I`, which drops the
# script's own directory from sys.path, so that one directory is put back. It is this repository's own
# workflow/scripts, never a data or download directory.
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import vibrio_check as vck  # noqa: E402

# Every subcommand is reused unchanged, so a change to the method lands in every check at the same time.
COMMANDS = dict(vck.COMMANDS)

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        sys.exit(f"usage: {sys.argv[0]} {{{'|'.join(COMMANDS)}}} ...")
    COMMANDS[sys.argv[1]](*sys.argv[2:])
