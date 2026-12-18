"""Bartonella genome check: the two Bartonellaceae bins of the Nathusius bats, SRR31860991__bin.20
(GTDB `Bartonella_B`) and SRR31860986__bin.6 (GTDB `Bartonella_A`), against the pinned reference panel
of config/bartonella_references.tsv.

The check is the Escherichia, Campylobacter and Vibrio method with a Bartonella panel, and no step of
it is written a second time here. The Vibrio check already generalised the three parts that are not
genome-agnostic - reading a panel file that carries its own pinned md5/sha256/byte count per assembly,
the bin x panel ANI table that keeps screened-out pairs as rows, and the tip summary that roots the
FastTree tree on a named outgroup group before reading the placement - and none of those three is
Vibrio-specific in anything but its docstrings. So this module is the Bartonella entry point and the
subcommands are the ones already written:

  refs, ani, tips                   workflow/scripts/vibrio_check.py
  bins, genomes                     workflow/scripts/campylobacter_check.py (via vibrio_check)
  proteins, core, supermatrix       workflow/scripts/escherichia_pathotype.py (via campylobacter_check)

What is specific to this check lives in config, not in code: the panel and its group counts, the two
target bins with the GTDB genus each is taken for, the seed genome (Bartonella henselae Houston-1) and
`outgroup_group: outgroup_rhizobiaceae`, which is the group the tree is rooted on. The Rhizobiaceae arm
is in the panel for exactly that: it sits outside Bartonellaceae, so rooting on it is what makes the
split between the Bartonella_A and Bartonella_B lineages readable rather than an artefact of FastTree's
arbitrary trifurcation.

Run it through the rules, not directly: workflow/rules/bartonella_check.smk, target `bartonella_check`.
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
