"""The candidate and kept contig x family pairs of the virulence family call, as a table.

`virulence_families.py table` counts them and prints them; it writes no table, so the two numbers the text
quotes (22,994 candidates and 1,785 calls) live only in that rule's log, which is git-ignored. This script
replays the same call, unchanged, into a scratch directory and writes the counts out.

Nothing of the virulence family rule is restated or re-implemented here: the command, the inputs and the
settings are handed to this script by the rule, and `results/manuscript/virulence_families.tsv` is not
touched - the replay writes its three tables into the scratch directory and they are discarded.

usage: virulence_family_pair_counts.py <scratch dir> <out tsv> <python> <script> <table args ...>
"""
import csv
import os
import re
import shutil
import subprocess
import sys

LINE = re.compile(r"candidate \(contig, family\) pairs:\s*(\d+)\s+calls:\s*(\d+)")


def main(scratch, out_tsv, python, script, args):
    shutil.rmtree(scratch, ignore_errors=True)
    os.makedirs(scratch, exist_ok=True)
    outputs = [f"{scratch}/virulence_families.tsv", f"{scratch}/virulence_families_by_host_group.tsv",
               f"{scratch}/virulence_families_bin_flags.tsv"]
    cmd = [python, "-I", script, "table"] + list(args) + outputs
    print("+ " + " ".join(cmd), file=sys.stderr)
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    sys.stderr.write(proc.stderr)
    m = None
    for line in proc.stdout.splitlines():
        print(line, file=sys.stderr)
        m = LINE.search(line) or m
    if m is None:
        sys.exit("virulence_family_pair_counts: the replay printed no pair counts")
    candidates, kept = int(m.group(1)), int(m.group(2))
    os.makedirs(os.path.dirname(out_tsv) or ".", exist_ok=True)
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["quantity", "value", "definition"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(dict(quantity="candidate_pairs", value=candidates, definition=(
            "contig x family pairs with at least one accepted hit, before the calling rule")))
        w.writerow(dict(quantity="kept_pairs", value=kept, definition=(
            "contig x family pairs the calling rule keeps: VFDB alone at its identity and coverage floor, "
            "or agreement between at least two of PHI-base, Victors and the E. coli virulence set")))
        w.writerow(dict(quantity="removed_pairs", value=candidates - kept, definition=(
            "candidates the calling rule does not keep")))
    print(f"{out_tsv}: candidates {candidates}, kept {kept}", file=sys.stderr)
    shutil.rmtree(scratch, ignore_errors=True)


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
