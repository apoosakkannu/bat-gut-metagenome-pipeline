"""ANIb (Goris et al. 2007) of one bin against one reference genome.

The query is cut into non-overlapping fragments of `--fragment` bp and searched against the reference with
blastn; a fragment counts when it aligns over at least 70 % of its length at at least 30 % identity. ANI is the
mean identity of the counted fragments, the aligned fraction their share of all fragments.

usage: campylobacter_anib.py <query.fa> <reference.fna> <blastn> <tmpdir> [--fragment N]
prints: ani <tab> aligned_fraction <tab> fragments
"""

import os
import subprocess
import sys

query, reference, blastn, tmp = sys.argv[1:5]
fragment = int(sys.argv[sys.argv.index("--fragment") + 1]) if "--fragment" in sys.argv else 1020
os.makedirs(tmp, exist_ok=True)

seqs, name = {}, None
for line in open(query):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:].split()[0]
        seqs[name] = []
    elif name:
        seqs[name].append(line)

frags = os.path.join(tmp, "frags.fa")
n = 0
with open(frags, "w") as out:
    for key, value in seqs.items():
        s = "".join(value)
        for i in range(0, len(s) - (fragment - 1), fragment):
            out.write(f">{key}_{i}\n{s[i:i + fragment]}\n")
            n += 1

hits = subprocess.run(
    [blastn, "-query", frags, "-subject", reference, "-task", "blastn", "-xdrop_gap_final", "150",
     "-penalty", "-1", "-reward", "1", "-dust", "no", "-max_target_seqs", "1", "-max_hsps", "1",
     "-outfmt", "6 qseqid pident length gaps"],
    capture_output=True, text=True, check=True).stdout

best = {}
for line in hits.splitlines():
    f = line.split("\t")
    if f[0] not in best:
        best[f[0]] = (float(f[1]), int(f[2]) - int(f[3]))
ok = [pident for pident, aligned in best.values() if pident >= 30 and aligned >= 0.7 * fragment]
print(f"{sum(ok) / len(ok):.3f}\t{len(ok) / n:.4f}\t{n}" if ok else f"NA\t0\t{n}")
