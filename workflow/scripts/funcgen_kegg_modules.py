"""KEGG module completeness per bin (funcgen): each bin's distinct eggNOG KOs, scored by kegg-pathways-completeness
in per-contig mode with the bin id (`<run>__<bin>`) as the contig name; bins are split into <threads> shards scored
in parallel (~6 s per bin per process).
Outputs: <bin_kos.tsv> (bin_id, ko, genes) and <module_completeness.tsv> (bin_id, module, completeness, name, class,
matching and missing KOs; only modules with at least one matching KO, as the tool writes them).
usage: python -I funcgen_kegg_modules.py <bin_kos.tsv> <module_completeness.tsv> <work dir> <threads> <eggnog annotations>
"""
import collections
import csv
import os
import shutil
import subprocess
import sys

kos_out, modules_out, work, threads, annotations = sys.argv[1:]
threads = int(threads)
counts = collections.defaultdict(collections.Counter)
for path in [annotations]:
    with open(path) as h:
        header = None
        for line in h:
            if line.startswith("##"):
                continue
            row = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = row
                continue
            rec = dict(zip(header, row))
            run, bin_name, _ = rec["#query"].split("__", 2)
            kos = rec.get("KEGG_ko", "-")
            if kos in ("", "-"):
                continue
            for ko in sorted({k.removeprefix("ko:") for k in kos.split(",")}):
                counts[f"{run}__{bin_name}"][ko] += 1

with open(kos_out, "w") as h:
    h.write("bin_id\tko\tgenes\n")
    for b in sorted(counts):
        for ko, n in sorted(counts[b].items()):
            h.write(f"{b}\t{ko}\t{n}\n")

shutil.rmtree(work, ignore_errors=True)
os.makedirs(work)
order = sorted(counts)
shards = [order[i::threads] for i in range(threads)]
procs = []
for i, shard in enumerate(shards):
    if not shard:
        continue
    with open(f"{work}/bins_kos.{i}.tsv", "w") as h:
        for b in shard:
            h.write("\t".join([b, *sorted(counts[b])]) + "\n")
    procs.append((i, subprocess.Popen(["give_completeness", "-i", f"{work}/bins_kos.{i}.tsv", "-m", "-o",
                                       f"{work}/out{i}"])))
for i, p in procs:
    if p.wait() != 0:
        sys.exit(f"give_completeness shard {i} failed")
rows = []
for i, _ in procs:
    with open(f"{work}/out{i}/summary.kegg_contigs.tsv") as h:
        rows += list(csv.DictReader(h, delimiter="\t"))
rows.sort(key=lambda r: (r["contig"], r["module_accession"]))
with open(modules_out, "w") as out:
    out.write("bin_id\tmodule\tcompleteness\tmodule_name\tmodule_class\tmatching_ko\tmissing_ko\n")
    for r in rows:
        out.write("\t".join([r["contig"], r["module_accession"], r["completeness"], r["pathway_name"],
                             r["pathway_class"], r["matching_ko"], r["missing_ko"]]) + "\n")
n = len(rows)
shutil.rmtree(work)
print(f"{len(counts)} bins with KOs, {n} bin x module rows", file=sys.stderr)
