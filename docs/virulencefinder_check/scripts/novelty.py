"""Which called VirulenceFinder genes have no counterpart in VFDB, Victors, the E. coli set or PHI-base."""
import collections, csv, glob, sys

W = "WORKDIR/vfcheck-1204"
exec(open(f"{W}/analyse.py").read().split("def main()")[0])

NUC = {"vfdb": 90.0, "victors": 90.0, "ecoli_vf": 90.0}
PHI_ID = 80.0
MIN_Q_COV = 60.0


def covered(path, min_id):
    """subject sequence of VirulenceFinder -> best query coverage % at >= min_id."""
    byq = collections.defaultdict(list)
    for r in read_hits(path):
        if r["pident"] >= min_id:
            byq[(r["qseqid"], r["sseqid"])].append(r)
    best = {}
    for (q, s), rs in byq.items():
        cov = 100.0 * merge([(r["qstart"], r["qend"]) for r in rs]) / rs[0]["qlen"]
        if cov > best.get(q, (0.0, ""))[0]:
            best[q] = (cov, s)
    return best


ref = {db: covered(f"{W}/work/cmp_{db}.tsv", mi) for db, mi in NUC.items()}
ref["phibase"] = covered(f"{W}/work/cmp_phibase.tsv", PHI_ID)

called = collections.defaultdict(set)   # (db, gene) -> subjects
for p in glob.glob(f"{W}/work/*.blast.tsv"):
    if p.endswith("bins.blast.tsv"):
        continue
    for c in call(read_hits(p)):
        called[gene_of(c["subject"])].add(c["subject"])

names = {db: {n.casefold() for n in open(f"{W}/vocab/{f}.names").read().split("\n") if n}
         for db, f in (("vfdb", "vfdb"), ("victors", "victors"), ("ecoli_vf", "ecoli_vf"),
                       ("phibase", "phibase_fasta"))}

rows = []
for (vdb, gene), subs in sorted(called.items()):
    row = {"database": vdb, "gene": gene, "db_sequences_called": len(subs)}
    seq_hit = []
    for db in ("vfdb", "victors", "ecoli_vf", "phibase"):
        best = max((ref[db].get(s, (0.0, ""))[0] for s in subs), default=0.0)
        row[f"{db}_best_seq_cover"] = f"{best:.1f}"
        if best >= MIN_Q_COV:
            seq_hit.append(db)
        row[f"{db}_name"] = "yes" if gene.casefold() in names[db] else "no"
    row["found_in_sequence"] = ";".join(seq_hit) if seq_hit else "none"
    row["new_by_sequence"] = "yes" if not seq_hit else "no"
    row["new_by_name"] = "yes" if all(row[f"{db}_name"] == "no" for db in names) else "no"
    rows.append(row)

with open(f"{W}/out/gene_novelty.tsv", "w", newline="") as fh:
    wtr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    wtr.writeheader()
    wtr.writerows(rows)
print("genes", len(rows),
      "new_by_sequence", sum(r["new_by_sequence"] == "yes" for r in rows),
      "new_by_name", sum(r["new_by_name"] == "yes" for r in rows))
