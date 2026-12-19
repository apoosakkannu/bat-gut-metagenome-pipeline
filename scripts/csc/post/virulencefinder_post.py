"""CGE VirulenceFinder (the fifth virulence database, screens job) in the set-level virulence tables, beside the first
manuscript's four. The first manuscript's lens and family rules are not changed; VirulenceFinder is added with the
same two rules as far as they reach a database those rules never named:

  lens <stage3f dir> <runs file> <sheet> <binning dir> <contig labels> <species lens tsv> <out dir>
      the host lens of a reference = the lens of its source species (virulence_lens.py for VFDB / Victors / E. coli
      set); for VirulenceFinder the source species is its database's species group (vf_species: S. aureus ->
      Staphylococcus aureus). Hits: passes_identity90_coverage80 = 1 (the lens's blastn contig rule, identity >= 90 %
      and >= 80 % of the reference). No minimum reference length (virulence_lens.min_reference_length lists no
      VirulenceFinder value). Per sample, host group, bin and contig, every contig and bacteria-only contigs
      (contig_domain labels) side by side:
        virulencefinder_lens_by_sample.tsv, virulencefinder_lens_by_host_group.tsv, virulencefinder_lens_by_bin.tsv,
        virulencefinder_lens_contigs.tsv
  families <families references.faa> <clusters.tsv> <virulencefinder db dir> <stage3f dir> <runs file> <sheet>
           <contig labels> <diamond> <threads> <out dir>
      VirulenceFinder references (translated in frame 1, virulence_families.translate) placed into the first
      manuscript's families: DIAMOND blastp against the family references at the family cut-offs (identity >= 80 %,
      >= 80 % of the VirulenceFinder protein covered: virulence_families cluster --approx-id / --member-cover), best
      hit's family. The families themselves (cluster of the four databases) and their calling rule are unchanged; a
      VirulenceFinder hit is reported per family, not counted towards the call:
        virulencefinder_reference_families.tsv, virulencefinder_families.tsv (per family and host group: genes,
        samples, contigs, bacteria-only contigs)
"""
import csv
import glob
import os
import subprocess
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "workflow", "scripts"))
sys.path.insert(0, HERE)
from contig_domain_common import excluded_contigs  # noqa: E402
from virulence_lens_common import species_lens  # noqa: E402
from species_lens_review import vf_species  # noqa: E402  (scripts/csc/post, same folder as this file)

csv.field_size_limit(10**9)
LENSES = ("human", "animal", "plant", "shared", "generic", "not_bacterial", "unknown")


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


def hits_of(s3f, run):
    path = f"{s3f}/runs/{run}/virulencefinder/hits.tsv"
    return [r for r in rd(path) if r["passes_identity90_coverage80"] == "1"] if os.path.exists(path) else None


def setup(runs_file, sheet, labels):
    runs = [line.strip() for line in open(runs_file) if line.strip()]
    meta = {r["run_accession"]: r for r in rd(sheet)}
    drop = excluded_contigs(labels)
    return runs, meta, drop


def lens(s3f, runs_file, sheet, binw, labels, table, out):
    runs, meta, drop = setup(runs_file, sheet, labels)
    sp_lens = species_lens(table)
    bin_of = {}
    for fa in glob.glob(f"{binw}/runs/*/refined_bins/*.fa"):
        run, b = fa.split("/")[-3], os.path.basename(fa)[:-3]
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = b
    os.makedirs(out, exist_ok=True)
    per = {layer: defaultdict(lambda: defaultdict(set)) for layer in ("", "_bacteria_only")}
    contigs, missing_runs = [], []
    for run in runs:
        hs = hits_of(s3f, run)
        if hs is None:
            missing_runs.append(run)
            continue
        for h in hs:
            labs = {sp_lens.get(s.lower(), "unknown") for s in vf_species(h["species_group"])}
            lab = labs.pop() if len(labs) == 1 else "shared"
            b = bin_of.get((run, h["contig"]), "")
            kept = h["contig"] not in drop.get(run, ())
            contigs.append({"run_accession": run, "sample_id": meta[run]["sample_id"], "host_group": meta[run]["host"],
                            "contig": h["contig"], "bin": b, "gene": h["gene"], "species_group": h["species_group"],
                            "database": h["database"], "lens": lab, "identity_pct": h["identity_pct"],
                            "coverage_pct": h["coverage_pct"], "bacteria_only": int(kept)})
            for layer in ("", "_bacteria_only") if kept else ("",):
                for key in (("sample", run), ("bin", (run, b)) if b else None, ("group", meta[run]["host"])):
                    if key:
                        per[layer][key][f"{lab}_genes"].add(h["gene"])
                        per[layer][key][f"{lab}_hits"].add((run, h["contig"], h["gene"]))
                        per[layer][key]["genes"].add(h["gene"])
    cols = [f"{lab}_{k}" for lab in LENSES for k in ("hits", "genes")] + ["genes", "gene_list"]

    def counts(kind, key):
        row = {}
        for layer in ("", "_bacteria_only"):
            d = per[layer].get((kind, key), {})
            for lab in LENSES:
                row[f"{lab}_hits{layer}"] = len(d.get(f"{lab}_hits", ()))
                row[f"{lab}_genes{layer}"] = len(d.get(f"{lab}_genes", ()))
            row[f"genes{layer}"] = len(d.get("genes", ()))
            row[f"gene_list{layer}"] = j(d.get("genes", ()))
        return row
    lcols = [c + layer for c in cols for layer in ("", "_bacteria_only")]
    write(f"{out}/virulencefinder_lens_by_sample.tsv", ["run_accession", "sample_id", "host_group"] + lcols,
          [{"run_accession": r, "sample_id": meta[r]["sample_id"], "host_group": meta[r]["host"], **counts("sample", r)}
           for r in runs if r not in missing_runs])
    groups = sorted({meta[r]["host"] for r in runs})
    write(f"{out}/virulencefinder_lens_by_host_group.tsv", ["host_group", "samples"] + lcols,
          [{"host_group": g, "samples": sum(1 for r in runs if meta[r]["host"] == g and r not in missing_runs),
            **counts("group", g)} for g in groups])
    bkeys = sorted({k[1] for layer in per.values() for k in layer if k[0] == "bin"})
    write(f"{out}/virulencefinder_lens_by_bin.tsv", ["run_accession", "bin", "host_group"] + lcols,
          [{"run_accession": r, "bin": b, "host_group": meta[r]["host"], **counts("bin", (r, b))} for r, b in bkeys])
    write(f"{out}/virulencefinder_lens_contigs.tsv", list(contigs[0]) if contigs else ["run_accession"], contigs)
    print(f"{len(runs) - len(missing_runs)} samples with VirulenceFinder hits tables ({len(missing_runs)} without: "
          f"{missing_runs[:5]}), {len(contigs)} hits passing 90/80, {len(bkeys)} bins")


def families(refs, clusters, vfdb, s3f, runs_file, sheet, labels, diamond, threads, out):
    from virulence_families import read_fasta, translate  # first manuscript's frame-1 translation
    runs, meta, drop = setup(runs_file, sheet, labels)
    fam_of = {m: rep for rep, m in (line.rstrip("\n").split("\t")[:2] for line in open(clusters))}
    os.makedirs(out, exist_ok=True)
    work = f"{out}/.vf_families"
    os.makedirs(work, exist_ok=True)
    meta_ref = {}
    with open(f"{work}/vf.faa", "w") as o:
        for path in sorted(glob.glob(f"{vfdb}/*.fsa")):
            db = os.path.basename(path)[:-4]
            for header, seq in read_fasta(path):
                rid = header.split()[0]
                p = translate(seq)
                if p:
                    o.write(f">{db}|{rid}\n{p}\n")
                    meta_ref[f"{db}|{rid}"] = (db, rid)
    subprocess.run([diamond, "makedb", "--in", refs, "-d", f"{work}/refs", "--quiet"], check=True)
    subprocess.run([diamond, "blastp", "-q", f"{work}/vf.faa", "-d", f"{work}/refs.dmnd", "-o", f"{work}/vf_vs_refs.tsv",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore",
                    "--id", "80", "--query-cover", "80", "--max-target-seqs", "1", "--max-hsps", "1",
                    "--threads", str(threads), "--quiet"], check=True)
    best = {}
    for line in open(f"{work}/vf_vs_refs.tsv"):
        q, s, pid, _l, _ql, _sl, _e, bs = line.rstrip("\n").split("\t")
        if q not in best or float(bs) > best[q][2]:
            best[q] = (s, float(pid), float(bs))
    rows = []
    fam_key = {}  # (db, gene, accession) -> family
    for q, (db, rid) in sorted(meta_ref.items()):
        s = best.get(q)
        fam = fam_of.get(s[0], "") if s else ""
        p = rid.split(":")
        fam_key[(db, p[0], p[-1])] = fam
        rows.append({"virulencefinder_database": db, "reference_id": rid, "gene": p[0], "family": fam,
                     "best_reference": s[0] if s else "", "identity_pct": s[1] if s else ""})
    write(f"{out}/virulencefinder_reference_families.tsv", list(rows[0]), rows)
    agg = defaultdict(lambda: defaultdict(set))
    for run in runs:
        for h in hits_of(s3f, run) or []:
            acc = h["accession"].split(":")[-1] if h.get("accession") else ""
            fam = fam_key.get((h["database"], h["gene"], acc)) or next(
                (f for (d, g, _a), f in fam_key.items() if d == h["database"] and g == h["gene"] and f), "")
            for hg in (meta[run]["host"], "all"):
                a = agg[(fam or "(no family)", hg)]
                a["genes"].add(h["gene"])
                a["samples"].add(run)
                a["contigs"].add((run, h["contig"]))
                if h["contig"] not in drop.get(run, ()):
                    a["contigs_bo"].add((run, h["contig"]))
    out_rows = [{"family": f, "host_group": hg, "virulencefinder_genes": j(a["genes"]), "samples": len(a["samples"]),
                 "contigs": len(a["contigs"]), "contigs_bacteria_only": len(a["contigs_bo"])}
                for (f, hg), a in sorted(agg.items())]
    write(f"{out}/virulencefinder_families.tsv", ["family", "host_group", "virulencefinder_genes", "samples", "contigs",
                                                  "contigs_bacteria_only"], out_rows)
    print(f"{len(meta_ref)} VirulenceFinder references, {sum(1 for r in rows if r['family'])} placed in a family; "
          f"{len(out_rows)} family x host-group rows")


if __name__ == "__main__":
    if sys.argv[1:2] == ["lens"] and len(sys.argv) == 9:
        lens(*sys.argv[2:])
    elif sys.argv[1:2] == ["families"] and len(sys.argv) == 12:
        families(*sys.argv[2:])
    else:
        sys.exit(__doc__)
