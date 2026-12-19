"""CGE VirulenceFinder as a fifth source in the contig and bin virulence calls of a CSC set, beside VFDB, Victors,
the E. coli set and PHI-base (decision of 9 December). The calling rule is the first manuscript's and is not changed:

  vfdb / victors / ecoli_vf   blastn_<db>/hits.tsv.gz, identity >= 90 % and aligned length >= 80 % of the reference
                              (the Stage 3c `main` rule; virulence_tables.py, level_comparison.py)
  phibase                     phibase_genes/hits.tsv.gz, identity >= 80 % over >= 60 aa; the contig of a gene call is
                              its identifier without the trailing `_<n>` (level_comparison.py)
  virulencefinder             virulencefinder/hits.tsv, passes_identity90_coverage80 = 1, written by
                              scripts/csc/virulencefinder_hits.py (identity >= 90 % and reference coverage >= 80 %,
                              the same two numbers)

No new parameter and no species condition: a contig or bin is called when any of the five sources calls it. The
database and the VirulenceFinder species group are kept as columns, never folded into the call.

usage: virulence_merge.py calls <stage3f dir> <runs file> <sheet> <binning dir> <contig labels|none> <out dir>
         virulence_merged_contigs.tsv   one row per contig with a call from any source
         virulence_merged_bins.tsv      one row per refined bin with a call from any source
         virulence_merged_counts.tsv    per sample: contigs and bins called by the four databases, by VirulenceFinder,
                                        by VirulenceFinder only, and merged (every contig / bin, and bacteria-only)
       virulence_merge.py lens <merged contigs tsv> <virulence_lens_contigs.tsv> <out tsv>
         virulence_lens_contigs_merged.tsv: the first manuscript's contig lens table with the VirulenceFinder gene,
         database and species-group columns, and a row for every contig only VirulenceFinder calls
       virulence_merge.py families <virulence_families.tsv> <virulencefinder_families.tsv> <out tsv>
         virulence_families_merged.tsv: the family table with the VirulenceFinder genes, samples and contigs of each
         family beside the first manuscript's columns, and a row for every family only VirulenceFinder reaches

Read-level tables are not touched: VirulenceFinder is an assembly-route tool and has no read route here.
Standard library apart from contig_domain_common (the repository's own module).
"""
import csv
import glob
import gzip
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "workflow", "scripts"))
from contig_domain_common import excluded_contigs  # noqa: E402

csv.field_size_limit(10**9)
MAIN_DBS = ("vfdb", "victors", "ecoli_vf")
SOURCES = MAIN_DBS + ("phibase",)


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def write(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


def gene_name(title):
    title = title.strip()
    return title.split("~~~")[1] if "~~~" in title else title.split()[0]


def blastn_calls(path):
    """(contig, gene) of the blastn hits passing identity >= 90 % and >= 80 % of the reference."""
    if not os.path.exists(path):
        return None
    out = set()
    with gzip.open(path, "rt") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            try:
                length, slen, pid = int(f[3]), int(f[5]), float(f[2])
            except ValueError:
                continue
            if pid >= 90 and slen and length / slen >= 0.80:
                out.add((f[0], gene_name(f[12] if len(f) > 12 else f[1])))
    return out


def phibase_calls(path):
    """(contig, protein) of the PHI-base gene calls passing identity >= 80 % over >= 60 aa."""
    if not os.path.exists(path):
        return None
    out = set()
    with gzip.open(path, "rt") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            try:
                if float(f[2]) < 80 or int(f[3]) < 60:
                    continue
            except ValueError:
                continue
            out.add((f[0].rsplit("_", 1)[0], f[1].split("#")[0]))
    return out


def vf_calls(path):
    """Passing CGE VirulenceFinder hits: contig -> {(database, species_group, gene)}."""
    if not os.path.exists(path):
        return None
    out = defaultdict(set)
    for r in rd(path):
        if r.get("passes_identity90_coverage80") == "1" and r.get("contig"):
            out[r["contig"]].add((r.get("database", ""), r.get("species_group", ""), r.get("gene", "")))
    return out


def bins_of(binw):
    """(run, contig) -> bin, and (run, bin) -> quality where the run's bins.tsv gives one."""
    bin_of, quality = {}, {}
    for p in glob.glob(f"{binw}/runs/*/bins.tsv"):
        for r in rd(p):
            quality[(r["run_accession"], r["bin"])] = r.get("quality", "")
    for fa in sorted(glob.glob(f"{binw}/runs/*/refined_bins/*.fa")):
        run, label = fa.split("/")[-3], os.path.basename(fa)[:-3]
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = label
    return bin_of, quality


CONTIG_COLS = ["run_accession", "sample_id", "host_group", "contig", "bin", "bacteria_only", "merged_call",
               "main_call", "main_databases", "main_genes", "virulencefinder", "virulencefinder_only",
               "virulencefinder_databases", "virulencefinder_species_groups", "virulencefinder_genes"]
BIN_COLS = ["run_accession", "sample_id", "host_group", "bin", "quality", "bacteria_only_contigs", "merged_call",
            "main_call", "main_databases", "virulencefinder", "virulencefinder_only", "virulencefinder_databases",
            "virulencefinder_species_groups", "contigs_main", "contigs_virulencefinder", "contigs_merged"]
LAYERS = ("", "_bacteria_only")
COUNT_KINDS = ["contigs_main", "contigs_virulencefinder", "contigs_virulencefinder_only", "contigs_merged",
               "bins_main", "bins_virulencefinder", "bins_virulencefinder_only", "bins_merged"]
COUNT_COLS = (["run_accession", "sample_id", "host_group", "virulencefinder_table"]
              + [k + layer for k in COUNT_KINDS for layer in LAYERS])


def calls(s3f, runs_file, sheet, binw, labels, out):
    runs = [line.strip() for line in open(runs_file) if line.strip()]
    meta = {r["run_accession"]: r for r in rd(sheet)}
    drop = excluded_contigs(labels) if labels != "none" else {}
    bin_of, quality = bins_of(binw)
    os.makedirs(out, exist_ok=True)
    contig_rows, bin_rows, count_rows = [], [], []
    for run in runs:
        s = meta.get(run, {})
        main = defaultdict(set)      # contig -> {database}
        main_genes = defaultdict(set)
        for db in MAIN_DBS:
            hits = blastn_calls(f"{s3f}/runs/{run}/blastn_{db}/hits.tsv.gz")
            for contig, gene in hits or ():
                main[contig].add(db)
                main_genes[contig].add(gene)
        for contig, protein in phibase_calls(f"{s3f}/runs/{run}/phibase_genes/hits.tsv.gz") or ():
            main[contig].add("phibase")
            main_genes[contig].add(protein)
        vf = vf_calls(f"{s3f}/runs/{run}/virulencefinder/hits.tsv")
        has_vf_table = vf is not None
        vf = vf if has_vf_table else {}
        per_bin = defaultdict(lambda: defaultdict(set))
        counts = {k + layer: 0 for k in COUNT_KINDS for layer in LAYERS}
        for contig in sorted(set(main) | set(vf)):
            kept = contig not in drop.get(run, ())
            m, v = contig in main, contig in vf
            b = bin_of.get((run, contig), "")
            contig_rows.append({
                "run_accession": run, "sample_id": s.get("sample_id", ""), "host_group": s.get("host", ""),
                "contig": contig, "bin": b, "bacteria_only": int(kept), "merged_call": 1,
                "main_call": int(m), "main_databases": j(main.get(contig, ())), "main_genes": j(main_genes.get(contig, ())),
                "virulencefinder": int(v), "virulencefinder_only": int(v and not m),
                "virulencefinder_databases": j({d for d, _g, _n in vf.get(contig, ())}),
                "virulencefinder_species_groups": j({g for _d, g, _n in vf.get(contig, ())}),
                "virulencefinder_genes": j({n for _d, _g, n in vf.get(contig, ())})})
            for layer in LAYERS if kept else ("",):
                counts["contigs_merged" + layer] += 1
                counts["contigs_main" + layer] += m
                counts["contigs_virulencefinder" + layer] += v
                counts["contigs_virulencefinder_only" + layer] += v and not m
            if b:
                for layer in LAYERS if kept else ("",):
                    per_bin[b]["contigs_merged" + layer].add(contig)
                    if m:
                        per_bin[b]["contigs_main" + layer].add(contig)
                    if v:
                        per_bin[b]["contigs_virulencefinder" + layer].add(contig)
                if m:
                    per_bin[b]["main_databases"] |= main[contig]
                if v:
                    per_bin[b]["vf_databases"] |= {d for d, _g, _n in vf[contig]}
                    per_bin[b]["vf_species_groups"] |= {g for _d, g, _n in vf[contig]}
        for b in sorted(per_bin):
            d = per_bin[b]
            m, v = bool(d.get("contigs_main")), bool(d.get("contigs_virulencefinder"))
            bin_rows.append({
                "run_accession": run, "sample_id": s.get("sample_id", ""), "host_group": s.get("host", ""), "bin": b,
                "quality": quality.get((run, b), ""), "bacteria_only_contigs": len(d.get("contigs_merged_bacteria_only", ())),
                "merged_call": 1, "main_call": int(m), "main_databases": j(d.get("main_databases", ())),
                "virulencefinder": int(v), "virulencefinder_only": int(v and not m),
                "virulencefinder_databases": j(d.get("vf_databases", ())),
                "virulencefinder_species_groups": j(d.get("vf_species_groups", ())),
                "contigs_main": len(d.get("contigs_main", ())), "contigs_virulencefinder": len(d.get("contigs_virulencefinder", ())),
                "contigs_merged": len(d.get("contigs_merged", ()))})
            for layer in LAYERS:
                bm = bool(d.get("contigs_main" + layer))
                bv = bool(d.get("contigs_virulencefinder" + layer))
                if bm or bv:
                    counts["bins_merged" + layer] += 1
                    counts["bins_main" + layer] += bm
                    counts["bins_virulencefinder" + layer] += bv
                    counts["bins_virulencefinder_only" + layer] += bv and not bm
        count_rows.append({"run_accession": run, "sample_id": s.get("sample_id", ""), "host_group": s.get("host", ""),
                           "virulencefinder_table": int(has_vf_table),
                           **{k: int(x) for k, x in counts.items()}})
    write(f"{out}/virulence_merged_contigs.tsv", CONTIG_COLS, contig_rows)
    write(f"{out}/virulence_merged_bins.tsv", BIN_COLS, bin_rows)
    write(f"{out}/virulence_merged_counts.tsv", COUNT_COLS, count_rows)
    no_table = [r["run_accession"] for r in count_rows if not r["virulencefinder_table"]]
    print(f"{len(runs)} samples: {len(contig_rows)} merged contig calls, {len(bin_rows)} merged bin calls, "
          f"{sum(r['contigs_virulencefinder_only'] for r in count_rows)} contigs only VirulenceFinder calls; "
          f"{len(no_table)} samples without a virulencefinder/hits.tsv {no_table[:5]}")


VF_LENS_COLS = ["virulencefinder_genes", "virulencefinder_databases", "virulencefinder_species_groups",
                "virulencefinder_call", "virulencefinder_only"]


def lens(merged, lens_contigs, out):
    """The contig lens table with the VirulenceFinder columns, and a row per contig only VirulenceFinder calls."""
    mrows = {(r["run_accession"], r["contig"]): r for r in rd(merged)}
    rows = rd(lens_contigs)
    cols = (list(rows[0]) if rows else ["run_accession", "contig", "bin"]) + VF_LENS_COLS
    seen = set()
    for r in rows:
        key = (r["run_accession"], r["contig"])
        seen.add(key)
        m = mrows.get(key, {})
        r.update({"virulencefinder_genes": m.get("virulencefinder_genes", ""),
                  "virulencefinder_databases": m.get("virulencefinder_databases", ""),
                  "virulencefinder_species_groups": m.get("virulencefinder_species_groups", ""),
                  "virulencefinder_call": m.get("virulencefinder", "0"), "virulencefinder_only": "0"})
    added = 0
    for key, m in sorted(mrows.items()):
        if key in seen or m["virulencefinder_only"] != "1":
            continue
        added += 1
        row = {c: "" for c in cols}
        row.update({"run_accession": m["run_accession"], "contig": m["contig"], "bin": m["bin"],
                    "virulencefinder_genes": m["virulencefinder_genes"],
                    "virulencefinder_databases": m["virulencefinder_databases"],
                    "virulencefinder_species_groups": m["virulencefinder_species_groups"],
                    "virulencefinder_call": "1", "virulencefinder_only": "1"})
        rows.append(row)
    write(out, cols, rows)
    print(f"{len(rows)} contig rows ({added} added by VirulenceFinder alone) -> {out}")


VF_FAM_COLS = ["virulencefinder_genes", "virulencefinder_samples", "virulencefinder_contigs",
               "virulencefinder_contigs_bacteria_only", "virulencefinder_host_groups", "virulencefinder_only"]


def families(fam_table, vf_table, out):
    """The family table with the VirulenceFinder columns, and a row per family only VirulenceFinder reaches.

    virulence_families.tsv is one row per family, keyed `family_id` (the cluster representative);
    virulencefinder_families.tsv is family x host group, keyed `family`, with `all` as the pooled host group and the
    same representative vocabulary. The pooled row is the one that joins; the host groups a family's VirulenceFinder
    hits come from are kept as a list, and p2's own virulencefinder_families.tsv keeps their counts."""
    vf_rows = rd(vf_table)
    vf = {r["family"]: r for r in vf_rows if r.get("host_group") == "all"}
    groups = defaultdict(set)
    for r in vf_rows:
        if r.get("host_group") not in ("all", "", None):
            groups[r["family"]].add(r["host_group"])
    rows = rd(fam_table)
    key_col = "family_id" if rows and "family_id" in rows[0] else "family"
    cols = (list(rows[0]) if rows else [key_col]) + VF_FAM_COLS
    seen = set()
    for r in rows:
        key = r.get(key_col, "")
        seen.add(key)
        v = vf.get(key, {})
        r.update({"virulencefinder_genes": v.get("virulencefinder_genes", ""),
                  "virulencefinder_samples": v.get("samples", "0"), "virulencefinder_contigs": v.get("contigs", "0"),
                  "virulencefinder_contigs_bacteria_only": v.get("contigs_bacteria_only", "0"),
                  "virulencefinder_host_groups": j(groups.get(key, ())), "virulencefinder_only": "0"})
    added = 0
    for key, v in sorted(vf.items()):
        if key in seen:
            continue
        added += 1
        row = {c: "" for c in cols}
        row.update({key_col: key, "virulencefinder_genes": v["virulencefinder_genes"],
                    "virulencefinder_samples": v["samples"], "virulencefinder_contigs": v["contigs"],
                    "virulencefinder_contigs_bacteria_only": v["contigs_bacteria_only"],
                    "virulencefinder_host_groups": j(groups.get(key, ())), "virulencefinder_only": "1"})
        rows.append(row)
    write(out, cols, rows)
    print(f"{len(rows)} family rows keyed {key_col} ({added} added by VirulenceFinder alone) -> {out}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["calls"] and len(sys.argv) == 8:
        calls(*sys.argv[2:])
    elif sys.argv[1:2] == ["lens"] and len(sys.argv) == 5:
        lens(*sys.argv[2:])
    elif sys.argv[1:2] == ["families"] and len(sys.argv) == 5:
        families(*sys.argv[2:])
    else:
        sys.exit(__doc__)
