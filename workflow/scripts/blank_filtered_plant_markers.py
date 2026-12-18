"""Blank-derived flags for the two plant marker searches (rule `blank_filtered_plant_markers`).

usage:
  blank_filtered_plant_markers.py inventory SETTINGS OUT_HITS OUT_CONTIGS
  blank_filtered_plant_markers.py sequences SETTINGS HITS CONTIGS OUT_CONTIG_FA OUT_GENE_FA
  blank_filtered_plant_markers.py flags     SETTINGS HITS PAF GENE_HITS OUT_DIR
  blank_filtered_plant_markers.py tables    SETTINGS HITS FLAGS S10 OUT_DIR

No new marker search is run. The accepted marker genes of the plant-association marker search
(`plant_association_markers`, commit 6c0f0e2, four tiers, bacterial and unclassified scope) and of the
plant-pathogen marker search (`plant_pathogen_markers`, commit a429c2e) are taken exactly as those runs
wrote them, and each hit is flagged by three independent rules:

  rule_genus  the hit's contig, or the bin it lies in, is called one of the seven blank genera
              (`blank_genera` of blank_audit_parts: Bradyrhizobium, Ralstonia, Pseudomonas,
              Stutzerimonas, Cutibacterium, Dermacoccus, Chryseobacterium). Three independent calls are
              read and any one of them is enough: the contig's own Kraken2 genus (from the sample's own
              report tree), the bin's GTDB genus, and the bin's Kraken2 majority genus.
  rule_reads  the hit's contig attracts host-free reads of Blank2 or Blank3 at >= `min_identity` identity
              over >= `min_query_cover` of the read - the rule and thresholds of `blank_read_origin`
              (commit 16e60db). That run kept only per-read hits with no contig column, so the alignment
              is redone here, against the hit contigs ONLY.
  rule_gene   the hit gene is >= `min_gene_identity` identical in nucleotides to a gene of the Blank2
              assembly over >= `min_gene_cover` of the shorter of the two genes (blastn).

A hit is `blank_derived` when any rule fires. Every table is written twice, `_all` over every hit and
`_filtered` over the hits no rule flagged.
"""
import collections
import csv
import glob
import gzip
import importlib.util
import json
import os
import re
import statistics
import subprocess
import sys

SEP = "__"
FA_SEP = "::"
TAXID_RE = re.compile(r"taxid (\d+)\)")
csv.field_size_limit(10 ** 7)
M, B = "Mallard", "Nathusius bat"


def die(msg):
    sys.exit(f"blank_filtered_plant_markers: {msg}")


def rd(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def wr(path, header, rows):
    op = gzip.open(path, "wt", newline="") if path.endswith(".gz") else open(path, "w", newline="")
    with op as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def load_settings(arg):
    return json.loads(open(arg[1:]).read()) if arg.startswith("@") else json.loads(arg)


HIT_COLS = ["search", "tier", "cohort", "unit", "sample_id", "host", "contig", "contig_bp", "domain",
            "length_class", "partial_gene", "bin", "bin_checkm2_completeness", "in_analysis_bin",
            "gene", "marker", "family_id", "specific", "identity", "query_cover", "subject_cover"]


# ------------------------------------------------------------------ inventory


def inventory(cfg, out_hits, out_contigs):
    """Every accepted marker gene of both searches, as one table, plus its distinct contigs."""
    rows = []
    # plant-association marker search: four tiers x two scopes, already carries every column.
    for path in sorted(glob.glob(f"{cfg['pam_dir']}/markers_by_contig_*.tsv.gz")) + \
            sorted(glob.glob(f"{cfg['pam_dir']}/unclassified_markers_by_contig_*.tsv.gz")):
        for r in rd(path):
            rows.append(["plant_association", r["tier"], r["cohort"], r["unit"], r["sample_id"], r["host"],
                         r["contig"], r["contig_bp"], r["domain"], r["length_class"], r["partial_gene"],
                         r["bin"], r["bin_checkm2_completeness"], r["in_analysis_bin"], r["gene"],
                         r["marker"], r["family_id"], r["specific"], r["identity"], r["query_cover"],
                         r["subject_cover"]])
    # plant-pathogen marker search: one tier (its published 40/50/50 call), 60 animals only.
    for r in rd(cfg["ppm_contigs"]):
        rows.append(["plant_pathogen", cfg["ppm_tier"], "animals", r["run_accession"], r["sample_id"],
                     r["host"], r["contig"], r["contig_bp"], r["domain"], "long", "no",
                     r["bin"], "NA", r["in_analysis_bin"], r["gene"], r["marker"], r["family_id"], "NA",
                     r["identity"], r["query_cover"], r["subject_cover"]])
    if not rows:
        die("no hits read from either search")
    wr(out_hits, HIT_COLS, rows)

    contigs = sorted({(r[2], r[3], r[6]) for r in rows})
    wr(out_contigs, ["cohort", "unit", "contig"], [list(c) for c in contigs])
    genes = len({(r[2], r[3], r[14]) for r in rows})
    print(f"{len(rows)} hit rows, {genes} distinct genes, {len(contigs)} distinct contigs "
          f"({len({r[0] for r in rows})} searches)", file=sys.stderr)


# ------------------------------------------------------------------ sequences


def fasta(path):
    name, seq = None, []
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def sequences(cfg, hits_path, contigs_path, out_contig_fa, out_gene_fa):
    """The hit contigs' nucleotides, and the hit genes' nucleotides, both cohorts, one file each."""
    want = collections.defaultdict(set)
    for r in rd(contigs_path):
        want[(r["cohort"], r["unit"])].add(r["contig"])
    want_gene = collections.defaultdict(set)
    for r in rd(hits_path):
        want_gene[(r["cohort"], r["unit"])].add(r["gene"])

    asm = cfg["assembly_dir"].rstrip("/")
    n_c = n_g = 0
    with open(out_contig_fa, "w") as cfa, open(out_gene_fa, "w") as gfa:
        for (cohort, unit), contigs in sorted(want.items()):
            if cohort == "animals":
                cpath = f"{asm}/{unit}/megahit/asm/{unit}.contigs.fa"
            else:
                cpath = f"{cfg['public_dir']}/{unit}/{unit}.contigs.fa"
            kept = {}
            for head, seq in fasta(cpath):
                c = head.split()[0]
                if c in contigs:
                    kept[c] = seq
                    cfa.write(f">{unit}{FA_SEP}{c}\n{seq}\n")
                    n_c += 1
            missing = contigs - set(kept)
            if missing:
                die(f"{unit}: {len(missing)} hit contigs not in the assembly, e.g. {sorted(missing)[0]}")

            genes = want_gene[(cohort, unit)]
            if cohort == "animals":
                # Stage 3c already wrote the nucleotides of every gene; never re-call them.
                for head, seq in fasta(f"{asm}/{unit}/genes/{unit}.fna"):
                    g = head.split("#")[0].split()[0]
                    if g in genes:
                        gfa.write(f">{unit}{FA_SEP}{g}\n{seq}\n")
                        n_g += 1
            else:
                # The public-bat proteins were called without nucleotides, so pyrodigal meta mode is run
                # again on the hit contigs only - same caller, same mode, so the same gene coordinates.
                import pyrodigal
                finder = pyrodigal.GeneFinder(meta=True)
                for c, seq in sorted(kept.items()):
                    for i, gene in enumerate(finder.find_genes(seq.encode()), 1):
                        name = f"{c}_{i}"
                        if name in genes:
                            gfa.write(f">{unit}{FA_SEP}{name}\n{gene.sequence()}\n")
                            n_g += 1
    print(f"{n_c} contigs, {n_g} genes written", file=sys.stderr)


# ------------------------------------------------------------------ taxonomy


def report_genus(report_path):
    """taxid -> genus name, from one Kraken2 report's own tree (rank G ancestor, or the taxon if G)."""
    out, stack = {}, []
    with open(report_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            genus = next((n for rank, n in reversed(stack) if rank == "G"), "")
            out[f[4]] = genus
    return out


def contig_genus(cfg, cohort, unit, contigs):
    """contig -> Kraken2 genus, for the wanted contigs of one sample."""
    if cohort == "animals":
        base = f"{cfg['assembly_dir'].rstrip('/')}/{unit}/kraken2"
        named = True
    else:
        base = f"{cfg['public_dir']}/{unit}/kraken2"
        named = False  # public_bats ran Kraken2 without --use-names: column 3 is the taxid itself
    genus = report_genus(f"{base}/report.txt")
    out = {}
    with gzip.open(f"{base}/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[1] not in contigs:
                continue
            if f[0] == "U":
                out[f[1]] = ""
                continue
            if named:
                m = TAXID_RE.search(f[2])
                taxid = m.group(1) if m else "0"
            else:
                taxid = f[2]
            out[f[1]] = genus.get(taxid, "")
    return out


def bin_genera(cfg):
    """(cohort, unit, bin) -> (gtdb genus, kraken2 majority genus)."""
    out = {}
    for r in rd(cfg["all_bins"]):
        out[("animals", r["run_accession"], r["bin"])] = ["", r.get("kraken2_majority_genus", "") or ""]
    for r in rd(cfg["analysis_bins"]):
        key = ("animals", r["run_accession"], r["bin"])
        if key in out:
            out[key][0] = r.get("gtdb_genus", "") or ""
    for path in sorted(glob.glob(f"{cfg['public_dir']}/*/gtdbtk/gtdbtk.summary.tsv")):
        sample = path.split("/")[-3]
        for r in rd(path):
            name = r["user_genome"]
            genus = ""
            for part in r.get("classification", "").split(";"):
                if part.startswith("g__") and part[3:]:
                    genus = part[3:]
            out.setdefault(("public_bats", sample, name), ["", ""])[0] = genus
    return out


# ------------------------------------------------------------------ flags


def flags(cfg, hits_path, paf_path, gene_hits_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    blank_genera = set(cfg["blank_genera"])
    hits = list(rd(hits_path))

    # ---------- rule_genus
    per_sample = collections.defaultdict(set)
    for r in hits:
        per_sample[(r["cohort"], r["unit"])].add(r["contig"])
    cgenus = {}
    for (cohort, unit), contigs in sorted(per_sample.items()):
        for c, g in contig_genus(cfg, cohort, unit, contigs).items():
            cgenus[(cohort, unit, c)] = g
    bgenus = bin_genera(cfg)

    # ---------- rule_reads: the redone blank-read alignment, read back from the PAF
    min_id, min_qc = float(cfg["min_identity"]), float(cfg["min_query_cover"])
    reads = collections.defaultdict(collections.Counter)   # (unit, contig) -> blank -> reads
    seen = set()
    with open(paf_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            qname, qlen, qs, qe, tname = f[0], int(f[1]), int(f[2]), int(f[3]), f[5]
            matches, alen = int(f[9]), int(f[10])
            if not alen or not qlen:
                continue
            if matches / alen < min_id or (qe - qs) / qlen < min_qc:
                continue
            blank = qname.split(":", 1)[0]
            unit, contig = tname.split(FA_SEP, 1)
            key = (blank, qname, unit, contig)
            if key in seen:
                continue
            seen.add(key)
            reads[(unit, contig)][blank] += 1

    # ---------- rule_gene: blastn of the hit genes against the Blank2 genes
    min_gid, min_gcov = float(cfg["min_gene_identity"]), float(cfg["min_gene_cover"])
    gene_hit = {}
    with open(gene_hits_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            q, s, pident, alen, qlen, slen = f[0], f[1], float(f[2]), int(f[3]), int(f[4]), int(f[5])
            cover = alen / min(qlen, slen) if min(qlen, slen) else 0.0
            if pident < min_gid or cover < min_gcov:
                continue
            unit, gene = q.split(FA_SEP, 1)
            prev = gene_hit.get((unit, gene))
            if prev is None or pident > prev[1]:
                gene_hit[(unit, gene)] = (s, pident, round(cover * 100, 1))

    # ---------- one row per hit
    out_rows = []
    for r in hits:
        cohort, unit, contig, bname = r["cohort"], r["unit"], r["contig"], r["bin"]
        cg = cgenus.get((cohort, unit, contig), "")
        gg, kg = ("", "")
        if bname and bname != "NA":
            gg, kg = bgenus.get((cohort, unit, bname), ["", ""])
        hit_genera = [g for g in (cg, gg, kg) if g in blank_genera]
        r1 = bool(hit_genera)
        counts = reads.get((unit, contig), {})
        r2 = bool(counts)
        gh = gene_hit.get((unit, r["gene"]))
        r3 = gh is not None
        why = ",".join(n for n, on in (("rule_genus", r1), ("rule_reads", r2), ("rule_gene", r3)) if on)
        out_rows.append([r[c] for c in HIT_COLS] + [
            cg or "NA", gg or "NA", kg or "NA",
            ",".join(sorted(set(hit_genera))) or "NA",
            "yes" if r1 else "no",
            sum(counts.values()), ",".join(f"{b}:{n}" for b, n in sorted(counts.items())) or "NA",
            "yes" if r2 else "no",
            gh[0] if gh else "NA", f"{gh[1]:.1f}" if gh else "NA", f"{gh[2]:.1f}" if gh else "NA",
            "yes" if r3 else "no",
            "yes" if why else "no", why or "none",
        ])
    header = HIT_COLS + ["contig_kraken2_genus", "bin_gtdb_genus", "bin_kraken2_genus",
                         "blank_genera_matched", "rule_genus", "blank_reads", "blank_reads_by_blank",
                         "rule_reads", "blank2_gene", "blank2_gene_identity", "blank2_gene_cover",
                         "rule_gene", "blank_derived", "flagged_by"]
    wr(f"{out_dir}/hit_flags.tsv", header, out_rows)

    n = len(out_rows)
    flagged = sum(1 for r in out_rows if r[-2] == "yes")
    by = collections.Counter(r[-1] for r in out_rows if r[-2] == "yes")
    print(f"{n} hits, {flagged} blank-derived ({flagged / n * 100:.1f}%); by rule set: "
          + "; ".join(f"{k} {v}" for k, v in by.most_common()), file=sys.stderr)


# ------------------------------------------------------------------ tables


def num(x, nd=3):
    return "NA" if x is None else f"{x:.{nd}f}"


def load_stats(path):
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def tables(cfg, hits_path, flags_path, s10_path, out_dir):
    st = load_stats(s10_path)
    os.makedirs(out_dir, exist_ok=True)
    rows = list(rd(flags_path))
    bacteria = cfg["bacteria_domain"]

    denom = collections.defaultdict(float)
    for path in cfg["denominators"]:
        for r in rd(path):
            denom[(r["unit"], r["length_class"], r["domain"])] += int(r["contig_bp"])

    s1 = {r["run_accession"]: r for r in rd(cfg["samples"])}
    animal_runs, blank = list(cfg["animal_runs"]), cfg["blank_run"]
    blank_like = {r["run_accession"] for r in rd(cfg["blank_like"])}
    flagsmap = {r: {"blank_like": r in blank_like,
                    "low_load": float(s1[r]["cell_equivalents"]) < float(cfg["load_low"])}
                for r in animal_runs}
    diet = {r["sample_alias"]: r for r in rd(cfg["public_diet_table"])}
    plant_eating = sorted(s for s, d in diet.items() if d["diet"] in cfg["plant_diets"]
                          and s in set(cfg["public_samples"]))
    insect_public = sorted(s for s, d in diet.items() if d["diet"] in cfg["insect_diets"]
                           and s in set(cfg["public_samples"]))
    nathusius = [r for r in animal_runs if s1[r]["host"] == B]
    mallards = [r for r in animal_runs if s1[r]["host"] == M]

    # ---------- both versions of the hit table
    keep = [r for r in rows if r["blank_derived"] == "no"]
    cols = list(rows[0].keys()) if rows else []
    for label, rr in (("all", rows), ("filtered", keep)):
        wr(f"{out_dir}/markers_by_contig_{label}.tsv.gz", cols, [[r[c] for c in cols] for r in rr])

    summary, animal_rows, comp_rows, marker_rows, genus_rows = [], [], [], [], []
    for search in sorted({r["search"] for r in rows}):
        for tier in sorted({r["tier"] for r in rows if r["search"] == search}):
            sel = [r for r in rows if r["search"] == search and r["tier"] == tier]
            lc = sel[0]["length_class"]
            bact = [r for r in sel if r["domain"] == bacteria]
            kept_b = [r for r in bact if r["blank_derived"] == "no"]
            summary.append([search, tier,
                            len(sel), sum(1 for r in sel if r["blank_derived"] == "yes"),
                            sum(1 for r in sel if r["rule_genus"] == "yes"),
                            sum(1 for r in sel if r["rule_reads"] == "yes"),
                            sum(1 for r in sel if r["rule_gene"] == "yes"),
                            len(bact), len(kept_b),
                            len({r["marker"] for r in bact}), len({r["marker"] for r in kept_b}),
                            len({(r["unit"], r["bin"]) for r in bact if r["bin"] not in ("", "NA")}),
                            len({(r["unit"], r["bin"]) for r in kept_b if r["bin"] not in ("", "NA")})])

            for label, rr in (("all", bact), ("filtered", kept_b)):
                per_unit = collections.defaultdict(list)
                for r in rr:
                    per_unit[r["unit"]].append(r)
                units = animal_runs + [blank]
                if search == "plant_association":
                    units = units + list(cfg["public_samples"])
                for unit in units:
                    mb = denom.get((unit, lc, bacteria), 0.0) / 1e6
                    got = per_unit.get(unit, [])
                    nmk = len({r["marker"] for r in got})
                    if unit in s1:
                        host, grp = s1[unit]["host"], ("blank" if unit == blank else "animal")
                        bl = "NA" if unit == blank else ("yes" if flagsmap[unit]["blank_like"] else "no")
                        ll = "NA" if unit == blank else ("yes" if flagsmap[unit]["low_load"] else "no")
                        sid, dgroup = s1[unit]["sample_id"], host
                    else:
                        host = diet.get(unit, {}).get("host_species", "NA")
                        grp, sid = "public_bat", unit
                        dgroup = diet.get(unit, {}).get("diet", "NA")
                        bl = ll = "NA"
                    animal_rows.append([search, tier, label, unit, sid, host, grp, dgroup, bl, ll,
                                        num(mb), len(got), nmk,
                                        num(len(got) / mb) if mb else "NA",
                                        num(nmk / mb) if mb else "NA"])

                def vals(us, measure):
                    out = []
                    for u in us:
                        mb = denom.get((u, lc, bacteria), 0.0) / 1e6
                        if not mb:
                            continue
                        got = per_unit.get(u, [])
                        v = len(got) if measure == "genes" else len({r["marker"] for r in got})
                        out.append(v / mb)
                    return out

                bmb = denom.get((blank, lc, bacteria), 0.0) / 1e6
                for measure in ("genes", "markers"):
                    got = per_unit.get(blank, [])
                    bv = ((len(got) if measure == "genes" else len({r["marker"] for r in got})) / bmb) \
                        if bmb else None
                    comps = [("mallard vs Nathusius bat", mallards, nathusius, "mallard", "bat")]
                    if search == "plant_association":
                        comps.append(("plant-eating vs insect-eating bat", plant_eating,
                                      insect_public + nathusius, "plant_eating", "insect_eating"))
                    for name, xs, ys, xn, yn in comps:
                        x, y = vals(xs, measure), vals(ys, measure)
                        if not x or not y:
                            continue
                        u, p, _how = st.mann_whitney(x, y)
                        d, lo, hi = st.cliffs_delta_ci(x, y)
                        comp_rows.append({
                            "search": search, "tier": tier, "hits": label, "comparison": name,
                            "measure": f"{measure}_per_mb", "group1": xn, "group2": yn,
                            "n1": len(x), "n2": len(y),
                            "median1": num(statistics.median(x)), "median2": num(statistics.median(y)),
                            "statistic": num(u, 1), "p_value": p, "effect": num(d),
                            "ci_low": num(lo), "ci_high": num(hi), "blank2_value": num(bv)})

            # ---------- what is left in the animals after filtering
            animal_only = [r for r in kept_b if r["unit"] != blank]
            per_marker = collections.defaultdict(list)
            for r in animal_only:
                per_marker[r["marker"]].append(r)
            for mk, rr in sorted(per_marker.items(), key=lambda kv: -len(kv[1])):
                marker_rows.append([search, tier, mk, rr[0]["family_id"], len(rr),
                                    len({r["unit"] for r in rr}),
                                    len({(r["unit"], r["bin"]) for r in rr if r["bin"] not in ("", "NA")}),
                                    f"{max(float(r['identity']) for r in rr):.1f}"])
            per_genus = collections.Counter()
            for r in animal_only:
                g = next((r[c] for c in ("bin_gtdb_genus", "bin_kraken2_genus", "contig_kraken2_genus")
                          if r[c] not in ("", "NA")), "(no genus)")
                per_genus[g] += 1
            for g, n in per_genus.most_common():
                genus_rows.append([search, tier, g, n,
                                   len({r["unit"] for r in animal_only
                                        if next((r[c] for c in ("bin_gtdb_genus", "bin_kraken2_genus",
                                                                "contig_kraken2_genus")
                                                 if r[c] not in ("", "NA")), "(no genus)") == g})])

    for r, p in zip(comp_rows, st.holm([r["p_value"] for r in comp_rows])):
        r["p_holm"] = p

    wr(f"{out_dir}/flag_summary.tsv",
       ["search", "tier", "hits", "blank_derived", "rule_genus", "rule_reads", "rule_gene",
        "bacterial_hits_all", "bacterial_hits_filtered", "markers_all", "markers_filtered",
        "bins_all", "bins_filtered"], summary)
    wr(f"{out_dir}/markers_by_animal.tsv",
       ["search", "tier", "hits", "unit", "sample_id", "host", "group", "diet_or_host", "blank_like",
        "low_load", "bacterial_contig_mb", "genes", "markers", "genes_per_mb", "markers_per_mb"],
       animal_rows)
    cc = ["search", "tier", "hits", "comparison", "measure", "group1", "group2", "n1", "n2",
          "median1", "median2", "statistic", "p_value", "p_holm", "effect", "ci_low", "ci_high",
          "blank2_value"]
    wr(f"{out_dir}/comparisons.tsv", cc,
       [[st.fmt_p(r[c]) if c in ("p_value", "p_holm") else r[c] for c in cc] for r in comp_rows])
    wr(f"{out_dir}/remaining_markers.tsv",
       ["search", "tier", "marker", "family_id", "genes", "animals", "bins", "best_identity"],
       marker_rows)
    wr(f"{out_dir}/remaining_genera.tsv", ["search", "tier", "genus", "genes", "animals"], genus_rows)

    print("; ".join(f"{s[0]}/{s[1]}: {s[3]}/{s[2]} flagged, bacterial {s[8]}/{s[7]}, markers {s[10]}/{s[9]}"
                    for s in summary), file=sys.stderr)
    print(f"{len(comp_rows)} comparison rows, Holm < 0.05: "
          f"{sum(r['p_holm'] < 0.05 for r in comp_rows)}", file=sys.stderr)


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    cfg = load_settings(args[0])
    if mode == "inventory":
        inventory(cfg, args[1], args[2])
    elif mode == "sequences":
        sequences(cfg, args[1], args[2], args[3], args[4])
    elif mode == "flags":
        flags(cfg, args[1], args[2], args[3], args[4])
    elif mode == "tables":
        tables(cfg, args[1], args[2], args[3], args[4])
    else:
        die(f"unknown mode {mode}")
