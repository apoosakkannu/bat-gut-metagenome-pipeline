"""Both plant marker panels over all 23 public bat diet metagenomes (rule `public_bat_plant_markers_23`).

usage:
  public_bat_plant_markers_23.py genes  SETTINGS SAMPLE long|short OUT_FAA THREADS
  public_bat_plant_markers_23.py query  SETTINGS WORK_DIR OUT_GENES OUT_DENOM OUT_PPM_FAA OUT_PAM_FAA
  public_bat_plant_markers_23.py tables SETTINGS S10 OUT_DIR

The two earlier public bat runs each cover part of the 23 samples of Supplementary Table S11 (commit
9542d4c):

  plant-pathogen panel      commit a429c2e, run 399f947, 18 samples
                            (missing DL2202, DL2205, KM1927, SZ2201, SZ2203);
  plant-association panel   commit db03ee3, run 6c0f0e2, 21 samples
                            (missing DL2205, SZ2201).

This rule extends both to the full 23 without touching either. The panels, the DIAMOND settings, the decoy
rule, the marker call and the bin assignment are read from the two earlier configs and reused exactly as
they stand; results/public_bats, results/plant_pathogen_markers*, results/plant_association_markers and
their logs are only ever read.

Only what is genuinely missing is computed:

  proteins   DL2205 and SZ2201 have no proteins anywhere, so both of their length classes are called here.
             Every other sample's proteins are read from the run that already wrote them - the >= 1.5 kb
             proteins of the 18 from results/plant_pathogen_markers_public/genes, the >= 1.5 kb proteins of
             the three extra samples and the 500-1499 bp proteins of all 21 from the plant-association
             run's work folders.
  searches   the plant-pathogen panel against the five sample's >= 1.5 kb proteins it never saw and against
             the 500-1499 bp proteins of all 23 (that panel has never been searched at the short tier);
             the plant-association panel against the two new samples only. Every other hit is reused from
             the two existing hits.tsv.gz files.

Contigs are set B, unfiltered: at least `short_contig_bp[0]` bp and Kraken2 domain bacteria or
unclassified, with no blank-derived filter, because the public bats have no blanks of their own. Set B is
split into the primary tier (>= `short_contig_bp[1]` bp) and the short contig tier
(`short_contig_bp[0]`-`short_contig_bp[1] - 1` bp), whose genes are reported separately and always marked
partial. Four tiers are applied to one hit file per panel, so rejected hits stay visible:

  primary  >= 1.5 kb, 80 % identity, both covers 80 %;
  sens60   >= 1.5 kb, 60 % identity, both covers 80 %;
  sens40   >= 1.5 kb, 40 % identity, both covers 50 %;
  short    500-1499 bp, 40 % identity, both covers 50 %, partial genes.

Every hit is assigned to its sample's metaWRAP refined bin, with that bin's GTDB-Tk name from S11b, and to
the Kraken2 genus of its own contig, read off the sample's own report tree. Rates are genes and markers per
megabase of that sample's set B contigs of the tier's length class, and a sample with less than
`low_yield_mb` Mb of set B primary contigs is flagged.

The diet comparison is the plant-eating public bats against the insect-eating public bats together with the
18 Nathusius bats of this study as a second insect-eating group, animal as the unit, Mann-Whitney with
Cliff's delta, at the three primary-length tiers, once with every marker of the panel and once without
hrpR, hrpS and the amylovoran ams genes. Holm runs over every row of the comparison table. The same code is
run again on the earlier 18- and 21-sample sets so the change is the sample addition alone.
"""
import collections
import csv
import glob
import gzip
import importlib.util
import json
import os
import statistics
import sys

SEP = "__"
csv.field_size_limit(10 ** 7)
NATHUSIUS = "Nathusius bat"


def die(msg):
    sys.exit(f"public_bat_plant_markers_23: {msg}")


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


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def pam_module(cfg):
    """The plant-association marker script of commit db03ee3, reused as it stands."""
    if cfg["script_dir"] not in sys.path:
        sys.path.insert(0, cfg["script_dir"])
    return load_module(f"{cfg['script_dir']}/plant_association_markers.py", "plant_association_markers")


def length_class(cfg, n):
    lo, hi = int(cfg["short_contig_bp"][0]), int(cfg["short_contig_bp"][1])
    if n >= hi:
        return "long"
    return "short" if n >= lo else None


# ------------------------------------------------------------------ Kraken2 labels


def report_tree(report_path):
    """taxid -> (domain label, genus name) for every taxon of one Kraken2 report.

    The domain is `contig_domain_common.report_lineage`'s, unchanged. The genus is the name of the first
    rank `G` taxon on the path from the root, read off the same indented tree, so no taxonomy dump is
    needed and the two labels cannot disagree about a contig.
    """
    out, stack = {}, []
    with open(report_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            names = [n for _rank, n in stack]
            dom = next((label for taxon, label in
                        (("Bacteria", "bacteria"), ("Archaea", "archaea"),
                         ("Eukaryota", "eukaryota"), ("Viruses", "viruses")) if taxon in names),
                       "unclassified")
            genus = next((n for rank, n in stack if rank == "G"), "")
            out[f[4]] = (dom, genus)
    return out


def contig_labels(cfg, sample):
    """contig -> (domain, genus), exactly as the public plant-marker run reads the domain."""
    tree = report_tree(f"{cfg['public_dir']}/{sample}/kraken2/report.txt")
    out = {}
    with gzip.open(f"{cfg['public_dir']}/{sample}/kraken2/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            status, contig, taxid = f[0], f[1], f[2]
            if status == "U" or taxid == "0":
                out[contig] = ("unclassified", "")
            else:
                out[contig] = tree.get(taxid, ("unclassified", ""))
    return out


# ------------------------------------------------------------------ gene calling


def genes(cfg, sample, which, out_faa, threads):
    """pyrodigal meta mode on one sample's set B contigs of one length class.

    Delegates to the plant-association run's own `public_genes`, so DL2205 and SZ2201 are called with the
    settings every other public bat sample was called with. The sample's run folder is only read.
    """
    if sample not in cfg["new_gene_samples"]:
        die(f"{sample} already has proteins; only {cfg['new_gene_samples']} are called here")
    pam = pam_module(cfg)
    pam.public_genes(
        {"short_contig_bp": cfg["short_contig_bp"], "domains": cfg["domains"],
         "public_dir": cfg["public_dir"], "script_dir": cfg["script_dir"]},
        sample, which, out_faa, threads)


# ------------------------------------------------------------------ query assembly


def protein_source(cfg, sample, which):
    """Where this sample's proteins of one length class already are, or this rule's own folder."""
    if sample in cfg["new_gene_samples"]:
        return f"{cfg['own_genes_dir'].rstrip('/')}/{which}/{sample}.faa", "this rule"
    if which == "long":
        if sample in cfg["ppm_samples"]:
            return f"{cfg['ppm_genes_dir'].rstrip('/')}/{sample}.faa", "plant-pathogen run 399f947"
        return f"{cfg['pam_work'].rstrip('/')}/long/{sample}.faa", "plant-association run 6c0f0e2"
    return f"{cfg['pam_work'].rstrip('/')}/short/{sample}.faa", "plant-association run 6c0f0e2"


def query(cfg, work_dir, out_genes, out_denom, out_ppm_faa, out_pam_faa):
    """The 23-sample gene table and set B denominators, and the two FASTAs that still have to be searched.

    `ppm_new.faa` is what the plant-pathogen panel has never seen: the >= 1.5 kb proteins of the five
    samples missing from that run and the 500-1499 bp proteins of all 23, since that panel was only ever
    searched at the primary length. `pam_new.faa` is the two new samples, both length classes.
    """
    os.makedirs(work_dir, exist_ok=True)
    samples = list(cfg["samples"])
    ppm_need = set(cfg["samples"]) - set(cfg["ppm_samples"])
    pam_need = set(cfg["new_gene_samples"])
    counts, source_rows = collections.Counter(), []

    with open(out_ppm_faa, "w") as ppm_faa, open(out_pam_faa, "w") as pam_faa, \
            gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["cohort", "sample", "contig", "contig_bp", "domain", "kraken2_genus", "length_class",
                    "gene", "query"])
        for s in samples:
            labels = contig_labels(cfg, s)
            lengths = {r["contig"]: int(r["length"])
                       for r in rd(f"{cfg['public_dir']}/{s}/contig_labels.tsv.gz")}
            for c, n in lengths.items():
                lc = length_class(cfg, n)
                if lc and labels[c][0] in set(cfg["domains"]):
                    counts[(s, lc, labels[c][0])] += n
            for which in ("long", "short"):
                path, origin = protein_source(cfg, s, which)
                if not os.path.exists(path):
                    die(f"{s} {which}: missing {path}")
                n_genes = 0
                with open(path) as fh:
                    for line in fh:
                        if line.startswith(">"):
                            q = line[1:].strip().split()[0]
                            sample_q, gene = q.split(SEP, 1)
                            if sample_q != s:
                                die(f"{path}: query {q} is not sample {s}")
                            contig = gene.rsplit("_", 1)[0]
                            if contig not in lengths:
                                die(f"{s}: gene {gene} is on contig {contig}, not in the assembly")
                            if length_class(cfg, lengths[contig]) != which:
                                die(f"{s}: {contig} is {lengths[contig]} bp in the {which} FASTA")
                            dom, genus = labels[contig]
                            w.writerow(["public_bats", s, contig, lengths[contig], dom, genus, which,
                                        gene, q])
                            n_genes += 1
                        if which == "short" or s in ppm_need:
                            ppm_faa.write(line)
                        if s in pam_need:
                            pam_faa.write(line)
                source_rows.append([s, which, origin, path, n_genes])
                print(f"{s}\t{which}\t{n_genes} genes\t{origin}", file=sys.stderr)

    wr(out_denom, ["sample", "length_class", "domain", "contig_bp"],
       [[s, lc, d, bp] for (s, lc, d), bp in sorted(counts.items())])
    wr(f"{work_dir}/protein_sources.tsv", ["sample", "length_class", "source", "path", "proteins"],
       source_rows)


# ------------------------------------------------------------------ panels


def ppm_panel(cfg):
    """(panel order, marker -> family, decoys, family -> (name, specific)) of the plant-pathogen panel."""
    rank, fam, families = {}, {}, {}
    decoy_families = {f["family_id"] for f in cfg["ppm_families"] if f["decoy"]}
    for f in cfg["ppm_families"]:
        families[f["family_id"]] = (f["name"], bool(f["specific"]))
    for r in cfg["ppm_references"]:
        mk = r["marker"]
        if mk not in rank:
            rank[mk], fam[mk] = len(rank), r["family"]
        elif fam[mk] != r["family"]:
            die(f"plant-pathogen marker {mk} is listed in two families")
    decoys = {m for m, f in fam.items() if f in decoy_families}
    return rank, fam, decoys, families


def pam_panel(cfg):
    """The same for the plant-association panel, read from its pinned panel table."""
    rank, fam, role, families = {}, {}, {}, {}
    for r in rd(cfg["pam_panel_tsv"]):
        mk = r["marker"]
        families.setdefault(r["family_id"], (r["family_name"], r["specific"] == "true"))
        if mk not in rank:
            rank[mk], fam[mk], role[mk] = len(rank), r["family_id"], r["role"]
        elif fam[mk] != r["family_id"]:
            die(f"plant-association marker {mk} is listed in two families")
    decoys = {m for m, rl in role.items() if rl == "decoy"}
    return rank, fam, decoys, families


# ------------------------------------------------------------------ marker call


def best_markers(paths, rank, decoys, max_evalue, min_id, min_qc, min_sc, wanted=None):
    """query -> call, over several hit files, with the decoy rule of commit a429c2e unchanged."""
    best, best_marker, rejected = {}, {}, 0
    for path in paths:
        for r in rd(path):
            q = r["qseqid"]
            if wanted is not None and q.split(SEP, 1)[0] not in wanted:
                continue
            evalue, pident = float(r["evalue"]), float(r["pident"])
            qcov, scov = float(r["qcovhsp"]), float(r["scovhsp"])
            if evalue > max_evalue or pident < min_id or qcov < min_qc or scov < min_sc:
                rejected += 1
                continue
            marker, accession = r["sseqid"].split("|", 1)
            if marker not in rank:
                die(f"hit to {r['sseqid']}: marker {marker!r} is not in the panel")
            key = (evalue, -float(r["bitscore"]), rank[marker])
            call = (marker, accession, pident, qcov, scov, evalue, float(r["bitscore"]))
            if q not in best or key < best[q][0]:
                best[q] = (key, call)
            if marker not in decoys:
                if q not in best_marker or key < best_marker[q][0]:
                    best_marker[q] = (key, call)
    kept, to_decoy = {}, {}
    for q, (_, call) in best.items():
        if call[0] in decoys:
            runner_up = best_marker.get(q)
            if runner_up is not None:
                to_decoy.setdefault(runner_up[1][0], []).append(q)
            continue
        kept[q] = call
    return kept, to_decoy, rejected


def better(call, current):
    return current is None or (call[6], call[2], call[3]) > (current[6], current[2], current[3])


def num(x, nd=3):
    return "NA" if x is None else f"{x:.{nd}f}"


# ------------------------------------------------------------------ tables


def public_bins(cfg, samples):
    """(sample, contig) -> bin, and (sample, bin) -> the S11b row, for the public bats' refined bins."""
    contig_bin = {}
    for s in samples:
        for fa in sorted(glob.glob(f"{cfg['public_dir']}/{s}/bins/refined_bins/*.fa")):
            name = os.path.basename(fa)[:-3]
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        contig_bin[(s, line[1:].split()[0])] = name
    s11 = {(r["sample"], r["bin"]): r for r in rd(cfg["s11_bins"])}
    if len(s11) != int(cfg["expected_s11_bins"]):
        die(f"{len(s11)} bins in {cfg['s11_bins']}, expected {cfg['expected_s11_bins']}")
    missing = {(s, b) for (s, _c), b in contig_bin.items()} - set(s11)
    if missing:
        die(f"{len(missing)} refined bins are not in S11b, e.g. {sorted(missing)[0]}")
    return contig_bin, s11


def tables(cfg, s10_path, out_dir):
    st = load_module(s10_path, "supplement_s10")
    os.makedirs(out_dir, exist_ok=True)
    samples = list(cfg["samples"])
    bacteria = cfg["bacteria_domain"]
    tiers = cfg["tiers"]
    long_tiers = [t for t in tiers if t["length_class"] == "long"]

    panels = {
        "plant_pathogen": dict(zip(("rank", "fam", "decoys", "families"), ppm_panel(cfg)),
                               hits=list(cfg["ppm_hits"]), animal_hits=list(cfg["ppm_animal_hits"]),
                               animal_genes=cfg["ppm_animal_genes"], label="plant-pathogen panel a429c2e"),
        "plant_association": dict(zip(("rank", "fam", "decoys", "families"), pam_panel(cfg)),
                                  hits=list(cfg["pam_hits"]), animal_hits=list(cfg["pam_hits"]),
                                  animal_genes=cfg["pam_animal_genes"],
                                  label="plant-association panel db03ee3"),
    }

    # ---------- the 23 public bats
    gene = {}
    for r in rd(cfg["gene_table"]):
        gene[r["query"]] = r
    denom = collections.defaultdict(float)
    for r in rd(cfg["denominator"]):
        denom[(r["sample"], r["length_class"])] += int(r["contig_bp"])

    diet = {r["sample_alias"]: r for r in rd(cfg["diet_table"]) if r["sample_alias"] in set(samples)}
    if len(diet) != len(samples):
        die(f"{len(diet)} of {len(samples)} samples in {cfg['diet_table']}")
    plant_eating = sorted(s for s in samples if diet[s]["diet"] in cfg["plant_diets"])
    insect_public = sorted(s for s in samples if diet[s]["diet"] in cfg["insect_diets"])
    if len(plant_eating) + len(insect_public) != len(samples):
        die("a public bat sample is neither plant- nor insect-eating")
    low_yield = {s for s in samples if denom.get((s, "long"), 0.0) / 1e6 < float(cfg["low_yield_mb"])}

    contig_bin, s11 = public_bins(cfg, samples)

    # ---------- the 18 Nathusius bats of this study, the second insect-eating group
    s1 = {r["run_accession"]: r for r in rd(cfg["s1_samples"])}
    nathusius = [r for r in s1 if s1[r]["host"] == NATHUSIUS]
    if len(nathusius) != int(cfg["expected_nathusius"]):
        die(f"{len(nathusius)} Nathusius bats, expected {cfg['expected_nathusius']}")
    animal_denom = collections.defaultdict(float)
    for r in rd(cfg["animal_denominator"]):
        animal_denom[(r["unit"], r["length_class"])] += int(r["contig_bp"])

    excluded = set(cfg["excluded_markers"])

    sample_rows, bin_rows, tier_rows, comp_rows, source_rows = [], [], [], [], []
    contig_files, summary = {}, []

    for panel_id, P in sorted(panels.items()):
        rank, fam, decoys, families = P["rank"], P["fam"], P["decoys"], P["families"]
        markers = [m for m in rank if m not in decoys]
        missing_excluded = excluded & set(rank)
        # Per-animal rates of the Nathusius bats need this panel's calls on the animal cohort too. Their
        # genes are only the >= 1.5 kb ones, which is exactly what the three long tiers use.
        animal_gene = {}
        for r in rd(P["animal_genes"]):
            unit = r.get("run_accession") or r.get("unit")
            if unit in set(nathusius) and r.get("length_class", "long") == "long":
                animal_gene[r["query"]] = (unit, r["domain"])

        for tier in tiers:
            tid, lc = tier["tier_id"], tier["length_class"]
            kept, dropped, rejected = best_markers(
                P["hits"], rank, decoys, float(cfg["max_evalue"]), float(tier["min_identity"]),
                float(tier["min_query_cover"]), float(tier["min_subject_cover"]), wanted=set(samples))
            rows = []
            bin_best, bin_genes = {}, collections.Counter()
            unit_genes = collections.Counter()
            unit_markers = collections.defaultdict(set)
            n_decoy = 0
            for qs in dropped.values():
                n_decoy += sum(1 for q in qs if q in gene and gene[q]["length_class"] == lc)

            for q, call in kept.items():
                g = gene.get(q)
                if g is None:
                    die(f"query {q} is not in the 23-sample gene table")
                if g["length_class"] != lc:
                    continue
                marker, accession, pident, qcov, scov, evalue, bits = call
                s, contig = g["sample"], g["contig"]
                bname = contig_bin.get((s, contig), "")
                b = s11.get((s, bname)) if bname else None
                d = diet[s]
                rows.append([
                    panel_id, tid, s, "public_bats", d["host_species"], d["diet"],
                    "plant_eating" if s in plant_eating else "insect_eating", d["project"],
                    "yes" if s in low_yield else "no",
                    contig, g["contig_bp"], g["domain"], g["kraken2_genus"] or "NA", lc,
                    "yes" if tier["partial_gene"] else "no",
                    bname or "NA", b["gtdb_name"] if b else "NA", b["gtdb_genus"] if b else "NA",
                    b["quality"] if b else "NA", b["completeness"] if b else "NA",
                    g["gene"], marker, fam[marker], "yes" if families[fam[marker]][1] else "no",
                    "yes" if marker in excluded else "no",
                    accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}",
                    f"{bits:.1f}"])
                unit_genes[(s, marker)] += 1
                unit_markers[s].add(marker)
                if bname:
                    key = (s, bname, marker)
                    bin_genes[key] += 1
                    if better(call, bin_best.get(key)):
                        bin_best[key] = call + (contig,)
            contig_files[f"markers_by_contig_{panel_id}_{tid}.tsv.gz"] = rows

            for s in samples:
                mb = denom.get((s, lc), 0.0) / 1e6
                for which, keep in (("all", None), ("no_hrpR_hrpS_ams", excluded)):
                    gset = sum(n for (u, m), n in unit_genes.items()
                               if u == s and (keep is None or m not in keep))
                    mset = {m for m in unit_markers.get(s, ()) if keep is None or m not in keep}
                    d = diet[s]
                    sample_rows.append([
                        panel_id, tid, which, s, "public_bats", d["host_species"], d["diet"],
                        "plant_eating" if s in plant_eating else "insect_eating", d["project"],
                        num(mb), "yes" if s in low_yield else "no",
                        gset, len(mset), len(markers) - (len(missing_excluded) if keep else 0),
                        num(gset / mb) if mb else "NA", num(len(mset) / mb) if mb else "NA"])

            for (s, bname, mk), call in sorted(bin_best.items()):
                b = s11[(s, bname)]
                bin_rows.append([panel_id, tid, s, bname, b["gtdb_name"], b["gtdb_genus"],
                                 b["gtdb_lowest_rank"], b["quality"], b["completeness"],
                                 b["contamination"], b["in_analysis_set"], mk, fam[mk],
                                 "yes" if families[fam[mk]][1] else "no", bin_genes[(s, bname, mk)],
                                 call[7], call[1], f"{call[2]:.1f}", f"{call[3]:.1f}", f"{call[4]:.1f}",
                                 f"{call[5]:.3g}", f"{call[6]:.1f}"])

            in_bin = sum(1 for r in rows if r[15] != "NA")
            tier_rows.append([panel_id, tid, tier["min_identity"], tier["min_query_cover"],
                              tier["min_subject_cover"], lc, "yes" if tier["partial_gene"] else "no",
                              len(rows), sum(1 for r in rows if r[11] == bacteria),
                              sum(1 for r in rows if r[11] != bacteria), in_bin, n_decoy, rejected,
                              len({r[21] for r in rows}), len(markers)])
            summary.append(f"{panel_id}/{tid}: {len(rows)} marker genes, {in_bin} in a bin, "
                           f"{len({r[21] for r in rows})} markers")

        # ---------- diet comparison, this panel, the three primary-length tiers
        for tier in long_tiers:
            tid = tier["tier_id"]
            pub = best_markers(P["hits"], rank, decoys, float(cfg["max_evalue"]),
                               float(tier["min_identity"]), float(tier["min_query_cover"]),
                               float(tier["min_subject_cover"]), wanted=set(samples))[0]
            ani = best_markers(P["animal_hits"], rank, decoys, float(cfg["max_evalue"]),
                               float(tier["min_identity"]), float(tier["min_query_cover"]),
                               float(tier["min_subject_cover"]), wanted=set(nathusius))[0]
            rates = {}
            for which, keep in (("all", None), ("no_hrpR_hrpS_ams", excluded)):
                per = collections.Counter()
                marks = collections.defaultdict(set)
                for q, call in pub.items():
                    g = gene.get(q)
                    if g is None or g["length_class"] != "long":
                        continue
                    if keep and call[0] in keep:
                        continue
                    per[g["sample"]] += 1
                    marks[g["sample"]].add(call[0])
                for q, call in ani.items():
                    a = animal_gene.get(q)
                    if a is None:
                        continue
                    if keep and call[0] in keep:
                        continue
                    per[a[0]] += 1
                    marks[a[0]].add(call[0])
                rates[which] = (per, marks)

            for which, (per, marks) in sorted(rates.items()):
                for scope, units in (("23_samples", samples),
                                     ("prior_run", list(cfg[f"{panel_id}_prior_samples"]))):
                    plant = [u for u in plant_eating if u in set(units)]
                    insect = [u for u in insect_public if u in set(units)] + nathusius

                    def rate(u, measure):
                        mb = (denom.get((u, "long"), 0.0) if u in set(samples)
                              else animal_denom.get((u, "long"), 0.0)) / 1e6
                        if not mb:
                            return None
                        v = per[u] if measure == "genes" else len(marks.get(u, ()))
                        return v / mb

                    for measure in ("genes", "markers"):
                        x = [v for v in (rate(u, measure) for u in plant) if v is not None]
                        y = [v for v in (rate(u, measure) for u in insect) if v is not None]
                        if not x or not y:
                            continue
                        u_stat, p, _how = st.mann_whitney(x, y)
                        d, lo, hi = st.cliffs_delta_ci(x, y)
                        comp_rows.append({
                            "panel": panel_id, "tier": tid, "marker_set": which, "sample_set": scope,
                            "comparison": "plant-eating vs insect-eating bat",
                            "measure": f"{measure}_per_mb", "group1": "plant_eating",
                            "group2": "insect_eating", "n1": len(x), "n2": len(y),
                            "n2_public": len([u for u in insect if u in set(samples)]),
                            "n2_nathusius": len(nathusius),
                            "median1": num(statistics.median(x)), "median2": num(statistics.median(y)),
                            "range1": f"{min(x):.3f}-{max(x):.3f}", "range2": f"{min(y):.3f}-{max(y):.3f}",
                            "statistic": num(u_stat, 1), "p_value": p, "effect": num(d),
                            "ci_low": num(lo), "ci_high": num(hi)})

    for r in rd(cfg["protein_sources"]):
        source_rows.append([r["sample"], r["length_class"], r["source"], r["path"], r["proteins"]])

    # Holm over every row of the comparison table, the convention of run 6c0f0e2.
    live = [r for r in comp_rows if r["sample_set"] == "23_samples"]
    for r, p in zip(live, st.holm([r["p_value"] for r in live])):
        r["p_holm"] = p
    prior = [r for r in comp_rows if r["sample_set"] != "23_samples"]
    for r, p in zip(prior, st.holm([r["p_value"] for r in prior])):
        r["p_holm"] = p

    # ---------- write
    contig_cols = ["panel", "tier", "sample", "cohort", "host_species", "diet", "diet_group", "study",
                   "low_set_b_yield", "contig", "contig_bp", "domain", "kraken2_genus", "length_class",
                   "partial_gene", "bin", "gtdb_name", "gtdb_genus", "bin_quality", "bin_completeness",
                   "gene", "marker", "family_id", "specific", "excluded_marker", "reference_accession",
                   "identity", "query_cover", "subject_cover", "evalue", "bitscore"]
    for name, rr in sorted(contig_files.items()):
        wr(f"{out_dir}/{name}", contig_cols, rr)
    wr(f"{out_dir}/markers_by_sample.tsv",
       ["panel", "tier", "marker_set", "sample", "cohort", "host_species", "diet", "diet_group", "study",
        "set_b_mb", "low_set_b_yield", "genes", "markers", "panel_markers", "genes_per_mb",
        "markers_per_mb"], sample_rows)
    wr(f"{out_dir}/markers_by_bin.tsv",
       ["panel", "tier", "sample", "bin", "gtdb_name", "gtdb_genus", "gtdb_lowest_rank", "quality",
        "completeness", "contamination", "in_analysis_set", "marker", "family_id", "specific", "genes",
        "best_contig", "reference_accession", "identity", "query_cover", "subject_cover", "evalue",
        "bitscore"], bin_rows)
    wr(f"{out_dir}/tier_summary.tsv",
       ["panel", "tier", "min_identity", "min_query_cover", "min_subject_cover", "length_class",
        "partial_gene", "marker_genes", "genes_bacteria", "genes_unclassified", "genes_in_bin",
        "genes_dropped_to_decoy", "hits_rejected", "markers_found", "panel_markers"], tier_rows)
    wr(f"{out_dir}/protein_sources.tsv", ["sample", "length_class", "source", "path", "proteins"],
       source_rows)
    comp_cols = ["panel", "tier", "marker_set", "sample_set", "comparison", "measure", "group1", "group2",
                 "n1", "n2", "n2_public", "n2_nathusius", "median1", "median2", "range1", "range2",
                 "statistic", "p_value", "p_holm", "effect", "ci_low", "ci_high"]
    wr(f"{out_dir}/comparisons.tsv", comp_cols,
       [[st.fmt_p(r[c]) if c in ("p_value", "p_holm") else r[c] for c in comp_cols] for r in comp_rows])

    # ---------- what the added samples changed
    key = ("panel", "tier", "marker_set", "measure")
    by = {}
    for r in comp_rows:
        by.setdefault(tuple(r[k] for k in key), {})[r["sample_set"]] = r
    change_rows = []
    for k, v in sorted(by.items()):
        a, b = v.get("prior_run"), v.get("23_samples")
        if not a or not b:
            continue
        change_rows.append(list(k) + [a["n1"], b["n1"], a["n2"], b["n2"], a["median1"], b["median1"],
                                      a["median2"], b["median2"], st.fmt_p(a["p_value"]),
                                      st.fmt_p(b["p_value"]), st.fmt_p(a["p_holm"]),
                                      st.fmt_p(b["p_holm"]), a["effect"], b["effect"],
                                      "yes" if (a["p_holm"] < 0.05) != (b["p_holm"] < 0.05) else "no"])
    wr(f"{out_dir}/comparison_changes.tsv",
       list(key) + ["n1_prior", "n1_23", "n2_prior", "n2_23", "median1_prior", "median1_23",
                    "median2_prior", "median2_23", "p_prior", "p_23", "p_holm_prior", "p_holm_23",
                    "effect_prior", "effect_23", "holm_significance_changed"], change_rows)

    print("; ".join(summary), file=sys.stderr)
    print(f"{len(live)} comparison rows on 23 samples, Holm < 0.05: "
          f"{sum(r['p_holm'] < 0.05 for r in live)}", file=sys.stderr)


# ------------------------------------------------------------------ entry


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    cfg = load_settings(args[0])
    if mode == "genes":
        genes(cfg, args[1], args[2], args[3], int(args[4]))
    elif mode == "query":
        query(cfg, *args[1:])
    elif mode == "tables":
        tables(cfg, args[1], args[2])
    else:
        die(f"unknown mode {mode}")
