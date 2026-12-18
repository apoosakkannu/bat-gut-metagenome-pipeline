"""Plant-association marker search (rule `plant_association_markers`).

usage:
  plant_association_markers.py animals      SETTINGS OUT_FAA OUT_GENES OUT_DENOM
  plant_association_markers.py public_genes SETTINGS SAMPLE long|short OUT_FAA THREADS
  plant_association_markers.py public       SETTINGS WORK_DIR OUT_FAA OUT_GENES OUT_DENOM
  plant_association_markers.py controls     SETTINGS OUT_FAA OUT_GENES
  plant_association_markers.py tables       SETTINGS S10 OUT_DIR

The panel is `resources/plant_association_markers/plant_association_panel.tsv` + `.faa` of commit db03ee3,
read as it stands: families, markers, decoys and the `specific` column come from that table, never from the
config. Code, search settings, decoy rule and bin assignment are those of the plant-pathogen marker search of
commit a429c2e (`plant_pathogen_markers.py`):

  * DIAMOND blastp is asked for a looser set (e-value 1e-5, identity 25) than any tier keeps, so the
    acceptance thresholds live in one place and the rejected hits stay visible in hits.tsv.gz;
  * one marker per gene - the accepted hit with the lowest e-value, ties by bitscore and then by the panel
    order of the table, so the call does not depend on the DIAMOND output order;
  * a gene whose best accepted hit is a decoy is not a marker gene however well it also hits a marker, and
    the genes lost that way are counted per marker;
  * a contig is in a bin when it is in one of that run's refined-bin FASTAs.

Four cohorts share one search:

  animals      the 60 binned animals of S1 and Blank2, Stage 3c pyrodigal meta calls on the MEGAHIT contigs,
               Kraken2 domain from contig_domain_labels.tsv.gz;
  public_bats  the 18 finished public_bats samples of the plant-marker run's sample list. The proteins of the
               contigs >= 1.5 kb are the ones that run already wrote (results/plant_pathogen_markers_public/
               genes/); the 500-1499 bp contigs are called here, into this rule's own folders. Nothing is
               written into results/public_bats, its logs or its config;
  ceiling      the 59 plant reference genomes of results/plant_marker_tree_inventory/genomes.tsv, 11 of them
               the Erwiniaceae panel, proteins as the tree inventory called them (pyrodigal single genome);
  floor        the 62 Escherichia pathotype references, proteins as escherichia_pathotype called them.

Tiers (`tiers` in the config, applied in the tables step, never in the search):

  primary  contigs >= 1500 bp, identity >= 80, query and subject cover >= 80;
  sens60   contigs >= 1500 bp, identity >= 60, query and subject cover >= 80;
  sens40   contigs >= 1500 bp, identity >= 40, query and subject cover >= 50;
  short    contigs 500-1499 bp, identity >= 40, query and subject cover >= 50, every gene marked a partial
           gene: a 500-1499 bp contig cannot hold a full-length copy of most of the panel.

Scope: the main tables are the Kraken2-Bacteria contigs. The Kraken2-unclassified contigs of the same length
window are a separate sensitivity file, never pooled with them. Reference genomes have no Kraken2 label and
are always in scope.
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
M, B = "Mallard", "Nathusius bat"
HOST_ORDER = ("Mallard", "Nathusius bat", "Black bird", "Wood pigeon")


def die(msg):
    sys.exit(f"plant_association_markers: {msg}")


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


def panel(cfg):
    """(markers in panel order, marker -> family, marker -> role, family -> (name, specific))."""
    rank, fam, role, families = {}, {}, {}, {}
    for r in rd(cfg["panel_tsv"]):
        mk = r["marker"]
        families.setdefault(r["family_id"], (r["family_name"], r["specific"] == "true"))
        if mk not in rank:
            rank[mk], fam[mk], role[mk] = len(rank), r["family_id"], r["role"]
        elif fam[mk] != r["family_id"]:
            die(f"marker {mk} is listed in two families")
    return rank, fam, role, families


def all_public(cfg):
    """The public bat samples of the search: the plant-marker run's list plus the ones that finished later."""
    return list(cfg["public_samples"]) + list(cfg["public_extra_samples"])


def length_class(cfg, n):
    lo, hi = int(cfg["short_contig_bp"][0]), int(cfg["short_contig_bp"][1])
    if n >= hi:
        return "long"
    return "short" if n >= lo else None


def contig_lengths(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                f = line[1:].split()
                lengths[f[0]] = int(next(x for x in f if x.startswith("len=")).split("=")[1])
    return lengths


def denom_rows(counts):
    """counts[(unit, length_class, domain)] = bp -> table rows."""
    return [[u, lc, d, bp] for (u, lc, d), bp in sorted(counts.items())]


# ------------------------------------------------------------------ animals


def animals(cfg, out_faa, out_genes, out_denom):
    runs = list(cfg["animal_runs"]) + [cfg["blank_run"]]
    domains, asm = set(cfg["domains"]), cfg["assembly_dir"].rstrip("/")
    labels = collections.defaultdict(dict)
    want = set(runs)
    for r in rd(cfg["labels"]):
        if r["run_accession"] in want:
            labels[r["run_accession"]][r["contig"]] = r["domain"]

    counts = collections.Counter()
    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["cohort", "unit", "contig", "contig_bp", "domain", "length_class", "gene", "query"])
        for run in runs:
            lengths = contig_lengths(f"{asm}/{run}/megahit/asm/{run}.contigs.fa")
            missing = set(lengths) - set(labels[run])
            if missing:
                die(f"{run}: {len(missing)} contigs without a domain label, e.g. {sorted(missing)[0]}")
            keep = {}
            for c, n in lengths.items():
                lc = length_class(cfg, n)
                if lc and labels[run][c] in domains:
                    keep[c] = lc
                    counts[(run, lc, labels[run][c])] += n
            n_genes, write = 0, False
            with open(f"{asm}/{run}/genes/{run}.faa") as fh:
                for line in fh:
                    if line.startswith(">"):
                        gene = line[1:].split("#")[0].split()[0]
                        contig = gene.rsplit("_", 1)[0]
                        if contig not in lengths:
                            die(f"{run}: gene {gene} on contig {contig} missing from the assembly")
                        write = contig in keep
                        if write:
                            q = f"{run}{SEP}{gene}"
                            faa.write(f">{q}\n")
                            w.writerow(["animals", run, contig, lengths[contig], labels[run][contig],
                                        keep[contig], gene, q])
                            n_genes += 1
                    elif write:
                        faa.write(line)
            print(f"{run}\t{len(keep)} contigs\t{n_genes} genes", file=sys.stderr)
    wr(out_denom, ["unit", "length_class", "domain", "contig_bp"], denom_rows(counts))


# ------------------------------------------------------------------ public bats


def contig_records(path):
    """(contig, sequence) of a MEGAHIT assembly, in file order."""
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if name:
        yield name, "".join(seq)


def public_domains(cfg, sample):
    """contig -> domain, read exactly as plant_pathogen_markers_public reads it.

    The public_bats Kraken2 rule runs without `--use-names`, so column 3 of contigs.tsv.gz is the taxid and
    the domain has to come off the sample's own report tree (`contig_domain_common.report_lineage`).
    """
    if cfg["script_dir"] not in sys.path:
        sys.path.insert(0, cfg["script_dir"])
    from contig_domain_common import report_lineage  # noqa: E402

    lineage = report_lineage(f"{cfg['public_dir']}/{sample}/kraken2/report.txt")
    out = {}
    with gzip.open(f"{cfg['public_dir']}/{sample}/kraken2/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            status, contig, taxid = f[0], f[1], f[2]
            out[contig] = ("unclassified" if status == "U" or taxid == "0"
                           else lineage.get(taxid, ("unclassified", ""))[0])
    return out


def public_genes(cfg, sample, which, out_faa, threads):
    """pyrodigal meta-mode on one public bat sample's in-scope contigs of one length class.

    `which` is `short` (500-1499 bp) for every sample, and `long` (>= 1500 bp) only for the samples that
    finished after `plant_pathogen_markers_public` ran and therefore have no proteins there. The settings
    are that rule's: meta mode, the bacteria-only domain filter, ThreadPool over the kept contigs. Output
    goes to this rule's own folder; results/public_bats is only read.
    """
    from multiprocessing.pool import ThreadPool

    import pyrodigal

    lo, hi = int(cfg["short_contig_bp"][0]), int(cfg["short_contig_bp"][1])
    domains = set(cfg["domains"])
    labels = public_domains(cfg, sample)
    kept = []
    for contig, seq in contig_records(f"{cfg['public_dir']}/{sample}/{sample}.contigs.fa"):
        if contig not in labels:
            die(f"{sample}: contig {contig} has no Kraken2 row")
        n = len(seq)
        want = n >= hi if which == "long" else lo <= n < hi
        if want and labels[contig] in domains:
            kept.append((contig, seq))

    finder = pyrodigal.GeneFinder(meta=True)
    with ThreadPool(threads) as pool:
        calls = pool.map(lambda r: finder.find_genes(r[1].encode()), kept, chunksize=64)

    n_genes = 0
    with open(out_faa, "w") as faa:
        for (contig, _seq), found in zip(kept, calls):
            for i, protein in enumerate(found, 1):
                faa.write(f">{sample}{SEP}{contig}_{i}\n{protein.translate()}\n")
                n_genes += 1
    print(f"{sample}\t{len(kept)} {which} contigs\t{n_genes} genes", file=sys.stderr)


def public(cfg, work_dir, out_faa, out_genes, out_denom):
    """One FASTA and gene table for the public bats, both length classes.

    `public_samples` are the samples `plant_pathogen_markers_public` already called: their >= 1.5 kb
    proteins are read from that run as they stand. `public_extra_samples` finished afterwards and have no
    proteins there, so both of their length classes are called by this rule instead. Either way the short
    class is this rule's own, and results/public_bats is only read.
    """
    extra = list(cfg["public_extra_samples"])
    counts = collections.Counter()
    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["cohort", "unit", "contig", "contig_bp", "domain", "length_class", "gene", "query"])
        for s in all_public(cfg):
            labels = public_domains(cfg, s)
            lengths = {r["contig"]: int(r["length"])
                       for r in rd(f"{cfg['public_dir']}/{s}/contig_labels.tsv.gz")}
            for c, n in lengths.items():
                lc, dom = length_class(cfg, n), labels[c]
                if lc and dom in set(cfg["domains"]):
                    counts[(s, lc, dom)] += n
            counted = {"long": 0, "short": 0}
            if s in extra:
                sources = [("long", f"{work_dir}/long/{s}.faa"), ("short", f"{work_dir}/short/{s}.faa")]
            else:
                # The proteins the public plant-marker run already wrote, read only, with its own table.
                for r in rd(f"{cfg['public_genes_dir']}/{s}.genes.tsv.gz"):
                    bp = int(r["contig_bp"])
                    if length_class(cfg, bp) != "long":
                        die(f"{s}: {r['contig']} is {bp} bp in the public gene table")
                    w.writerow(["public_bats", s, r["contig"], bp, r["domain"], "long", r["gene"],
                                r["query"]])
                    counted["long"] += 1
                with open(f"{cfg['public_genes_dir']}/{s}.faa") as fh:
                    for line in fh:
                        faa.write(line)
                sources = [("short", f"{work_dir}/short/{s}.faa")]
            for lc, path in sources:
                with open(path) as fh:
                    for line in fh:
                        faa.write(line)
                        if line.startswith(">"):
                            q = line[1:].strip()
                            gene = q.split(SEP, 1)[1]
                            contig = gene.rsplit("_", 1)[0]
                            if length_class(cfg, lengths[contig]) != lc:
                                die(f"{s}: {contig} is {lengths[contig]} bp in the {lc} FASTA")
                            w.writerow(["public_bats", s, contig, lengths[contig], labels[contig],
                                        lc, gene, q])
                            counted[lc] += 1
            print(f"{s}\t{counted['long']} long genes\t{counted['short']} short genes", file=sys.stderr)
    wr(out_denom, ["unit", "length_class", "domain", "contig_bp"], denom_rows(counts))


# ------------------------------------------------------------------ controls


def controls(cfg, out_faa, out_genes):
    """Ceiling (59 plant reference genomes) and floor (62 Escherichia references), proteins as they stand."""
    erw = set(cfg["erwiniaceae_references"])
    units = []
    for r in rd(cfg["ceiling_genomes"]):
        units.append(("ceiling", r["label"], r["accession"], r["organism"],
                      "yes" if r["label"] in erw else "no",
                      f"{cfg['ceiling_protein_dir'].rstrip('/')}/{r['label']}.faa"))
    if len(units) != int(cfg["expected_ceiling"]):
        die(f"{len(units)} ceiling genomes, expected {cfg['expected_ceiling']}")
    n_erw = sum(1 for u in units if u[4] == "yes")
    if n_erw != int(cfg["expected_erwiniaceae"]):
        die(f"{n_erw} Erwiniaceae among the ceiling genomes, expected {cfg['expected_erwiniaceae']}")
    floor = [r for r in rd(cfg["floor_proteins"]) if r["kind"] == "reference"]
    if len(floor) != int(cfg["expected_floor"]):
        die(f"{len(floor)} floor genomes, expected {cfg['expected_floor']}")
    for r in floor:
        units.append(("floor", r["genome_id"], r["genome_id"], "Escherichia pathotype reference", "no",
                      f"{cfg['floor_protein_dir'].rstrip('/')}/{os.path.basename(r['faa'])}"))

    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["cohort", "unit", "accession", "organism", "erwiniaceae", "contig", "gene", "query"])
        for cohort, label, acc, organism, is_erw, path in units:
            n = 0
            with open(path) as fh:
                for line in fh:
                    if line.startswith(">"):
                        raw = line[1:].split()[0]
                        gene = raw.split(SEP, 1)[1] if raw.startswith(label + SEP) else raw.split("|", 1)[-1]
                        q = f"{label}{SEP}{gene}"
                        faa.write(f">{q}\n")
                        w.writerow([cohort, label, acc, organism, is_erw, "NA", gene, q])
                        n += 1
                    else:
                        faa.write(line)
            if not n:
                die(f"{label}: no proteins in {path}")
    print(f"{len(units)} control genomes", file=sys.stderr)


# ------------------------------------------------------------------ marker call


def best_markers(hits_path, rank, decoys, max_evalue, min_id, min_qc, min_sc):
    """query -> call, and the genes each marker lost to a decoy, at one tier's thresholds (a429c2e rule)."""
    best, best_marker, rejected = {}, {}, 0
    for r in rd(hits_path):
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
        if r["qseqid"] not in best or key < best[r["qseqid"]][0]:
            best[r["qseqid"]] = (key, call)
        if marker not in decoys:
            if r["qseqid"] not in best_marker or key < best_marker[r["qseqid"]][0]:
                best_marker[r["qseqid"]] = (key, call)
    kept, to_decoy = {}, {}
    for q, (_, call) in best.items():
        if call[0] in decoys:
            runner_up = best_marker.get(q)
            if runner_up is not None:
                # Keep the query, not just a count: a tier reports only the drops of its own contig length
                # class, and that is not known until the gene table is read.
                to_decoy.setdefault(runner_up[1][0], []).append(q)
            continue
        kept[q] = call
    return kept, to_decoy, rejected


def better(call, current):
    return current is None or (call[6], call[2], call[3]) > (current[6], current[2], current[3])


# ------------------------------------------------------------------ tables


def num(x, nd=3):
    return "NA" if x is None else f"{x:.{nd}f}"


def load_stats(path):
    spec = importlib.util.spec_from_file_location("supplement_s10", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def bin_membership(cfg):
    """(run, contig) -> bin name, over the FULL refined-bin set, + per-bin completeness and analysis flag."""
    allbins = {}
    for r in rd(cfg["all_bins"]):
        allbins[(r["run_accession"], r["bin"])] = r
    if len(allbins) != int(cfg["expected_all_bins"]):
        die(f"{len(allbins)} bins in {cfg['all_bins']}, expected {cfg['expected_all_bins']}")
    analysis = {(r["run_accession"], r["bin"]) for r in rd(cfg["analysis_bins"])}
    if len(analysis) != int(cfg["expected_analysis_bins"]):
        die(f"{len(analysis)} analysis bins, expected {cfg['expected_analysis_bins']}")
    unknown = analysis - set(allbins)
    if unknown:
        die(f"{len(unknown)} analysis bins are not in the full bin set, e.g. {sorted(unknown)[0]}")
    contig_bin = {}
    root = cfg["all_bin_dir"].rstrip("/")
    for (run, name) in allbins:
        fa = f"{root}/{run}/refined_bins/{name}.fa"
        if not os.path.exists(fa):
            die(f"missing bin FASTA {fa}")
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    contig_bin[(run, line[1:].split()[0])] = name
    return contig_bin, allbins, analysis


def public_bin_membership(cfg):
    """(sample, contig) -> bin, for the public bats' metaWRAP refined bins (read only)."""
    out, bins = {}, {}
    for s in all_public(cfg):
        for fa in sorted(glob.glob(f"{cfg['public_dir']}/{s}/bins/refined_bins/*.fa")):
            name = os.path.basename(fa)[:-3]
            bins[(s, name)] = True
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        out[(s, line[1:].split()[0])] = name
    return out, bins


def tables(cfg, s10_path, out_dir):
    st = load_stats(s10_path)
    os.makedirs(out_dir, exist_ok=True)
    rank, fam, role, families = panel(cfg)
    decoys = {m for m, rl in role.items() if rl == "decoy"}
    markers = [m for m in rank if m not in decoys]
    bacteria = cfg["bacteria_domain"]

    # ---------- gene tables and denominators of the three cohorts
    # Every tier's marker call first, on the hit file alone, so only the genes that any tier accepts have to
    # be held: the two gene tables together are about 15 million rows and will not fit in memory as dicts.
    calls = {}
    for tier in cfg["tiers"]:
        calls[tier["tier_id"]] = best_markers(
            cfg["hits"], rank, decoys, float(cfg["max_evalue"]), float(tier["min_identity"]),
            float(tier["min_query_cover"]), float(tier["min_subject_cover"]))
    accepted = set()
    for kept, dropped, _r in calls.values():
        accepted |= set(kept)
        for qs in dropped.values():
            accepted |= set(qs)

    gene = {}
    for path in cfg["gene_tables"]:
        for r in rd(path):
            if r["query"] in accepted:
                gene[r["query"]] = r
    denom = collections.defaultdict(float)
    for path in cfg["denominators"]:
        for r in rd(path):
            denom[(r["unit"], r["length_class"], r["domain"])] += int(r["contig_bp"])

    control, ceiling_units, erw_units, floor_units = {}, set(), set(), set()
    for r in rd(cfg["control_table"]):
        if r["cohort"] == "ceiling":
            ceiling_units.add(r["unit"])
            if r["erwiniaceae"] == "yes":
                erw_units.add(r["unit"])
        else:
            floor_units.add(r["unit"])
        if r["query"] in accepted:
            control[r["query"]] = (r["cohort"], r["unit"], r["erwiniaceae"])

    contig_bin, allbins, analysis = bin_membership(cfg)
    pub_contig_bin, _pub_bins = public_bin_membership(cfg)

    s1 = {r["run_accession"]: r for r in rd(cfg["samples"])}
    animal_runs = list(cfg["animal_runs"])
    blank = cfg["blank_run"]
    blank_like = {r["run_accession"] for r in rd(cfg["blank_like"])}
    load = {r: float(s1[r]["cell_equivalents"]) for r in animal_runs}
    flags = {r: {"blank_like": r in blank_like, "low_load": load[r] < float(cfg["load_low"])}
             for r in animal_runs}
    got = {k: sum(f[k] for f in flags.values()) for k in ("blank_like", "low_load")}
    want = cfg["expected_flags"]
    if got != {k: int(v) for k, v in want.items()}:
        die(f"flag counts {got}, expected {want}")

    diet = {}
    for r in rd(cfg["public_diet_table"]):
        if r["sample_alias"] in set(all_public(cfg)):
            diet[r["sample_alias"]] = r
    plant_eating = sorted(s for s, r in diet.items() if r["diet"] in cfg["plant_diets"])
    insect_public = sorted(s for s, r in diet.items() if r["diet"] in cfg["insect_diets"])
    nathusius = [r for r in animal_runs if s1[r]["host"] == B]

    summary_lines = []
    tier_rows, class_rows, animal_rows, comp_rows, outside_rows, bin_rows = [], [], [], [], [], []
    contig_files = {}

    for tier in cfg["tiers"]:
        tid = tier["tier_id"]
        lc = tier["length_class"]
        kept, dropped, rejected = calls[tid]
        # Only this tier's length class, and only the sample cohorts: a reference genome has no contig.
        to_decoy = collections.Counter()
        for mk, qs in dropped.items():
            n = sum(1 for q in qs if q in gene and gene[q]["length_class"] == lc)
            if n:
                to_decoy[mk] = n

        rows = {"bacteria": [], "unclassified": []}
        bin_best, bin_genes = {}, collections.Counter()
        unit_genes = collections.Counter()      # (unit, scope, marker) -> genes
        unit_markers = collections.defaultdict(set)
        ctrl_hit = collections.defaultdict(set)  # marker -> units
        n_outside = 0

        for q, call in kept.items():
            marker, accession, pident, qcov, scov, evalue, bits = call
            g = gene.get(q)
            if g is None:
                c = control.get(q)
                if c is None:
                    die(f"query {q} is in neither the gene nor the control table")
                cohort_c, unit_c, is_erw_c = c
                ctrl_hit[(cohort_c, marker)].add(unit_c)
                if is_erw_c == "yes":
                    ctrl_hit[("erwiniaceae", marker)].add(unit_c)
                continue
            if g["length_class"] != lc:
                continue
            cohort, unit, contig = g["cohort"], g["unit"], g["contig"]
            domain = g["domain"]
            if cohort == "animals":
                bname = contig_bin.get((unit, contig), "")
                rec = allbins.get((unit, bname)) if bname else None
                completeness = rec["checkm2_completeness"] if rec else "NA"
                in_analysis = "yes" if bname and (unit, bname) in analysis else "no"
                bin_set = "538-bin set"
            else:
                bname = pub_contig_bin.get((unit, contig), "")
                completeness, in_analysis, bin_set = "NA", "NA", "public refined bins"
            row = [tid, cohort, unit, g.get("sample_id", s1[unit]["sample_id"] if unit in s1 else unit),
                   s1[unit]["host"] if unit in s1 else diet.get(unit, {}).get("host_species", "NA"),
                   contig, g["contig_bp"], domain, lc,
                   "yes" if tier["partial_gene"] else "no",
                   bname or "NA", bin_set, completeness, in_analysis,
                   g["gene"], marker, fam[marker], "yes" if families[fam[marker]][1] else "no",
                   accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}", f"{bits:.1f}"]
            rows[domain].append(row)
            if cohort == "animals" and bname and in_analysis == "no":
                outside_rows.append(row)
                n_outside += 1
            if domain == bacteria:
                if cohort == "animals" and bname:
                    key = (unit, bname, marker)
                    bin_genes[key] += 1
                    if better(call, bin_best.get(key)):
                        bin_best[key] = call + (contig,)
                unit_genes[(unit, marker)] += 1
                unit_markers[unit].add(marker)

        for scope, rr in rows.items():
            name = (f"markers_by_contig_{tid}.tsv.gz" if scope == bacteria
                    else f"unclassified_markers_by_contig_{tid}.tsv.gz")
            contig_files[name] = rr

        # ---------- marker class from the controls
        for mk in markers:
            c_hits = len(ctrl_hit.get(("ceiling", mk), ()))
            e_hits = len(ctrl_hit.get(("erwiniaceae", mk), ()))
            f_hits = len(ctrl_hit.get(("floor", mk), ()))
            c_rate = c_hits / len(ceiling_units)
            f_rate = f_hits / len(floor_units)
            if not c_hits and not f_hits:
                klass = "absent"
            elif f_hits:
                klass = "generic"
            else:
                klass = "specific"
            class_rows.append([tid, mk, fam[mk], families[fam[mk]][0],
                               "yes" if families[fam[mk]][1] else "no",
                               c_hits, len(ceiling_units), num(c_rate),
                               e_hits, len(erw_units), num(e_hits / len(erw_units)),
                               f_hits, len(floor_units), num(f_rate), klass])

        # ---------- per animal
        for cohort, units in (("animals", animal_runs + [blank]), ("public_bats", all_public(cfg))):
            for unit in units:
                mb = denom.get((unit, lc, bacteria), 0.0) / 1e6
                genes = sum(n for (u, _m), n in unit_genes.items() if u == unit)
                nmk = len(unit_markers.get(unit, ()))
                spec = len({m for m in unit_markers.get(unit, ()) if families[fam[m]][1]})
                if cohort == "animals":
                    host = s1[unit]["host"]
                    group = "blank" if unit == blank else "animal"
                    dgroup = B if host == B else host
                    bl = "NA" if unit == blank else ("yes" if flags[unit]["blank_like"] else "no")
                    ll = "NA" if unit == blank else ("yes" if flags[unit]["low_load"] else "no")
                    cells = s1[unit]["cell_equivalents"]
                    sid = s1[unit]["sample_id"]
                else:
                    host = diet[unit]["host_species"]
                    group, dgroup, bl, ll, cells, sid = "public_bat", diet[unit]["diet"], "NA", "NA", "NA", unit
                animal_rows.append([
                    tid, cohort, unit, sid, host, group, dgroup, bl, ll, cells, num(mb),
                    genes, nmk, spec, len(markers),
                    num(genes / mb) if mb else "NA", num(nmk / mb) if mb else "NA"])

        # ---------- per bin (animals, Kraken2-Bacteria contigs)
        for (unit, bname, mk), call in sorted(bin_best.items()):
            rec = allbins[(unit, bname)]
            bin_rows.append([tid, unit, s1[unit]["sample_id"], s1[unit]["host"], bname,
                             rec["quality"], rec["checkm2_completeness"], rec["checkm2_contamination"],
                             "yes" if (unit, bname) in analysis else "no",
                             mk, fam[mk], "yes" if families[fam[mk]][1] else "no",
                             bin_genes[(unit, bname, mk)], call[7], call[1],
                             f"{call[2]:.1f}", f"{call[3]:.1f}", f"{call[4]:.1f}",
                             f"{call[5]:.3g}", f"{call[6]:.1f}"])

        n_bact = len(rows[bacteria])
        tier_rows.append([tid, tier["min_identity"], tier["min_query_cover"], tier["min_subject_cover"],
                          lc, "yes" if tier["partial_gene"] else "no", n_bact,
                          len(rows["unclassified"]), n_outside, sum(to_decoy.values()), rejected,
                          len({r[15] for r in rows[bacteria]})])
        summary_lines.append(f"{tid}: {n_bact} bacterial marker genes, {len(rows['unclassified'])} "
                             f"unclassified, {n_outside} in non-analysis bins, "
                             f"{sum(to_decoy.values())} dropped to a decoy")

        # ---------- comparisons
        def per_animal(units, measure):
            out = []
            for u in units:
                mb = denom.get((u, lc, bacteria), 0.0) / 1e6
                if not mb:
                    continue
                v = (sum(n for (x, _m), n in unit_genes.items() if x == u) if measure == "genes"
                     else len(unit_markers.get(u, ())))
                out.append(v / mb)
            return out

        blank_mb = denom.get((blank, lc, bacteria), 0.0) / 1e6
        for measure in ("genes", "markers"):
            blank_v = ((sum(n for (x, _m), n in unit_genes.items() if x == blank) if measure == "genes"
                        else len(unit_markers.get(blank, ()))) / blank_mb) if blank_mb else None
            for label, xs_u, ys_u, xn, yn in (
                ("mallard vs Nathusius bat", [r for r in animal_runs if s1[r]["host"] == M], nathusius,
                 "mallard", "bat"),
                ("plant-eating vs insect-eating bat", plant_eating, insect_public + nathusius,
                 "plant_eating", "insect_eating"),
            ):
                x, y = per_animal(xs_u, measure), per_animal(ys_u, measure)
                if not x or not y:
                    continue
                u, p, _how = st.mann_whitney(x, y)
                d, lo, hi = st.cliffs_delta_ci(x, y)
                comp_rows.append({
                    "tier": tid, "comparison": label, "measure": f"{measure}_per_mb",
                    "group1": xn, "group2": yn, "n1": len(x), "n2": len(y),
                    "median1": num(statistics.median(x)), "median2": num(statistics.median(y)),
                    "range1": f"{min(x):.3f}-{max(x):.3f}", "range2": f"{min(y):.3f}-{max(y):.3f}",
                    "statistic": num(u, 1), "p_value": p, "effect": num(d),
                    "ci_low": num(lo), "ci_high": num(hi), "blank2_value": num(blank_v),
                })

    for r, p in zip(comp_rows, st.holm([r["p_value"] for r in comp_rows])):
        r["p_holm"] = p

    # ---------- write
    for name, rr in contig_files.items():
        wr(f"{out_dir}/{name}",
           ["tier", "cohort", "unit", "sample_id", "host", "contig", "contig_bp", "domain", "length_class",
            "partial_gene", "bin", "bin_set", "bin_checkm2_completeness", "in_analysis_bin", "gene",
            "marker", "family_id", "specific", "reference_accession", "identity", "query_cover",
            "subject_cover", "evalue", "bitscore"], rr)
    wr(f"{out_dir}/markers_in_non_analysis_bins.tsv",
       ["tier", "cohort", "unit", "sample_id", "host", "contig", "contig_bp", "domain", "length_class",
        "partial_gene", "bin", "bin_set", "bin_checkm2_completeness", "in_analysis_bin", "gene", "marker",
        "family_id", "specific", "reference_accession", "identity", "query_cover", "subject_cover",
        "evalue", "bitscore"], outside_rows)
    wr(f"{out_dir}/markers_by_bin.tsv",
       ["tier", "run_accession", "sample_id", "host", "bin", "quality", "checkm2_completeness",
        "checkm2_contamination", "in_analysis_bin", "marker", "family_id", "specific", "genes",
        "best_contig", "reference_accession", "identity", "query_cover", "subject_cover", "evalue",
        "bitscore"], bin_rows)
    wr(f"{out_dir}/markers_by_animal.tsv",
       ["tier", "cohort", "unit", "sample_id", "host", "group", "diet_or_host", "blank_like", "low_load",
        "cell_equivalents", "bacterial_contig_mb", "genes", "markers", "specific_markers", "panel_markers",
        "genes_per_mb", "markers_per_mb"], animal_rows)
    wr(f"{out_dir}/marker_classes.tsv",
       ["tier", "marker", "family_id", "family", "specific_in_panel", "ceiling_genomes",
        "ceiling_total", "ceiling_rate", "erwiniaceae_genomes", "erwiniaceae_total", "erwiniaceae_rate",
        "floor_genomes", "floor_total", "floor_rate", "class"], class_rows)
    wr(f"{out_dir}/tier_summary.tsv",
       ["tier", "min_identity", "min_query_cover", "min_subject_cover", "length_class", "partial_gene",
        "bacterial_genes", "unclassified_genes", "genes_in_non_analysis_bins", "genes_dropped_to_decoy",
        "hits_rejected", "markers_found"], tier_rows)
    comp_cols = ["tier", "comparison", "measure", "group1", "group2", "n1", "n2", "median1", "median2",
                 "range1", "range2", "statistic", "p_value", "p_holm", "effect", "ci_low", "ci_high",
                 "blank2_value"]
    wr(f"{out_dir}/comparisons.tsv", comp_cols,
       [[st.fmt_p(r[c]) if c in ("p_value", "p_holm") else r[c] for c in comp_cols] for r in comp_rows])

    print("; ".join(summary_lines), file=sys.stderr)
    print(f"{len(comp_rows)} comparison rows, Holm < 0.05: "
          f"{sum(r['p_holm'] < 0.05 for r in comp_rows)}", file=sys.stderr)


# ------------------------------------------------------------------ entry


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    cfg = load_settings(args[0])
    if mode == "animals":
        animals(cfg, *args[1:])
    elif mode == "public_genes":
        public_genes(cfg, args[1], args[2], args[3], int(args[4]))
    elif mode == "public":
        public(cfg, *args[1:])
    elif mode == "controls":
        controls(cfg, *args[1:])
    elif mode == "tables":
        tables(cfg, args[1], args[2])
    else:
        die(f"unknown mode {mode}")
