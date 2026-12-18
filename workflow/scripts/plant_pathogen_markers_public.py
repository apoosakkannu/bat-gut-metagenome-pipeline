"""Plant-pathogen marker genes in the public bat diet metagenomes (rule `plant_pathogen_markers_public`).

The panel, the decoys and the acceptance thresholds are the ones commit a429c2e fixed for the 60 animals
(`config plant_pathogen_markers`), unchanged. Only the sample set and the inputs differ: the public bat
samples carry their own MEGAHIT assembly, their own Kraken2 contig labels and their own metaWRAP bins, and
no Stage 3c pyrodigal call, so the proteins of the kept contigs are called here with the Stage 3c settings.

Usage:
  plant_pathogen_markers_public.py genes SETTINGS SAMPLE CONTIGS REPORT KRAKEN OUT_FAA OUT_GENES OUT_STATS
                                         THREADS
  plant_pathogen_markers_public.py tables SETTINGS GENES_LIST STATS_LIST HITS DIET BINS_DIR OUT_CONTIG
                                         OUT_BIN OUT_ANIMAL OUT_SAMPLE OUT_T3SS OUT_SUMMARY

genes: the contigs of one sample of at least `min_contig_bp` whose Kraken2 domain is in `domains`
       (bacteria and unclassified, read off the sample's own report tree exactly as contig_domain does),
       and pyrodigal meta-mode proteins called on them, with ids `<sample>__<contig>_<n>`. OUT_STATS holds
       the contig-base totals of the sample, including the bacterial share of the kept bases.

tables: the marker call of every protein and the six tables. A hit is accepted by the rule's thresholds
        (e-value, identity, query and subject coverage); of the accepted hits of a protein the one with the
        lowest e-value wins, ties by bitscore and then by the panel order, so the call does not depend on
        the DIAMOND output order. A protein whose best accepted hit is a decoy - the flagellar export
        apparatus, the colanic acid capsule machinery, the Salmonella SPI-1/SPI-2 or the LEE injectisome -
        is not a marker gene at all, however well it also hits a marker.

        Every table that lists a hit carries its identity, query cover, subject cover, e-value and bitscore,
        and beside them the best decoy hit of the same protein (accession, family, identity, covers, e-value
        and bitscore), so the distance to the nearest paralogue is visible wherever the hit is. The best hit
        is banded by identity (>=90, 80-90, 60-80, 40-60) and flagged `full_length` when both covers reach
        `full_length_cover`.

Six tables:
  markers_by_contig.tsv.gz  one row per protein with an accepted marker hit, with its contig and its bin;
  markers_by_bin.tsv        one row per (bin, marker) present, with the best protein's identity, covers,
                            band, full-length flag and best decoy hit;
  markers_by_animal.tsv     one row per (sample, marker) present, the same per-marker figures, plus the
                            sample's diet group, diet, study and bacterial share of contig bases;
  samples.tsv               one row per sample: diet group, diet, study, contigs and bases kept, bacterial
                            share, proteins, marker genes, markers, bins and markers inside and outside bins;
  t3ss_bins.tsv             the bins that reach the T3SS rule;
  marker_summary.tsv        one row per marker of the panel, so markers with no hit stay visible as zeros.
"""

import collections
import csv
import glob
import gzip
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_domain_common import report_lineage  # noqa: E402

SEP = "__"
csv.field_size_limit(10 ** 7)


def read_tsv(path):
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, header, rows):
    op = gzip.open(path, "wt", newline="") if path.endswith(".gz") else open(path, "w", newline="")
    with op as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def contig_records(path):
    """(contig, length, sequence) of a MEGAHIT assembly, in file order."""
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


def kraken_domains(report_path, contigs_path):
    """contig -> domain label for one public bat sample.

    The public_bats Kraken2 rule runs without `--use-names`, so the third column is the taxid itself; the
    domain is read off the sample's own report tree, the same way contig_domain does it for the 60 animals.
    """
    lineage = report_lineage(report_path)
    out = {}
    with gzip.open(contigs_path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            status, contig, taxid = f[0], f[1], f[2]
            if status == "U" or taxid == "0":
                out[contig] = "unclassified"
            else:
                out[contig] = lineage.get(taxid, ("unclassified", ""))[0]
    return out


# ---------------------------------------------------------------- genes


def genes(cfg, sample, contigs_path, report_path, kraken_path, out_faa, out_genes, out_stats, threads):
    from multiprocessing.pool import ThreadPool

    import pyrodigal

    min_bp, domains = int(cfg["min_contig_bp"]), set(cfg["domains"])
    bacteria = cfg["bacteria_domain"]
    labels = kraken_domains(report_path, kraken_path)

    total_contigs = total_bp = 0
    kept = []
    for contig, seq in contig_records(contigs_path):
        total_contigs += 1
        total_bp += len(seq)
        if contig not in labels:
            sys.exit(f"{sample}: contig {contig} has no Kraken2 row")
        if len(seq) >= min_bp and labels[contig] in domains:
            kept.append((contig, seq))

    finder = pyrodigal.GeneFinder(meta=True)
    with ThreadPool(threads) as pool:
        calls = pool.map(lambda r: finder.find_genes(r[1].encode()), kept, chunksize=64)

    n_genes = 0
    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "contig", "contig_bp", "domain", "gene", "query"])
        for (contig, seq), found in zip(kept, calls):
            for i, protein in enumerate(found, 1):
                gene = f"{contig}_{i}"
                faa.write(f">{sample}{SEP}{gene}\n{protein.translate()}\n")
                w.writerow([sample, contig, len(seq), labels[contig], gene, f"{sample}{SEP}{gene}"])
                n_genes += 1

    kept_bp = sum(len(s) for _c, s in kept)
    kept_bp_bacteria = sum(len(s) for c, s in kept if labels[c] == bacteria)
    stats = {
        "sample": sample,
        "contigs": total_contigs,
        "contig_bp_assembly": total_bp,
        "contigs_kept": len(kept),
        "contig_bp": kept_bp,
        "contigs_bacteria": sum(1 for c, _s in kept if labels[c] == bacteria),
        "contig_bp_bacteria": kept_bp_bacteria,
        "bacterial_bp_pct": round(100 * kept_bp_bacteria / kept_bp, 2) if kept_bp else "NA",
        "genes": n_genes,
    }
    with open(out_stats, "w") as fh:
        fh.write("\t".join(stats) + "\n" + "\t".join(str(v) for v in stats.values()) + "\n")
    print(f"{sample}\t{total_contigs} contigs\t{len(kept)} kept\t{n_genes} genes", file=sys.stderr)


# ---------------------------------------------------------------- marker call


def best_hits(hits_path, cfg, marker_rank, decoy_markers):
    """query -> (marker call, decoy call) of its best accepted marker hit and its best accepted decoy hit.

    A call is (marker, accession, pident, qcov, scov, evalue, bitscore). The second return value counts,
    per marker, the proteins whose overall best hit was a decoy, so the rejection stays visible.
    """
    max_e = float(cfg["max_evalue"])
    min_id = float(cfg["min_identity"])
    min_qc = float(cfg["min_query_cover"])
    min_sc = float(cfg["min_subject_cover"])
    best, best_marker, best_decoy, rejected = {}, {}, {}, 0
    for r in read_tsv(hits_path):
        evalue, pident = float(r["evalue"]), float(r["pident"])
        qcov, scov = float(r["qcovhsp"]), float(r["scovhsp"])
        if evalue > max_e or pident < min_id or qcov < min_qc or scov < min_sc:
            rejected += 1
            continue
        marker, accession = r["sseqid"].split("|", 1)
        if marker not in marker_rank:
            sys.exit(f"hit to {r['sseqid']}: marker {marker!r} is not in the reference panel")
        key = (evalue, -float(r["bitscore"]), marker_rank[marker])
        call = (marker, accession, pident, qcov, scov, evalue, float(r["bitscore"]))
        q = r["qseqid"]
        if q not in best or key < best[q][0]:
            best[q] = (key, call)
        target = best_decoy if marker in decoy_markers else best_marker
        if q not in target or key < target[q][0]:
            target[q] = (key, call)

    kept, to_decoy = {}, collections.Counter()
    for query, (_k, call) in best.items():
        if call[0] in decoy_markers:
            runner_up = best_marker.get(query)
            if runner_up is not None:
                to_decoy[runner_up[1][0]] += 1
            continue
        kept[query] = (call, best_decoy[query][1] if query in best_decoy else None)
    print(f"{len(kept)} proteins with an accepted marker hit, {sum(to_decoy.values())} dropped to a decoy, "
          f"{rejected} hits rejected by the thresholds", file=sys.stderr)
    return kept, to_decoy


def better(entry, current):
    """Best protein of a (bin or sample, marker) group: highest bitscore, ties by identity then cover."""
    if current is None:
        return True
    call, cur = entry[0], current[0]
    return (call[6], call[2], call[3]) > (cur[6], cur[2], cur[3])


def band(pident, bands):
    """The identity band of a hit: the first band whose lower bound it reaches."""
    for lo, label in bands:
        if pident >= lo:
            return label
    return bands[-1][1]


HIT_COLS = ["reference_accession", "identity", "query_cover", "subject_cover", "evalue", "bitscore",
            "identity_band", "full_length"]
DECOY_COLS = ["decoy_marker", "decoy_family_id", "decoy_accession", "decoy_identity", "decoy_query_cover",
              "decoy_subject_cover", "decoy_evalue", "decoy_bitscore"]


def hit_cells(call, decoy, marker_family, bands, full_cover):
    _m, accession, pident, qcov, scov, evalue, bits = call
    cells = [accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}", f"{bits:.1f}",
             band(pident, bands), "yes" if qcov >= full_cover and scov >= full_cover else "no"]
    if decoy is None:
        return cells + ["NA"] * len(DECOY_COLS)
    dm, dacc, dpid, dqc, dsc, de, dbits = decoy
    return cells + [dm, marker_family[dm], dacc, f"{dpid:.1f}", f"{dqc:.1f}", f"{dsc:.1f}",
                    f"{de:.3g}", f"{dbits:.1f}"]


# ---------------------------------------------------------------- tables


def tables(settings, genes_list, stats_list, hits_path, diet_path, bins_dir, out_contig, out_bin,
           out_animal, out_sample, out_t3ss, out_summary):
    cfg = json.loads(settings)
    samples = list(cfg["samples"])
    sample_set = set(samples)
    bacteria = cfg["bacteria_domain"]
    no_genus = cfg["unclassified_genus"]
    min_t3ss = int(cfg["min_t3ss_markers"])
    t3ss_families = list(cfg["t3ss_families"])
    bands = [(float(lo), label) for lo, label in cfg["identity_bands"]]
    full_cover = float(cfg["full_length_cover"])
    quality = cfg["quality"]

    families = {f["family_id"]: f for f in cfg["families"]}
    unknown = [f for f in t3ss_families if f not in families]
    if unknown:
        sys.exit(f"t3ss_families not in families: {unknown}")
    specific_families = {k for k, f in families.items() if f["specific"]}

    marker_family, marker_rank = {}, {}
    for ref in cfg["references"]:
        if ref["marker"] not in marker_rank:
            marker_rank[ref["marker"]] = len(marker_rank)
            marker_family[ref["marker"]] = ref["family"]
        elif marker_family[ref["marker"]] != ref["family"]:
            sys.exit(f"marker {ref['marker']} is listed in two families")
    decoy_markers = {m for m, f in marker_family.items() if families[f]["decoy"]}
    panel = [m for m in marker_rank if m not in decoy_markers]

    # ---------- sample metadata: diet group, diet and study, keyed on the alias the config uses
    diet = {}
    for r in read_tsv(diet_path):
        diet[r["sample_alias"]] = r
    missing = [s for s in samples if s not in diet]
    if missing:
        sys.exit(f"{diet_path} has no row for {missing}")

    stats = {}
    for path in stats_list.split():
        row = next(read_tsv(path))
        stats[row["sample"]] = row
    if set(stats) != sample_set:
        sys.exit(f"contig stats cover {sorted(stats)}, the sample list is {samples}")

    best, to_decoy = best_hits(hits_path, cfg, marker_rank, decoy_markers)

    # ---------- contig -> refined bin, and the bin table of each sample
    contig_bin, bin_rows_meta = {}, {}
    for sample in samples:
        checkm2 = f"{bins_dir}/{sample}/bins/refined_bins.checkm2.tsv"
        fastas = sorted(glob.glob(f"{bins_dir}/{sample}/bins/refined_bins/*.fa"))
        rows = list(read_tsv(checkm2))
        if len(fastas) != len(rows):
            sys.exit(f"{sample}: {len(fastas)} bin FASTAs vs {len(rows)} CheckM2 rows")
        gtdb = {}
        summary = f"{bins_dir}/{sample}/gtdbtk/gtdbtk.summary.tsv"
        if os.path.exists(summary):
            for r in read_tsv(summary):
                ranks = dict(p.split("__", 1) for p in r["classification"].split(";") if "__" in p)
                gtdb[r["user_genome"].split(SEP, 1)[1]] = (ranks.get("p", ""), ranks.get("g", ""))
        for r in rows:
            comp, cont = float(r["Completeness"]), float(r["Contamination"])
            if comp >= quality["high"]["completeness"] and cont <= quality["high"]["contamination"]:
                tier = "high"
            elif comp >= quality["medium"]["completeness"] and cont <= quality["medium"]["contamination"]:
                tier = "medium"
            else:
                tier = "low"
            phylum, genus = gtdb.get(r["Name"], ("", ""))
            bin_rows_meta[(sample, r["Name"])] = {
                "quality": tier, "completeness": f"{comp:.2f}", "contamination": f"{cont:.2f}",
                "gtdb_phylum": phylum or "NA", "gtdb_genus": genus or no_genus,
            }
        for fa in fastas:
            name = fa.rsplit("/", 1)[1][: -len(".fa")]
            if (sample, name) not in bin_rows_meta:
                sys.exit(f"{sample}: bin {name} has no CheckM2 row")
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        contig_bin[(sample, line[1:].split()[0])] = name

    # ---------- proteins with an accepted marker hit
    contig_rows = []
    bin_best, bin_genes = {}, collections.Counter()
    sample_best, sample_genes = {}, collections.Counter()
    sample_contigs = collections.defaultdict(set)
    genes_in_bin = collections.Counter()
    genes_total = collections.Counter()
    proteins = collections.Counter()
    for path in genes_list.split():
        for r in read_tsv(path):
            sample = r["sample"]
            if sample not in sample_set:
                continue
            proteins[sample] += 1
            entry = best.get(r["query"])
            if entry is None:
                continue
            call, decoy = entry
            marker = call[0]
            contig, domain = r["contig"], r["domain"]
            in_bin = contig_bin.get((sample, contig), "")
            meta = bin_rows_meta.get((sample, in_bin)) if in_bin else None
            genes_total[sample] += 1
            genes_in_bin[sample] += 1 if in_bin else 0
            contig_rows.append(
                [sample, diet[sample]["group"], diet[sample]["project"], contig, r["contig_bp"], domain,
                 in_bin or "NA", "yes" if in_bin else "no", meta["quality"] if meta else "NA",
                 r["gene"], marker, marker_family[marker]]
                + hit_cells(call, decoy, marker_family, bands, full_cover))
            if in_bin:
                key = (sample, in_bin, marker)
                bin_genes[key] += 1
                if better(entry, bin_best.get(key)):
                    bin_best[key] = entry + (contig,)
            for scope in (("all", "bacteria") if domain == bacteria else ("all",)):
                key = (sample, scope, marker)
                sample_genes[key] += 1
                sample_contigs[key].add(contig)
                if scope == "all" and better(entry, sample_best.get(key)):
                    sample_best[key] = entry + (contig,)
    write_tsv(out_contig,
              ["sample", "diet_group", "study", "contig", "contig_bp", "domain", "bin", "in_refined_bin",
               "bin_quality", "gene", "marker", "family_id"] + HIT_COLS + DECOY_COLS,
              contig_rows)

    # ---------- per bin
    bin_rows, t3ss_rows = [], []
    bins_with_marker = collections.Counter()
    bins_total = marker_bins = 0
    for sample in samples:
        for (s, name), meta in sorted(bin_rows_meta.items()):
            if s != sample:
                continue
            bins_total += 1
            head = [f"{sample}{SEP}{name}", sample, diet[sample]["group"], diet[sample]["project"], name,
                    meta["quality"], meta["completeness"], meta["contamination"], meta["gtdb_phylum"],
                    meta["gtdb_genus"]]
            present = [mk for mk in panel if (sample, name, mk) in bin_best]
            if present:
                marker_bins += 1
            for mk in present:
                (call, decoy), contig = bin_best[(sample, name, mk)][:2], bin_best[(sample, name, mk)][2]
                bin_rows.append(head + [mk, marker_family[mk], bin_genes[(sample, name, mk)], contig]
                                + hit_cells(call, decoy, marker_family, bands, full_cover))
                bins_with_marker[mk] += 1
            t3ss = [mk for mk in present if marker_family[mk] in t3ss_families]
            if len(t3ss) >= min_t3ss:
                hrp = [mk for mk in t3ss if marker_family[mk] == "t3ss_hrp"]
                hrc = [mk for mk in t3ss if marker_family[mk] == "t3ss_hrc"]
                spec = [mk for mk in present if marker_family[mk] in specific_families
                        and marker_family[mk] not in t3ss_families]
                t3ss_rows.append(head + [
                    len(t3ss), len(hrp), len(hrc), len(spec),
                    sum(bin_genes[(sample, name, mk)] for mk in t3ss),
                    ",".join(t3ss), ",".join(spec) or "NA",
                    f"{max(bin_best[(sample, name, mk)][0][2] for mk in t3ss):.1f}",
                ])
    bin_head = ["bin_id", "sample", "diet_group", "study", "bin", "quality", "completeness",
                "contamination", "gtdb_phylum", "gtdb_genus"]
    write_tsv(out_bin, bin_head + ["marker", "family_id", "genes", "best_contig"] + HIT_COLS + DECOY_COLS,
              bin_rows)
    write_tsv(out_t3ss,
              bin_head + ["t3ss_markers", "hrp_markers", "hrc_markers", "specific_markers", "t3ss_genes",
                          "t3ss_marker_ids", "specific_marker_ids", "best_t3ss_identity"],
              t3ss_rows)

    # ---------- per sample and marker
    animal_rows = []
    samples_with_marker = collections.Counter()
    for sample in samples:
        st = stats[sample]
        kept_bp = int(st["contig_bp"])
        for mk in panel:
            key = (sample, "all", mk)
            if key not in sample_best:
                continue
            (call, decoy), contig = sample_best[key][:2], sample_best[key][2]
            animal_rows.append(
                [sample, diet[sample]["group"], diet[sample]["diet"], diet[sample]["project"],
                 diet[sample]["host_species"], mk, marker_family[mk], sample_genes[key],
                 len(sample_contigs[key]), sample_genes[(sample, "bacteria", mk)],
                 f"{kept_bp / 1e6:.3f}", st["bacterial_bp_pct"],
                 f"{sample_genes[key] / kept_bp * 1e6:.3f}" if kept_bp else "NA", contig]
                + hit_cells(call, decoy, marker_family, bands, full_cover))
            samples_with_marker[mk] += 1
    write_tsv(out_animal,
              ["sample", "diet_group", "diet", "study", "host_species", "marker", "family_id", "genes",
               "contigs", "genes_bacteria", "contig_mb", "bacterial_bp_pct", "genes_per_mb", "best_contig"]
              + HIT_COLS + DECOY_COLS,
              animal_rows)

    # ---------- one row per sample
    sample_rows = []
    for sample in samples:
        st = stats[sample]
        markers_here = {mk for mk in panel if (sample, "all", mk) in sample_best}
        bins_here = [n for (s, n) in bin_rows_meta if s == sample]
        bins_marked = {n for (s, n, _mk) in bin_best if s == sample}
        sample_rows.append([
            sample, diet[sample]["group"], diet[sample]["diet"], diet[sample]["project"],
            diet[sample]["host_species"], diet[sample]["country"], st["contigs"], st["contigs_kept"],
            st["contig_bp"], st["contig_bp_bacteria"], st["bacterial_bp_pct"], st["genes"],
            genes_total[sample], genes_in_bin[sample], genes_total[sample] - genes_in_bin[sample],
            len(markers_here), len(bins_here), len(bins_marked),
        ])
    write_tsv(out_sample,
              ["sample", "diet_group", "diet", "study", "host_species", "country", "contigs",
               "contigs_kept", "contig_bp", "contig_bp_bacteria", "bacterial_bp_pct", "proteins",
               "marker_genes", "marker_genes_in_bin", "marker_genes_outside_bin", "markers", "bins",
               "bins_with_marker"],
              sample_rows)

    # ---------- panel summary
    gene_total = collections.Counter()
    for (s, scope, mk), n in sample_genes.items():
        if scope == "all":
            gene_total[mk] += n
    write_tsv(out_summary,
              ["marker", "family_id", "family", "specific", "samples", "bins", "genes",
               "genes_dropped_to_decoy"],
              [[mk, marker_family[mk], families[marker_family[mk]]["name"],
                "yes" if marker_family[mk] in specific_families else "no",
                samples_with_marker[mk], bins_with_marker[mk], gene_total[mk], to_decoy[mk]]
               for mk in panel])

    found = sum(1 for mk in panel if gene_total[mk])
    in_bin = sum(genes_in_bin.values())
    print(f"{len(contig_rows)} marker genes ({in_bin} in a refined bin, {len(contig_rows) - in_bin} outside), "
          f"{found} of {len(panel)} markers found in {len(samples)} samples, "
          f"{marker_bins} of {bins_total} bins with a marker, "
          f"{len(t3ss_rows)} bins with at least {min_t3ss} hrp/hrc markers", file=sys.stderr)


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "genes":
        genes(json.loads(args[0]), *args[1:8], int(args[8]))
    elif mode == "tables":
        tables(*args)
    else:
        sys.exit(f"unknown mode {mode}")
