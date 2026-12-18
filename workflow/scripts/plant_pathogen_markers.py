"""Plant-pathogen marker genes on the assembled contigs and in the bins (rule `plant_pathogen_markers`).

Usage:
  plant_pathogen_markers.py select SETTINGS_JSON LABELS ASM_DIR OUT_FAA OUT_GENES
  plant_pathogen_markers.py tables SETTINGS_JSON S1 GENES HITS SUMMARY BINA_RUNS BIN_FUNCTION
                                   OUT_CONTIG OUT_BIN OUT_ANIMAL OUT_T3SS OUT_SUMMARY

select: per run, the MEGAHIT contigs of at least `min_contig_bp` whose results/contig_domain label is in
`domains`, and the Stage 3c pyrodigal proteins called on them, as one FASTA with ids `<run>__<gene>`. Same
contig and gene set as the other contig tables; nothing is re-annotated.

tables: assigns each gene its marker from the DIAMOND hits and writes the five tables.

  Marker call  One marker per gene: the accepted hit with the lowest e-value, ties broken by bitscore and
               then by the marker order of the config, so the call does not depend on the DIAMOND output
               order. A hit is accepted by the rule's own thresholds (e-value, identity, query and subject
               coverage); DIAMOND is asked for a looser set than the rule keeps, so the thresholds live in
               one place and the rejected hits stay visible in hits.tsv.gz. Several reference proteins can
               stand for one marker (an Erwinia and a Pseudomonas copy of the same hrc gene); the best of
               them wins and the table records which accession it was.

  Presence     A marker is present in a bin, or in an animal, when at least one gene there has an accepted
               hit to it. Identity and coverage are reported for the best such gene, never averaged.

  T3SS rule    A bin is listed in t3ss_bins.tsv when it carries at least `min_t3ss_markers` distinct markers
               of the `t3ss_families`. The hrc core is shared with the type III secretion systems of animal
               pathogens and of many commensal Enterobacteriaceae, so that count alone is not a plant-
               pathogen call: the table reports the hrp and hrc counts separately and, beside them, the
               markers from families the config marks `specific` (effectors, amylovoran, coronatine,
               syringomycin and the rest), which is what a plant-pathogen claim would have to rest on.

Five tables:

  markers_by_contig.tsv.gz  one row per gene with an accepted marker hit, with its contig and bin;
  markers_by_bin.tsv        one row per (bin, marker) present, with identity and coverage of the best gene;
  markers_by_animal.tsv     one row per (animal, marker) present, over all kept contigs and over the
                            Kraken2-Bacteria contigs only;
  t3ss_bins.tsv             the bins that reach the T3SS rule;
  marker_summary.tsv        one row per marker of the panel: animals, bins and genes carrying it, so the
                            markers the panel found nothing for stay visible as zero rows.
"""

import collections
import csv
import glob
import gzip
import json
import sys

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


def contig_lengths(path):
    lengths = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].split()
                lengths[fields[0]] = int(next(f for f in fields if f.startswith("len=")).split("=")[1])
    return lengths


def scopes_of(domain, bacteria):
    return ("all", "bacteria") if domain == bacteria else ("all",)


# ---------------------------------------------------------------- select


def select(cfg, labels_path, asm_dir, out_faa, out_genes):
    runs = cfg["runs"]
    min_bp, domains = cfg["min_contig_bp"], set(cfg["domains"])
    labels = collections.defaultdict(dict)
    for r in read_tsv(labels_path):
        if r["run_accession"] in set(runs):
            labels[r["run_accession"]][r["contig"]] = r["domain"]

    with open(out_faa, "w") as faa, gzip.open(out_genes, "wt", newline="") as gz:
        w = csv.writer(gz, delimiter="\t", lineterminator="\n")
        w.writerow(["run_accession", "contig", "contig_bp", "domain", "gene", "query"])
        for run in runs:
            lengths = contig_lengths(f"{asm_dir}/{run}/megahit/asm/{run}.contigs.fa")
            missing = set(lengths) - set(labels[run])
            if missing:
                sys.exit(f"{run}: {len(missing)} contigs without a domain label, e.g. {sorted(missing)[0]}")
            keep = {c for c, n in lengths.items() if n >= min_bp and labels[run][c] in domains}
            n_genes, write = 0, False
            with open(f"{asm_dir}/{run}/genes/{run}.faa") as fh:
                for line in fh:
                    if line.startswith(">"):
                        gene = line[1:].split("#")[0].split()[0]
                        contig = gene.rsplit("_", 1)[0]
                        if contig not in lengths:
                            sys.exit(f"{run}: gene {gene} on contig {contig} missing from the assembly")
                        write = contig in keep
                        if write:
                            query = f"{run}{SEP}{gene}"
                            faa.write(f">{query}\n")
                            w.writerow([run, contig, lengths[contig], labels[run][contig], gene, query])
                            n_genes += 1
                    elif write:
                        faa.write(line)
            print(f"{run}\t{len(keep)} contigs\t{n_genes} genes", file=sys.stderr)


# ---------------------------------------------------------------- marker call


def best_markers(hits_path, cfg, marker_rank, decoy_markers):
    """gene query -> (marker, accession, pident, qcov, scov, evalue, bitscore) of its accepted best hit.

    A gene whose best accepted hit is a decoy - the flagellar export apparatus, the colanic acid capsule
    machinery, the Salmonella SPI-1/SPI-2 or the LEE injectisome - is not a marker gene at all, however well
    it also hits a marker: those paralogues are what a gut bacterium carries for its own reasons. The second
    return value counts, per marker, the genes lost that way, so the rejection stays visible in the tables.
    """
    max_e = float(cfg["max_evalue"])
    min_id = float(cfg["min_identity"])
    min_qc = float(cfg["min_query_cover"])
    min_sc = float(cfg["min_subject_cover"])
    best, best_marker, rejected = {}, {}, 0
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
        if r["qseqid"] not in best or key < best[r["qseqid"]][0]:
            best[r["qseqid"]] = (key, call)
        if marker not in decoy_markers:
            if r["qseqid"] not in best_marker or key < best_marker[r["qseqid"]][0]:
                best_marker[r["qseqid"]] = (key, call)

    kept, to_decoy = {}, collections.Counter()
    for query, (_, call) in best.items():
        if call[0] in decoy_markers:
            runner_up = best_marker.get(query)
            if runner_up is not None:
                to_decoy[runner_up[1][0]] += 1
            continue
        kept[query] = call
    print(f"{len(kept)} genes with an accepted marker hit, {sum(to_decoy.values())} dropped to a decoy, "
          f"{rejected} hits rejected by the thresholds", file=sys.stderr)
    return kept, to_decoy


def better(call, current):
    """Best gene of a (bin or animal, marker) group: highest bitscore, ties by identity then coverage."""
    if current is None:
        return True
    return (call[6], call[2], call[3]) > (current[6], current[2], current[3])


# ---------------------------------------------------------------- tables


def main_tables(settings, s1_path, genes_path, hits_path, summary_path, bina_runs, bin_function_path,
                out_contig, out_bin, out_animal, out_t3ss, out_summary):
    cfg = json.loads(settings)
    runs = list(cfg["runs"])
    run_set = set(runs)
    bacteria = cfg["bacteria_domain"]
    no_genus = cfg["unclassified_genus"]
    min_t3ss = int(cfg["min_t3ss_markers"])
    t3ss_families = list(cfg["t3ss_families"])

    families = {f["family_id"]: f for f in cfg["families"]}
    unknown = [f for f in t3ss_families if f not in families]
    if unknown:
        sys.exit(f"t3ss_families not in families: {unknown}")
    if any(families[f]["decoy"] for f in t3ss_families):
        sys.exit(f"t3ss_families must not name a decoy family: {t3ss_families}")
    specific_families = {k for k, f in families.items() if f["specific"]}

    # Panel order: the config order of the references, one entry per marker.
    marker_family, marker_rank = {}, {}
    for ref in cfg["references"]:
        if ref["marker"] not in marker_rank:
            marker_rank[ref["marker"]] = len(marker_rank)
            marker_family[ref["marker"]] = ref["family"]
        elif marker_family[ref["marker"]] != ref["family"]:
            sys.exit(f"marker {ref['marker']} is listed in two families")
    decoy_markers = {m for m, f in marker_family.items() if families[f]["decoy"]}
    panel = [m for m in marker_rank if m not in decoy_markers]

    s1 = {r["run_accession"]: r for r in read_tsv(s1_path) if r["run_accession"] in run_set}
    if len(s1) != len(runs):
        sys.exit(f"{s1_path} covers {len(s1)} of the {len(runs)} runs")

    best, to_decoy = best_markers(hits_path, cfg, marker_rank, decoy_markers)

    # ---------- contig -> analysis-set bin
    contig_bin = {}
    for run in runs:
        fastas = sorted(glob.glob(f"{bina_runs}/{run}/refined_bins/*.fa"))
        expected = sum(1 for _ in read_tsv(f"{bina_runs}/{run}/bins.tsv"))
        if len(fastas) != expected:
            sys.exit(f"{run}: {len(fastas)} bin FASTAs vs {expected} rows in {bina_runs}/{run}/bins.tsv")
        for fa in fastas:
            name = fa.rsplit("/", 1)[1][: -len(".fa")]
            with open(fa) as fh:
                for line in fh:
                    if line.startswith(">"):
                        contig_bin[(run, line[1:].split()[0])] = name

    # ---------- genes with an accepted hit
    contig_rows = []
    bin_best, bin_genes = {}, collections.Counter()        # (run, bin, marker)
    animal_best, animal_genes = {}, collections.Counter()  # (run, scope, marker)
    animal_contigs = collections.defaultdict(set)
    for r in read_tsv(genes_path):
        run = r["run_accession"]
        if run not in run_set:
            continue
        call = best.get(r["query"])
        if call is None:
            continue
        marker, accession, pident, qcov, scov, evalue, bits = call
        contig, domain = r["contig"], r["domain"]
        in_bin = contig_bin.get((run, contig), "")
        contig_rows.append([
            run, s1[run]["sample_id"], s1[run]["host"], contig, r["contig_bp"], domain,
            in_bin or "NA", "yes" if in_bin else "no", r["gene"], marker, marker_family[marker],
            accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}", f"{bits:.1f}",
        ])
        if in_bin:
            key = (run, in_bin, marker)
            bin_genes[key] += 1
            if better(call, bin_best.get(key)):
                bin_best[key] = call + (contig,)
        for scope in scopes_of(domain, bacteria):
            key = (run, scope, marker)
            animal_genes[key] += 1
            animal_contigs[key].add(contig)
            if better(call, animal_best.get(key)):
                animal_best[key] = call + (contig,)
    write_tsv(out_contig,
              ["run_accession", "sample_id", "host", "contig", "contig_bp", "domain", "bin",
               "in_analysis_bin", "gene", "marker", "family_id", "reference_accession", "identity",
               "query_cover", "subject_cover", "evalue", "bitscore"],
              contig_rows)

    # ---------- per bin
    meta = {}
    for r in read_tsv(bin_function_path):
        meta[(r["run_accession"], r["bin"])] = r
    bin_rows, t3ss_rows = [], []
    bins_with_marker = collections.Counter()
    for run in runs:
        for b in read_tsv(f"{bina_runs}/{run}/bins.tsv"):
            name = b["bin"]
            m = meta.get((run, name))
            genus = ((m["gtdb_genus"] if m and m["gtdb_genus"] else "") or no_genus)
            head = [f"{run}{SEP}{name}", m["host_group"] if m else "", run, b["sample_id"], b["host"],
                    name, b["quality"], m["gtdb_phylum"] if m else "NA", genus]
            present = [mk for mk in panel if (run, name, mk) in bin_best]
            for mk in present:
                marker, accession, pident, qcov, scov, evalue, bits, contig = bin_best[(run, name, mk)]
                bin_rows.append(head + [mk, marker_family[mk], bin_genes[(run, name, mk)], contig,
                                        accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}",
                                        f"{evalue:.3g}", f"{bits:.1f}"])
                bins_with_marker[mk] += 1
            t3ss = [mk for mk in present if marker_family[mk] in t3ss_families]
            if len(t3ss) >= min_t3ss:
                hrp = [mk for mk in t3ss if marker_family[mk] == "t3ss_hrp"]
                hrc = [mk for mk in t3ss if marker_family[mk] == "t3ss_hrc"]
                spec = [mk for mk in present if marker_family[mk] in specific_families
                        and marker_family[mk] not in t3ss_families]
                t3ss_rows.append(head + [
                    len(t3ss), len(hrp), len(hrc), len(spec),
                    sum(bin_genes[(run, name, mk)] for mk in t3ss),
                    ",".join(t3ss), ",".join(spec) or "NA",
                    f"{max(bin_best[(run, name, mk)][2] for mk in t3ss):.1f}",
                ])
    write_tsv(out_bin,
              ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin", "quality",
               "gtdb_phylum", "gtdb_genus", "marker", "family_id", "genes", "best_contig",
               "reference_accession", "identity", "query_cover", "subject_cover", "evalue", "bitscore"],
              bin_rows)
    write_tsv(out_t3ss,
              ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin", "quality",
               "gtdb_phylum", "gtdb_genus", "t3ss_markers", "hrp_markers", "hrc_markers",
               "specific_markers", "t3ss_genes", "t3ss_marker_ids", "specific_marker_ids",
               "best_t3ss_identity"],
              t3ss_rows)

    # ---------- per animal
    denom = {}
    cols = {"all": "contig_bp", "bacteria": "contig_bp_bacteria"}
    for r in read_tsv(summary_path):
        if r["run_accession"] in run_set:
            for scope, nbp in cols.items():
                denom[(r["run_accession"], scope)] = int(r[nbp])
    if len(denom) != 2 * len(runs):
        sys.exit(f"{summary_path} covers {len(denom) // 2} of the {len(runs)} runs")

    animal_rows = []
    animals_with_marker = collections.Counter()
    for run in runs:
        for mk in panel:
            key = (run, "all", mk)
            if key not in animal_best:
                continue
            marker, accession, pident, qcov, scov, evalue, bits, contig = animal_best[key]
            bkey = (run, "bacteria", mk)
            animal_rows.append([
                run, s1[run]["sample_id"], s1[run]["host"], mk, marker_family[mk],
                animal_genes[key], len(animal_contigs[key]), animal_genes[bkey],
                f"{denom[(run, 'all')] / 1e6:.3f}",
                f"{animal_genes[key] / denom[(run, 'all')] * 1e6:.3f}" if denom[(run, "all")] else "NA",
                contig, accession, f"{pident:.1f}", f"{qcov:.1f}", f"{scov:.1f}", f"{evalue:.3g}",
                f"{bits:.1f}",
            ])
            animals_with_marker[mk] += 1
    write_tsv(out_animal,
              ["run_accession", "sample_id", "host", "marker", "family_id", "genes", "contigs",
               "genes_bacteria", "contig_mb", "genes_per_mb", "best_contig", "reference_accession",
               "identity", "query_cover", "subject_cover", "evalue", "bitscore"],
              animal_rows)

    # ---------- panel summary, so markers with no hit stay visible
    gene_total = collections.Counter()
    for (run, scope, mk), n in animal_genes.items():
        if scope == "all":
            gene_total[mk] += n
    summary_rows = [[mk, marker_family[mk], families[marker_family[mk]]["name"],
                     "yes" if marker_family[mk] in specific_families else "no",
                     animals_with_marker[mk], bins_with_marker[mk], gene_total[mk], to_decoy[mk]]
                    for mk in panel]
    write_tsv(out_summary,
              ["marker", "family_id", "family", "specific", "animals", "bins", "genes",
               "genes_dropped_to_decoy"], summary_rows)

    found = sum(1 for mk in panel if gene_total[mk])
    print(f"{len(contig_rows)} marker genes, {found} of {len(panel)} markers found, "
          f"{len(t3ss_rows)} bins with at least {min_t3ss} hrp/hrc markers", file=sys.stderr)


if __name__ == "__main__":
    mode, args = sys.argv[1], sys.argv[2:]
    if mode == "select":
        select(json.loads(args[0]), *args[1:])
    elif mode == "tables":
        main_tables(*args)
    else:
        sys.exit(f"unknown mode {mode}")
