#!/usr/bin/env python3
"""Vibrio typing: the seven-gene MLST sequence type and the O-antigen serogroup call.

Subcommands, in the order the rules of workflow/rules/vibrio_typing.smk run them:

  annotations <annotations.tsv> <cache> <out_dir> <out_meta.tsv>
      The pinned RefSeq annotation files (GFF and protein FASTA) for the typing references.
  mlst_table <mlst_raw.tsv> <selected.tsv> <ref_meta.tsv> <profiles.txt> <settings> <out.tsv>
             <nearest.tsv>
      The seven-gene scheme read into one row per genome, plus the nearest profiles for each bin.
  flanks <annotations_dir> <meta.tsv> <settings> <out_flanks.fa> <out_anchors.tsv>
      The two conserved genes that flank the O-antigen gene cluster, taken from the O1 reference.
  clusters <panel.tsv> <ref_dir> <flanks.fa> <blastn> <out_dir> <out.tsv>
      The cluster of every panel genome: the sequence between the two flanks.
  bin_cluster <bins.list> <flanks.fa> <blastn> <settings> <out_fragments.fa> <out.tsv>
      The same two flanks located in the bin, and the cluster sequence they bracket.
  cluster_cmp <fragments.fa> <cluster_dir> <clusters.tsv> <blastn> <settings> <out.tsv>
      How much of each reference cluster the bin's cluster covers.
  markers <annotations_dir> <meta.tsv> <ref_dir> <clusters.tsv> <fragments.fa> <blastn>
          <settings> <out.tsv>
      Per-CDS presence of the O1 and O139 clusters in the bin.
  orfs <fragments.fa> <out.faa> <out.tsv>
      pyrodigal gene calls for the bin's cluster.
  orf_annotation <orf_hits.tsv> <annotations_dir> <meta.tsv> <orfs.tsv> <settings> <out.tsv>
      The best reference protein per cluster ORF, with its RefSeq product name.
  summary <mlst.tsv> <nearest.tsv> <bin_cluster.tsv> <cluster_cmp.tsv> <markers.tsv>
          <orf_annotation.tsv> <settings> <out.tsv>
      The two calls this check exists for, with the evidence each one rests on.

The serogroup call is an exclusion call. The panel carries O1, O139 and four named non-O1/non-O139
serogroups, so a cluster that matches none of them is reported as non-O1/non-O139 with no serogroup
name, never as a guessed O number: naming it would need a curated O-antigen cluster database, which
this workflow does not pin.
"""
import collections
import glob
import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request

MLST_LOCI = ("adk", "gyrB", "mdh", "metE", "pntA", "purM", "pyrC")


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()]


def write_tsv(path, rows, columns):
    pathlib.Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in columns) + "\n")


def read_fasta(path):
    opener = __import__("gzip").open if str(path).endswith(".gz") else open
    seqs, name = {}, None
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def fasta_id(path):
    """`<run>__<bin>` for a bin FASTA, the accession for a reference FASTA.

    Bin FASTAs repeat their names across runs (every run has a `bin.1.fa`), so a bin is only ever
    identified by the run directory above it, never by the file name alone. Same rule as
    workflow/scripts/campylobacter_check.py, so the ids match the tables of the other checks.
    """
    p = pathlib.Path(path)
    if p.parent.name == "refined_bins":
        return f"{p.parts[-3]}__{p.name.rsplit('.fa', 1)[0]}"
    return re.sub(r"\.(fna|fa|fasta)(\.gz)?$", "", p.name)


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def blast(blastn, query, subject, outfmt, extra=()):
    """blastn of one FASTA against one FASTA, returned as a list of split rows."""
    cmd = [blastn, "-query", str(query), "-subject", str(subject), "-outfmt", outfmt, *extra]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [ln.split("\t") for ln in out.splitlines() if ln.strip()]


def merged_coverage(intervals, length):
    """Covered bases and identity weighted by covered bases, over overlapping HSPs."""
    covered, weighted, last = 0, 0.0, 0
    for start, end, pident in sorted(intervals):
        start = max(start, last + 1)
        if end >= start:
            covered += end - start + 1
            weighted += (end - start + 1) * pident
            last = end
    frac = covered / length if length else 0.0
    return covered, frac, (weighted / covered if covered else 0.0)


def parse_gff(path, contig=None):
    """RefSeq GFF into {locus_tag: {...}}; `gene` carries old_locus_tag, `CDS` the product."""
    genes, cds = {}, {}
    opener = __import__("gzip").open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or (contig is not None and f[0] != contig):
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            tag = attrs.get("locus_tag", "")
            if not tag:
                continue
            if f[2] == "gene":
                genes[tag] = {"contig": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                              "old_locus_tag": attrs.get("old_locus_tag", "").split("%2C")[0]}
            elif f[2] == "CDS":
                cds.setdefault(tag, {"gene": attrs.get("gene", ""),
                                     "product": attrs.get("product", "").replace("%2C", ",")})
    for tag, rec in genes.items():
        rec.update(cds.get(tag, {"gene": "", "product": ""}))
    return genes


def cmd_annotations(annotations_tsv, cache, out_dir, out_meta):
    """The pinned GFF and protein FASTA of every typing reference, md5-checked before use.

    The pin in the panel file is the reference value, exactly as in the assembly panel: the run uses
    the bytes the panel named, not whatever the FTP path serves today.
    """
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for ref in read_tsv(annotations_tsv):
        for kind in ("gff", "faa"):
            filename = ref[f"{kind}_file"]
            if not filename:
                continue
            want_md5 = ref[f"{kind}_md5"]
            want_bytes = int(ref[f"{kind}_bytes"])
            target = out_dir / filename
            if not target.exists():
                cached = pathlib.Path(cache) / filename if cache else None
                if cached is not None and cached.exists():
                    shutil.copyfile(cached, target)
                else:
                    url = ref["base_url"].rstrip("/") + "/" + urllib.parse.quote(filename)
                    print(f"fetch {url}", flush=True)
                    with urllib.request.urlopen(url, timeout=300) as resp, open(target, "wb") as fh:
                        shutil.copyfileobj(resp, fh)
                    if cache:
                        pathlib.Path(cache).mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(target, pathlib.Path(cache) / filename)
            size, digest = target.stat().st_size, md5_of(target)
            if size != want_bytes or digest != want_md5:
                sys.exit(f"{filename}: md5/size {digest}/{size} is not the pinned "
                         f"{want_md5}/{want_bytes}")
            rows.append({**{k: ref[k] for k in ("assembly_accession", "strain", "serogroup", "role")},
                         "kind": kind, "file": filename, "md5": digest, "bytes": size})
            print(f"ok {filename} {digest} {size}")
    write_tsv(out_meta, rows,
              ["assembly_accession", "strain", "serogroup", "role", "kind", "file", "md5", "bytes"])
    print(f"annotation files verified: {len(rows)}")


def read_profiles(path):
    """The scheme's profile table: {ST: (allele tuple, clonal complex)}."""
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        idx = [head.index(locus) for locus in MLST_LOCI]
        cc = head.index("clonal_complex") if "clonal_complex" in head else None
        profiles = {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head):
                continue
            profiles[f[0]] = (tuple(f[i] for i in idx), f[cc] if cc is not None else "")
    return profiles


def cmd_mlst_table(mlst_raw, selected_tsv, ref_meta, profiles_txt, settings, out_tsv, nearest_tsv):
    """One row per genome: the seven alleles, the ST, and why there is no ST where there is none."""
    s = json.loads(settings)
    profiles = read_profiles(profiles_txt)
    bins_meta = {b["bin_id"]: b for b in read_tsv(selected_tsv)}
    refs_meta = {r["refseq_accession"]: r for r in read_tsv(ref_meta)}
    rows, nearest = [], []
    for line in open(mlst_raw):
        if not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 3 + len(MLST_LOCI):
            sys.exit(f"unexpected mlst row with {len(f)} fields: {line[:120]}")
        genome_id = fasta_id(f[0])
        st = f[2].strip()
        alleles, exact = [], {}
        for locus, field in zip(MLST_LOCI, f[3:3 + len(MLST_LOCI)]):
            value = field.strip()
            if value.startswith(f"{locus}("):
                value = value[len(locus) + 1:].rstrip(")")
            alleles.append(f"{locus}({value or '-'})")
            # `-` is absent, `~n` the nearest allele of an inexact match, `n?` a partial one; only a
            # bare number is an exact allele call, and only exact calls can look up an ST.
            if value.isdigit():
                exact[locus] = value
        called = len(exact)
        note, cc = "", ""
        if st and st not in ("-", "0"):
            cc = profiles.get(st, (None, ""))[1]
        elif called < len(MLST_LOCI):
            inexact = [a for a in alleles if "~" in a or "?" in a]
            note = (f"{called} of {len(MLST_LOCI)} loci called exactly"
                    + (f"; inexact: {' '.join(inexact)}" if inexact else "")
                    + ": a novel allele has no ST until the scheme assigns one")
        else:
            note = "all seven loci called exactly but the combination is not a named ST"
        if genome_id in bins_meta:
            b = bins_meta[genome_id]
            kind, label, group, host = "bin", f"{b['sample_id']} {b['bin']}", b["target"], b["host"]
            species = b.get("gtdb_species") or b.get("gtdb_genus", "")
        elif genome_id in refs_meta:
            m = refs_meta[genome_id]
            strain = "" if m["strain"] in ("", "na") else f" {m['strain']}"
            kind, label, group, host = "reference", f"{m['species']}{strain}", m["group"], m["origin"]
            species = m["species"]
        else:
            sys.exit(f"{genome_id} in {mlst_raw} is neither a target bin nor a panel genome")
        rows.append({"genome_id": genome_id, "kind": kind, "label": label, "group": group,
                     "host": host, "species": species, "scheme": s["mlst_scheme"],
                     "sequence_type": "" if st in ("-", "0", None) else st, "clonal_complex": cc,
                     "loci_called_exactly": called, "alleles": " ".join(alleles), "note": note})
        if kind != "bin":
            continue
        # For a bin without an ST, how far the profile is from every named one: the number of shared
        # alleles, so "novel ST" is reported as a distance and not only as an absence.
        shared = collections.Counter()
        for st_id, (profile, cc_id) in profiles.items():
            n = sum(1 for locus, allele in zip(MLST_LOCI, profile) if exact.get(locus) == allele)
            shared[n] += 1
            if n >= s["nearest_min_shared"]:
                nearest.append({"genome_id": genome_id, "sequence_type": st_id,
                                "clonal_complex": cc_id, "shared_alleles": n,
                                "profile": " ".join(f"{l}({a})"
                                                    for l, a in zip(MLST_LOCI, profile))})
        print(genome_id, "shared-allele counts over the profile table:",
              dict(sorted(shared.items(), reverse=True)))
    write_tsv(out_tsv, rows,
              ["genome_id", "kind", "label", "group", "host", "species", "scheme", "sequence_type",
               "clonal_complex", "loci_called_exactly", "alleles", "note"])
    nearest.sort(key=lambda r: (-r["shared_alleles"], int(r["sequence_type"])))
    write_tsv(nearest_tsv, nearest,
              ["genome_id", "sequence_type", "clonal_complex", "shared_alleles", "profile"])
    print(f"genomes typed: {len(rows)}, profiles in the scheme table: {len(profiles)}")


def anchor_genes(annotations_dir, meta_rows, s):
    """The GFF record of the two flanking genes in the O1 reference, by old locus tag."""
    accession = s["anchor_reference"]
    gff = next((r["file"] for r in meta_rows
                if r["assembly_accession"] == accession and r["kind"] == "gff"), None)
    if gff is None:
        sys.exit(f"no GFF pinned for the anchor reference {accession}")
    genes = parse_gff(pathlib.Path(annotations_dir) / gff, contig=s["anchor_contig"])
    by_old = {g["old_locus_tag"]: dict(g, locus_tag=tag) for tag, g in genes.items()
              if g["old_locus_tag"]}
    out = {}
    for side, old_tag in (("left", s["anchor_left"]), ("right", s["anchor_right"])):
        if old_tag not in by_old:
            sys.exit(f"{old_tag} is not in {gff} on {s['anchor_contig']}")
        out[side] = by_old[old_tag]
    return accession, out


def cmd_flanks(annotations_dir, meta_tsv, settings, out_fa, out_tsv):
    """The conserved genes that bracket the O-antigen cluster, cut out of the O1 reference.

    In V. cholerae the cluster sits between gmhD and rjg. Both are outside the serogroup-specific
    part, so they are present in every serogroup and can be used to find the cluster in a genome
    whose serogroup is not known.
    """
    s = json.loads(settings)
    meta = read_tsv(meta_tsv)
    accession, anchors = anchor_genes(annotations_dir, meta, s)
    ref_fna = pathlib.Path(s["ref_dir"]) / f"{accession}.fna"
    contig = read_fasta(ref_fna)[s["anchor_contig"]]
    rows = []
    with open(out_fa, "w") as fh:
        for side, gene in anchors.items():
            seq = contig[gene["start"] - 1:gene["end"]]
            name = f"{side}_{gene['old_locus_tag']}"
            fh.write(f">{name}\n{seq}\n")
            rows.append({"side": side, "name": name, "reference": accession,
                         "contig": s["anchor_contig"], "locus_tag": gene["locus_tag"],
                         "old_locus_tag": gene["old_locus_tag"], "start": gene["start"],
                         "end": gene["end"], "strand": gene["strand"], "gene": gene["gene"],
                         "product": gene["product"], "length_bp": len(seq)})
    write_tsv(out_tsv, rows, ["side", "name", "reference", "contig", "locus_tag", "old_locus_tag",
                              "start", "end", "strand", "gene", "product", "length_bp"])
    print("flanking genes:", {r["side"]: r["old_locus_tag"] for r in rows})


def locate_flanks(blastn, flanks_fa, subject, min_coverage):
    """Best hit per flank in one genome: {side: (contig, start, end, bitscore)}."""
    hits = blast(blastn, flanks_fa, subject, "6 qseqid sseqid pident length qlen sstart send bitscore")
    best = {}
    for f in hits:
        side = f[0].split("_")[0]
        if int(f[3]) / int(f[4]) < min_coverage:
            continue
        bits = float(f[7])
        if side not in best or bits > best[side][3]:
            best[side] = (f[1], int(f[5]), int(f[6]), bits)
    return best


def cluster_interval(best):
    """The interval between the two flank hits, or a reason why there is none."""
    if "left" not in best or "right" not in best:
        return None, "flank_missing"
    if best["left"][0] != best["right"][0]:
        return None, "flanks_on_different_contigs"
    left = sorted(best["left"][1:3])
    right = sorted(best["right"][1:3])
    if left[1] < right[0]:
        lo, hi = left[1] + 1, right[0] - 1
    else:
        lo, hi = right[1] + 1, left[0] - 1
    if hi <= lo:
        return None, "flanks_overlap"
    return (best["left"][0], lo, hi), "ok"


def cmd_clusters(panel_tsv, ref_dir, flanks_fa, blastn, out_dir, out_tsv):
    """The O-antigen cluster of every panel genome, as the sequence between the two flanks."""
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for ref in read_tsv(panel_tsv):
        accession = ref["assembly_accession"]
        fna = pathlib.Path(ref_dir) / f"{accession}.fna"
        best = locate_flanks(blastn, flanks_fa, fna, 0.5)
        interval, status = cluster_interval(best)
        row = {"assembly_accession": accession, "strain": ref["strain"], "group": ref["group"],
               "note": ref["note"], "flank_status": status}
        if interval:
            contig, lo, hi = interval
            seq = read_fasta(fna)[contig][lo - 1:hi]
            path = out_dir / f"cluster_{accession}.fa"
            path.write_text(f">{accession}_cluster\n{seq}\n")
            row.update({"contig": contig, "start": lo, "end": hi, "cluster_bp": len(seq)})
        rows.append(row)
        print(accession, ref["strain"], status, row.get("cluster_bp", ""))
    write_tsv(out_tsv, rows, ["assembly_accession", "strain", "group", "note", "contig", "start",
                              "end", "cluster_bp", "flank_status"])
    extracted = sum(1 for r in rows if r["flank_status"] == "ok")
    print(f"clusters extracted: {extracted} of {len(rows)}")


def cmd_bin_cluster(bins_list, flanks_fa, blastn, settings, out_fa, out_tsv):
    """The bin's own cluster: the flanks located in the bin and the sequence they bracket.

    A metagenomic assembly can break inside the cluster - it is repeat-rich and carries IS copies -
    so the two flanks may land on different contigs. That is not a failure: each flank then defines
    the cluster-facing end of its contig, and those two fragments together are the cluster as
    assembled. The fragments are written in cluster orientation, left flank first.
    """
    s = json.loads(settings)
    rows, fragments = [], []
    for bin_fa in [ln.strip() for ln in open(bins_list) if ln.strip()]:
        bin_id = fasta_id(bin_fa)
        seqs = read_fasta(bin_fa)
        best = locate_flanks(blastn, flanks_fa, bin_fa, s["flank_min_coverage"])
        interval, status = cluster_interval(best)
        if interval:
            contig, lo, hi = interval
            fragments.append((f"{bin_id}|cluster|{contig}:{lo}-{hi}", seqs[contig][lo - 1:hi]))
            rows.append({"bin_id": bin_id, "fragment": "cluster", "contig": contig, "start": lo,
                         "end": hi, "length_bp": hi - lo + 1, "flank_status": status,
                         "note": "one contig carries both flanks"})
        elif status == "flanks_on_different_contigs":
            for side in ("left", "right"):
                contig, hs, he, _ = best[side]
                length = len(seqs[contig])
                # The cluster lies on the side of the flank that faces the other flank. The flank hit
                # keeps the query's orientation, so for the left flank the cluster continues past the
                # hit's end, and for the right flank it precedes the hit's start.
                forward = hs <= he
                if (side == "left") == forward:
                    lo, hi = max(hs, he) + 1, length
                else:
                    lo, hi = 1, min(hs, he) - 1
                if hi < lo:
                    continue
                fragments.append((f"{bin_id}|{side}|{contig}:{lo}-{hi}", seqs[contig][lo - 1:hi]))
                rows.append({"bin_id": bin_id, "fragment": side, "contig": contig, "start": lo,
                             "end": hi, "length_bp": hi - lo + 1, "flank_status": status,
                             "note": f"contig end on the cluster side of the {side} flank"})
        else:
            rows.append({"bin_id": bin_id, "fragment": "", "flank_status": status,
                         "note": "the flanks were not both found in this bin"})
        print(bin_id, status, sum(r["length_bp"] for r in rows if r.get("length_bp")))
    if not fragments:
        sys.exit("no cluster sequence could be located in any bin")
    with open(out_fa, "w") as fh:
        for name, seq in fragments:
            fh.write(f">{name}\n{seq}\n")
    write_tsv(out_tsv, rows,
              ["bin_id", "fragment", "contig", "start", "end", "length_bp", "flank_status", "note"])
    total = sum(r.get("length_bp", 0) for r in rows)
    print(f"cluster sequence located: {total} bp in {len(fragments)} fragment(s)")


def cmd_cluster_cmp(fragments_fa, cluster_dir, clusters_tsv, blastn, settings, out_tsv):
    """Coverage of every reference cluster by the bin's cluster sequence."""
    s = json.loads(settings)
    meta = {r["assembly_accession"]: r for r in read_tsv(clusters_tsv)}
    rows = []
    for path in sorted(glob.glob(os.path.join(cluster_dir, "cluster_*.fa"))):
        accession = os.path.basename(path)[len("cluster_"):-len(".fa")]
        length = len(next(iter(read_fasta(path).values())))
        hits = blast(blastn, path, fragments_fa, "6 qstart qend pident length sseqid",
                     ("-evalue", str(s["cluster_evalue"])))
        intervals = [(min(int(f[0]), int(f[1])), max(int(f[0]), int(f[1])), float(f[2]))
                     for f in hits]
        covered, frac, pident = merged_coverage(intervals, length)
        ref = meta.get(accession, {})
        rows.append({"assembly_accession": accession, "strain": ref.get("strain", ""),
                     "group": ref.get("group", ""), "note": ref.get("note", ""),
                     "cluster_bp": length, "covered_bp": covered, "covered_frac": round(frac, 4),
                     "weighted_pident": round(pident, 2), "hsps": len(hits),
                     "match": "same_cluster" if frac >= s["same_cluster_min_frac"]
                              and pident >= s["same_cluster_min_identity"] else "different_cluster"})
    rows.sort(key=lambda r: -r["covered_frac"])
    write_tsv(out_tsv, rows, ["assembly_accession", "strain", "group", "note", "cluster_bp",
                              "covered_bp", "covered_frac", "weighted_pident", "hsps", "match"])
    best = rows[0] if rows else {}
    print("best reference cluster:", best.get("strain"), best.get("covered_frac"),
          best.get("weighted_pident"))


def cmd_markers(annotations_dir, meta_tsv, ref_dir, clusters_tsv, fragments_fa, blastn, settings,
                out_tsv):
    """Per-CDS presence of the serogroup-defining clusters (O1 and O139) in the bin.

    Each annotated CDS inside the reference's cluster is searched in the bin's cluster sequence.
    The conserved genes at the cluster edges are expected to be present whatever the serogroup is;
    what decides the call is the serogroup-specific part between them.
    """
    s = json.loads(settings)
    meta = read_tsv(meta_tsv)
    clusters = {r["assembly_accession"]: r for r in read_tsv(clusters_tsv)}
    rows = []
    for accession, label in s["marker_references"].items():
        ref = clusters.get(accession)
        if not ref or ref["flank_status"] != "ok":
            sys.exit(f"no extracted cluster for the marker reference {accession}")
        gff = next((r["file"] for r in meta
                    if r["assembly_accession"] == accession and r["kind"] == "gff"), None)
        if gff is None:
            sys.exit(f"no GFF pinned for the marker reference {accession}")
        contig, lo, hi = ref["contig"], int(ref["start"]), int(ref["end"])
        genes = parse_gff(pathlib.Path(annotations_dir) / gff, contig=contig)
        seq = read_fasta(pathlib.Path(ref_dir) / f"{accession}.fna")[contig]
        tmp = pathlib.Path(out_tsv).with_suffix(f".{accession}.genes.fna")
        picked = []
        with open(tmp, "w") as fh:
            for tag, gene in sorted(genes.items(), key=lambda kv: kv[1]["start"]):
                if gene["start"] < lo or gene["end"] > hi or not gene["product"]:
                    continue
                picked.append((tag, gene))
                fh.write(f">{tag}\n{seq[gene['start'] - 1:gene['end']]}\n")
        hits = collections.defaultdict(list)
        for f in blast(blastn, tmp, fragments_fa, "6 qseqid qstart qend pident sseqid",
                       ("-evalue", str(s["marker_evalue"]))):
            hits[f[0]].append((min(int(f[1]), int(f[2])), max(int(f[1]), int(f[2])), float(f[3]),
                               f[4]))
        tmp.unlink()
        for tag, gene in picked:
            length = gene["end"] - gene["start"] + 1
            covered, frac, pident = merged_coverage([h[:3] for h in hits[tag]], length)
            if frac >= s["gene_present_min_frac"] and pident >= s["gene_present_min_identity"]:
                call = "present"
            elif frac >= s["gene_partial_min_frac"]:
                call = "partial"
            else:
                call = "absent"
            rows.append({"reference": label, "assembly_accession": accession, "locus_tag": tag,
                         "old_locus_tag": gene["old_locus_tag"], "gene": gene["gene"],
                         "product": gene["product"], "gene_bp": length, "covered_bp": covered,
                         "covered_frac": round(frac, 4), "weighted_pident": round(pident, 2),
                         "call": call,
                         "bin_fragments": ";".join(sorted({h[3] for h in hits[tag]}))})
        counts = collections.Counter(r["call"] for r in rows if r["assembly_accession"] == accession)
        print(label, dict(counts))
    write_tsv(out_tsv, rows, ["reference", "assembly_accession", "locus_tag", "old_locus_tag",
                              "gene", "product", "gene_bp", "covered_bp", "covered_frac",
                              "weighted_pident", "call", "bin_fragments"])


def cmd_orfs(fragments_fa, out_faa, out_tsv):
    """pyrodigal gene calls for the bin's cluster fragments."""
    import pyrodigal

    finder = pyrodigal.GeneFinder(meta=True)
    rows = []
    with open(out_faa, "w") as fh:
        for fragment, seq in read_fasta(fragments_fa).items():
            short = fragment.split("|")[1]
            for i, gene in enumerate(finder.find_genes(seq.encode()), start=1):
                orf_id = f"{short}|{i}"
                protein = gene.translate().rstrip("*")
                fh.write(f">{orf_id}\n{protein}\n")
                rows.append({"orf_id": orf_id, "fragment": fragment, "start": gene.begin,
                             "end": gene.end, "strand": f"{gene.strand:+d}", "aa_len": len(protein)})
    write_tsv(out_tsv, rows, ["orf_id", "fragment", "start", "end", "strand", "aa_len"])
    print(f"pyrodigal {pyrodigal.__version__}, cluster ORFs: {len(rows)}")


def cmd_orf_annotation(hits_tsv, annotations_dir, meta_tsv, orfs_tsv, settings, out_tsv):
    """The best reference protein per cluster ORF, named from the RefSeq FASTA header.

    An ORF with no hit in any pinned reference proteome is the informative case: the cluster's
    serogroup-specific part has no counterpart in the references, which is what a cluster of a
    serogroup outside the panel looks like.
    """
    s = json.loads(settings)
    meta = read_tsv(meta_tsv)
    names, strain_of = {}, {}
    for ref in meta:
        if ref["kind"] != "faa":
            continue
        strain_of[ref["assembly_accession"]] = ref["strain"]
        opener = __import__("gzip").open
        with opener(pathlib.Path(annotations_dir) / ref["file"], "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    pid, _, desc = line[1:].strip().partition(" ")
                    names[f"{ref['assembly_accession']}|{pid}"] = desc
    best = {}
    for line in open(hits_tsv):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        bits = float(f[11])
        if float(f[2]) < s["orf_min_identity"]:
            continue
        if f[0] not in best or bits > float(best[f[0]][11]):
            best[f[0]] = f
    rows = []
    for orf in read_tsv(orfs_tsv):
        f = best.get(orf["orf_id"])
        if f is None:
            rows.append({**orf, "best_hit": "", "best_hit_strain": "", "pident": "",
                         "align_len": "", "product": "",
                         "call": "no_reference_homologue"})
            continue
        accession = f[1].split("|")[0]
        rows.append({**orf, "best_hit": f[1], "best_hit_strain": strain_of.get(accession, ""),
                     "pident": f[2], "align_len": f[3], "product": names.get(f[1], ""),
                     "call": "reference_homologue"})
    write_tsv(out_tsv, rows, ["orf_id", "fragment", "start", "end", "strand", "aa_len", "best_hit",
                              "best_hit_strain", "pident", "align_len", "product", "call"])
    counts = collections.Counter(r["call"] for r in rows)
    print("cluster ORFs:", dict(counts))


def cmd_summary(mlst_tsv, nearest_tsv, bin_cluster_tsv, cluster_cmp_tsv, markers_tsv,
                orf_annotation_tsv, settings, out_tsv):
    """The sequence type and the serogroup call, each with the evidence it rests on."""
    s = json.loads(settings)
    bins = [r for r in read_tsv(mlst_tsv) if r["kind"] == "bin"]
    nearest = read_tsv(nearest_tsv)
    fragments = read_tsv(bin_cluster_tsv)
    cmp_rows = read_tsv(cluster_cmp_tsv)
    markers = read_tsv(markers_tsv)
    orfs = read_tsv(orf_annotation_tsv)
    rows = []
    for b in bins:
        bin_id = b["genome_id"]
        best_shared = max((int(r["shared_alleles"]) for r in nearest
                           if r["genome_id"] == bin_id), default=0)
        st = b["sequence_type"]
        if st:
            mlst_call = f"ST{st}"
            mlst_note = f"clonal complex {b['clonal_complex']}" if b["clonal_complex"] else \
                        "the profile table assigns this ST to no clonal complex"
        else:
            mlst_call = "novel sequence type"
            mlst_note = (f"{b['loci_called_exactly']} of {len(MLST_LOCI)} loci are exact allele "
                         f"matches; no profile in the scheme table shares more than {best_shared} "
                         "of the seven alleles")

        own = [r for r in fragments if r["bin_id"] == bin_id and r.get("length_bp")]
        cluster_bp = sum(int(r["length_bp"]) for r in own)
        matches = [r for r in cmp_rows if r["match"] == "same_cluster"]
        best = cmp_rows[0] if cmp_rows else {}
        serogroup_markers = {}
        for label in sorted({r["reference"] for r in markers}):
            group = [r for r in markers if r["reference"] == label]
            specific = [r for r in group if r["call"] == "present"]
            serogroup_markers[label] = f"{len(specific)}/{len(group)} CDS present"
        if matches:
            serogroup_call = matches[0]["strain"]
            serogroup_note = (f"the cluster matches the {matches[0]['strain']} cluster over "
                              f"{matches[0]['covered_frac']} of its length at "
                              f"{matches[0]['weighted_pident']}% identity")
        else:
            serogroup_call = s["no_match_call"]
            serogroup_note = (f"no reference cluster is matched: the closest is "
                              f"{best.get('strain', '')} at {best.get('covered_frac', '')} of its "
                              f"length, below the {s['same_cluster_min_frac']} threshold, so the "
                              "cluster belongs to a serogroup this panel does not carry and is not "
                              "given an O number here")
        novel_orfs = sum(1 for r in orfs if r["call"] == "no_reference_homologue")
        rows.append({"bin_id": bin_id, "label": b["label"], "host": b["host"],
                     "species": b["species"], "mlst_scheme": b["scheme"], "mlst_call": mlst_call,
                     "alleles": b["alleles"], "mlst_note": mlst_note,
                     "cluster_bp": cluster_bp,
                     "cluster_fragments": len(own),
                     "serogroup_call": serogroup_call, "serogroup_note": serogroup_note,
                     "closest_reference_cluster": best.get("strain", ""),
                     "closest_cluster_covered_frac": best.get("covered_frac", ""),
                     "marker_clusters": "; ".join(f"{k}: {v}" for k, v in serogroup_markers.items()),
                     "cluster_orfs": len(orfs),
                     "cluster_orfs_without_reference_homologue": novel_orfs})
        print(bin_id, mlst_call, "|", serogroup_call)
    write_tsv(out_tsv, rows, ["bin_id", "label", "host", "species", "mlst_scheme", "mlst_call",
                              "alleles", "mlst_note", "cluster_bp", "cluster_fragments",
                              "serogroup_call", "serogroup_note", "closest_reference_cluster",
                              "closest_cluster_covered_frac", "marker_clusters", "cluster_orfs",
                              "cluster_orfs_without_reference_homologue"])


COMMANDS = {
    "annotations": cmd_annotations,
    "mlst_table": cmd_mlst_table,
    "flanks": cmd_flanks,
    "clusters": cmd_clusters,
    "bin_cluster": cmd_bin_cluster,
    "cluster_cmp": cmd_cluster_cmp,
    "markers": cmd_markers,
    "orfs": cmd_orfs,
    "orf_annotation": cmd_orf_annotation,
    "summary": cmd_summary,
}


def main(argv):
    if len(argv) < 2 or argv[1] not in COMMANDS:
        sys.exit(__doc__)
    COMMANDS[argv[1]](*argv[2:])


if __name__ == "__main__":
    main(sys.argv)
