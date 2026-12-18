#!/usr/bin/env python3
"""Vibrio cholerae marker genes and islands in the bat bin, with a present/partial/absent call.

Subcommands, in the order workflow/rules/vibrio_markers.smk runs them:

  sources <sources.tsv> <cache> <out_dir> <out_meta.tsv>
      The pinned annotation records the marker coordinates are read from, md5-checked before use.
  extract <markers.tsv> <sources_dir> <sources_meta.tsv> <ref_dir> <out.fna> <out.tsv>
      Every marker cut out of its source genome as nucleotide sequence, plus, for an island, the
      island's own CDS set cut out one gene at a time.
  search <markers.fna> <subjects.tsv> <blastn> <settings> <out_hits.tsv>
      Each marker searched against the bin and against every panel genome.
  calls <hits.tsv> <markers.tsv> <marker_meta.tsv> <subjects.tsv> <settings> <out_calls.tsv>
        <out_island_cds.tsv>
      Identity, coverage and the present/partial/absent call per marker per genome.
  capacity <calls.tsv> <selected.tsv> <marker_meta.tsv> <settings> <out.tsv>
      For every marker called absent in the bin: whether the unassembled part of the genome is large
      enough to hold it, from the bin's CheckM2 completeness.
  summary <calls.tsv> <capacity.tsv> <island_cds.tsv> <subjects.tsv> <settings> <out.tsv>
      The bin's marker table with the panel controls that show the search would have found each
      marker had it been there.

A call is made on the covered fraction of the marker, not on the best alignment: a toxin gene whose
first 200 bp align at 99% is not a present gene, and reporting the best HSP alone would make it look
like one. Identity is weighted by covered bases over the merged HSPs, so it describes the part that
aligned and cannot be inflated by one short perfect stretch.

The panel columns are the control the absent calls rest on. Each marker is searched in all 35
reference genomes of the same run, so the table shows the search finding ctxA in the toxigenic
references and not finding it in the environmental ones. An absent call in the bin only means
something beside a present call made by the same code on the same day.
"""
import hashlib
import json
import pathlib
import re
import shutil
import subprocess
import sys
import urllib.request

OUTFMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"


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


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def merged_coverage(intervals, length):
    """Covered bases, covered fraction and identity weighted by covered bases over merged HSPs."""
    covered, weighted, last = 0, 0.0, 0
    for start, end, pident in sorted(intervals):
        start = max(start, last + 1)
        if end >= start:
            covered += end - start + 1
            weighted += (end - start + 1) * pident
            last = end
    return covered, (covered / length if length else 0.0), (weighted / covered if covered else 0.0)


def parse_gff(path):
    """RefSeq GFF into {locus_tag: {...}} and {old_locus_tag: locus_tag}."""
    genes, cds, old = {}, {}, {}
    opener = __import__("gzip").open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            tag = attrs.get("locus_tag", "")
            if not tag:
                continue
            if f[2] == "gene":
                genes[tag] = {"contig": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6]}
                for alias in attrs.get("old_locus_tag", "").split("%2C"):
                    if alias:
                        old.setdefault(alias, tag)
            elif f[2] == "CDS":
                cds.setdefault(tag, {"gene": attrs.get("gene", ""),
                                     "product": attrs.get("product", "").replace("%2C", ",")})
    for tag, rec in genes.items():
        rec.update(cds.get(tag, {"gene": "", "product": ""}))
    return genes, old


def parse_genbank(path):
    """One GenBank flat file into its sequence and {gene name: (start, end, strand, product)}."""
    text = pathlib.Path(path).read_text()
    seq = "".join(re.findall(r"[acgtn]+", text.split("ORIGIN", 1)[1])).upper()
    feats = {}
    block = text.split("FEATURES", 1)[1].split("\nORIGIN", 1)[0]
    for m in re.finditer(r"\n     CDS +(\S[^\n]*)\n((?:                     [^\n]*\n)*)", block):
        loc, quals = m.group(1).strip(), m.group(2).replace("\n                     ", "")
        gene = re.search(r'/gene="([^"]+)"', quals)
        product = re.search(r'/product="([^"]+)"', quals)
        span = re.search(r"(\d+)\.\.(\d+)", loc)
        if gene and span:
            feats[gene.group(1)] = (int(span.group(1)), int(span.group(2)),
                                    "-" if "complement" in loc else "+",
                                    product.group(1) if product else "")
    return seq, feats


def cmd_sources(sources_tsv, cache, out_dir, out_meta):
    """The pinned records the marker coordinates are read from, checked against their md5.

    Same rule as the assembly panel: the run uses the bytes the config named, not whatever the
    server returns today, so a marker's coordinates cannot move under a rerun.
    """
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for src in read_tsv(sources_tsv):
        target = out_dir / src["file"]
        if not target.exists():
            cached = pathlib.Path(cache) / src["file"] if cache else None
            if cached is not None and cached.exists():
                shutil.copyfile(cached, target)
            else:
                url = src["base_url"]
                url = url if "?" in url else url.rstrip("/") + "/" + src["file"]
                print(f"fetch {url}", flush=True)
                with urllib.request.urlopen(url, timeout=300) as resp, open(target, "wb") as fh:
                    shutil.copyfileobj(resp, fh)
                if cache:
                    pathlib.Path(cache).mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(target, pathlib.Path(cache) / src["file"])
        size, digest = target.stat().st_size, md5_of(target)
        if size != int(src["bytes"]) or digest != src["md5"]:
            sys.exit(f"{src['file']}: md5/size {digest}/{size} is not the pinned "
                     f"{src['md5']}/{src['bytes']}")
        print(f"ok {src['source_id']} {src['file']} {digest} {size}")
        rows.append({**{k: src[k] for k in ("source_id", "kind", "accession", "strain", "file")},
                     "md5": digest, "bytes": size})
    write_tsv(out_meta, rows,
              ["source_id", "kind", "accession", "strain", "file", "md5", "bytes"])
    print(f"marker sources verified: {len(rows)}")


def cmd_extract(markers_tsv, sources_dir, sources_meta, ref_dir, out_fa, out_tsv):
    """Every marker as nucleotide sequence, cut from the genome its coordinates belong to.

    An island is cut as the whole span between its two anchor genes and, separately, as every
    annotated CDS inside that span: a 40 kb island is never present or absent as one block in a
    metagenomic assembly, and the CDS set is what makes a partial call readable.
    """
    sources = {s["source_id"]: s for s in read_tsv(sources_meta)}
    sources_dir = pathlib.Path(sources_dir)
    gff_cache, gb_cache, genome_cache = {}, {}, {}
    records, rows = [], []

    def n16961_genome(accession):
        if accession not in genome_cache:
            genome_cache[accession] = read_fasta(f"{ref_dir}/{accession}.fna")
        return genome_cache[accession]

    def cut(seqs, contig, start, end, strand):
        seq = seqs[contig][start - 1:end]
        return revcomp(seq) if strand == "-" else seq

    for mk in read_tsv(markers_tsv):
        src = sources[mk["source_id"]]
        if src["kind"] == "refseq_gff":
            if mk["source_id"] not in gff_cache:
                gff_cache[mk["source_id"]] = parse_gff(sources_dir / src["file"])
            genes, old = gff_cache[mk["source_id"]]
            seqs = n16961_genome(src["accession"])
            if mk["kind"] == "gene":
                tag = mk["key_left"] if mk["key_type"] == "locus_tag" else old.get(mk["key_left"], "")
                rec = genes.get(tag)
                if rec is None:
                    sys.exit(f"{mk['marker']}: {mk['key_left']} is not in {src['file']}")
                seq = cut(seqs, rec["contig"], rec["start"], rec["end"], rec["strand"])
                rows.append({**mk, "source_accession": src["accession"],
                             "source_contig": rec["contig"], "source_start": rec["start"],
                             "source_end": rec["end"], "length_bp": len(seq),
                             "source_gene_name": rec["gene"], "source_product": rec["product"],
                             "island_cds": ""})
                records.append((mk["marker"], seq))
            else:
                left = old.get(mk["key_left"], mk["key_left"])
                right = old.get(mk["key_right"], mk["key_right"])
                if left not in genes or right not in genes:
                    sys.exit(f"{mk['marker']}: anchors {mk['key_left']}/{mk['key_right']} not found")
                a, b = genes[left], genes[right]
                if a["contig"] != b["contig"]:
                    sys.exit(f"{mk['marker']}: anchors are on different contigs")
                start, end = min(a["start"], b["start"]), max(a["end"], b["end"])
                seq = cut(seqs, a["contig"], start, end, "+")
                inside = sorted(((r["start"], t, r) for t, r in genes.items()
                                 if r["contig"] == a["contig"] and r["start"] >= start
                                 and r["end"] <= end), key=lambda x: x[0])
                rows.append({**mk, "source_accession": src["accession"],
                             "source_contig": a["contig"], "source_start": start,
                             "source_end": end, "length_bp": len(seq), "source_gene_name": "",
                             "source_product": "", "island_cds": len(inside)})
                records.append((mk["marker"], seq))
                for _, tag, rec in inside:
                    name = f"{mk['marker']}::{tag}"
                    records.append((name, cut(seqs, rec["contig"], rec["start"], rec["end"],
                                              rec["strand"])))
                    rows.append({"marker": name, "kind": "island_cds", "group": mk["marker"],
                                 "source_id": mk["source_id"], "key_type": "locus_tag",
                                 "key_left": tag, "expected_in_n16961": "yes",
                                 "source_accession": src["accession"],
                                 "source_contig": rec["contig"], "source_start": rec["start"],
                                 "source_end": rec["end"],
                                 "length_bp": rec["end"] - rec["start"] + 1,
                                 "source_gene_name": rec["gene"],
                                 "source_product": rec["product"], "island_cds": "",
                                 "note": f"CDS of {mk['marker']}"})
        else:
            if mk["source_id"] not in gb_cache:
                gb_cache[mk["source_id"]] = parse_genbank(sources_dir / src["file"])
            seq_all, feats = gb_cache[mk["source_id"]]
            if mk["key_left"] not in feats:
                sys.exit(f"{mk['marker']}: gene {mk['key_left']} is not in {src['file']}")
            start, end, strand, product = feats[mk["key_left"]]
            seq = seq_all[start - 1:end]
            seq = revcomp(seq) if strand == "-" else seq
            rows.append({**mk, "source_accession": src["accession"], "source_contig": src["accession"],
                         "source_start": start, "source_end": end, "length_bp": len(seq),
                         "source_gene_name": mk["key_left"], "source_product": product,
                         "island_cds": ""})
            records.append((mk["marker"], seq))

    seen = set()
    with open(out_fa, "w") as fh:
        for name, seq in records:
            if name in seen:
                sys.exit(f"duplicate marker name {name}")
            seen.add(name)
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")
    write_tsv(out_tsv, rows,
              ["marker", "kind", "group", "source_id", "source_accession", "source_contig",
               "source_start", "source_end", "length_bp", "key_type", "key_left", "key_right",
               "source_gene_name", "source_product", "island_cds", "expected_in_n16961", "note"])
    print(f"markers extracted: {len(records)} sequences, "
          f"{sum(1 for r in rows if r['kind'] != 'island_cds')} named markers")


def cmd_search(markers_fa, subjects_tsv, blastn, settings, out_hits):
    """Each marker against the bin and against every panel genome, one subject at a time."""
    s = json.loads(settings)
    subjects = read_tsv(subjects_tsv)
    with open(out_hits, "w") as out:
        out.write("subject_id\tqseqid\tpident\tlength\tqstart\tqend\tsstart\tsend\tbitscore\n")
        for i, sub in enumerate(subjects, 1):
            cmd = [blastn, "-task", s["task"], "-query", str(markers_fa), "-subject", sub["path"],
                   "-outfmt", OUTFMT, "-evalue", str(s["evalue"]),
                   "-num_threads", str(s["threads"]), "-dust", "no"]
            res = subprocess.run(cmd, capture_output=True, text=True, check=True)
            n = 0
            for line in res.stdout.splitlines():
                if not line.strip():
                    continue
                f = line.split("\t")
                out.write("\t".join([sub["subject_id"], f[0], f[2], f[3], f[4], f[5], f[6], f[7],
                                     f[9]]) + "\n")
                n += 1
            print(f"[{i}/{len(subjects)}] {sub['subject_id']}: {n} hsps", flush=True)


def call_of(frac, identity, s):
    """present / partial / absent from the covered fraction and the weighted identity."""
    if frac >= s["present_min_frac"] and identity >= s["present_min_identity"]:
        return "present"
    if frac >= s["partial_min_frac"] and identity >= s["partial_min_identity"]:
        return "partial"
    return "absent"


def cmd_calls(hits_tsv, markers_tsv, marker_meta, subjects_tsv, settings, out_calls, out_island):
    """Coverage, identity and the call, per marker per genome, plus the per-island CDS counts."""
    s = json.loads(settings)
    meta = {m["marker"]: m for m in read_tsv(marker_meta)}
    subjects = read_tsv(subjects_tsv)
    per = {}
    with open(hits_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(head, line.rstrip("\n").split("\t")))
            pid = float(f["pident"])
            if pid < s["hsp_min_identity"] or int(f["length"]) < s["hsp_min_length"]:
                continue
            q0, q1 = sorted((int(f["qstart"]), int(f["qend"])))
            per.setdefault((f["subject_id"], f["qseqid"]), []).append((q0, q1, pid))

    rows, island_rows = [], []
    for sub in subjects:
        for name, m in meta.items():
            length = int(m["length_bp"])
            covered, frac, ident = merged_coverage(per.get((sub["subject_id"], name), []), length)
            hsps = len(per.get((sub["subject_id"], name), []))
            best = max((h[2] for h in per.get((sub["subject_id"], name), [])), default=0.0)
            rows.append({"subject_id": sub["subject_id"], "subject_role": sub["role"],
                         "subject_group": sub["group"], "marker": name, "kind": m["kind"],
                         "marker_group": m["group"], "length_bp": length,
                         "covered_bp": covered, "covered_frac": round(frac, 4),
                         "identity_pct": round(ident, 2), "best_hsp_identity_pct": round(best, 2),
                         "hsps": hsps, "call": call_of(frac, ident, s)})
    by = {(r["subject_id"], r["marker"]): r for r in rows}
    for sub in subjects:
        for name, m in meta.items():
            if m["kind"] != "island":
                continue
            cds = [c for c in meta if meta[c]["kind"] == "island_cds" and meta[c]["group"] == name]
            calls = [by[(sub["subject_id"], c)]["call"] for c in cds]
            island_rows.append({"subject_id": sub["subject_id"], "subject_role": sub["role"],
                                "island": name, "cds_total": len(cds),
                                "cds_present": calls.count("present"),
                                "cds_partial": calls.count("partial"),
                                "cds_absent": calls.count("absent"),
                                "cds_present_frac": round(calls.count("present") / len(calls), 4)
                                if cds else "",
                                "span_covered_frac": by[(sub["subject_id"], name)]["covered_frac"],
                                "span_identity_pct": by[(sub["subject_id"], name)]["identity_pct"],
                                "span_call": by[(sub["subject_id"], name)]["call"]})
    write_tsv(out_calls, rows,
              ["subject_id", "subject_role", "subject_group", "marker", "kind", "marker_group",
               "length_bp", "covered_bp", "covered_frac", "identity_pct",
               "best_hsp_identity_pct", "hsps", "call"])
    write_tsv(out_island, island_rows,
              ["subject_id", "subject_role", "island", "cds_total", "cds_present", "cds_partial",
               "cds_absent", "cds_present_frac", "span_covered_frac", "span_identity_pct",
               "span_call"])
    print(f"calls: {len(rows)} marker x genome, {len(island_rows)} island rows")


def cmd_capacity(calls_tsv, selected_tsv, marker_meta, ref_meta, settings, out_tsv):
    """Can the unassembled part of the bin hold the markers the bin does not carry?

    The estimate is the bin's own CheckM2 completeness: a bin that is `c` complete is missing about
    `size / c - size` bases, and a marker longer than that cannot be hiding in what is missing.

    The number is a bound on the core genome and not on this marker set, and the table says so in
    its own column. CheckM2 reads completeness off conserved single-copy marker genes, and every
    mobile marker here - the CTX prophage, VPI-1, VPI-2, VSP-I, VSP-II, the T3SS - is by
    construction outside that set: a genome that never carried the CTX prophage is 100% complete.
    So a high completeness shows that little sequence is missing overall, which is what makes an
    absent call informative, but it can never prove that the missing part does not carry one
    specific accessory element.

    Completeness alone is also degenerate at the top of its range: a bin CheckM2 scores 100.0%
    leaves an estimated zero missing bases, which would rule out every marker on size by
    arithmetic. The second column is the one that carries the argument there - the bin's assembled
    size against the median assembled size of the panel's V. cholerae genomes. A bin that is as
    large as the reference genomes has no size deficit that a 39 kb island could be hiding in.
    """
    s = json.loads(settings)
    meta = {m["marker"]: m for m in read_tsv(marker_meta)}
    bins = {b["bin_id"]: b for b in read_tsv(selected_tsv)}
    sizes = sorted(int(r["size_bp"]) for r in read_tsv(ref_meta)
                   if r["species"].startswith("Vibrio cholerae"))
    panel_median = sizes[len(sizes) // 2] if sizes else 0
    print(f"panel V. cholerae genomes: {len(sizes)}, median size {panel_median} bp")
    rows = []
    for call in read_tsv(calls_tsv):
        if call["subject_role"] != "bin" or call["kind"] == "island_cds":
            continue
        b = bins[call["subject_id"]]
        size = int(b["size_bp"])
        completeness = float(b["checkm2_completeness"]) / 100.0
        missing = max(0.0, size / completeness - size) if completeness > 0 else float("inf")
        length = int(call["length_bp"])
        if call["call"] == "present":
            verdict = "not applicable, the marker is present"
        elif missing >= length:
            verdict = "possible on size alone"
        else:
            verdict = "ruled out on size"
        rows.append({"bin_id": call["subject_id"], "marker": call["marker"],
                     "kind": call["kind"], "call": call["call"], "length_bp": length,
                     "bin_size_bp": size, "checkm2_completeness": b["checkm2_completeness"],
                     "checkm2_contamination": b["checkm2_contamination"],
                     "estimated_missing_bp": int(missing) if missing != float("inf") else "",
                     "panel_median_size_bp": panel_median,
                     "size_vs_panel_median_bp": size - panel_median,
                     "mean_depth": b["mean_depth"], "unassembled_verdict": verdict,
                     "basis": s["basis"]})
    write_tsv(out_tsv, rows,
              ["bin_id", "marker", "kind", "call", "length_bp", "bin_size_bp",
               "checkm2_completeness", "checkm2_contamination", "estimated_missing_bp",
               "panel_median_size_bp", "size_vs_panel_median_bp",
               "mean_depth", "unassembled_verdict", "basis"])
    print(f"capacity rows: {len(rows)}")


def cmd_summary(calls_tsv, capacity_tsv, island_tsv, subjects_tsv, settings, out_tsv):
    """The bin's marker table, each row carrying the panel control for that marker."""
    s = json.loads(settings)
    calls = read_tsv(calls_tsv)
    capacity = {c["marker"]: c for c in read_tsv(capacity_tsv)}
    islands = {i["island"]: i for i in read_tsv(island_tsv) if i["subject_role"] == "bin"}
    bin_rows = [c for c in calls if c["subject_role"] == "bin" and c["kind"] != "island_cds"]
    refs = [c for c in calls if c["subject_role"] == "reference" and c["kind"] != "island_cds"]
    by_marker = {}
    for c in refs:
        by_marker.setdefault(c["marker"], []).append(c)
    rows = []
    for c in bin_rows:
        ref = by_marker.get(c["marker"], [])
        present = [r for r in ref if r["call"] == "present"]
        rows.append({
            "bin_id": c["subject_id"], "marker": c["marker"], "group": c["marker_group"],
            "length_bp": c["length_bp"], "covered_bp": c["covered_bp"],
            "covered_frac": c["covered_frac"], "identity_pct": c["identity_pct"],
            "best_hsp_identity_pct": c["best_hsp_identity_pct"], "call": c["call"],
            "island_cds_present": islands[c["marker"]]["cds_present"] if c["marker"] in islands
            else "",
            "island_cds_total": islands[c["marker"]]["cds_total"] if c["marker"] in islands else "",
            "references_present": len(present), "references_searched": len(ref),
            "reference_groups_present": ",".join(sorted({r["subject_group"] for r in present})),
            "unassembled_verdict": capacity.get(c["marker"], {}).get("unassembled_verdict", ""),
            "estimated_missing_bp": capacity.get(c["marker"], {}).get("estimated_missing_bp", ""),
        })
    order = {k: i for i, k in enumerate(s["marker_order"])}
    rows.sort(key=lambda r: order.get(r["marker"], len(order)))
    write_tsv(out_tsv, rows,
              ["bin_id", "marker", "group", "length_bp", "covered_bp", "covered_frac",
               "identity_pct", "best_hsp_identity_pct", "call", "island_cds_present",
               "island_cds_total", "references_present", "references_searched",
               "reference_groups_present", "unassembled_verdict", "estimated_missing_bp"])
    counts = {}
    for r in rows:
        counts[r["call"]] = counts.get(r["call"], 0) + 1
    print(f"summary rows: {len(rows)}; {counts}")
    missing_control = [r["marker"] for r in rows if r["references_present"] == 0]
    if missing_control:
        print(f"WARNING no reference carries: {','.join(missing_control)}")


def main(argv):
    cmds = {"sources": cmd_sources, "extract": cmd_extract, "search": cmd_search,
            "calls": cmd_calls, "capacity": cmd_capacity, "summary": cmd_summary}
    if len(argv) < 2 or argv[1] not in cmds:
        sys.exit(f"usage: {argv[0]} {{{'|'.join(cmds)}}} ...")
    cmds[argv[1]](*argv[2:])


if __name__ == "__main__":
    main(sys.argv)
