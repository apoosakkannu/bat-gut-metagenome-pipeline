"""Escherichia pathotype comparison: the Escherichia and E. marmotae bins of the Stage 3m analysis set
against a pinned panel of characterised E. coli, Shigella and E. marmotae reference genomes.

Subcommands (one per rule in workflow/rules/escherichia_pathotype.smk):

  refs     <references.tsv> <cache_dir> <out_dir> <ref_meta.tsv> <what>
           Panel assemblies from NCBI, md5-checked against the assembly's md5checksums.txt. `what` is
           `genomic`, `cds` or `gff`; only the files a later rule needs are fetched.
  genomes  <bins.list> <ref_meta.tsv> <refs_dir> <genomes.tsv> <genomes.list>
           One row per genome that enters the comparison: the bins and the panel.
  queries  <gene_table>[,<gene_table>...] <db1=path,...> <cds_dir> <queries.fna> <query_meta.tsv>
           Marker query sequences from the abricate nucleotide databases, from a panel assembly's coding
           sequences (`cds` source) or from a pinned NCBI accession and range (`nuccore` source).
  intimin_queries <intimin.tsv> <cds_dir> <variable_bp> <out.fna> <out_meta.tsv>
           The 3' variable region of the eae coding sequence of every intimin-typed panel reference.
  site_queries <gff.gz> <genomic.fna.gz> <site1,site2,...> <flank_bp> <out.fna> <out_meta.tsv>
           Each LEE insertion-site tRNA locus with its flanks, cut from the pinned site reference.
  blast    <queries.fna> <query_meta.tsv> <genomes.tsv> <blastn> <makeblastdb> <threads>
           '<settings json>' <mode> <tmp> <hits.tsv>
           blastn of every query against every genome. `mode` is `markers`, `serotype`, `intimin` or
           `site`; it selects how the hits are reduced.
  proteins <genomes.tsv> <out_dir> <threads> <proteins.tsv>     pyrodigal gene calls per genome.
  core     <genomes.tsv> <blast_dir> <proteins_dir> '<settings json>' <genes_dir> <core.tsv> <occupancy.tsv>
  supermatrix <genes_dir> <alignments_dir> <genomes.tsv> <supermatrix.faa> <partitions.txt> <taxa.tsv>
  lee_site <marker_hits.tsv> <site_hits.tsv> <gene_table>[,...] '<settings json>' <lee_site.tsv>
  table    ... the per-genome comparison table, the long marker table and the per-bin ANI table.
  figure   <table.tsv> <ani.tsv> <treefile> <marker_long.tsv> '<settings json>' <png> <pdf>
"""

import collections
import csv
import gzip
import hashlib
import json
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import urllib.parse
import urllib.request

EAE_TAG = r"eae[A-Za-z]?"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
REF_META_COLS = ["refseq_accession", "species", "strain", "assembly_name", "assembly_level",
                 "refseq_category", "panel_group", "pathotype", "serotype_published", "note",
                 "file", "md5"]
GENOME_COLS = ["genome_id", "kind", "label", "panel_group", "pathotype", "serotype_published", "fasta"]
QUERY_META_COLS = ["query_id", "gene", "gene_group", "source", "db_symbol", "accession", "length_bp"]
HIT_COLS = ["genome_id", "gene", "gene_group", "present", "identity", "coverage", "db_symbol", "accession",
            "query_id", "query_length_bp", "contig", "contig_start", "contig_end", "aligned_bp", "bitscore",
            "members_present", "queries_searched"]


# ---------------------------------------------------------------- small helpers

def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def bin_key(path):
    """<run>__<bin> from .../runs/<run>/refined_bins/<bin>.fa"""
    p = pathlib.Path(path)
    return f"{p.parts[-3]}__{p.name[:-3]}"


def iter_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    name, chunks = None, []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def merged_length(intervals):
    total, end_prev = 0, 0
    for start, end in sorted(intervals):
        start = max(start, end_prev + 1)
        if end >= start:
            total += end - start + 1
            end_prev = end
    return total


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def ncbi_assembly_base(acc, assembly_name):
    digits = acc.split("_")[1].split(".")[0]
    stem = f"{acc}_{assembly_name.replace(' ', '_')}"
    return (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/"
            f"{digits[6:9]}/{stem}/"), stem


def retrieve(url, dest, tries=4):
    for attempt in range(tries):
        try:
            urllib.request.urlretrieve(url, dest)
            return
        except Exception as exc:  # noqa: BLE001 - NCBI drops connections under load
            if attempt == tries - 1:
                raise SystemExit(f"download failed after {tries} tries: {url}: {exc}")


# ---------------------------------------------------------------- panel assemblies

SUFFIX = {"genomic": "_genomic.fna.gz", "cds": "_cds_from_genomic.fna.gz", "gff": "_genomic.gff.gz"}


def cmd_refs(references, cache, out_dir, ref_meta, what):
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = []
    for r in read_tsv(references):
        base, stem = ncbi_assembly_base(r["refseq_accession"], r["assembly_name"])
        name = stem + SUFFIX[what]
        dest = out / name
        cached = pathlib.Path(cache) / name if cache else None
        if cached and cached.is_file():
            shutil.copyfile(cached, dest)
            source = str(cached)
        else:
            source = base + name
            retrieve(source, dest)
            if cached:
                cached.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(dest, cached)
        # The assembly's own md5checksums.txt is the reference value; the digest is written to ref_meta.tsv
        # so a later run can be compared against this one.
        sums_path = out / f"{stem}.md5checksums.txt"
        if not sums_path.is_file():
            retrieve(base + "md5checksums.txt", sums_path)
        sums = {line.split()[1].split("/")[-1]: line.split()[0]
                for line in sums_path.read_text().splitlines() if line.strip()}
        want, got = sums.get(name), md5(dest)
        if want is None:
            raise SystemExit(f"{name} is not in md5checksums.txt of {base}")
        if got != want:
            raise SystemExit(f"md5 mismatch for {name}: {got} != {want}")
        if what == "genomic":
            with gzip.open(dest, "rb") as src, open(out / f"{r['refseq_accession']}.fna", "wb") as dst:
                shutil.copyfileobj(src, dst)
        else:
            shutil.copyfile(dest, out / f"{r['refseq_accession']}.{what}.gz")
        print(f"{r['refseq_accession']}\t{what}\tmd5 ok {got}\t{source}")
        meta.append({**r, "file": name, "md5": got})
    write_tsv(ref_meta, meta, REF_META_COLS)
    print(f"{what} files:", len(meta))


def cmd_genomes(bins_list, ref_meta, refs_dir, genomes_tsv, genomes_list):
    rows = []
    for line in open(bins_list):
        path = line.strip()
        if not path:
            continue
        rows.append({"genome_id": bin_key(path), "kind": "bin", "label": bin_key(path),
                     "panel_group": "bin", "pathotype": "na", "serotype_published": "na", "fasta": path})
    for r in read_tsv(ref_meta):
        strain = "" if r["strain"] in ("", "na") else f" {r['strain']}"
        rows.append({"genome_id": r["refseq_accession"], "kind": "reference",
                     "label": f"{r['species']}{strain}", "panel_group": r["panel_group"],
                     "pathotype": r["pathotype"], "serotype_published": r["serotype_published"],
                     "fasta": str(pathlib.Path(refs_dir) / f"{r['refseq_accession']}.fna")})
    for r in rows:
        if not pathlib.Path(r["fasta"]).is_file():
            raise SystemExit(f"missing FASTA for {r['genome_id']}: {r['fasta']}")
    write_tsv(genomes_tsv, rows, GENOME_COLS)
    with open(genomes_list, "w") as handle:
        for r in rows:
            handle.write(f"{r['fasta']}\n")
    print("genomes:", len(rows), "bins:", sum(1 for r in rows if r["kind"] == "bin"))


# ---------------------------------------------------------------- query sequences

def cds_records(cds_gz, tag_pattern=None):
    """Coding sequences of a RefSeq `_cds_from_genomic` file, keyed by their `[gene=X]` tag.

    `tag_pattern` collects every tag the pattern matches under the pattern itself, which is how a gene
    that RefSeq names differently between assemblies (eae in most, eaeA in E2348/69) is found in all of
    them. The `[protein=...]` string is kept beside the sequence, so an annotation that already names the
    variant can be checked against what the pipeline is told to call it.
    """
    out = collections.defaultdict(list)
    pattern = re.compile(tag_pattern) if tag_pattern else None
    for header, seq in iter_fasta(cds_gz):
        m = re.search(r"\[gene=([^\]]+)\]", header)
        if not m:
            continue
        product = re.search(r"\[protein=([^\]]+)\]", header)
        record = (header.split()[0], seq, product.group(1) if product else "")
        if pattern is not None and pattern.fullmatch(m.group(1)):
            out[tag_pattern].append(record)
        out[m.group(1)].append(record)
    return out


def fetch_nuccore(locator, cache_dir):
    """`<accession>:<start>-<end>[:minus]`, fetched once and cached; the md5 goes into the query table."""
    parts = locator.split(":")
    acc, span = parts[0], parts[1]
    strand = "2" if len(parts) > 2 and parts[2] == "minus" else "1"
    start, end = span.split("-")
    cache = pathlib.Path(cache_dir) / f"nuccore_{acc}_{start}_{end}_{strand}.fna"
    if not cache.is_file():
        cache.parent.mkdir(parents=True, exist_ok=True)
        q = urllib.parse.urlencode({"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
                                    "seq_start": start, "seq_stop": end, "strand": strand})
        retrieve(f"{EUTILS}?{q}", cache)
    seq = "".join(s for _h, s in iter_fasta(cache))
    want = abs(int(end) - int(start)) + 1
    if len(seq) != want:
        raise SystemExit(f"{locator}: fetched {len(seq)} bp, the range is {want} bp")
    return seq


def gene_table_rows(gene_tables):
    """Both gene-table shapes: the escherichia_check table (gene/gene_group/match/note) and the pathotype
    table (gene/gene_group/source/locator/note)."""
    rows = []
    for path in gene_tables.split(","):
        for r in read_tsv(path):
            rows.append({"gene": r["gene"], "gene_group": r["gene_group"],
                         "source": r.get("source") or "abricate",
                         "locator": r.get("locator") or r.get("match"),
                         "note": r.get("note", ""), "table": path})
    seen = collections.Counter(r["gene"] for r in rows)
    duplicate = [g for g, n in seen.items() if n > 1]
    if duplicate:
        raise SystemExit(f"gene rows repeated across the gene tables: {', '.join(sorted(duplicate))}")
    return rows


def cmd_queries(gene_tables, databases, cds_dir, out_fasta, out_meta):
    gene_rows = gene_table_rows(gene_tables)
    abricate = [(r, re.compile(r["locator"])) for r in gene_rows if r["source"] == "abricate"]
    meta, seen = [], set()
    with open(out_fasta, "w") as out:
        for spec in databases.split(","):
            db, path = spec.split("=", 1)
            for header, seq in iter_fasta(path):
                parts = header.split("~~~")
                if len(parts) < 3:
                    continue
                symbol, acc = parts[1], parts[2]
                for r, pattern in abricate:
                    if not pattern.match(symbol):
                        continue
                    qid = f"{r['gene']}|{db}|{symbol}|{acc}".replace(" ", "_")
                    if qid in seen:
                        continue
                    seen.add(qid)
                    out.write(f">{qid}\n{seq}\n")
                    meta.append({"query_id": qid, "gene": r["gene"], "gene_group": r["gene_group"],
                                 "source": db, "db_symbol": symbol, "accession": acc, "length_bp": len(seq)})
                    break
        for r in gene_rows:
            if r["source"] == "abricate":
                continue
            if r["source"] == "cds":
                acc, tag = r["locator"].split(":", 1)
                hits = cds_records(pathlib.Path(cds_dir) / f"{acc}.cds.gz", tag).get(tag, [])
                if not hits:
                    raise SystemExit(f"{r['gene']}: no [gene={tag}] coding sequence in {acc}")
                for i, (cid, seq, _product) in enumerate(hits, start=1):
                    qid = f"{r['gene']}|cds|{acc}|{i}"
                    out.write(f">{qid}\n{seq}\n")
                    meta.append({"query_id": qid, "gene": r["gene"], "gene_group": r["gene_group"],
                                 "source": "cds", "db_symbol": tag, "accession": acc, "length_bp": len(seq)})
            elif r["source"] == "nuccore":
                seq = fetch_nuccore(r["locator"], cds_dir)
                qid = f"{r['gene']}|nuccore|{r['locator'].replace(':', '_')}"
                out.write(f">{qid}\n{seq}\n")
                meta.append({"query_id": qid, "gene": r["gene"], "gene_group": r["gene_group"],
                             "source": "nuccore", "db_symbol": r["gene"], "accession": r["locator"],
                             "length_bp": len(seq)})
            else:
                raise SystemExit(f"{r['gene']}: unknown query source {r['source']}")
    write_tsv(out_meta, meta, QUERY_META_COLS)
    per_gene = collections.Counter(m["gene"] for m in meta)
    for r in gene_rows:
        print(f"{r['gene']}\t{r['source']}\t{per_gene[r['gene']]}")
    missing = [r["gene"] for r in gene_rows if not per_gene[r["gene"]]]
    if missing:
        raise SystemExit(f"no query sequence for: {', '.join(missing)}")
    print("queries:", len(meta))


def cmd_intimin_queries(intimin_tsv, cds_dir, variable_bp, out_fasta, out_meta):
    """The 3' variable region of eae: the part that carries the intimin subtype."""
    variable_bp = int(variable_bp)
    meta = []
    with open(out_fasta, "w") as out:
        for r in read_tsv(intimin_tsv):
            acc = r["reference_accession"]
            # RefSeq names the gene eae in most assemblies and eaeA in E2348/69.
            hits = cds_records(pathlib.Path(cds_dir) / f"{acc}.cds.gz", EAE_TAG).get(EAE_TAG, [])
            if not hits:
                raise SystemExit(f"{acc} ({r['strain']}): no [gene=eae] coding sequence")
            if len(hits) > 1:
                print(f"note: {acc} has {len(hits)} eae copies, the longest is used")
            _cid, seq, product = max(hits, key=lambda h: len(h[1]))
            region = seq[-variable_bp:]
            qid = f"eae3p|{r['subtype']}|{acc}"
            out.write(f">{qid}\n{region}\n")
            meta.append({"query_id": qid, "gene": "eae_3prime", "gene_group": "intimin",
                         "source": "cds", "db_symbol": r["subtype"], "accession": acc,
                         "length_bp": len(region), "subtype": r["subtype"], "strain": r["strain"],
                         "eae_length_bp": len(seq), "annotated_product": product})
            print(f"{r['subtype']}\t{acc}\t{r['strain']}\teae {len(seq)} bp\t"
                  f"variable region {len(region)} bp\tRefSeq: {product or 'no product string'}")
    write_tsv(out_meta, meta,
              QUERY_META_COLS + ["subtype", "strain", "eae_length_bp", "annotated_product"])


def cmd_site_queries(gff_gz, genomic_gz, sites, flank_bp, out_fasta, out_meta):
    """Each insertion-site tRNA locus with `flank_bp` of sequence on either side."""
    flank_bp = int(flank_bp)
    wanted = [s for s in sites.split(",") if s]
    contigs = {h.split()[0]: s for h, s in iter_fasta(genomic_gz)}
    found, meta = {}, []
    with gzip.open(gff_gz, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            m = re.search(r"(?:^|;)gene=([^;]+)", f[8])
            if m and m.group(1) in wanted and m.group(1) not in found:
                found[m.group(1)] = (f[0], int(f[3]), int(f[4]), f[6])
    missing = [s for s in wanted if s not in found]
    if missing:
        raise SystemExit(f"insertion-site loci not in the GFF: {', '.join(missing)}")
    with open(out_fasta, "w") as out:
        for site in wanted:
            contig, start, end, strand = found[site]
            seq = contigs[contig]
            lo, hi = max(0, start - 1 - flank_bp), min(len(seq), end + flank_bp)
            region = seq[lo:hi]
            if strand == "-":
                region = revcomp(region)
            out.write(f">site|{site}\n{region}\n")
            meta.append({"query_id": f"site|{site}", "gene": site, "gene_group": "lee_site",
                         "source": "site_reference", "db_symbol": site, "accession": contig,
                         "length_bp": len(region), "locus_start": start, "locus_end": end,
                         "strand": strand, "flank_bp": flank_bp})
            print(f"{site}\t{contig}:{start}-{end}({strand})\t{len(region)} bp with {flank_bp} bp flanks")
    write_tsv(out_meta, meta, QUERY_META_COLS + ["locus_start", "locus_end", "strand", "flank_bp"])


# ---------------------------------------------------------------- blastn

def blast_pairs(queries, genome_fasta, blastn, makeblastdb, threads, settings, work, key):
    """Per query and contig: merged query coverage, length-weighted identity, summed bitscore and the
    subject span of the best high-scoring pair."""
    db = work / key
    subprocess.run([makeblastdb, "-in", genome_fasta, "-dbtype", "nucl", "-out", str(db)],
                   check=True, stdout=subprocess.DEVNULL)
    hits = work / f"{key}.tsv"
    subprocess.run(
        [blastn, "-task", settings["blast_task"], "-query", queries, "-db", str(db), "-outfmt",
         "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
         "-evalue", str(settings["evalue"]), "-perc_identity", str(settings["blast_min_identity"]),
         "-max_target_seqs", str(settings["max_target_seqs"]), "-num_threads", str(threads),
         "-out", str(hits)], check=True)
    per_pair = collections.defaultdict(
        lambda: {"intervals": [], "ident_bp": 0.0, "aln": 0, "bits": 0.0, "best_bits": -1.0,
                 "sstart": 0, "send": 0})
    with open(hits) as handle:
        for line in handle:
            q, sub, pident, length, qs, qe, ss, se, _ev, bits = line.rstrip("\n").split("\t")
            rec = per_pair[(q, sub)]
            qs, qe = int(qs), int(qe)
            rec["intervals"].append((qs, qe) if qs <= qe else (qe, qs))
            rec["ident_bp"] += float(pident) * int(length)
            rec["aln"] += int(length)
            rec["bits"] += float(bits)
            if float(bits) > rec["best_bits"]:
                rec["best_bits"] = float(bits)
                rec["sstart"], rec["send"] = int(ss), int(se)
    for key_pair, rec in per_pair.items():
        rec["coverage_bp"] = merged_length(rec["intervals"])
        rec["identity"] = rec["ident_bp"] / rec["aln"] if rec["aln"] else 0.0
    db_files = list(work.glob(f"{key}.n*"))
    for f in db_files:
        f.unlink()
    hits.unlink()
    return per_pair


def cmd_blast(queries, query_meta, genomes_tsv, blastn, makeblastdb, threads, settings, mode, tmp, out_tsv):
    s = json.loads(settings)
    qmeta = {r["query_id"]: r for r in read_tsv(query_meta)}
    gene_order = []
    for r in qmeta.values():
        if (r["gene"], r["gene_group"]) not in gene_order:
            gene_order.append((r["gene"], r["gene_group"]))
    work = pathlib.Path(tmp)
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    for g in read_tsv(genomes_tsv):
        key = g["genome_id"]
        per_pair = blast_pairs(queries, g["fasta"], blastn, makeblastdb, threads, s, work, key)
        if mode in ("markers", "intimin"):
            rows += reduce_best(key, per_pair, qmeta, gene_order, s, mode)
        else:  # serotype and site keep every query that passes, not one row per gene
            rows += reduce_all(key, per_pair, qmeta, s)
        print(f"{key}\t{len([r for r in rows if r['genome_id'] == key])} rows")
    cols = HIT_COLS if mode in ("markers", "intimin") else HIT_COLS
    write_tsv(out_tsv, rows, cols)
    print("rows:", len(rows))


def reduce_best(key, per_pair, qmeta, gene_order, s, mode):
    """One row per gene row: the query with the largest identity x coverage product, so a full-length match
    of a divergent allele beats a short match of a close one."""
    best, members = {}, collections.defaultdict(set)
    for (q, sub), rec in per_pair.items():
        meta = qmeta[q]
        qlen = int(meta["length_bp"])
        cov = min(rec["coverage_bp"] / qlen, 1.0)
        score = rec["identity"] / 100.0 * cov
        gene = meta["gene"]
        if rec["identity"] >= s["min_identity"] and cov >= s["min_coverage"]:
            members[gene].add(meta["db_symbol"])
        if gene not in best or score > best[gene]["score"]:
            best[gene] = {"score": score, "query": q, "contig": sub, "identity": rec["identity"],
                          "coverage": cov, "aligned_bp": rec["aln"], "bitscore": rec["bits"],
                          "sstart": rec["sstart"], "send": rec["send"]}
    rows = []
    for gene, group in gene_order:
        n_queries = sum(1 for r in qmeta.values() if r["gene"] == gene)
        b = best.get(gene)
        if b is None:
            rows.append({"genome_id": key, "gene": gene, "gene_group": group, "present": "no",
                         "queries_searched": n_queries, "members_present": ""})
            continue
        meta = qmeta[b["query"]]
        present = ("yes" if b["identity"] >= s["min_identity"] and b["coverage"] >= s["min_coverage"]
                   else "partial")
        rows.append({"genome_id": key, "gene": gene, "gene_group": group, "present": present,
                     "identity": round(b["identity"], 2), "coverage": round(b["coverage"], 3),
                     "db_symbol": meta["db_symbol"], "accession": meta["accession"],
                     "query_id": b["query"], "query_length_bp": meta["length_bp"], "contig": b["contig"],
                     "contig_start": min(b["sstart"], b["send"]), "contig_end": max(b["sstart"], b["send"]),
                     "aligned_bp": b["aligned_bp"], "bitscore": round(b["bitscore"], 1),
                     "members_present": ";".join(sorted(members.get(gene, ()))),
                     "queries_searched": n_queries})
    return rows


def reduce_all(key, per_pair, qmeta, s):
    """Every query x contig pair that clears the thresholds, best pair per query kept."""
    best = {}
    for (q, sub), rec in per_pair.items():
        meta = qmeta[q]
        cov = min(rec["coverage_bp"] / int(meta["length_bp"]), 1.0)
        if rec["identity"] < s["min_identity"] or cov < s["min_coverage"]:
            continue
        score = rec["identity"] / 100.0 * cov
        if q not in best or score > best[q]["score"]:
            best[q] = {"score": score, "contig": sub, "identity": rec["identity"], "coverage": cov,
                       "aligned_bp": rec["aln"], "bitscore": rec["bits"],
                       "sstart": rec["sstart"], "send": rec["send"]}
    rows = []
    for q, b in best.items():
        meta = qmeta[q]
        rows.append({"genome_id": key, "gene": meta["gene"], "gene_group": meta["gene_group"],
                     "present": "yes", "identity": round(b["identity"], 2),
                     "coverage": round(b["coverage"], 3), "db_symbol": meta["db_symbol"],
                     "accession": meta["accession"], "query_id": q,
                     "query_length_bp": meta["length_bp"], "contig": b["contig"],
                     "contig_start": min(b["sstart"], b["send"]),
                     "contig_end": max(b["sstart"], b["send"]), "aligned_bp": b["aligned_bp"],
                     "bitscore": round(b["bitscore"], 1), "members_present": "", "queries_searched": 1})
    return rows


# ---------------------------------------------------------------- serotype

ANTIGEN = re.compile(r"^(wzx|wzy|wzm|wzt|fliC|flkA|fllA|flmA|flnA)-([OH]\d+)", re.IGNORECASE)


def cmd_serotype(hits_tsv, genomes_tsv, settings, out_tsv):
    """The O and H antigen call per genome from the EcOH hits: the antigen whose best locus hit scores
    highest, with every antigen that clears the thresholds kept beside it."""
    s = json.loads(settings)
    per_genome = collections.defaultdict(lambda: {"O": collections.defaultdict(list),
                                                  "H": collections.defaultdict(list)})
    for r in read_tsv(hits_tsv):
        m = ANTIGEN.match(r["db_symbol"])
        if not m:
            continue
        locus, antigen = m.group(1), m.group(2).upper()
        score = float(r["identity"]) / 100.0 * float(r["coverage"])
        per_genome[r["genome_id"]][antigen[0]][antigen].append((score, locus, float(r["identity"]),
                                                                float(r["coverage"])))
    rows = []
    for g in read_tsv(genomes_tsv):
        rec = per_genome.get(g["genome_id"], {"O": {}, "H": {}})
        row = {"genome_id": g["genome_id"], "kind": g["kind"], "label": g["label"],
               "serotype_published": g["serotype_published"]}
        for group in ("O", "H"):
            ranked = sorted(((max(v)[0], k, v) for k, v in rec.get(group, {}).items()), reverse=True)
            if not ranked:
                row[f"{group}_antigen"] = "-"
                row[f"{group}_identity"] = ""
                row[f"{group}_loci"] = ""
                row[f"{group}_other"] = ""
                continue
            top_score, antigen, obs = ranked[0]
            row[f"{group}_antigen"] = antigen
            row[f"{group}_identity"] = round(max(o[2] for o in obs), 2)
            row[f"{group}_loci"] = ";".join(sorted({o[1] for o in obs}))
            row[f"{group}_other"] = ";".join(f"{a}({sc:.2f})" for sc, a, _o in ranked[1:4])
        row["serotype_called"] = f"{row['O_antigen']}:{row['H_antigen']}"
        published = (g["serotype_published"] or "na").strip()
        row["serotype_agrees"] = "na"
        if published not in ("", "na"):
            parts = published.split(":")
            o_ok = parts[0] == row["O_antigen"] or parts[0] in ("OR", "ONT")
            h_ok = any(p == row["H_antigen"] for p in parts[1:]) or published.endswith("H-")
            row["serotype_agrees"] = "yes" if o_ok and h_ok else ("partial" if o_ok or h_ok else "no")
        rows.append(row)
    cols = ["genome_id", "kind", "label", "serotype_called", "serotype_published", "serotype_agrees",
            "O_antigen", "O_identity", "O_loci", "O_other", "H_antigen", "H_identity", "H_loci", "H_other"]
    write_tsv(out_tsv, rows, cols)
    for r in rows:
        print(f"{r['genome_id']}\t{r['serotype_called']}\t(published {r['serotype_published']}, "
              f"{r['serotype_agrees']})")


# ---------------------------------------------------------------- intimin and the LEE insertion site

def cmd_intimin(hits_tsv, intimin_meta, genomes_tsv, settings, out_tsv):
    s = json.loads(settings)
    best = {}
    for r in read_tsv(hits_tsv):
        if not r["identity"]:
            continue
        score = float(r["identity"]) / 100.0 * float(r["coverage"])
        cur = best.get(r["genome_id"])
        if cur is None or score > cur["score"]:
            best[r["genome_id"]] = {"score": score, **r}
    subtype_of = {m["query_id"]: m for m in read_tsv(intimin_meta)}
    rows = []
    for g in read_tsv(genomes_tsv):
        b = best.get(g["genome_id"])
        row = {"genome_id": g["genome_id"], "kind": g["kind"], "label": g["label"]}
        if b is None or b["present"] == "no":
            row.update({"intimin_subtype": "no eae", "nearest_subtype": "", "identity": "",
                        "coverage": "", "reference": "", "reference_annotation": "", "contig": ""})
            rows.append(row)
            continue
        meta = subtype_of[b["query_id"]]
        ident, cov = float(b["identity"]), float(b["coverage"])
        confident = ident >= s["intimin_min_identity"] and cov >= s["intimin_min_coverage"]
        row.update({"intimin_subtype": meta["subtype"] if confident else "untyped",
                    "nearest_subtype": meta["subtype"], "identity": round(ident, 2),
                    "coverage": round(cov, 3), "reference": f"{meta['strain']} ({meta['accession']})",
                    "reference_annotation": meta.get("annotated_product", ""),
                    "contig": b["contig"]})
        rows.append(row)
    write_tsv(out_tsv, rows, ["genome_id", "kind", "label", "intimin_subtype", "nearest_subtype",
                              "identity", "coverage", "reference", "reference_annotation", "contig"])
    for r in rows:
        print(f"{r['genome_id']}\t{r['intimin_subtype']}\t(nearest {r['nearest_subtype']} "
              f"{r['identity']})")


def cmd_lee_site(marker_hits, site_hits, gene_tables, settings, out_tsv):
    """Where the LEE sits: the contig that carries the LEE genes, the insertion-site tRNA locus found on
    that contig and the distance from the LEE span to it."""
    s = json.loads(settings)
    lee_genes = {r["gene"] for r in gene_table_rows(gene_tables) if r["gene_group"] == "LEE"}
    spans = collections.defaultdict(lambda: collections.defaultdict(list))
    present = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in read_tsv(marker_hits):
        if r["gene"] not in lee_genes or r["present"] != "yes" or not r["contig"]:
            continue
        spans[r["genome_id"]][r["contig"]].append((int(r["contig_start"]), int(r["contig_end"])))
        present[r["genome_id"]][r["contig"]].add(r["gene"])
    sites = collections.defaultdict(list)
    for r in read_tsv(site_hits):
        sites[r["genome_id"]].append(r)
    rows = []
    for genome_id, contigs in sorted(spans.items()):
        contig, hits = max(contigs.items(), key=lambda kv: len(present[genome_id][kv[0]]))
        lo = min(a for a, _b in hits)
        hi = max(b for _a, b in hits)
        row = {"genome_id": genome_id, "lee_contig": contig, "lee_genes_on_contig":
               len(present[genome_id][contig]), "lee_genes_total":
               sum(len(v) for v in present[genome_id].values()),
               "lee_contigs": len(contigs), "lee_start": lo, "lee_end": hi, "lee_span_bp": hi - lo + 1}
        on_contig = [h for h in sites[genome_id] if h["contig"] == contig]
        if not on_contig:
            row.update({"insertion_site": "not resolved", "site_distance_bp": "",
                        "site_identity": "", "site_coverage": "",
                        "note": "no insertion-site locus on the LEE contig of this assembly"})
        else:
            def distance(h):
                a, b = int(h["contig_start"]), int(h["contig_end"])
                return 0 if a <= hi and b >= lo else min(abs(a - hi), abs(lo - b))
            nearest = min(on_contig, key=distance)
            d = distance(nearest)
            row.update({"insertion_site": nearest["gene"], "site_distance_bp": d,
                        "site_identity": nearest["identity"], "site_coverage": nearest["coverage"],
                        "note": ("site locus adjacent to the LEE" if d <= s["lee_site_max_distance_bp"]
                                 else "nearest site locus on the contig, beyond the adjacency distance")})
        row["sites_elsewhere"] = ";".join(sorted({h["gene"] for h in sites[genome_id]
                                                  if h["contig"] != contig}))
        rows.append(row)
    cols = ["genome_id", "insertion_site", "site_distance_bp", "site_identity", "site_coverage",
            "lee_contig", "lee_genes_on_contig", "lee_genes_total", "lee_contigs", "lee_start", "lee_end",
            "lee_span_bp", "sites_elsewhere", "note"]
    write_tsv(out_tsv, rows, cols)
    for r in rows:
        print(f"{r['genome_id']}\t{r['insertion_site']}\t{r['site_distance_bp']} bp\t"
              f"{r['lee_genes_on_contig']} LEE genes on {r['lee_contig']}")


# ---------------------------------------------------------------- core-gene tree

def cmd_proteins(genomes_tsv, out_dir, threads, out_tsv):
    """pyrodigal single-genome gene calling, one protein FASTA per genome, ids `<genome_id>|<n>`."""
    import pyrodigal

    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for g in read_tsv(genomes_tsv):
        dest = out / f"{g['genome_id']}.faa"
        contigs = [s for _h, s in iter_fasta(g["fasta"])]
        finder = pyrodigal.GeneFinder()
        finder.train(*contigs, translation_table=11)
        n = 0
        with open(dest, "w") as handle:
            for i, seq in enumerate(contigs, start=1):
                for gene in finder.find_genes(seq):
                    n += 1
                    handle.write(f">{g['genome_id']}|{n} contig_{i} {gene.begin}..{gene.end}\n"
                                 f"{gene.translate().rstrip('*')}\n")
        rows.append({"genome_id": g["genome_id"], "kind": g["kind"], "proteins": n,
                     "contigs": len(contigs), "faa": str(dest),
                     "bp": sum(len(s) for s in contigs)})
        print(f"{g['genome_id']}\t{n} proteins\t{len(contigs)} contigs")
    write_tsv(out_tsv, rows, ["genome_id", "kind", "contigs", "bp", "proteins", "faa"])
    print("pyrodigal", pyrodigal.__version__, "genomes:", len(rows))


def cmd_core(genomes_tsv, blast_dir, proteins_dir, settings, genes_dir, core_tsv, occupancy_tsv):
    """Single-copy core genes against the seed proteome.

    A seed gene counts for a genome when exactly one of that genome's proteins has it as its best DIAMOND
    hit above the identity and coverage floor; a seed gene that two or more proteins claim is a paralogue
    family in that genome and is dropped there rather than guessed at.
    """
    s = json.loads(settings)
    genomes = read_tsv(genomes_tsv)
    claims = collections.defaultdict(lambda: collections.defaultdict(list))
    for g in genomes:
        path = pathlib.Path(blast_dir) / f"{g['genome_id']}.tsv"
        best = {}
        for line in open(path):
            q, sub, pident, _length, qlen, slen, _qs, _qe, _ev, bits = line.rstrip("\n").split("\t")
            cov = min(int(_length) / int(qlen), int(_length) / int(slen))
            if float(pident) < s["ortholog_min_identity"] or cov < s["ortholog_min_coverage"]:
                continue
            if q not in best or float(bits) > best[q][1]:
                best[q] = (sub, float(bits), float(pident))
        for q, (seed, _bits, pident) in best.items():
            claims[seed][g["genome_id"]].append((q, pident))
    n_genomes = len(genomes)
    occupancy, core = [], []
    for seed, per_genome in claims.items():
        single = {gid: v[0] for gid, v in per_genome.items() if len(v) == 1}
        occ = len(single) / n_genomes
        mean_id = (sum(v[0][1] for v in per_genome.values() if len(v) == 1) / len(single)
                   if single else 0.0)
        occupancy.append({"seed_gene": seed, "genomes_single_copy": len(single),
                          "genomes_any": len(per_genome), "occupancy": round(occ, 4),
                          "mean_identity": round(mean_id, 2),
                          "core": "yes" if occ >= s["core_min_occupancy"] else "no"})
        if occ >= s["core_min_occupancy"]:
            core.append((occ, mean_id, seed, single))
    core.sort(key=lambda c: (-c[0], -c[1], c[2]))
    core = core[: s["max_core_genes"]]
    if len(core) < s["min_core_genes"]:
        raise SystemExit(f"only {len(core)} core genes at occupancy {s['core_min_occupancy']}, "
                         f"min_core_genes is {s['min_core_genes']}")
    proteins = {}
    for g in genomes:
        for header, seq in iter_fasta(pathlib.Path(proteins_dir) / f"{g['genome_id']}.faa"):
            proteins[header.split()[0]] = seq
    out = pathlib.Path(genes_dir)
    out.mkdir(parents=True, exist_ok=True)
    for f in out.glob("*.faa"):
        f.unlink()
    rows = []
    for occ, mean_id, seed, single in core:
        safe = re.sub(r"[^A-Za-z0-9._-]", "_", seed)
        with open(out / f"{safe}.faa", "w") as handle:
            for gid, (pid, _ident) in sorted(single.items()):
                handle.write(f">{gid}\n{proteins[pid]}\n")
        rows.append({"seed_gene": seed, "file": f"{safe}.faa", "taxa": len(single),
                     "occupancy": round(occ, 4), "mean_identity": round(mean_id, 2)})
    write_tsv(core_tsv, rows, ["seed_gene", "file", "taxa", "occupancy", "mean_identity"])
    write_tsv(occupancy_tsv, sorted(occupancy, key=lambda r: -r["occupancy"]),
              ["seed_gene", "genomes_single_copy", "genomes_any", "occupancy", "mean_identity", "core"])
    print(f"seed genes seen: {len(occupancy)}; core genes written: {len(rows)}; genomes: {n_genomes}")


def cmd_supermatrix(alignments_dir, genomes_tsv, core_tsv, out_fasta, out_partitions, out_taxa):
    """Concatenate the per-gene alignments; a genome missing a gene gets gaps for that partition."""
    genomes = [g["genome_id"] for g in read_tsv(genomes_tsv)]
    blocks, partitions, offset = {g: [] for g in genomes}, [], 0
    kept = 0
    for r in read_tsv(core_tsv):
        path = pathlib.Path(alignments_dir) / r["file"].replace(".faa", ".aln.faa")
        if not path.is_file():
            continue
        seqs = {h.split()[0]: s for h, s in iter_fasta(path)}
        width = len(next(iter(seqs.values())))
        if any(len(s) != width for s in seqs.values()):
            raise SystemExit(f"{path}: the aligned sequences are not the same length")
        for g in genomes:
            blocks[g].append(seqs.get(g, "-" * width))
        partitions.append(f"AA, {r['seed_gene'].replace(',', '_')} = {offset + 1}-{offset + width}")
        offset += width
        kept += 1
    with open(out_fasta, "w") as handle:
        for g in genomes:
            handle.write(f">{g}\n{''.join(blocks[g])}\n")
    pathlib.Path(out_partitions).write_text("\n".join(partitions) + "\n")
    taxa = []
    for g in read_tsv(genomes_tsv):
        seq = "".join(blocks[g["genome_id"]])
        taxa.append({**g, "alignment_columns": len(seq),
                     "ungapped_columns": sum(1 for c in seq if c != "-"),
                     "gap_fraction": round(sum(1 for c in seq if c == "-") / len(seq), 4) if seq else ""})
    write_tsv(out_taxa, taxa, GENOME_COLS + ["alignment_columns", "ungapped_columns", "gap_fraction"])
    print(f"partitions: {kept}; columns: {offset}; taxa: {len(genomes)}")


# ---------------------------------------------------------------- the comparison table

def read_skani(path):
    """skani dist columns: Ref_file Query_file ANI Align_fraction_query Align_fraction_ref ..."""
    rows = []
    for r in read_tsv(path):
        rows.append({"query": r["Query_file"], "ref": r["Ref_file"],
                     "ani": float(r["ANI"]), "af_query": float(r["Align_fraction_query"]),
                     "af_ref": float(r["Align_fraction_ref"])})
    return rows


def cmd_ani(skani_tsv, genomes_tsv, bins_list, ref_meta, out_tsv, out_matrix):
    """One row per bin and panel genome, and the same numbers as a wide matrix."""
    bins = [bin_key(l.strip()) for l in open(bins_list) if l.strip()]
    refs = {r["refseq_accession"]: r for r in read_tsv(ref_meta)}
    panel = [r["refseq_accession"] for r in read_tsv(ref_meta)]

    def key_of(path):
        """skani echoes the paths it was given: a bin FASTA keys on <run>__<bin>, a panel genome on its
        accession, which is the file stem."""
        if path.endswith(".fa"):
            return bin_key(path)
        name = pathlib.Path(path).name
        return name[:-4] if name.endswith(".fna") else name

    pairs = {}
    for r in read_skani(skani_tsv):
        q = key_of(r["query"])
        s = key_of(r["ref"])
        pairs[(q, s)] = r
    rows = []
    for b in bins:
        for acc in panel:
            r = pairs.get((b, acc))
            meta = refs[acc]
            strain = "" if meta["strain"] in ("", "na") else f" {meta['strain']}"
            rows.append({"bin_id": b, "refseq_accession": acc,
                         "organism": f"{meta['species']}{strain}", "panel_group": meta["panel_group"],
                         "pathotype": meta["pathotype"],
                         "ani": round(r["ani"], 3) if r else "",
                         "af_bin": round(r["af_query"], 2) if r else "",
                         "af_reference": round(r["af_ref"], 2) if r else "",
                         "note": "" if r else "below the skani alignment-fraction screen"})
    rows.sort(key=lambda r: (r["bin_id"], -(r["ani"] if r["ani"] != "" else 0)))
    write_tsv(out_tsv, rows, ["bin_id", "refseq_accession", "organism", "panel_group", "pathotype",
                              "ani", "af_bin", "af_reference", "note"])
    with open(out_matrix, "w") as handle:
        handle.write("refseq_accession\torganism\t" + "\t".join(bins) + "\n")
        for acc in panel:
            meta = refs[acc]
            strain = "" if meta["strain"] in ("", "na") else f" {meta['strain']}"
            cells = []
            for b in bins:
                r = pairs.get((b, acc))
                cells.append(f"{r['ani']:.2f}" if r else "")
            handle.write(f"{acc}\t{meta['species']}{strain}\t" + "\t".join(cells) + "\n")
    for b in bins:
        top = [r for r in rows if r["bin_id"] == b and r["ani"] != ""][:3]
        print(f"{b}\t" + "; ".join(f"{t['organism']} {t['ani']}" for t in top))


def tree_neighbours(treefile, focus):
    """The tips nearest each focus tip: the smallest clade that holds the focus tip and at least one
    other tip.

    The Newick string is walked directly. A label straight after a closing bracket is the internal node's
    own label - FastTree writes its support values there - so it is read and dropped rather than taken for
    a tip.
    """
    text = pathlib.Path(treefile).read_text().strip()
    stack, out, i, after_close = [[]], {}, 0, False
    while i < len(text):
        c = text[i]
        if c == "(":
            stack.append([])
            after_close = False
            i += 1
        elif c == ")":
            clade = stack.pop()
            for f in focus:
                if f in clade and f not in out and len(clade) > 1:
                    out[f] = [t for t in clade if t != f]
            if not stack:
                raise SystemExit(f"{treefile}: unbalanced brackets")
            stack[-1].extend(clade)
            after_close = True
            i += 1
        elif c in ",;":
            after_close = False
            i += 1
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < len(text) and text[j] not in "(),;":
                j += 1
            token = text[i:j].strip()
            name = token.split(":")[0].strip().strip("'\"")
            if name and not after_close:
                stack[-1].append(name)
            after_close = False
            i = j
    return out


def cmd_table(genomes_tsv, markers_tsv, serotype_tsv, intimin_tsv, lee_site_tsv, ani_tsv, treefile,
              taxa_tsv, gene_tables, settings, out_tsv, long_tsv):
    s = json.loads(settings)
    genomes = read_tsv(genomes_tsv)
    gene_rows = gene_table_rows(gene_tables)
    groups = collections.OrderedDict()
    for r in gene_rows:
        groups.setdefault(r["gene_group"], []).append(r["gene"])
    markers = collections.defaultdict(dict)
    for r in read_tsv(markers_tsv):
        markers[r["genome_id"]][r["gene"]] = r
    sero = {r["genome_id"]: r for r in read_tsv(serotype_tsv)}
    intimin = {r["genome_id"]: r for r in read_tsv(intimin_tsv)}
    lee = {r["genome_id"]: r for r in read_tsv(lee_site_tsv)}
    taxa = {r["genome_id"]: r for r in read_tsv(taxa_tsv)}
    ani_top = collections.defaultdict(list)
    for r in read_tsv(ani_tsv):
        if r["ani"]:
            ani_top[r["bin_id"]].append(r)
    for v in ani_top.values():
        v.sort(key=lambda r: -float(r["ani"]))
    bins = [g["genome_id"] for g in genomes if g["kind"] == "bin"]
    neighbours = tree_neighbours(treefile, bins) if pathlib.Path(treefile).is_file() else {}

    out, long_rows = [], []
    for g in genomes:
        gid = g["genome_id"]
        row = {k: g[k] for k in GENOME_COLS if k != "fasta"}
        t = taxa.get(gid, {})
        row["tree_alignment_columns"] = t.get("alignment_columns", "")
        row["tree_gap_fraction"] = t.get("gap_fraction", "")
        nb = neighbours.get(gid, [])
        row["tree_nearest_tips"] = ";".join(nb[: s["report_top_n"]])
        row["tree_nearest_clade_size"] = len(nb) if nb else ""
        for i, r in enumerate(ani_top.get(gid, [])[: s["report_top_n"]], start=1):
            row[f"ani_hit{i}"] = f"{r['organism']} ({r['refseq_accession']})"
            row[f"ani_hit{i}_value"] = r["ani"]
            row[f"ani_hit{i}_pathotype"] = r["pathotype"]
        sr = sero.get(gid, {})
        row["serotype_called"] = sr.get("serotype_called", "")
        row["serotype_agrees"] = sr.get("serotype_agrees", "")
        row["O_antigen_identity"] = sr.get("O_identity", "")
        row["H_antigen_identity"] = sr.get("H_identity", "")
        it = intimin.get(gid, {})
        row["intimin_subtype"] = it.get("intimin_subtype", "")
        row["intimin_nearest_subtype"] = it.get("nearest_subtype", "")
        row["intimin_identity"] = it.get("identity", "")
        ls = lee.get(gid, {})
        row["lee_insertion_site"] = ls.get("insertion_site", "no LEE")
        row["lee_site_distance_bp"] = ls.get("site_distance_bp", "")
        row["lee_contig"] = ls.get("lee_contig", "")
        row["lee_genes_on_contig"] = ls.get("lee_genes_on_contig", "")
        for group, genes in groups.items():
            present = [gene for gene in genes
                       if markers.get(gid, {}).get(gene, {}).get("present") == "yes"]
            row[f"{group}_present"] = len(present)
            row[f"{group}_tested"] = len(genes)
            row[f"{group}_genes"] = ";".join(present)
        for gene_row in gene_rows:
            gene = gene_row["gene"]
            h = markers.get(gid, {}).get(gene, {})
            row[gene] = h.get("present", "no")
            row[f"{gene}_identity"] = h.get("identity", "")
            row[f"{gene}_coverage"] = h.get("coverage", "")
            long_rows.append({"genome_id": gid, "kind": g["kind"], "label": g["label"],
                              "panel_group": g["panel_group"], "pathotype": g["pathotype"],
                              "gene": gene, "gene_group": gene_row["gene_group"],
                              "present": h.get("present", "no"), "identity": h.get("identity", ""),
                              "coverage": h.get("coverage", ""), "db_symbol": h.get("db_symbol", ""),
                              "accession": h.get("accession", ""), "contig": h.get("contig", ""),
                              "members_present": h.get("members_present", ""),
                              "note": gene_row["note"]})
        out.append(row)

    cols = [c for c in GENOME_COLS if c != "fasta"]
    for i in range(1, s["report_top_n"] + 1):
        cols += [f"ani_hit{i}", f"ani_hit{i}_value", f"ani_hit{i}_pathotype"]
    cols += ["tree_nearest_tips", "tree_nearest_clade_size", "tree_alignment_columns",
             "tree_gap_fraction", "serotype_called", "serotype_agrees", "O_antigen_identity",
             "H_antigen_identity", "intimin_subtype", "intimin_nearest_subtype", "intimin_identity",
             "lee_insertion_site", "lee_site_distance_bp", "lee_contig", "lee_genes_on_contig"]
    for group in groups:
        cols += [f"{group}_present", f"{group}_tested", f"{group}_genes"]
    for gene_row in gene_rows:
        cols += [gene_row["gene"], f"{gene_row['gene']}_identity", f"{gene_row['gene']}_coverage"]
    write_tsv(out_tsv, out, cols)
    write_tsv(long_tsv, long_rows,
              ["genome_id", "kind", "label", "panel_group", "pathotype", "gene", "gene_group", "present",
               "identity", "coverage", "db_symbol", "accession", "contig", "members_present", "note"])
    print("genomes:", len(out))
    for r in out:
        if r["kind"] != "bin":
            continue
        print(f"{r['genome_id']}\t{r.get('ani_hit1', '')} {r.get('ani_hit1_value', '')}\t"
              f"{r['serotype_called']}\tintimin {r['intimin_subtype']}\t"
              f"LEE at {r['lee_insertion_site']}\t"
              + " ".join(f"{g}:{r[f'{g}_present']}/{r[f'{g}_tested']}" for g in groups))


def cmd_figure(table_tsv, ani_tsv, long_tsv, settings, out_png, out_pdf):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap

    s = json.loads(settings)
    rows = read_tsv(table_tsv)
    bins = [r for r in rows if r["kind"] == "bin"]
    long_rows = read_tsv(long_tsv)
    groups = []
    for r in long_rows:
        if r["gene_group"] not in groups and r["gene_group"] in s["figure"]["gene_groups"]:
            groups.append(r["gene_group"])
    genes = [g for grp in groups
             for g in dict.fromkeys(r["gene"] for r in long_rows if r["gene_group"] == grp)]
    call = {(r["genome_id"], r["gene"]): r["present"] for r in long_rows}
    order = {"no": 0, "partial": 1, "yes": 2}

    # Panel A: ANI of every bin against every panel genome, bins as rows.
    ani = collections.defaultdict(dict)
    for r in read_tsv(ani_tsv):
        if r["ani"]:
            ani[r["bin_id"]][r["refseq_accession"]] = float(r["ani"])
    panel = list(dict.fromkeys(r["refseq_accession"] for r in read_tsv(ani_tsv)))
    labels = {r["refseq_accession"]: r["organism"] for r in read_tsv(ani_tsv)}
    bin_ids = [b["genome_id"] for b in bins]

    fig, axes = plt.subplots(2, 1, figsize=(s["figure"]["width_mm"] / 25.4,
                                            s["figure"]["height_mm"] / 25.4),
                             gridspec_kw={"height_ratios": [2.0, 1.0]})
    ax = axes[0]
    grid = [[ani[b].get(a, math.nan) for b in bin_ids] for a in panel]
    im = ax.imshow(grid, aspect="auto", cmap="viridis", vmin=s["figure"]["ani_vmin"], vmax=100)
    ax.set_yticks(range(len(panel)))
    ax.set_yticklabels([f"{labels[a]}" for a in panel], fontsize=3.4)
    ax.set_xticks(range(len(bin_ids)))
    ax.set_xticklabels(bin_ids, fontsize=4, rotation=90)
    ax.set_title("ANI of each bin against the reference panel (skani)", fontsize=6)
    cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cb.ax.tick_params(labelsize=4)
    cb.set_label("ANI (%)", fontsize=5)

    ax = axes[1]
    grid = [[order[call.get((b, g), "no")] for g in genes] for b in bin_ids]
    ax.imshow(grid, aspect="auto", cmap=ListedColormap(["#f0f0f0", "#fdbb84", "#2b8cbe"]),
              vmin=0, vmax=2)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, fontsize=4, rotation=90)
    ax.set_yticks(range(len(bin_ids)))
    ax.set_yticklabels(bin_ids, fontsize=4)
    ax.set_title("Marker genes in the bins (blue present, orange partial, grey absent)", fontsize=6)
    edge = 0
    for grp in groups:
        edge += sum(1 for g in genes if any(r["gene"] == g and r["gene_group"] == grp
                                            for r in long_rows))
        ax.axvline(edge - 0.5, color="black", linewidth=0.6)
    fig.tight_layout()
    fig.savefig(out_png, dpi=s["figure"]["dpi"])
    fig.savefig(out_pdf)
    print(f"figure: {len(bin_ids)} bins x {len(panel)} panel genomes, {len(genes)} marker genes")


def main():
    cmd, args = sys.argv[1], sys.argv[2:]
    {"refs": cmd_refs, "genomes": cmd_genomes, "queries": cmd_queries,
     "intimin_queries": cmd_intimin_queries, "site_queries": cmd_site_queries, "blast": cmd_blast,
     "serotype": cmd_serotype, "intimin": cmd_intimin, "lee_site": cmd_lee_site,
     "proteins": cmd_proteins, "core": cmd_core, "supermatrix": cmd_supermatrix, "ani": cmd_ani,
     "table": cmd_table, "figure": cmd_figure}[cmd](*args)


if __name__ == "__main__":
    main()
