"""Escherichia genome check: the Escherichia bins of the analysis set against RefSeq references, the
seven-gene MLST scheme, the phylogroup and a fixed virulence/colonisation gene panel.

Subcommands (one per rule in workflow/rules/escherichia_check.smk):

  bins    <funcgen_bins.tsv> <bins.tsv> <bin_dir> '<settings json>' <bins.list> <selected.tsv>
          Analysis-set bins whose GTDB genus (alphabet suffix stripped) is in `genera`.
  refs    <references.tsv> <cache_dir> <out_dir> <ref_meta.tsv>
          The reference genomes of config/escherichia_references.tsv, md5-checked against the NCBI
          md5checksums.txt of the assembly; written gunzipped for skani.
  queries <genes.tsv> <db1>[,<db2>...] <queries.fna> <query_meta.tsv>
          The panel query sequences pulled out of the abricate nucleotide databases by gene symbol.
  genes   <queries.fna> <query_meta.tsv> <bins.list> <blastn> <makeblastdb> <threads> '<settings json>'
          <tmp> <gene_hits.tsv>
          blastn of every query against each bin; best hit per bin and gene row.
  table   <selected.tsv> <skani.tsv> <ref_meta.tsv> <mlst.tsv> <phylogroup.tsv> <gene_hits.tsv>
          <genes.tsv> '<settings json>' <out.tsv> <long.tsv>
"""

import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import shutil
import subprocess
import sys
import urllib.request

REF_META_COLS = ["ref_file", "refseq_accession", "species", "strain", "assembly_name", "assembly_level",
                 "refseq_category", "md5", "note"]
QUERY_META_COLS = ["query_id", "gene", "gene_group", "database", "db_symbol", "length_bp"]
GENE_HIT_COLS = ["bin_id", "gene", "gene_group", "present", "identity", "coverage", "db_symbol", "database",
                 "query_id", "query_length_bp", "contig", "aligned_bp", "bitscore", "queries_searched"]
BIN_COLS = ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin", "quality",
            "checkm2_completeness", "checkm2_contamination", "contigs", "size_bp", "mean_depth",
            "gtdb_genus", "gtdb_species", "gtdb_closest_reference", "gtdb_closest_ani", "gtdb_closest_af",
            "gtdb_classification_method"]
GTDB_SUFFIX = re.compile(r"_[A-Z]+$")


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def strip_suffix(name):
    """GTDB splits genera and species with an alphabet suffix: `Escherichia_C coli` is Escherichia."""
    return GTDB_SUFFIX.sub("", name.strip())


def bin_path(bin_dir, run, name):
    return pathlib.Path(bin_dir) / "runs" / run / "refined_bins" / f"{name}.fa"


def bin_key(path):
    """<run>__<bin> from .../runs/<run>/refined_bins/<bin>.fa"""
    p = pathlib.Path(path)
    return f"{p.parts[-3]}__{p.name[:-3]}"


def cmd_bins(funcgen_tsv, bins_tsv, bin_dir, settings, bins_list, selected_tsv):
    s = json.loads(settings)
    genera = {g.lower() for g in s["genera"]}
    analysis = {f"{r['run_accession']}__{r['bin']}" for r in read_tsv(bins_tsv)}
    keep = []
    for r in read_tsv(funcgen_tsv):
        if r["bin_id"] not in analysis:
            continue
        if strip_suffix(r["gtdb_genus"]).lower() not in genera:
            continue
        r["gtdb_species_plain"] = strip_suffix(r["gtdb_species"])
        keep.append(r)
    keep.sort(key=lambda r: r["bin_id"])
    if s.get("expected_bins") and len(keep) != s["expected_bins"]:
        sys.exit(f"{len(keep)} {sorted(genera)} bins in the analysis set, config expects {s['expected_bins']}")
    with open(bins_list, "w") as handle:
        for r in keep:
            path = bin_path(bin_dir, r["run_accession"], r["bin"])
            if not path.is_file():
                sys.exit(f"missing bin FASTA {path}")
            handle.write(f"{path}\n")
    write_tsv(selected_tsv, keep, list(keep[0].keys()))
    for r in keep:
        print(f"{r['bin_id']}\t{r['host']}\t{r['gtdb_species']}\t{r['checkm2_completeness']}")


def ncbi_assembly_url(acc, assembly_name):
    digits = acc.split("_")[1].split(".")[0]
    stem = f"{acc}_{assembly_name.replace(' ', '_')}"
    return (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
            f"{stem}/"), f"{stem}_genomic.fna.gz"


def cmd_refs(references, cache, out_dir, ref_meta):
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = []
    for r in read_tsv(references):
        base, name = ncbi_assembly_url(r["refseq_accession"], r["assembly_name"])
        dest = out / name
        cached = pathlib.Path(cache) / name if cache else None
        if cached and cached.is_file():
            shutil.copyfile(cached, dest)
            source = str(cached)
        else:
            source = base + name
            urllib.request.urlretrieve(source, dest)
        # The assembly's own md5checksums.txt is the reference value; the digest goes into ref_meta.tsv so a
        # later run can be compared against this one.
        with urllib.request.urlopen(base + "md5checksums.txt", timeout=120) as handle:
            sums = {line.split()[1].split("/")[-1]: line.split()[0]
                    for line in handle.read().decode().splitlines() if line.strip()}
        want = sums.get(name)
        got = md5(dest)
        if want is None:
            sys.exit(f"{name} not in md5checksums.txt of {base}")
        if got != want:
            sys.exit(f"md5 mismatch for {name}: {got} != {want}")
        with gzip.open(dest, "rb") as src, open(out / f"{r['refseq_accession']}.fna", "wb") as dst:
            shutil.copyfileobj(src, dst)
        print(f"{name}\tmd5 ok {got}\t{source}")
        meta.append({**r, "ref_file": name, "md5": got})
    write_tsv(ref_meta, meta, REF_META_COLS)
    print("references:", len(meta))


def iter_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def cmd_queries(genes_tsv, databases, out_fasta, out_meta):
    """abricate headers are `<db>~~~<symbol>~~~<accession>~~~<description>`."""
    gene_rows = read_tsv(genes_tsv)
    patterns = [(r["gene"], r["gene_group"], re.compile(r["match"])) for r in gene_rows]
    meta, seen = [], set()
    with open(out_fasta, "w") as out:
        for spec in databases.split(","):
            db, path = spec.split("=", 1)
            for header, seq in iter_fasta(path):
                parts = header.split("~~~")
                if len(parts) < 3:
                    continue
                symbol, acc = parts[1], parts[2]
                for gene, group, pattern in patterns:
                    if not pattern.match(symbol):
                        continue
                    qid = f"{gene}|{db}|{symbol}|{acc}".replace(" ", "_")
                    if qid in seen:
                        continue
                    seen.add(qid)
                    out.write(f">{qid}\n{seq}\n")
                    meta.append({"query_id": qid, "gene": gene, "gene_group": group, "database": db,
                                 "db_symbol": symbol, "length_bp": len(seq)})
                    break
    write_tsv(out_meta, meta, QUERY_META_COLS)
    per_gene = collections.Counter(m["gene"] for m in meta)
    missing = [r["gene"] for r in gene_rows if not per_gene[r["gene"]]]
    for r in gene_rows:
        print(f"{r['gene']}\t{per_gene[r['gene']]}")
    if missing:
        sys.exit(f"no query sequence for: {', '.join(missing)}")
    print("queries:", len(meta))


def merged_length(intervals):
    total, end_prev = 0, 0
    for start, end in sorted(intervals):
        start = max(start, end_prev + 1)
        if end >= start:
            total += end - start + 1
            end_prev = end
    return total


def cmd_genes(queries, query_meta, bins_list, blastn, makeblastdb, threads, settings, tmp, out_tsv):
    s = json.loads(settings)
    qmeta = {r["query_id"]: r for r in read_tsv(query_meta)}
    genes = []
    for r in qmeta.values():
        if (r["gene"], r["gene_group"]) not in genes:
            genes.append((r["gene"], r["gene_group"]))
    work = pathlib.Path(tmp)
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    for bin_fasta in [line.strip() for line in open(bins_list) if line.strip()]:
        key = bin_key(bin_fasta)
        db = work / key
        subprocess.run([makeblastdb, "-in", bin_fasta, "-dbtype", "nucl", "-out", str(db)],
                       check=True, stdout=subprocess.DEVNULL)
        hits = work / f"{key}.tsv"
        subprocess.run(
            [blastn, "-task", s["blast_task"], "-query", queries, "-db", str(db), "-outfmt",
             "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore",
             "-evalue", str(s["evalue"]), "-perc_identity", str(s["blast_min_identity"]),
             "-max_target_seqs", str(s["max_target_seqs"]), "-num_threads", str(threads),
             "-out", str(hits)], check=True)
        # Per query and contig: merged query coverage, identity weighted by aligned length, summed bitscore.
        per_pair = collections.defaultdict(lambda: {"intervals": [], "ident_bp": 0.0, "aln": 0, "bits": 0.0})
        with open(hits) as handle:
            for line in handle:
                q, sub, pident, length, qs, qe, _ss, _se, _ev, bits = line.rstrip("\n").split("\t")
                rec = per_pair[(q, sub)]
                rec["intervals"].append((int(qs), int(qe)) if int(qs) <= int(qe) else (int(qe), int(qs)))
                rec["ident_bp"] += float(pident) * int(length)
                rec["aln"] += int(length)
                rec["bits"] += float(bits)
        best = {}
        for (q, sub), rec in per_pair.items():
            qlen = int(qmeta[q]["length_bp"])
            cov = merged_length(rec["intervals"]) / qlen
            ident = rec["ident_bp"] / rec["aln"]
            gene = qmeta[q]["gene"]
            # Best query of a gene row: the one with the largest identity x coverage product, so a full-length
            # match of a divergent allele beats a short match of a close one.
            score = ident / 100.0 * min(cov, 1.0)
            if gene not in best or score > best[gene]["score"]:
                best[gene] = {"score": score, "query": q, "contig": sub, "identity": ident,
                              "coverage": min(cov, 1.0), "aligned_bp": rec["aln"], "bitscore": rec["bits"]}
        for gene, group in genes:
            n_queries = sum(1 for r in qmeta.values() if r["gene"] == gene)
            b = best.get(gene)
            if b is None:
                rows.append({"bin_id": key, "gene": gene, "gene_group": group, "present": "no",
                             "identity": "", "coverage": "", "db_symbol": "", "database": "", "query_id": "",
                             "query_length_bp": "", "contig": "", "aligned_bp": "", "bitscore": "",
                             "queries_searched": n_queries})
                continue
            q = qmeta[b["query"]]
            present = ("yes" if b["identity"] >= s["min_identity"] and b["coverage"] >= s["min_coverage"]
                       else "partial")
            rows.append({"bin_id": key, "gene": gene, "gene_group": group, "present": present,
                         "identity": round(b["identity"], 2), "coverage": round(b["coverage"], 3),
                         "db_symbol": q["db_symbol"], "database": q["database"], "query_id": b["query"],
                         "query_length_bp": q["length_bp"], "contig": b["contig"],
                         "aligned_bp": b["aligned_bp"], "bitscore": round(b["bitscore"], 1),
                         "queries_searched": n_queries})
        print(f"{key}\t{sum(1 for r in rows if r['bin_id'] == key and r['present'] == 'yes')} present")
    write_tsv(out_tsv, rows, GENE_HIT_COLS)


def cmd_mlst_table(raw, out_tsv):
    """mlst writes FILE, SCHEME, ST and one allele column per locus (no header)."""
    rows = []
    with open(raw) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[0] in ("FILE", ""):
                continue
            alleles = [f for f in fields[3:] if f]
            called = sum(1 for a in alleles if re.fullmatch(r"\w+\(\d+\)", a))
            rows.append({"bin_id": bin_key(fields[0]), "scheme": fields[1], "st": fields[2],
                         "alleles": " ".join(alleles), "loci_called": f"{called}/{len(alleles)}"})
    write_tsv(out_tsv, rows, ["bin_id", "scheme", "st", "loci_called", "alleles"])
    for r in rows:
        print(f"{r['bin_id']}\t{r['scheme']}\tST {r['st']}\t{r['loci_called']}")


def cmd_phylogroup_table(raw, out_tsv):
    """EzClermont prints `<label>\t<phylogroup>` per genome; the quadruplex profile follows when reported."""
    rows = []
    with open(raw) as handle:
        for line in handle:
            fields = [f for f in line.rstrip("\n").split("\t") if f != ""]
            if len(fields) < 2:
                continue
            rows.append({"bin_id": fields[0], "phylogroup": fields[1],
                         "profile": " ".join(fields[2:])})
    write_tsv(out_tsv, rows, ["bin_id", "phylogroup", "profile"])
    for r in rows:
        print(f"{r['bin_id']}\t{r['phylogroup']}")


def read_skani(path):
    """skani dist default columns: Ref_file Query_file ANI Align_fraction_query Align_fraction_ref ..."""
    per_bin = collections.defaultdict(list)
    for r in read_tsv(path):
        per_bin[bin_key(r["Query_file"])].append(
            {"ref": pathlib.Path(r["Ref_file"]).name, "ani": float(r["ANI"]),
             "af_query": float(r["Align_fraction_query"]), "af_ref": float(r["Align_fraction_ref"])})
    for hits in per_bin.values():
        hits.sort(key=lambda h: -h["ani"])
    return per_bin


def cmd_table(selected, skani, ref_meta, mlst_tsv, phylo_tsv, gene_hits, genes_tsv, settings, out_tsv, long_tsv):
    s = json.loads(settings)
    refs = {r["ref_file"].replace(".fna.gz", "").replace("_genomic", ""): r for r in read_tsv(ref_meta)}
    by_acc = {r["refseq_accession"]: r for r in read_tsv(ref_meta)}

    def ref_label(fname):
        acc = fname.split("_", 2)
        acc = "_".join(acc[:2]).replace(".fna", "")
        r = by_acc.get(acc)
        if r is None:
            return fname, ""
        strain = "" if r["strain"] in ("", "na") else f" {r['strain']}"
        return acc, f"{r['species']}{strain}"

    ani = read_skani(skani)
    mlst = {}
    for row in read_tsv(mlst_tsv):
        mlst[row["bin_id"]] = row
    phylo = {row["bin_id"]: row for row in read_tsv(phylo_tsv)}
    hits = collections.defaultdict(dict)
    for r in read_tsv(gene_hits):
        hits[r["bin_id"]][r["gene"]] = r
    gene_rows = read_tsv(genes_tsv)
    lee = [r["gene"] for r in gene_rows if r["gene_group"] == "LEE"]

    out, long_rows = [], []
    for b in read_tsv(selected):
        key = b["bin_id"]
        top = ani.get(key, [])[: s["report_top_n"]]
        row = {c: b.get(c, "") for c in BIN_COLS}
        row["gtdb_species"] = strip_suffix(b["gtdb_species"])
        for i, h in enumerate(top, start=1):
            acc, label = ref_label(h["ref"])
            row[f"refseq_hit{i}_accession"] = acc
            row[f"refseq_hit{i}_organism"] = label
            row[f"refseq_hit{i}_ani"] = round(h["ani"], 2)
            row[f"refseq_hit{i}_af_query"] = round(h["af_query"], 1)
        m = mlst.get(key, {})
        row["mlst_scheme"] = m.get("scheme", "")
        row["mlst_st"] = m.get("st", "")
        row["mlst_alleles"] = m.get("alleles", "")
        row["mlst_loci_called"] = m.get("loci_called", "")
        p = phylo.get(key, {})
        row["phylogroup"] = p.get("phylogroup", "")
        row["phylogroup_profile"] = p.get("profile", "")
        present = []
        for g in gene_rows:
            h = hits.get(key, {}).get(g["gene"], {})
            call = h.get("present", "no")
            row[f"{g['gene']}"] = call
            row[f"{g['gene']}_identity"] = h.get("identity", "")
            row[f"{g['gene']}_coverage"] = h.get("coverage", "")
            if call == "yes":
                present.append(g["gene"])
            long_rows.append({"bin_id": key, "host": b["host"], "sample_id": b["sample_id"],
                              "gtdb_species": row["gtdb_species"], **{k: h.get(k, "") for k in GENE_HIT_COLS[1:]},
                              "gene": g["gene"], "gene_group": g["gene_group"],
                              "present": call, "note": g["note"]})
        row["genes_present"] = len(present)
        row["lee_genes_present"] = sum(1 for g in lee if row[g] == "yes")
        row["lee_genes_tested"] = len(lee)
        row["genes_present_list"] = ";".join(present)
        out.append(row)

    cols = BIN_COLS[:]
    for i in range(1, s["report_top_n"] + 1):
        cols += [f"refseq_hit{i}_accession", f"refseq_hit{i}_organism", f"refseq_hit{i}_ani",
                 f"refseq_hit{i}_af_query"]
    cols += ["mlst_scheme", "mlst_st", "mlst_loci_called", "mlst_alleles", "phylogroup", "phylogroup_profile",
             "genes_present", "lee_genes_present", "lee_genes_tested"]
    for g in gene_rows:
        cols += [g["gene"], f"{g['gene']}_identity", f"{g['gene']}_coverage"]
    cols += ["genes_present_list"]
    write_tsv(out_tsv, out, cols)
    long_cols = (["bin_id", "sample_id", "host", "gtdb_species", "gene", "gene_group", "present", "identity",
                  "coverage", "db_symbol", "database", "query_id", "query_length_bp", "contig", "aligned_bp",
                  "bitscore", "queries_searched", "note"])
    write_tsv(long_tsv, long_rows, long_cols)
    print("bins:", len(out))
    for r in out:
        print(f"{r['bin_id']}\t{r['gtdb_species']}\tST {r['mlst_st']}\t{r['phylogroup']}\t"
              f"{r['genes_present']} genes\tLEE {r['lee_genes_present']}/{r['lee_genes_tested']}")


def main():
    cmd, args = sys.argv[1], sys.argv[2:]
    {"bins": cmd_bins, "refs": cmd_refs, "queries": cmd_queries, "genes": cmd_genes,
     "mlst_table": cmd_mlst_table, "phylogroup_table": cmd_phylogroup_table, "table": cmd_table}[cmd](*args)


if __name__ == "__main__":
    main()
