"""Campylobacter genome check: the Campylobacter bins of the analysis set and the two read-level samples
against a pinned RefSeq reference panel.

Subcommands (one per rule in workflow/rules/campylobacter_check.smk):

  refs    <references.tsv> <cache_dir> <out_dir> <ref_meta.tsv> '<settings json>'
          The reference genomes of config/campylobacter_references.tsv, md5-checked against the NCBI
          md5checksums.txt of the assembly and written gunzipped for skani, MLST and blastn. The panel
          composition is checked against the group and origin counts the settings demand, so a silently
          shrunken panel stops the run instead of producing a thinner comparison.
  bins    <funcgen_bins.tsv> <bins.tsv> <bin_dir> '<settings json>' <bins.list> <bins_selected.tsv>
          The target bins named in `bins` - the C. jejuni and C. novaezeelandiae bins of the two
          blackbirds and the ten Campylobacter_E bins of the mallards - with their CheckM2 record.
  ani     <bins_selected.tsv> <ref_meta.tsv> <skani.tsv> <bin_skani.tsv> '<settings json>'
          <ani_long.tsv> <ani_summary.tsv>
          One row per bin x panel genome, every pair present whether or not skani reported it, plus the
          bin x bin comparison and a per-bin summary of the closest references.
  genomes <bins_selected.tsv> <ref_meta.tsv> <refs_dir> <genomes.tsv> <genomes.list>
          The bins and the panel genomes as one table for the core-gene tree.
  tips    <genomes.tsv> <core_genes.tsv> <tree.nwk> '<settings json>' <tree_tips.tsv> <tree_summary.tsv>
          The tip labels of the core-gene tree with the group each tip belongs to, and the per-bin
          summary: the bin's nearest tips in the tree and the support of the branch that holds it.
  loci    <scheme_dir> <reference.fna> <blastn> <makeblastdb> <loci.bed> <loci.tsv>
          Where the seven MLST loci sit in the NCTC 11168 reference, from the scheme's own allele files.
  readmlst <loci.bed> <scheme_dir> <consensus_dir> '<settings json>' <read_mlst.tsv>
          The allele of each locus called from a sample's read pileup, and the ST where all seven are
          called exactly.
  queries <genes.tsv> <db1=path>[,<db2=path>...] <mode> <queries.fa> <query_meta.tsv>
          Panel query sequences pulled out of the abricate nucleotide databases by gene symbol and, so a
          flaA of Aeromonas is never used to look for a Campylobacter flaA, by the organism the VFDB
          description names. `mode` is `nucleotide` or `protein` (the CDS translated in frame 1).
  markers <queries.fa> <query_meta.tsv> <genomes.tsv> <blast program> <makeblastdb> <threads>
          '<settings json>' <tmp> <marker_hits.tsv>
          blastn (or tblastn for protein queries) of every query against every genome; best hit per
          genome and gene.
  markers_table <marker_hits.tsv> <t6ss_hits.tsv> <genes.tsv> <t6ss.tsv> <genomes.tsv> <amrfinder.tsv>
          '<settings json>' <markers.tsv> <markers_long.tsv> <amr.tsv>
          One row per genome with every panel gene, the locus completeness of the capsule, LOS and T6SS
          loci, and the resistance determinants beside them.
  mlst_table <mlst_raw.tsv> <read_mlst.tsv> <bins_selected.tsv> <ref_meta.tsv> <profiles.txt>
          '<settings json>' <mlst.tsv> <mlst_panel.tsv>
          Sequence type and clonal complex per bin and per panel genome, the clonal complex taken from
          the scheme profile table that ships with the mlst database.

The protein calling, the single-copy core gene selection and the supermatrix are not reimplemented here.
They are the genome-agnostic `proteins`, `core` and `supermatrix` subcommands of
workflow/scripts/escherichia_pathotype.py, imported below, so both checks build their tree the same way
and a change to the method lands in both at once.
"""

import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import shutil
import sys
import urllib.request

# The core-gene tree reuses the genome-agnostic steps of the Escherichia pathotype check. Every rule in
# this workflow runs its script under `python -I`, which also implies `-P` and so drops the script's own
# directory from sys.path; a sibling import therefore has to put that one directory back. It is this
# repository's own workflow/scripts, never a data or download directory, so the isolation that `-I` is
# there for - no module picked up from the working directory or from beside an input file - still holds.
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import escherichia_pathotype as ept  # noqa: E402

REF_META_COLS = ["ref_file", "refseq_accession", "species", "strain", "assembly_name", "assembly_level",
                 "refseq_category", "group", "origin", "contigs", "size_bp", "md5", "note"]
BIN_COLS = ["bin_id", "target", "host", "sample_id", "run_accession", "bin", "quality",
            "checkm2_completeness", "checkm2_contamination", "contigs", "size_bp", "mean_depth",
            "kraken2_majority_genus", "gtdb_genus", "gtdb_species", "gtdb_classification"]
ANI_LONG_COLS = ["bin_id", "target", "host", "sample_id", "subject_kind", "subject_id", "species", "strain",
                 "group", "origin", "assembly_level", "reported", "ani", "align_fraction_query",
                 "align_fraction_reference", "note"]
MLST_LOCI = ["aspA", "glnA", "gltA", "glyA", "pgm", "tkt", "uncA"]
LOCUS_COLS = ["locus", "contig", "start", "end", "length_bp", "alleles_in_scheme", "best_allele",
              "identity", "note"]
READ_MLST_COLS = ["sample", "run_accession", "locus", "mean_depth", "covered_bp", "locus_bp",
                  "covered_fraction", "consensus_ns", "allele", "match", "note"]
QUERY_META_COLS = ["query_id", "gene", "gene_group", "database", "db_symbol", "organism", "length"]
MARKER_HIT_COLS = ["genome_id", "kind", "gene", "gene_group", "present", "identity", "coverage",
                   "db_symbol", "database", "query_id", "query_length", "contig", "aligned", "bitscore",
                   "queries_searched"]
LOCUS_GROUPS = ("capsule", "los", "t6ss")
AMR_COLS = ["genome_id", "kind", "target", "host", "sample_id", "determinant", "class", "method",
            "identity", "coverage", "contig", "note"]
MLST_COLS = ["genome_id", "kind", "target", "host", "sample_id", "label", "species", "scheme",
             "sequence_type", "clonal_complex", "loci_called", "alleles", "note"]
GENOME_COLS = ["genome_id", "kind", "label", "group", "origin", "species", "strain", "fasta"]
TIP_COLS = ["tip", "genome_id", "kind", "label", "group", "origin", "species", "strain", "target", "host"]
TREE_SUMMARY_COLS = ["bin_id", "target", "host", "sample_id", "sister_tips", "sister_group",
                     "sister_support", "nearest_reference_tip", "nearest_reference_species",
                     "nearest_reference_group", "nearest_reference_origin", "patristic_to_nearest",
                     "core_genes", "note"]
ANI_SUMMARY_COLS = ["bin_id", "target", "host", "sample_id", "checkm2_completeness",
                    "checkm2_contamination", "contigs", "size_bp", "gtdb_species", "references_reported",
                    "references_total", "best_ani", "best_ani_subject", "best_ani_species",
                    "best_ani_strain", "best_ani_group", "best_ani_origin", "best_ani_af_query",
                    "closest_references", "closest_bin", "closest_bin_ani"]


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


def ncbi_assembly_url(acc, assembly_name):
    digits = acc.split("_")[1].split(".")[0]
    stem = f"{acc}_{assembly_name.replace(' ', '_')}"
    return (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
            f"{stem}/"), f"{stem}_genomic.fna.gz"


def fasta_stats(path):
    """Contig count and total length of a plain FASTA."""
    contigs = size = 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                contigs += 1
            else:
                size += len(line.strip())
    return contigs, size


def check_panel(rows, settings):
    """Stop unless the panel still holds the species and host origins the check is built on."""
    groups = collections.Counter(r["group"] for r in rows)
    origins = collections.Counter(r["origin"] for r in rows)
    problems = []
    total = settings.get("expected_references")
    if total is not None and len(rows) != total:
        problems.append(f"{len(rows)} references, config expects {total}")
    for name, want in sorted(settings.get("min_per_group", {}).items()):
        if groups[name] < want:
            problems.append(f"group {name}: {groups[name]} references, at least {want} required")
    for name, want in sorted(settings.get("min_jejuni_per_origin", {}).items()):
        have = sum(1 for r in rows if r["group"] == "C. jejuni" and r["origin"] == name)
        if have < want:
            problems.append(f"C. jejuni of {name} origin: {have} references, at least {want} required")
    if problems:
        sys.exit("reference panel does not match the configured composition:\n  " + "\n  ".join(problems))
    print("panel groups:", dict(sorted(groups.items())))
    print("panel origins:", dict(sorted(origins.items())))


def cmd_refs(references, cache, out_dir, ref_meta, settings):
    s = json.loads(settings)
    rows = read_tsv(references)
    seen = collections.Counter(r["refseq_accession"] for r in rows)
    duplicates = sorted(a for a, n in seen.items() if n > 1)
    if duplicates:
        sys.exit(f"duplicate accessions in {references}: {duplicates}")
    check_panel(rows, s)
    out = pathlib.Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    meta = []
    for r in rows:
        base, name = ncbi_assembly_url(r["refseq_accession"], r["assembly_name"])
        dest = out / name
        cached = pathlib.Path(cache) / name if cache else None
        if cached and cached.is_file():
            shutil.copyfile(cached, dest)
            source = str(cached)
        else:
            source = base + name
            urllib.request.urlretrieve(source, dest)
            if cached:
                cached.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(dest, cached)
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
        plain = out / f"{r['refseq_accession']}.fna"
        with gzip.open(dest, "rb") as src, open(plain, "wb") as dst:
            shutil.copyfileobj(src, dst)
        contigs, size = fasta_stats(plain)
        print(f"{r['refseq_accession']}\t{r['strain']}\tmd5 ok {got}\t{contigs} contigs\t{size} bp\t{source}")
        meta.append({**r, "ref_file": name, "md5": got, "contigs": contigs, "size_bp": size})
    write_tsv(ref_meta, meta, REF_META_COLS)
    print("references:", len(meta))


def gtdb_field(classification, rank):
    """`g__Campylobacter_E` / `s__Campylobacter_E sp022369455` out of a GTDB classification string."""
    for part in (classification or "").split(";"):
        part = part.strip()
        if part.startswith(rank + "__"):
            return part[len(rank) + 2:]
    return ""


def bin_path(bin_dir, run, name):
    return pathlib.Path(bin_dir) / "runs" / run / "refined_bins" / f"{name}.fa"


def cmd_bins(funcgen_tsv, bins_tsv, bin_dir, settings, bins_list, selected_tsv):
    """The named target bins, read out of the existing binning and funcgen tables."""
    s = json.loads(settings)
    targets = s["bins"]
    analysis = {f"{r['run_accession']}__{r['bin']}" for r in read_tsv(bins_tsv)}
    by_id = {r["bin_id"]: r for r in read_tsv(funcgen_tsv)}
    keep = []
    for bin_id, spec in sorted(targets.items()):
        r = by_id.get(bin_id)
        if r is None:
            sys.exit(f"{bin_id} is not in {funcgen_tsv}")
        if bin_id not in analysis:
            sys.exit(f"{bin_id} is not in the Stage 3m analysis set")
        genus = gtdb_field(r.get("gtdb_classification"), "g")
        species = gtdb_field(r.get("gtdb_classification"), "s")
        # The target list names the GTDB genus each bin is taken for; a reclassified bin stops the run
        # rather than quietly entering the comparison as something else.
        if spec["gtdb_genus"] != genus:
            sys.exit(f"{bin_id}: GTDB genus is {genus!r}, the target list says {spec['gtdb_genus']!r}")
        if spec["host"].lower() not in r["host"].lower():
            sys.exit(f"{bin_id}: host is {r['host']!r}, the target list says {spec['host']!r}")
        keep.append({**r, "target": spec["target"], "gtdb_genus": genus, "gtdb_species": species})
    counts = collections.Counter(r["target"] for r in keep)
    for name, want in sorted(s.get("expected_per_target", {}).items()):
        if counts[name] != want:
            sys.exit(f"target {name}: {counts[name]} bins, config expects {want}")
    with open(bins_list, "w") as handle:
        for r in keep:
            path = bin_path(bin_dir, r["run_accession"], r["bin"])
            if not path.is_file():
                sys.exit(f"missing bin FASTA {path}")
            handle.write(f"{path}\n")
    write_tsv(selected_tsv, keep, BIN_COLS)
    for r in keep:
        print(f"{r['bin_id']}\t{r['target']}\t{r['host']}\t{r['sample_id']}\t"
              f"{r['checkm2_completeness']}% complete\t{r['gtdb_species'] or r['gtdb_genus']}")
    print("bins:", len(keep), dict(sorted(counts.items())))


def fasta_id(path):
    """`<run>__<bin>` for a bin FASTA, the accession for a reference FASTA.

    Bin FASTAs repeat their names across runs (every run has a `bin.1.fa`), so a bin is only ever
    identified by the run directory above it, never by the file name alone.
    """
    p = pathlib.Path(path)
    if p.parent.name == "refined_bins":
        return f"{p.parts[-3]}__{p.name[:-3]}"
    return p.name.rsplit(".fna", 1)[0]


def read_skani(path):
    """skani dist output keyed by (query id, subject id), both run-aware for bins."""
    out = {}
    for r in read_tsv(path):
        out[(fasta_id(r["Query_file"]), fasta_id(r["Ref_file"]))] = r
    return out


def cmd_ani(selected_tsv, ref_meta, skani_tsv, bin_skani_tsv, settings, long_tsv, summary_tsv):
    s = json.loads(settings)
    bins = read_tsv(selected_tsv)
    refs = read_tsv(ref_meta)
    hits = read_skani(skani_tsv)
    bin_hits = read_skani(bin_skani_tsv)
    floor = s["skani_screen_identity"]
    rows, summary = [], []
    for b in bins:
        stem = b["bin_id"]
        reported = []
        for ref in refs:
            h = hits.get((stem, ref["refseq_accession"]))
            row = {
                "bin_id": stem, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
                "subject_kind": "reference", "subject_id": ref["refseq_accession"],
                "species": ref["species"], "strain": ref["strain"], "group": ref["group"],
                "origin": ref["origin"], "assembly_level": ref["assembly_level"],
            }
            if h is None:
                # skani screens out pairs below `skani_screen_identity`; the pair is kept in the table
                # with an empty ANI so that "not reported" is never read as "not compared".
                row.update({"reported": "no", "ani": "", "align_fraction_query": "",
                            "align_fraction_reference": "",
                            "note": f"below the skani screening threshold of {floor}% identity"})
            else:
                ani = float(h["ANI"])
                row.update({"reported": "yes", "ani": f"{ani:.4f}",
                            "align_fraction_query": h["Align_fraction_query"],
                            "align_fraction_reference": h["Align_fraction_ref"],
                            "note": "" if ani >= s["ani_trusted_identity"] else
                                    f"below {s['ani_trusted_identity']}% ANI, where skani's estimate is "
                                    "not reliable; treat as a lower bound"})
                reported.append((ani, ref, h))
            rows.append(row)
        # Bin against bin, so the ten mallard bins can be read against each other as well.
        best_bin = None
        for other in bins:
            if other["bin_id"] == stem:
                continue
            h = bin_hits.get((stem, other["bin_id"]))
            if h is None:
                continue
            ani = float(h["ANI"])
            rows.append({
                "bin_id": stem, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
                "subject_kind": "bin", "subject_id": other["bin_id"], "species": other["gtdb_species"],
                "strain": "", "group": other["target"], "origin": other["host"], "assembly_level": "bin",
                "reported": "yes", "ani": f"{ani:.4f}",
                "align_fraction_query": h["Align_fraction_query"],
                "align_fraction_reference": h["Align_fraction_ref"], "note": "",
            })
            if best_bin is None or ani > best_bin[0]:
                best_bin = (ani, other["bin_id"])
        reported.sort(key=lambda x: -x[0])
        top = reported[:s["report_top_n"]]
        best = reported[0] if reported else None
        summary.append({
            "bin_id": stem, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
            "checkm2_completeness": b["checkm2_completeness"],
            "checkm2_contamination": b["checkm2_contamination"],
            "contigs": b["contigs"], "size_bp": b["size_bp"], "gtdb_species": b["gtdb_species"],
            "references_reported": len(reported), "references_total": len(refs),
            "best_ani": f"{best[0]:.4f}" if best else "",
            "best_ani_subject": best[1]["refseq_accession"] if best else "",
            "best_ani_species": best[1]["species"] if best else "",
            "best_ani_strain": best[1]["strain"] if best else "",
            "best_ani_group": best[1]["group"] if best else "",
            "best_ani_origin": best[1]["origin"] if best else "",
            "best_ani_af_query": best[2]["Align_fraction_query"] if best else "",
            "closest_references": "; ".join(
                f"{r['strain'] or r['refseq_accession']} ({r['species']}) {a:.2f}%" for a, r, _ in top),
            "closest_bin": best_bin[1] if best_bin else "",
            "closest_bin_ani": f"{best_bin[0]:.4f}" if best_bin else "",
        })
        print(f"{stem}\t{b['target']}\t{len(reported)}/{len(refs)} references reported\t"
              f"best {summary[-1]['best_ani'] or 'none'} "
              f"{summary[-1]['best_ani_strain'] or summary[-1]['best_ani_subject']}")
    write_tsv(long_tsv, rows, ANI_LONG_COLS)
    write_tsv(summary_tsv, summary, ANI_SUMMARY_COLS)
    print("ani rows:", len(rows), "bins:", len(summary))


def cmd_genomes(bins_list, selected_tsv, ref_meta, refs_dir, genomes_tsv, genomes_list):
    """The twelve bins and the 43 panel genomes as the one table the tree steps read.

    `genome_id` is what becomes a tip label in the tree, so it stays the bin id and the accession; the
    readable name travels in `label` and is attached to the tips afterwards. The bin FASTA paths come
    from bins.list, which is where the bins rule already wrote them.
    """
    paths = {fasta_id(l.strip()): l.strip() for l in open(bins_list) if l.strip()}
    rows = []
    for b in read_tsv(selected_tsv):
        if b["bin_id"] not in paths:
            sys.exit(f"{b['bin_id']} is not in {bins_list}")
        rows.append({"genome_id": b["bin_id"], "kind": "bin",
                     "label": f"{b['sample_id']} {b['bin']}", "group": b["target"],
                     "origin": b["host"], "species": b["gtdb_species"] or b["gtdb_genus"],
                     "strain": "", "fasta": paths[b["bin_id"]]})
    for r in read_tsv(ref_meta):
        strain = "" if r["strain"] in ("", "na") else f" {r['strain']}"
        rows.append({"genome_id": r["refseq_accession"], "kind": "reference",
                     "label": f"{r['species']}{strain}", "group": r["group"], "origin": r["origin"],
                     "species": r["species"], "strain": r["strain"],
                     "fasta": str(pathlib.Path(refs_dir) / f"{r['refseq_accession']}.fna")})
    for r in rows:
        if not pathlib.Path(r["fasta"]).is_file():
            sys.exit(f"missing FASTA for {r['genome_id']}: {r['fasta']}")
    write_tsv(genomes_tsv, rows, GENOME_COLS)
    with open(genomes_list, "w") as handle:
        for r in rows:
            handle.write(f"{r['fasta']}\n")
    print("genomes:", len(rows), "bins:", sum(1 for r in rows if r["kind"] == "bin"))


class Node:
    """A Newick node: `name` and `support` are both the label field, read by position."""

    def __init__(self, parent=None):
        self.parent = parent
        self.children = []
        self.name = ""
        self.support = ""
        self.length = 0.0

    def tips(self):
        if not self.children:
            return [self]
        out = []
        for c in self.children:
            out.extend(c.tips())
        return out


def parse_newick(text):
    """Parse a Newick tree. An internal node's label is FastTree's support value, a tip's is its name."""
    text = text.strip()
    if not text.endswith(";"):
        sys.exit("Newick string does not end in ';'")
    root = Node()
    node = root
    i = 0
    while i < len(text):
        c = text[i]
        if c == "(":
            child = Node(node)
            node.children.append(child)
            node = child
            i += 1
        elif c == ",":
            sibling = Node(node.parent)
            node.parent.children.append(sibling)
            node = sibling
            i += 1
        elif c == ")":
            node = node.parent
            i += 1
        elif c == ";":
            break
        else:
            j = i
            while j < len(text) and text[j] not in "(),;":
                j += 1
            label = text[i:j]
            if ":" in label:
                label, _, length = label.partition(":")
                node.length = float(length) if length else 0.0
            # FastTree writes the support of an internal node where a tip writes its name.
            if node.children:
                node.support = label
            else:
                node.name = label
            i = j
    return root


def patristic(a, b):
    """Summed branch length between two nodes, through their last common ancestor."""
    up_a, n = {}, a
    d = 0.0
    while n is not None:
        up_a[id(n)] = d
        d += n.length
        n = n.parent
    n, d = b, 0.0
    while n is not None:
        if id(n) in up_a:
            return up_a[id(n)] + d
        d += n.length
        n = n.parent
    return float("nan")


def cmd_tips(genomes_tsv, core_tsv, tree_nwk, settings, tips_tsv, summary_tsv):
    """Tip labels of the core-gene tree, and where each bin sits in it."""
    s = json.loads(settings)
    meta = {g["genome_id"]: g for g in read_tsv(genomes_tsv)}
    bins_meta = {b["bin_id"]: b for b in read_tsv(s["bins_selected"])}
    core = read_tsv(core_tsv)
    root = parse_newick(pathlib.Path(tree_nwk).read_text())
    tips = root.tips()
    names = [t.name for t in tips]
    missing = sorted(set(meta) - set(names))
    extra = sorted(set(names) - set(meta))
    if missing or extra:
        sys.exit(f"tree tips do not match the genome table; missing {missing}, unexpected {extra}")
    rows = []
    for t in tips:
        g = meta[t.name]
        b = bins_meta.get(t.name, {})
        rows.append({"tip": t.name, "genome_id": t.name, "kind": g["kind"], "label": g["label"],
                     "group": g["group"], "origin": g["origin"], "species": g["species"],
                     "strain": g["strain"], "target": b.get("target", ""), "host": b.get("host", "")})
    write_tsv(tips_tsv, rows, TIP_COLS)

    by_name = {t.name: t for t in tips}
    refs = [t for t in tips if meta[t.name]["kind"] == "reference"]
    summary = []
    for bin_id, b in sorted(bins_meta.items()):
        node = by_name[bin_id]
        parent = node.parent
        sisters = [t for t in parent.tips() if t.name != bin_id] if parent else []
        nearest = min(refs, key=lambda r: patristic(node, r)) if refs else None
        groups = sorted({meta[t.name]["group"] for t in sisters})
        summary.append({
            "bin_id": bin_id, "target": b["target"], "host": b["host"], "sample_id": b["sample_id"],
            "sister_tips": "; ".join(f"{t.name} ({meta[t.name]['label']})" for t in sisters[:5]),
            "sister_group": "; ".join(groups),
            # FastTree's support on the branch that holds the bin and its sisters.
            "sister_support": parent.support if parent else "",
            "nearest_reference_tip": nearest.name if nearest else "",
            "nearest_reference_species": meta[nearest.name]["species"] if nearest else "",
            "nearest_reference_group": meta[nearest.name]["group"] if nearest else "",
            "nearest_reference_origin": meta[nearest.name]["origin"] if nearest else "",
            "patristic_to_nearest": f"{patristic(node, nearest):.5f}" if nearest else "",
            "core_genes": len(core),
            "note": "" if len(sisters) <= s["max_sister_tips"] else
                    f"{len(sisters)} sister tips: the bin sits on a poorly resolved branch",
        })
        print(f"{bin_id}\t{summary[-1]['sister_group'] or 'unresolved'}\tsupport "
              f"{summary[-1]['sister_support'] or 'na'}\tnearest {summary[-1]['nearest_reference_species']}")
    write_tsv(summary_tsv, summary, TREE_SUMMARY_COLS)
    print("tips:", len(rows), "core genes:", len(core))


def read_profiles(path):
    """ST -> (allele profile, clonal complex) from the scheme's profile table."""
    out = {}
    with open(path, newline="") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            cc = (r.get("clonal_complex") or "").strip()
            out[r["ST"].strip()] = (tuple(r[l].strip() for l in MLST_LOCI), cc)
    return out


def cmd_loci(scheme_dir, reference, blastn, makeblastdb, loci_bed, loci_tsv):
    """Locate the seven MLST loci in the reference, using the scheme's own allele sequences as queries."""
    import subprocess
    import tempfile
    scheme = pathlib.Path(scheme_dir)
    with tempfile.TemporaryDirectory() as tmp:
        db = pathlib.Path(tmp) / "ref"
        subprocess.run([makeblastdb, "-in", reference, "-dbtype", "nucl", "-out", str(db)],
                       check=True, stdout=subprocess.DEVNULL)
        rows, bed = [], []
        for locus in MLST_LOCI:
            tfa = scheme / f"{locus}.tfa"
            if not tfa.is_file():
                sys.exit(f"missing allele file {tfa}")
            n_alleles = sum(1 for line in open(tfa) if line.startswith(">"))
            out = subprocess.run(
                [blastn, "-query", str(tfa), "-db", str(db), "-outfmt",
                 "6 qseqid sseqid pident length sstart send bitscore", "-max_target_seqs", "5"],
                check=True, capture_output=True, text=True).stdout
            best = None
            for line in out.splitlines():
                q, sub, pident, length, sstart, send, bits = line.split("\t")
                if best is None or float(bits) > best[-1]:
                    lo, hi = sorted((int(sstart), int(send)))
                    best = (q, sub, float(pident), int(length), lo, hi, float(bits))
            if best is None:
                sys.exit(f"{locus}: no blastn hit in {reference}")
            q, sub, pident, length, lo, hi, _bits = best
            rows.append({"locus": locus, "contig": sub, "start": lo, "end": hi,
                         "length_bp": hi - lo + 1, "alleles_in_scheme": n_alleles,
                         "best_allele": q, "identity": f"{pident:.2f}",
                         "note": "" if pident >= 99 else
                                 "the reference carries a divergent allele of this locus"})
            # BED is half-open and zero-based.
            bed.append(f"{sub}\t{lo - 1}\t{hi}\t{locus}")
            print(f"{locus}\t{sub}:{lo}-{hi}\t{hi - lo + 1} bp\tbest {q} at {pident:.2f}%\t"
                  f"{n_alleles} alleles in the scheme")
    pathlib.Path(loci_bed).write_text("\n".join(bed) + "\n")
    write_tsv(loci_tsv, rows, LOCUS_COLS)
    print("loci:", len(rows))


def allele_index(scheme_dir):
    """Exact allele sequence -> `<locus>_<number>`, for both strands."""
    index = {}
    for locus in MLST_LOCI:
        for header, seq in ept.iter_fasta(str(pathlib.Path(scheme_dir) / f"{locus}.tfa")):
            name = header.split()[0]
            index[seq.upper()] = name
            index[revcomp(seq.upper())] = name
    return index


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def cmd_readmlst(loci_bed, scheme_dir, consensus_dir, settings, out_tsv):
    """Call each locus from a sample's pileup consensus and look the allele up in the scheme."""
    s = json.loads(settings)
    index = allele_index(scheme_dir)
    loci = {}
    for line in open(loci_bed):
        contig, start, end, locus = line.rstrip("\n").split("\t")
        loci[locus] = (contig, int(start), int(end))
    rows = []
    for sample, run in sorted(s["samples"].items()):
        # <locus> <covered_bp> <mean_depth>, written by samtools depth in the consensus rule.
        stats = {}
        for line in open(pathlib.Path(consensus_dir) / f"{run}.depth.tsv"):
            locus, covered, depth = line.rstrip("\n").split("\t")
            stats[locus] = {"covered_bp": int(covered), "mean_depth": float(depth)}
        seqs = {h.split()[0]: q for h, q in
                ept.iter_fasta(str(pathlib.Path(consensus_dir) / f"{run}.consensus.fa"))}
        for locus, (_contig, start, end) in sorted(loci.items()):
            seq = seqs.get(locus, "").upper()
            locus_bp = end - start
            ns = seq.count("N")
            covered = stats.get(locus, {}).get("covered_bp", 0)
            depth = stats.get(locus, {}).get("mean_depth", 0.0)
            allele = index.get(seq, "")
            if allele:
                match, note = "exact", ""
            elif ns:
                match, note = "none", f"{ns} undetermined bases: coverage too thin to call the allele"
            else:
                match, note = "none", "complete consensus but no exact allele in the scheme"
            rows.append({
                "sample": sample, "run_accession": run, "locus": locus,
                "mean_depth": f"{depth:.2f}", "covered_bp": covered, "locus_bp": locus_bp,
                "covered_fraction": f"{covered / locus_bp:.4f}" if locus_bp else "",
                "consensus_ns": ns, "allele": allele.split("_")[-1] if allele else "",
                "match": match, "note": note,
            })
            print(f"{sample}\t{locus}\tdepth {depth:.1f}\t{covered}/{locus_bp} bp\t"
                  f"{allele or 'no exact allele'}")
    write_tsv(out_tsv, rows, READ_MLST_COLS)
    print("read MLST rows:", len(rows))


def cmd_mlst_table(mlst_raw, read_mlst, selected_tsv, ref_meta, profiles_txt, settings, out_tsv,
                   panel_tsv):
    """Sequence type and clonal complex per bin, per panel genome and per read-level sample."""
    s = json.loads(settings)
    profiles = read_profiles(profiles_txt)
    bins_meta = {b["bin_id"]: b for b in read_tsv(selected_tsv)}
    refs_meta = {r["refseq_accession"]: r for r in read_tsv(ref_meta)}
    scheme = s["mlst_scheme"]

    def row_for(genome_id, kind, label, species, st, alleles, called):
        cc = ""
        note = ""
        if st and st not in ("-", "0"):
            entry = profiles.get(st)
            if entry is None:
                note = f"ST {st} is not in the scheme profile table that ships with the mlst database"
            else:
                cc = entry[1]
                if not cc:
                    note = f"ST {st} is in the profile table but is assigned to no clonal complex"
        elif called < len(MLST_LOCI):
            note = (f"{called} of {len(MLST_LOCI)} loci called: the seven-gene scheme does not reach "
                    "this genome, so it has no sequence type rather than an unknown one")
        else:
            note = "all seven loci called but the allele combination is not a named ST"
        b = bins_meta.get(genome_id, {})
        return {"genome_id": genome_id, "kind": kind, "target": b.get("target", ""),
                "host": b.get("host", ""), "sample_id": b.get("sample_id", ""), "label": label,
                "species": species, "scheme": scheme,
                "sequence_type": "" if st in ("-", "0", None) else st,
                "clonal_complex": cc, "loci_called": called, "alleles": alleles, "note": note}

    rows, panel = [], []
    # `mlst` writes a headerless TSV: <file> <scheme> <ST> <locus(allele)> x7, so it is read by position.
    for line in open(mlst_raw):
        line = line.rstrip("\n")
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 3 + len(MLST_LOCI):
            sys.exit(f"unexpected mlst row with {len(fields)} fields: {line[:120]}")
        genome_id = fasta_id(fields[0])
        st = fields[2].strip()
        alleles = []
        called = 0
        for locus, field in zip(MLST_LOCI, fields[3:3 + len(MLST_LOCI)]):
            value = field.strip()
            if value.startswith(f"{locus}("):
                value = value[len(locus) + 1:].rstrip(")")
            alleles.append(f"{locus}({value or '-'})")
            # `-` is absent, `~n` an inexact match, `n?` a partial one; only a bare number is a call.
            if value.isdigit():
                called += 1
        if genome_id in bins_meta:
            b = bins_meta[genome_id]
            rows.append(row_for(genome_id, "bin", f"{b['sample_id']} {b['bin']}",
                                b["gtdb_species"] or b["gtdb_genus"], st, " ".join(alleles), called))
        elif genome_id in refs_meta:
            m = refs_meta[genome_id]
            strain = "" if m["strain"] in ("", "na") else f" {m['strain']}"
            panel.append({**row_for(genome_id, "reference", f"{m['species']}{strain}", m["species"],
                                    st, " ".join(alleles), called),
                          "target": m["group"], "host": m["origin"]})
        else:
            sys.exit(f"{genome_id} in {mlst_raw} is neither a target bin nor a panel genome")

    # The read-level samples: an ST only where all seven loci matched an allele exactly.
    by_sample = collections.defaultdict(dict)
    for r in read_tsv(read_mlst):
        by_sample[r["sample"]][r["locus"]] = r
    for sample, loci in sorted(by_sample.items()):
        alleles = [f"{l}({loci[l]['allele'] or '-'})" for l in MLST_LOCI]
        called = sum(1 for l in MLST_LOCI if loci[l]["allele"])
        st = ""
        if called == len(MLST_LOCI):
            want = tuple(loci[l]["allele"] for l in MLST_LOCI)
            st = next((k for k, (prof, _cc) in profiles.items() if prof == want), "")
        row = row_for(f"{sample}__reads", "reads", f"{sample} (read level)", "", st,
                      " ".join(alleles), called)
        row["sample_id"] = sample
        row["host"] = s["samples_host"].get(sample, "")
        if called < len(MLST_LOCI):
            row["note"] = (f"{called} of {len(MLST_LOCI)} loci called from the read pileup; "
                           "an ST is only reported when all seven match an allele exactly")
        rows.append(row)

    # Where a sample has both a bin and a read-level call, the two routes are combined - but only when
    # they agree on every locus both of them called. The bin misses a locus that falls on a contig break,
    # the pileup misses a locus that is too thin, and they are not the same loci, so together they can
    # complete a profile that neither reaches alone. A disagreement is reported instead of a profile.
    by_id = {r["genome_id"]: r for r in rows}

    def alleles_of(row):
        out = {}
        for token in row["alleles"].split():
            locus, _, value = token.partition("(")
            value = value.rstrip(")")
            if value.isdigit():
                out[locus] = value
        return out

    for sample, bin_id in sorted(s.get("combine", {}).items()):
        read_row = by_id.get(f"{sample}__reads")
        bin_row = by_id.get(bin_id)
        if read_row is None or bin_row is None:
            continue
        from_bin, from_reads = alleles_of(bin_row), alleles_of(read_row)
        shared = sorted(set(from_bin) & set(from_reads))
        conflicts = [l for l in shared if from_bin[l] != from_reads[l]]
        merged = {**from_reads, **from_bin}
        alleles = " ".join(f"{l}({merged.get(l, '-')})" for l in MLST_LOCI)
        called = sum(1 for l in MLST_LOCI if l in merged)
        st, note = "", ""
        if conflicts:
            note = ("the bin and the read pileup disagree at " + ", ".join(conflicts) +
                    "; no combined profile is reported")
        elif called == len(MLST_LOCI):
            want = tuple(merged[l] for l in MLST_LOCI)
            st = next((k for k, (prof, _cc) in profiles.items() if prof == want), "")
            note = (f"combined from the bin ({len(from_bin)} loci) and the read pileup "
                    f"({len(from_reads)} loci), which agree at all {len(shared)} loci both called")
        else:
            note = (f"{called} of {len(MLST_LOCI)} loci even after combining the bin and the read "
                    "pileup; no sequence type is reported")
        row = row_for(f"{sample}__combined", "bin+reads", f"{sample} (bin and reads combined)", "", st,
                      alleles, called)
        row["sample_id"] = sample
        row["host"] = s["samples_host"].get(sample, "")
        row["target"] = bin_row["target"]
        # row_for's own note is about a single route; this one describes the combination.
        row["note"] = note if not st else f"{note}. {row['note']}".strip(". ")
        rows.append(row)

    write_tsv(out_tsv, rows, MLST_COLS)
    write_tsv(panel_tsv, panel, MLST_COLS)
    typed = sum(1 for r in panel if r["sequence_type"])
    ccs = sorted({r["clonal_complex"] for r in panel if r["clonal_complex"]})
    for r in rows:
        print(f"{r['genome_id']}\t{r['kind']}\tST {r['sequence_type'] or '-'}\t"
              f"{r['clonal_complex'] or '-'}\t{r['loci_called']}/7 loci")
    print(f"panel genomes typed: {typed}/{len(panel)}; clonal complexes in the panel: {len(ccs)}")
    print("panel clonal complexes:", "; ".join(ccs))
    if s.get("min_panel_clonal_complexes") and len(ccs) < s["min_panel_clonal_complexes"]:
        sys.exit(f"the panel spans {len(ccs)} clonal complexes, config expects at least "
                 f"{s['min_panel_clonal_complexes']}")


CODONS = {}
for _i, _aa in enumerate("KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"):
    CODONS["".join("ACGT"[(_i >> _s) & 3] for _s in (4, 2, 0))] = _aa


def translate(seq):
    """Frame-1 translation of a CDS; an unknown codon becomes X."""
    seq = seq.upper().replace("U", "T")
    out = [CODONS.get(seq[i:i + 3], "X") for i in range(0, len(seq) - len(seq) % 3, 3)]
    return "".join(out).rstrip("*")


def cmd_queries(genes_tsv, databases, mode, out_fasta, out_meta):
    """abricate headers are `<db>~~~<symbol>~~~<accession>~~~<description [organism]>`."""
    gene_rows = read_tsv(genes_tsv)
    patterns = [(r["gene"], r["gene_group"], re.compile(r["match"]),
                 re.compile(r["organism_match"])) for r in gene_rows]
    meta, seen = [], set()
    with open(out_fasta, "w") as out:
        for spec in databases.split(","):
            db, path = spec.split("=", 1)
            for header, seq in ept.iter_fasta(path):
                parts = header.split("~~~")
                if len(parts) < 4:
                    continue
                symbol, acc, description = parts[1], parts[2], parts[3]
                # VFDB puts the source organism last, in square brackets.
                organism = description.rsplit("[", 1)[-1].rstrip("]") if "[" in description else ""
                for gene, group, pattern, org_pattern in patterns:
                    if not pattern.match(symbol) or not org_pattern.search(organism):
                        continue
                    qid = f"{gene}|{db}|{symbol}|{acc}".replace(" ", "_")
                    if qid in seen:
                        continue
                    seen.add(qid)
                    payload = translate(seq) if mode == "protein" else seq
                    if not payload:
                        continue
                    out.write(f">{qid}\n{payload}\n")
                    meta.append({"query_id": qid, "gene": gene, "gene_group": group, "database": db,
                                 "db_symbol": symbol, "organism": organism, "length": len(payload)})
                    break
    write_tsv(out_meta, meta, QUERY_META_COLS)
    per_gene = collections.Counter(m["gene"] for m in meta)
    for r in gene_rows:
        print(f"{r['gene']}\t{per_gene[r['gene']]}")
    missing = [r["gene"] for r in gene_rows if not per_gene[r["gene"]]]
    if missing:
        sys.exit(f"no query sequence for {missing} in {databases} under mode {mode}")
    print(f"{mode} queries:", len(meta))


def cmd_markers(queries_fa, query_meta, genomes_tsv, program, makeblastdb, threads, settings, tmp,
                out_tsv):
    """Best hit per genome and gene. blastn for nucleotide queries, tblastn for protein ones."""
    import subprocess
    s = json.loads(settings)
    qmeta = {r["query_id"]: r for r in read_tsv(query_meta)}
    genomes = read_tsv(genomes_tsv)
    work = pathlib.Path(tmp)
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    for g in genomes:
        db = work / g["genome_id"]
        subprocess.run([makeblastdb, "-in", g["fasta"], "-dbtype", "nucl", "-out", str(db)],
                       check=True, stdout=subprocess.DEVNULL)
        cmd = [program, "-query", queries_fa, "-db", str(db), "-outfmt",
               "6 qseqid sseqid pident length qlen sstart send evalue bitscore",
               "-evalue", str(s["evalue"]), "-max_target_seqs", str(s["max_target_seqs"]),
               "-num_threads", str(threads)]
        # `tblastn` also ends in "blastn" but takes neither -task nor -perc_identity, so the program is
        # matched exactly rather than by suffix.
        if pathlib.Path(program).name == "blastn":
            cmd += ["-task", s["blast_task"], "-perc_identity", str(s["blast_min_identity"])]
        out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
        best = {}
        for line in out.splitlines():
            q, sub, pident, length, qlen, sstart, send, _ev, bits = line.split("\t")
            # tblastn reports the query length in amino acids and the alignment in amino acids too.
            cov = int(length) / int(qlen)
            key = qmeta[q]["gene"]
            score = float(bits)
            if key not in best or score > best[key][0]:
                best[key] = (score, q, float(pident), cov, sub, int(length))
        searched = collections.Counter(m["gene"] for m in qmeta.values())
        for gene in sorted(searched):
            hit = best.get(gene)
            row = {"genome_id": g["genome_id"], "kind": g["kind"], "gene": gene,
                   "gene_group": next(m["gene_group"] for m in qmeta.values() if m["gene"] == gene),
                   "queries_searched": searched[gene]}
            if hit is None:
                row.update({"present": "no", "identity": "", "coverage": "", "db_symbol": "",
                            "database": "", "query_id": "", "query_length": "", "contig": "",
                            "aligned": "", "bitscore": ""})
            else:
                score, q, pident, cov, sub, length = hit
                present = "yes" if (pident >= s["min_identity"] and cov >= s["min_coverage"]) else "no"
                row.update({"present": present, "identity": f"{pident:.2f}", "coverage": f"{cov:.4f}",
                            "db_symbol": qmeta[q]["db_symbol"], "database": qmeta[q]["database"],
                            "query_id": q, "query_length": qmeta[q]["length"], "contig": sub,
                            "aligned": length, "bitscore": f"{score:.1f}"})
            rows.append(row)
        print(f"{g['genome_id']}\t{sum(1 for r in rows if r['genome_id'] == g['genome_id'] and r['present'] == 'yes')}"
              f"/{len(searched)} genes present")
    write_tsv(out_tsv, rows, MARKER_HIT_COLS)
    print("marker rows:", len(rows))


def cmd_markers_table(marker_hits, t6ss_hits, genes_tsv, t6ss_tsv, genomes_tsv, amrfinder_tsv, settings,
                      out_tsv, long_tsv, amr_tsv):
    s = json.loads(settings)
    genomes = {g["genome_id"]: g for g in read_tsv(genomes_tsv)}
    bins_meta = {b["bin_id"]: b for b in read_tsv(s["bins_selected"])}
    gene_rows = read_tsv(genes_tsv) + read_tsv(t6ss_tsv)
    order = [r["gene"] for r in gene_rows]
    group_of = {r["gene"]: r["gene_group"] for r in gene_rows}
    hits = collections.defaultdict(dict)
    long_rows = []
    for r in read_tsv(marker_hits) + read_tsv(t6ss_hits):
        hits[r["genome_id"]][r["gene"]] = r
        long_rows.append(r)
    write_tsv(long_tsv, long_rows, MARKER_HIT_COLS)

    rows = []
    for genome_id, g in sorted(genomes.items()):
        b = bins_meta.get(genome_id, {})
        row = {"genome_id": genome_id, "kind": g["kind"], "label": g["label"], "group": g["group"],
               "origin": g["origin"], "species": g["species"],
               "target": b.get("target", ""), "host": b.get("host", ""),
               "sample_id": b.get("sample_id", "")}
        for gene in order:
            h = hits[genome_id].get(gene)
            row[gene] = "" if h is None else (
                f"{h['identity']}/{float(h['coverage']) * 100:.0f}" if h["present"] == "yes" else "-")
        # Locus completeness: how many of the locus's genes are present, which is the only honest way to
        # call a multi-gene locus that is variable between strains.
        for group in LOCUS_GROUPS:
            members = [gene for gene in order if group_of[gene] == group]
            present = [gene for gene in members
                       if (hits[genome_id].get(gene) or {}).get("present") == "yes"]
            row[f"{group}_genes_present"] = f"{len(present)}/{len(members)}"
            row[f"{group}_call"] = (
                "complete" if len(present) == len(members) else
                "partial" if len(present) >= s["locus_partial_min"] else "absent")
        rows.append(row)
    cols = (["genome_id", "kind", "target", "host", "sample_id", "label", "group", "origin", "species"]
            + [f"{x}_{y}" for x in LOCUS_GROUPS for y in ("genes_present", "call")] + order)
    write_tsv(out_tsv, rows, cols)

    # AMRFinderPlus rows for the bins: point mutations and acquired genes side by side.
    wanted = [re.compile(p) for p in s["amr_determinants"]]
    amr = []
    seen = collections.defaultdict(set)
    for r in read_tsv(amrfinder_tsv):
        genome_id = r.get("Name") or r.get("name") or ""
        symbol = (r.get("Element symbol") or r.get("Gene symbol") or "").strip()
        if not any(p.search(symbol) for p in wanted):
            continue
        b = bins_meta.get(genome_id, {})
        amr.append({
            "genome_id": genome_id, "kind": "bin", "target": b.get("target", ""),
            "host": b.get("host", ""), "sample_id": b.get("sample_id", ""), "determinant": symbol,
            "class": (r.get("Class") or "").strip(), "method": (r.get("Method") or "").strip(),
            "identity": (r.get("% Identity to reference") or r.get("% Identity to reference sequence")
                         or "").strip(),
            "coverage": (r.get("% Coverage of reference")
                         or r.get("% Coverage of reference sequence") or "").strip(),
            "contig": (r.get("Contig id") or "").strip(), "note": "",
        })
        seen[genome_id].add(symbol)
    # A determinant that AMRFinderPlus did not report is absent, not unexamined; say so per bin.
    for genome_id in sorted(bins_meta):
        for pattern in s["amr_determinants"]:
            if not any(re.search(pattern, sym) for sym in seen[genome_id]):
                b = bins_meta[genome_id]
                amr.append({"genome_id": genome_id, "kind": "bin", "target": b["target"],
                            "host": b["host"], "sample_id": b["sample_id"],
                            "determinant": pattern.strip("^$"), "class": "", "method": "",
                            "identity": "", "coverage": "", "contig": "",
                            "note": "not reported by AMRFinderPlus for this bin, i.e. absent at its "
                                    "thresholds, not unexamined"})
    write_tsv(amr_tsv, amr, AMR_COLS)
    for r in rows:
        if r["kind"] == "bin":
            print(f"{r['genome_id']}\tcapsule {r['capsule_call']} {r['capsule_genes_present']}\t"
                  f"LOS {r['los_call']} {r['los_genes_present']}\tT6SS {r['t6ss_call']} "
                  f"{r['t6ss_genes_present']}")
    print("genomes:", len(rows), "marker rows:", len(long_rows), "amr rows:", len(amr))


COMMANDS = {"refs": cmd_refs, "bins": cmd_bins, "ani": cmd_ani, "genomes": cmd_genomes,
            "queries": cmd_queries, "markers": cmd_markers, "markers_table": cmd_markers_table,
            "loci": cmd_loci, "readmlst": cmd_readmlst, "mlst_table": cmd_mlst_table,
            "tips": cmd_tips,
            # Reused unchanged from the Escherichia pathotype check (see the module docstring).
            "proteins": ept.cmd_proteins, "core": ept.cmd_core, "supermatrix": ept.cmd_supermatrix}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in COMMANDS:
        sys.exit(f"usage: {sys.argv[0]} {{{'|'.join(COMMANDS)}}} ...")
    COMMANDS[sys.argv[1]](*sys.argv[2:])
