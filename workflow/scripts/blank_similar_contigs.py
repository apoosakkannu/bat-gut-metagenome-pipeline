"""Contig-level blank similarity for our 60 animals (rule `blank_similar_contigs`).

usage:
  blank_similar_contigs.py inventory   SETTINGS OUT_CONTIGS
  blank_similar_contigs.py fasta       SETTINGS RUN CONTIGS OUT_FA
  blank_similar_contigs.py blank_refs  SETTINGS OUT_FA OUT_TSV
  blank_similar_contigs.py reads       SETTINGS OUT_TSV          (PAF on stdin)
  blank_similar_contigs.py asm         SETTINGS OUT_TSV          (PAF on stdin)
  blank_similar_contigs.py kmer_index  SETTINGS READS OUT_NPY
  blank_similar_contigs.py kmers       SETTINGS INDEX FA OUT_TSV
  blank_similar_contigs.py annotations SETTINGS CONTIGS OUT_TSV
  blank_similar_contigs.py tables      SETTINGS CONTIGS ANNOTATIONS OUT_DIR

Scope: the 60 binned animals, every contig >= `min_contig_bp` whose Stage 3c Kraken2 domain label is one
of `domains` (results/contig_domain/contig_domain_labels.tsv.gz). Both `bacteria` and `unclassified` are
scored and the label is kept on every row as `contig_domain`; eukaryotic, archaeal and viral contigs are
never scored. Two contig sets are summarised side by side:

  A_bacterial                     the `bacteria` rows, the scope of ce0e386
  B_bacterial_plus_unclassified   both labels together

The extraction blanks themselves and the public bat samples are never scored; the blanks are read only as
the source of the blank reads and the blank assemblies.

Three independent rules, each one on its own, as asked:

  rule_reads     the contig attracts host-free reads of Blank2 or Blank3 at >= `read_min_identity`
                 identity (matching bases / alignment columns) over >= `read_min_query_cover` of the read.
                 This is the rule and the thresholds of `blank_read_origin` (16e60db), which kept no
                 contig column, so the alignment is redone here and the reads are counted per blank.
  rule_assembly  the contig aligns to a contig of one of the blank assemblies at >= `asm_min_identity`
                 identity over >= `asm_min_cover` of the SHORTER of the two contigs. The blank assemblies
                 are the Blank2 assembly, the Blank3 assembly and a co-assembly of the pooled blank reads,
                 all three at MEGAHIT `--min-contig-len 500`.
  rule_kmers     >= `kmer_min_share` of the contig's canonical `kmer`-mers occur in the blank reads.

`blank_similar` is yes when any rule fires; `flagged_by` names the rules that did. Every flagged contig is
then graded: `strong` when at least `strong_min_rules` rules fired or the contig attracts at least
`strong_min_blank_reads` blank reads, `weak` otherwise. Unflagged contigs grade `none`.

Per contig the table also carries its length, its jgi mean depth, its refined bin (and whether that bin is
one of the 509 bacterial analysis bins), its Stage 3c Kraken2 genus, and three annotation flags: an
acquired resistance gene (acquired genes v5), a virulence-family call (the two-branch rule of
`virulence_families`, recomputed at contig grain because that rule only wrote per-family and per-bin
tables) and a plant marker hit (both marker searches, every tier).
"""
import collections
import csv
import glob
import gzip
import json
import os
import re
import sys

SEP = "__"
TAXID_RE = re.compile(r"taxid (\d+)\)")
csv.field_size_limit(10 ** 7)

# The Stage 3f contig rules of `virulence_families`, repeated here so the virulence annotation is the
# same call that rule makes. Kept in step with workflow/scripts/virulence_families.py.
VF_DBS = ("vfdb", "victors", "ecoli_vf")
VF_BLASTN_MIN_IDENTITY, VF_BLASTN_MIN_COVERAGE = 90.0, 80.0
VF_PHI_MIN_IDENTITY, VF_PHI_MIN_ALN = 80.0, 60

CONTIG_COLS = ["run_accession", "sample_id", "host", "contig", "contig_bp", "contig_domain", "depth",
               "bin", "in_analysis_bin", "kraken2_genus"]

# The two contig sets every summary is reported for: a name and the domain labels it covers.
SET_A, SET_B = "A_bacterial", "B_bacterial_plus_unclassified"
CONTIG_SETS = ((SET_A, ("bacteria",)), (SET_B, ("bacteria", "unclassified")))
GRADES = ("strong", "weak")


def die(msg):
    sys.exit(f"blank_similar_contigs: {msg}")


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


def fasta(path):
    name, seq = None, []
    op = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    with op as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].rstrip("\n"), []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def asm_path(cfg, run):
    return f"{cfg['assembly_dir'].rstrip('/')}/{run}/megahit/asm/{run}.contigs.fa"


# ------------------------------------------------------------------ inventory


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


def contig_genus(cfg, run, wanted):
    """contig -> Kraken2 genus for the wanted contigs of one animal (Stage 3c run, --use-names)."""
    base = f"{cfg['assembly_dir'].rstrip('/')}/{run}/kraken2"
    genus = report_genus(f"{base}/report.txt")
    out = {}
    with gzip.open(f"{base}/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[1] not in wanted:
                continue
            if f[0] == "U":
                out[f[1]] = ""
                continue
            m = TAXID_RE.search(f[2])
            out[f[1]] = genus.get(m.group(1) if m else "0", "")
    return out


def scored_contigs(cfg):
    """run -> {contig: domain label} for the animals only, over the scored `domains`."""
    runs = set(cfg["runs"])
    domains = set(cfg["domains"])
    out = collections.defaultdict(dict)
    with gzip.open(cfg["labels"], "rt") as fh:
        head = next(fh)
        if not head.startswith("run_accession"):
            die(f"unexpected header in {cfg['labels']}")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[2] in domains and f[0] in runs:
                out[f[0]][f[1]] = f[2]
    return out


def contig_bins(cfg, run):
    """contig -> bin id, from the refined bins of one animal."""
    out = {}
    for fa in sorted(glob.glob(f"{cfg['binning_dir'].rstrip('/')}/runs/{run}/refined_bins/*.fa")):
        bid = f"{run}{SEP}{os.path.basename(fa)[:-3]}"
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    out[line[1:].split()[0]] = bid
    return out


def contig_depth(cfg, run):
    """contig -> jgi totalAvgDepth, the value MetaBAT2 and MaxBin2 were given."""
    path = f"{cfg['binning_dir'].rstrip('/')}/runs/{run}/depth.txt"
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.split("\t")
            out[f[0]] = f[2]
    return out


def inventory(cfg, out_contigs):
    samples = {r["run_accession"]: r for r in rd(cfg["samples"])}
    analysis = {r["bin_id"] for r in rd(cfg["analysis_bins"]) if r["gtdb_domain"] == "Bacteria"}
    labelled = scored_contigs(cfg)
    min_bp = int(cfg["min_contig_bp"])
    rows, n_bin = [], 0
    per_domain = collections.Counter()
    for run in cfg["runs"]:
        wanted = labelled.get(run, {})
        if not wanted:
            die(f"no scored contigs for {run}")
        bins, depth = contig_bins(cfg, run), contig_depth(cfg, run)
        keep = {}
        for name, seq in fasta(asm_path(cfg, run)):
            cid = name.split()[0]
            if cid in wanted and len(seq) >= min_bp:
                keep[cid] = len(seq)
        if not keep:
            die(f"no contig >= {min_bp} bp for {run}")
        genus = contig_genus(cfg, run, set(keep))
        s = samples[run]
        for cid, bp in sorted(keep.items(), key=lambda kv: (-kv[1], kv[0])):
            bid = bins.get(cid, "")
            n_bin += bool(bid)
            per_domain[wanted[cid]] += 1
            rows.append([run, s["sample_id"], s["host"], cid, bp, wanted[cid], depth.get(cid, "NA"),
                         bid or "NA", "yes" if bid in analysis else "no", genus.get(cid, "") or "NA"])
        print(f"{run}: {len(keep)} contigs, {sum(keep.values()) / 1e6:.2f} Mb", file=sys.stderr)
    # The scope must not move under us: `bacteria` is the count ce0e386 scored.
    for domain, expected in sorted(cfg.get("expected_domain_contigs", {}).items()):
        if domain in cfg["domains"] and per_domain[domain] != int(expected):
            die(f"{domain}: {per_domain[domain]} contigs, expected {expected}")
    bp_col = CONTIG_COLS.index("contig_bp")
    wr(out_contigs, CONTIG_COLS, rows)
    print(f"{len(rows)} contigs over {len(cfg['runs'])} animals, {n_bin} binned, "
          f"{sum(int(r[bp_col]) for r in rows) / 1e6:.1f} Mb; "
          + ", ".join(f"{d} {per_domain[d]}" for d in cfg["domains"]), file=sys.stderr)


# ------------------------------------------------------------------ sequences


def fasta_one(cfg, run, contigs_path, out_fa):
    wanted = {r["contig"] for r in rd(contigs_path) if r["run_accession"] == run}
    if not wanted:
        die(f"no contigs listed for {run}")
    n = 0
    with open(out_fa, "w") as out:
        for name, seq in fasta(asm_path(cfg, run)):
            cid = name.split()[0]
            if cid in wanted:
                out.write(f">{cid}\n{seq}\n")
                n += 1
    if n != len(wanted):
        die(f"{run}: wrote {n} of {len(wanted)} contigs")
    print(f"{run}: {n} contigs", file=sys.stderr)


def blank_refs(cfg, out_fa, out_tsv):
    """Blank2, Blank3 and the pooled co-assembly as one reference, names `<source>::<contig>`."""
    sources = [(cfg["blank_names"][r], asm_path(cfg, r)) for r in cfg["blank_runs"]]
    sources.append(("pooled", cfg["pooled_contigs"]))
    rows, n = [], 0
    min_bp = int(cfg["blank_min_contig_bp"])
    with open(out_fa, "w") as out:
        for source, path in sources:
            kept = 0
            for name, seq in fasta(path):
                if len(seq) < min_bp:
                    continue
                out.write(f">{source}::{name.split()[0]}\n{seq}\n")
                rows.append([source, name.split()[0], len(seq)])
                kept += 1
            if not kept:
                die(f"no contig >= {min_bp} bp in {path}")
            print(f"{source}: {kept} contigs", file=sys.stderr)
            n += kept
    wr(out_tsv, ["source", "contig", "contig_bp"], rows)
    print(f"{n} blank reference contigs", file=sys.stderr)


# ------------------------------------------------------------------ rule_reads


def reads(cfg, out_tsv):
    """PAF of the blank reads against one animal's contigs -> matching reads per contig per blank."""
    min_id, min_qc = float(cfg["read_min_identity"]), float(cfg["read_min_query_cover"])
    counts = collections.defaultdict(collections.Counter)
    seen = set()
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        qname, qlen, qs, qe, tname = f[0], int(f[1]), int(f[2]), int(f[3]), f[5]
        matches, alen = int(f[9]), int(f[10])
        if not alen or not qlen:
            continue
        if matches / alen < min_id or (qe - qs) / qlen < min_qc:
            continue
        key = (qname, tname)
        if key in seen:
            continue
        seen.add(key)
        counts[tname][qname.split(":", 1)[0]] += 1
    rows = [[c, b, n] for c, per in sorted(counts.items()) for b, n in sorted(per.items())]
    wr(out_tsv, ["contig", "blank", "reads"], rows)
    print(f"{len(counts)} contigs attract blank reads", file=sys.stderr)


# ------------------------------------------------------------------ rule_assembly


def merged(spans):
    spans.sort()
    total, cur_s, cur_e = 0, None, None
    for s, e in spans:
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s
            cur_s, cur_e = s, e
    return total + (cur_e - cur_s if cur_s is not None else 0)


def asm(cfg, out_tsv):
    """PAF of one animal's contigs against the blank assemblies -> the best blank contig per contig.

    Identity and cover are taken over all alignment blocks of a contig pair together: identity is the
    matching bases over the alignment columns, cover is the merged aligned bases on the shorter of the
    two contigs over that contig's length.
    """
    min_id, min_cov = float(cfg["asm_min_identity"]), float(cfg["asm_min_cover"])
    pairs = {}
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        q, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
        t, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        matches, alen = int(f[9]), int(f[10])
        if not alen:
            continue
        p = pairs.get((q, t))
        if p is None:
            p = pairs[(q, t)] = {"qlen": qlen, "tlen": tlen, "m": 0, "a": 0, "qs": [], "ts": []}
        p["m"] += matches
        p["a"] += alen
        p["qs"].append((qs, qe))
        p["ts"].append((ts, te))
    best = {}
    for (q, t), p in pairs.items():
        identity = p["m"] / p["a"]
        if identity < min_id:
            continue
        if p["qlen"] <= p["tlen"]:
            cover = merged(p["qs"]) / p["qlen"]
        else:
            cover = merged(p["ts"]) / p["tlen"]
        if cover < min_cov:
            continue
        prev = best.get(q)
        score = (cover, identity)
        if prev is None or score > prev[0]:
            best[q] = (score, t, identity, cover, min(p["qlen"], p["tlen"]))
    rows = [[q, t, f"{identity * 100:.2f}", f"{cover * 100:.1f}", shorter]
            for q, (_s, t, identity, cover, shorter) in sorted(best.items())]
    wr(out_tsv, ["contig", "blank_contig", "identity", "cover_of_shorter", "shorter_bp"], rows)
    print(f"{len(rows)} contigs align to a blank assembly contig", file=sys.stderr)


# ------------------------------------------------------------------ rule_kmers


def _numpy():
    import numpy as np
    return np


def _encode(np, k, seq_bytes):
    """Canonical k-mer codes of one byte string, and a mask of the windows with no ambiguous base.

    k <= 31, so a k-mer fits in the 62 low bits of a uint64. The canonical form is the smaller of the
    forward and the reverse-complement code, so a contig is scored the same on either strand.
    """
    table = np.full(256, 255, dtype=np.uint8)
    for i, b in enumerate(b"ACGT"):
        table[b] = i
        table[b + 32] = i
    a = table[np.frombuffer(seq_bytes, dtype=np.uint8)]
    m = a.size - k + 1
    if m <= 0:
        return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    bad = (a == 255)
    av = np.where(bad, 0, a).astype(np.uint64)
    cv = np.uint64(3) - av
    two = np.uint64(2)
    fwd = np.zeros(m, dtype=np.uint64)
    rev = np.zeros(m, dtype=np.uint64)
    for j in range(k):
        fwd = (fwd << two) | av[j:j + m]
        rev |= cv[j:j + m] << np.uint64(2 * j)
    cum = np.concatenate(([0], np.cumsum(bad, dtype=np.int64)))
    ok = (cum[k:] - cum[:-k]) == 0
    return np.minimum(fwd, rev), ok


def kmer_index(cfg, reads_path, out_npy):
    """Every canonical k-mer of the blank reads, sorted and unique, as a uint64 array."""
    np = _numpy()
    k, batch_bp = int(cfg["kmer"]), int(cfg["kmer_batch_bp"])
    parts, buf, buf_bp, n_reads = [], [], 0, 0

    def flush():
        nonlocal buf, buf_bp
        if not buf:
            return
        sep = b"N" * (k - 1)
        codes, ok = _encode(np, k, sep.join(buf))
        parts.append(np.unique(codes[ok]))
        buf, buf_bp = [], 0

    for _name, seq in fasta(reads_path):
        n_reads += 1
        buf.append(seq.encode())
        buf_bp += len(seq)
        if buf_bp >= batch_bp:
            flush()
    flush()
    if not parts:
        die(f"no reads in {reads_path}")
    index = np.unique(np.concatenate(parts))
    np.save(out_npy, index)
    print(f"{n_reads} blank reads, {index.size} distinct canonical {k}-mers "
          f"({index.nbytes / 1e6:.0f} MB)", file=sys.stderr)


def kmers(cfg, index_path, fa_path, out_tsv):
    """Share of each contig's canonical k-mers that occur in the blank reads."""
    np = _numpy()
    k, batch_bp = int(cfg["kmer"]), int(cfg["kmer_batch_bp"])
    index = np.load(index_path)
    sep = b"N" * (k - 1)
    rows, batch, batch_bp_now = [], [], 0

    def flush():
        nonlocal batch, batch_bp_now
        if not batch:
            return
        codes, ok = _encode(np, k, sep.join(s for _n, s in batch))
        pos = np.searchsorted(index, codes)
        pos_c = np.minimum(pos, index.size - 1)
        hit = ok & (index[pos_c] == codes)
        off = 0
        for name, seq in batch:
            m = len(seq) - k + 1
            w_ok, w_hit = ok[off:off + m], hit[off:off + m]
            valid = int(w_ok.sum())
            found = int(w_hit.sum())
            rows.append([name, valid, found, f"{found / valid:.4f}" if valid else "0.0000"])
            off += len(seq) + (k - 1)
        batch, batch_bp_now = [], 0

    for name, seq in fasta(fa_path):
        batch.append((name.split()[0], seq.encode()))
        batch_bp_now += len(seq) + k - 1
        if batch_bp_now >= batch_bp:
            flush()
    flush()
    wr(out_tsv, ["contig", "kmers", "blank_kmers", "blank_kmer_share"], rows)
    print(f"{len(rows)} contigs scored", file=sys.stderr)


# ------------------------------------------------------------------ annotations


def acquired_contigs(cfg):
    """(run, contig) -> the acquired resistance genes v5 called on it."""
    out = collections.defaultdict(set)
    for r in rd(cfg["acquired_genes"]):
        if r.get("rule", "").startswith("excluded"):
            continue
        for c in (r.get("contigs") or "").split(";"):
            if c.strip():
                out[(r["run_accession"], c.strip())].add(r["gene_unit"])
    return out


def virulence_contigs(cfg):
    """(run, contig) -> the virulence families called on it, by the rule of `virulence_families`.

    That rule writes only per-family and per-bin tables, so the per-contig calls are recomputed from the
    same Stage 3f hit tables, the same clustering and the same two branches: a VFDB member of the family
    at >= `vfdb_min_identity` over >= `vfdb_min_coverage` of the reference, or members of at least
    `min_other_databases` of PHI-base / Victors / the E. coli set, each at its own route's cut-off.
    """
    sys.path.insert(0, cfg["scripts_dir"])
    from virulence_source_species import ref_id  # noqa: E402

    family_of = {}
    for line in open(cfg["virulence_clusters"]):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            family_of[f[1]] = f[0]
    fam_name = {}
    for m in rd(cfg["virulence_members"]):
        key = f"{m['database']}|{m['reference_id']}"
        fam = family_of.setdefault(key, key)
        if m["gene"]:
            fam_name.setdefault(fam, m["gene"])

    vmin_id, vmin_cov = float(cfg["vfdb_min_identity"]), float(cfg["vfdb_min_coverage"])
    min_other = int(cfg["min_other_databases"])
    calls = {}

    def record(run, contig, key, strong_vfdb):
        fam = family_of.get(key)
        if fam is None:
            return
        call = calls.setdefault((run, contig, fam), {"vfdb": False, "other": set()})
        if key.startswith("vfdb|"):
            call["vfdb"] = call["vfdb"] or strong_vfdb
        else:
            call["other"].add(key.split("|", 1)[0])

    wanted = set(cfg["runs"])
    for run in cfg["runs"]:
        for db in VF_DBS:
            path = f"{cfg['virulence_dir'].rstrip('/')}/runs/{run}/blastn_{db}/hits.tsv.gz"
            if not os.path.exists(path):
                die(f"missing {path}")
            with gzip.open(path, "rt") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    try:
                        pident, aln, slen = float(f[2]), int(f[3]), int(f[5])
                    except ValueError:
                        continue
                    if not slen:
                        continue
                    cov = 100.0 * aln / slen
                    key = f"{db}|{ref_id(f[1])}"
                    if db == "vfdb":
                        if pident >= vmin_id and cov >= vmin_cov:
                            record(run, f[0], key, True)
                    elif pident >= VF_BLASTN_MIN_IDENTITY and cov >= VF_BLASTN_MIN_COVERAGE:
                        record(run, f[0], key, False)
        path = f"{cfg['virulence_dir'].rstrip('/')}/runs/{run}/phibase_genes/hits.tsv.gz"
        if not os.path.exists(path):
            die(f"missing {path}")
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                try:
                    pident, aln = float(f[2]), int(f[3])
                except ValueError:
                    continue
                if pident < VF_PHI_MIN_IDENTITY or aln < VF_PHI_MIN_ALN:
                    continue
                record(run, f[0].rsplit("_", 1)[0], f"phibase|{f[1].split('#')[0].strip()}", False)

    out = collections.defaultdict(set)
    for (run, contig, fam), call in calls.items():
        if run not in wanted:
            continue
        if call["vfdb"] or len(call["other"]) >= min_other:
            out[(run, contig)].add(fam_name.get(fam, fam))
    return out


def plant_contigs(cfg):
    """(run, contig) -> the plant markers called on it by either marker search."""
    out = collections.defaultdict(set)
    for path in cfg["plant_marker_tables"]:
        if not os.path.exists(path):
            die(f"missing {path}")
        for r in rd(path):
            # The plant-association tables carry both cohorts; only our animals are read here.
            if r.get("cohort", "animals") != "animals":
                continue
            run = r.get("run_accession") or r.get("unit")
            marker = r.get("marker") or r.get("gene")
            if run and r.get("contig"):
                out[(run, r["contig"])].add(marker)
    return out


def annotations(cfg, contigs_path, out_tsv):
    acq = acquired_contigs(cfg)
    vir = virulence_contigs(cfg)
    plant = plant_contigs(cfg)
    rows = []
    for r in rd(contigs_path):
        key = (r["run_accession"], r["contig"])
        a, v, p = acq.get(key), vir.get(key), plant.get(key)
        if not (a or v or p):
            continue
        rows.append([r["run_accession"], r["contig"],
                     "yes" if a else "no", ";".join(sorted(a)) if a else "NA",
                     "yes" if v else "no", ";".join(sorted(v)) if v else "NA",
                     "yes" if p else "no", ";".join(sorted(p)) if p else "NA"])
    wr(out_tsv, ["run_accession", "contig", "acquired_resistance_gene", "acquired_genes",
                 "virulence_family_hit", "virulence_families", "plant_marker_hit", "plant_markers"], rows)
    print(f"{len(rows)} annotated contigs: "
          f"{sum(1 for r in rows if r[2] == 'yes')} acquired, "
          f"{sum(1 for r in rows if r[4] == 'yes')} virulence, "
          f"{sum(1 for r in rows if r[6] == 'yes')} plant", file=sys.stderr)


# ------------------------------------------------------------------ tables


OUT_COLS = CONTIG_COLS + [
    "blank_read_total", "blank_reads_by_blank", "rule_reads",
    "blank_contig", "blank_contig_source", "blank_contig_identity", "blank_contig_cover_of_shorter",
    "rule_assembly",
    "kmers", "blank_kmers", "blank_kmer_share", "rule_kmers",
    "blank_similar", "flagged_by", "n_rules", "grade",
    "bin_blank_similar_bp_share_a", "bin_blank_similar_bp_share_b",
    "acquired_resistance_gene", "acquired_genes", "virulence_family_hit", "virulence_families",
    "plant_marker_hit", "plant_markers",
]
RULES = ("rule_reads", "rule_assembly", "rule_kmers")


def tables(cfg, contigs_path, annotations_path, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    work = cfg["work_dir"].rstrip("/")
    ann = {(r["run_accession"], r["contig"]): r for r in rd(annotations_path)}

    reads_hit, asm_hit, kmer_hit = {}, {}, {}
    for run in cfg["runs"]:
        per = collections.defaultdict(dict)
        for r in rd(f"{work}/reads/{run}.tsv.gz"):
            per[r["contig"]][cfg["blank_names"].get(r["blank"], r["blank"])] = int(r["reads"])
        for c, d in per.items():
            reads_hit[(run, c)] = d
        for r in rd(f"{work}/asm/{run}.tsv.gz"):
            asm_hit[(run, r["contig"])] = r
        for r in rd(f"{work}/kmers/{run}.tsv.gz"):
            kmer_hit[(run, r["contig"])] = r

    min_share = float(cfg["kmer_min_share"])
    min_rules, min_reads = int(cfg["strong_min_rules"]), int(cfg["strong_min_blank_reads"])
    rows, bin_bp = [], collections.defaultdict(lambda: [0, 0, 0, 0])
    for r in rd(contigs_path):
        key = (r["run_accession"], r["contig"])
        bp = int(r["contig_bp"])
        counts = reads_hit.get(key, {})
        r1 = bool(counts)
        a = asm_hit.get(key)
        r2 = a is not None
        km = kmer_hit.get(key)
        share = float(km["blank_kmer_share"]) if km else 0.0
        r3 = share >= min_share
        fired = [n for n, on in zip(RULES, (r1, r2, r3)) if on]
        n_reads = sum(counts.values())
        if not fired:
            grade = "none"
        elif len(fired) >= min_rules or n_reads >= min_reads:
            grade = "strong"
        else:
            grade = "weak"
        if r["bin"] != "NA":
            # One denominator per contig set, so the set A share stays the value ce0e386 reported.
            for i, (_name, domains) in enumerate(CONTIG_SETS):
                if r["contig_domain"] in domains:
                    bin_bp[r["bin"]][2 * i] += bp
                    if fired:
                        bin_bp[r["bin"]][2 * i + 1] += bp
        src, bcontig = ("NA", "NA")
        if a:
            src, bcontig = (a["blank_contig"].split("::", 1) + ["NA"])[:2]
        g = ann.get(key)
        rows.append([r[c] for c in CONTIG_COLS] + [
            n_reads, ";".join(f"{b}:{n}" for b, n in sorted(counts.items())) or "NA",
            "yes" if r1 else "no",
            bcontig, src if a else "NA",
            a["identity"] if a else "NA", a["cover_of_shorter"] if a else "NA",
            "yes" if r2 else "no",
            km["kmers"] if km else "NA", km["blank_kmers"] if km else "NA",
            km["blank_kmer_share"] if km else "NA", "yes" if r3 else "no",
            "yes" if fired else "no", ",".join(fired) or "none", len(fired), grade,
            "", "",  # the two bin shares, filled below
            g["acquired_resistance_gene"] if g else "no", g["acquired_genes"] if g else "NA",
            g["virulence_family_hit"] if g else "no", g["virulence_families"] if g else "NA",
            g["plant_marker_hit"] if g else "no", g["plant_markers"] if g else "NA",
        ])
    share_cols = [OUT_COLS.index(f"bin_blank_similar_bp_share_{s}") for s in ("a", "b")]
    bin_col = OUT_COLS.index("bin")
    for row in rows:
        b = row[bin_col]
        for i, col in enumerate(share_cols):
            den, num = bin_bp[b][2 * i], bin_bp[b][2 * i + 1]
            row[col] = f"{num / den:.4f}" if b != "NA" and den else "NA"
    wr(f"{out_dir}/contig_table.tsv.gz", OUT_COLS, rows)

    # ---- every summary is reported once per contig set: A is the bacterial rows, B is both labels
    flag_col, bp_col = OUT_COLS.index("blank_similar"), OUT_COLS.index("contig_bp")
    dom_col, grade_col = OUT_COLS.index("contig_domain"), OUT_COLS.index("grade")
    n_rules_col, combo_col = OUT_COLS.index("n_rules"), OUT_COLS.index("flagged_by")
    sets = [(name, [row for row in rows if row[dom_col] in domains]) for name, domains in CONTIG_SETS]
    for name, subset in sets:
        if not subset:
            die(f"contig set {name} is empty")

    # ---- per animal, per set
    animal_rows = []
    for set_name, subset in sets:
        per_animal = collections.defaultdict(collections.Counter)
        for row in subset:
            a = per_animal[(row[0], row[1], row[2])]
            a["contigs"] += 1
            a["bp"] += int(row[bp_col])
            if row[flag_col] == "yes":
                a["flagged_contigs"] += 1
                a["flagged_bp"] += int(row[bp_col])
                a[row[grade_col]] += 1
            for rule_name in RULES:
                if row[OUT_COLS.index(rule_name)] == "yes":
                    a[rule_name] += 1
        for (run, sid, host), a in sorted(per_animal.items(), key=lambda kv: -kv[1]["flagged_bp"]):
            animal_rows.append([set_name, run, sid, host, a["contigs"], f"{a['bp'] / 1e6:.3f}",
                                a["flagged_contigs"], f"{a['flagged_bp'] / 1e6:.3f}",
                                f"{a['flagged_contigs'] / a['contigs'] * 100:.2f}",
                                f"{a['flagged_bp'] / a['bp'] * 100:.2f}"]
                               + [a[n] for n in RULES] + [a[g] for g in GRADES])
    wr(f"{out_dir}/by_animal.tsv",
       ["contig_set", "run_accession", "sample_id", "host", "contigs", "mb", "flagged_contigs",
        "flagged_mb", "flagged_contig_pct", "flagged_mb_pct"] + list(RULES) + list(GRADES), animal_rows)

    # ---- per rule, per grade and per rule combination, each per set
    rule_rows, grade_rows, combo_rows = [], [], []
    totals = {}
    for set_name, subset in sets:
        total_bp = sum(int(row[bp_col]) for row in subset)
        any_hit = [row for row in subset if row[flag_col] == "yes"]
        totals[set_name] = (len(subset), total_bp, any_hit)

        def summarise(label, hit, only=None):
            bp = sum(int(r[bp_col]) for r in hit)
            graded = collections.Counter(r[grade_col] for r in hit)
            return [set_name, label, len(hit), f"{bp / 1e6:.3f}", f"{bp / total_bp * 100:.3f}",
                    "NA" if only is None else len(only),
                    "NA" if only is None else f"{sum(int(r[bp_col]) for r in only) / 1e6:.3f}",
                    len({r[0] for r in hit})] + [graded[g] for g in GRADES]

        for rule_name in RULES:
            i = OUT_COLS.index(rule_name)
            hit = [row for row in subset if row[i] == "yes"]
            rule_rows.append(summarise(rule_name, hit, [r for r in hit if r[n_rules_col] == 1]))
        rule_rows.append(summarise("any_rule", any_hit))

        for grade in GRADES:
            hit = [row for row in subset if row[grade_col] == grade]
            per_domain = collections.Counter(r[dom_col] for r in hit)
            bp = sum(int(r[bp_col]) for r in hit)
            grade_rows.append([set_name, grade, len(hit), f"{bp / 1e6:.3f}",
                               f"{bp / total_bp * 100:.3f}", len({r[0] for r in hit}),
                               f"{len(hit) / len(any_hit) * 100:.2f}" if any_hit else "NA"]
                              + [per_domain[d] for d in ("bacteria", "unclassified")])

        combo_bp, combo_n, combo_grade = collections.Counter(), collections.Counter(), {}
        for row in subset:
            key = row[combo_col]
            combo_n[key] += 1
            combo_bp[key] += int(row[bp_col])
            combo_grade.setdefault(key, collections.Counter())[row[grade_col]] += 1
        for key, n in combo_n.most_common():
            combo_rows.append([set_name, key, n, f"{combo_bp[key] / 1e6:.3f}"]
                              + [combo_grade[key][g] for g in GRADES])

    wr(f"{out_dir}/by_rule.tsv",
       ["contig_set", "rule", "contigs", "mb", "mb_pct_of_total", "contigs_this_rule_only",
        "mb_this_rule_only", "animals"] + list(GRADES), rule_rows)
    wr(f"{out_dir}/by_grade.tsv",
       ["contig_set", "grade", "contigs", "mb", "mb_pct_of_total", "animals", "pct_of_flagged",
        "contigs_bacteria", "contigs_unclassified"], grade_rows)
    wr(f"{out_dir}/by_rule_combination.tsv",
       ["contig_set", "flagged_by", "contigs", "mb"] + list(GRADES), combo_rows)

    # ---- the flagged contigs that carry an annotation, over contig set B
    ann_cols = ("acquired_resistance_gene", "virulence_family_hit", "plant_marker_hit")
    acq_col = OUT_COLS.index("acquired_resistance_gene")

    def flagged_with(cols):
        hit = [row for row in rows
               if row[flag_col] == "yes" and any(row[OUT_COLS.index(c)] == "yes" for c in cols)]
        hit.sort(key=lambda row: (-int(row[bp_col]), row[0]))
        return hit

    acq_rows = flagged_with(("acquired_resistance_gene",))
    ann_rows = flagged_with(ann_cols)
    wr(f"{out_dir}/flagged_acquired_contigs.tsv", OUT_COLS, acq_rows)
    wr(f"{out_dir}/flagged_annotated_contigs.tsv", OUT_COLS, ann_rows)

    for set_name, (n, total_bp, any_hit) in totals.items():
        graded = collections.Counter(r[grade_col] for r in any_hit)
        print(f"{set_name}: {n} contigs, {len(any_hit)} blank-similar "
              f"({len(any_hit) / n * 100:.2f}%), {sum(int(r[bp_col]) for r in any_hit) / 1e6:.1f} of "
              f"{total_bp / 1e6:.1f} Mb; {graded['strong']} strong, {graded['weak']} weak",
              file=sys.stderr)
    print(f"{len(acq_rows)} flagged contigs carry an acquired resistance gene; "
          f"{len(ann_rows)} carry an acquired gene, a virulence family or a plant marker",
          file=sys.stderr)


# ------------------------------------------------------------------ entry point


def main(argv):
    if len(argv) < 3:
        die(__doc__)
    cmd, cfg = argv[1], load_settings(argv[2])
    rest = argv[3:]
    if cmd == "inventory":
        inventory(cfg, *rest)
    elif cmd == "fasta":
        fasta_one(cfg, *rest)
    elif cmd == "blank_refs":
        blank_refs(cfg, *rest)
    elif cmd == "reads":
        reads(cfg, *rest)
    elif cmd == "asm":
        asm(cfg, *rest)
    elif cmd == "kmer_index":
        kmer_index(cfg, *rest)
    elif cmd == "kmers":
        kmers(cfg, *rest)
    elif cmd == "annotations":
        annotations(cfg, *rest)
    elif cmd == "tables":
        tables(cfg, *rest)
    else:
        die(f"unknown command {cmd}")


if __name__ == "__main__":
    main(sys.argv)
