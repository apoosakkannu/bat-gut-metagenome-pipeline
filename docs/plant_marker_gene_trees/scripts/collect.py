"""Collect the per-marker sequence sets for the plant marker gene trees.

One FASTA per tree candidate marker of the tree inventory (17e0656):

  hit proteins   our 60 animals, contig set B without the strong_by_density contigs and without the
                 contigs of the one bin the v5 bin rule drops (`B_clean_density`, contig rules v5),
                 primary length tier only, and the 23 public bat samples, set B unfiltered
                 (contig rules definition 7), both accepted at identity >= 60 % with both covers
                 >= 80 %;
  references     the pinned panel reference proteins of the marker, plus every protein of the 59
                 pinned plant reference genomes accepted for the marker under the same rule;
  outgroup       the panel's own decoy proteins that are homologous to the marker, chosen by
                 DIAMOND blastp of the marker's reference proteins against the 36 decoys.

Nothing is re-searched for the samples: every hit comes from the DIAMOND tables the two runs
already wrote. The one search this script runs is the small reference-vs-reference blastp that
picks the outgroups, and the hit-vs-reference blastp that names the nearest reference species.

usage: collect.py <settings json> <out dir>
"""
import collections
import csv
import glob
import gzip
import importlib.util
import json
import os
import re
import subprocess
import sys

csv.field_size_limit(10 ** 9)

SEP = "__"
TAXID_RE = re.compile(r"taxid (\d+)")


def die(msg):
    sys.exit(f"collect: {msg}")


def _open(path):
    return gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else open(path, newline="")


def rd(path):
    return csv.DictReader(_open(path), delimiter="\t")


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_fasta(path):
    name, buf = None, []
    with (gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].rstrip("\n"), []
            else:
                buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def write_fasta(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# ---------------------------------------------------------------- panel


def panel_of(cfg):
    """marker -> (family_id, family_name, specific, decoy), in the config order of the references."""
    families = {f["family_id"]: f for f in cfg["ppm"]["families"]}
    out = {}
    for ref in cfg["ppm"]["references"]:
        mk, fam = ref["marker"], ref["family"]
        if mk in out:
            continue
        f = families[fam]
        out[mk] = (fam, f["name"], bool(f["specific"]), bool(f["decoy"]))
    return out


def best_markers(hits_path, panel, max_evalue, min_id, min_qc, min_sc):
    """query -> (marker, accession, identity, qcov, scov, evalue, bitscore) at one acceptance tier.

    The a429c2e decoy rule, unchanged: the best hit of a gene decides, and a gene whose best hit is
    a decoy is not a marker gene however well it also hits a marker.
    """
    rank = {mk: i for i, mk in enumerate(panel)}
    decoys = {mk for mk, v in panel.items() if v[3]}
    best, rejected = {}, 0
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
        q = r["qseqid"]
        call = (marker, accession, pident, qcov, scov, evalue, float(r["bitscore"]))
        if q not in best or key < best[q][0]:
            best[q] = (key, call)
    kept = {q: call for q, (_, call) in best.items() if call[0] not in decoys}
    return kept, rejected


# ---------------------------------------------------------------- our 60 animals


def bin_membership(cfg, repo):
    """(run, contig) -> bin name, over all 538 refined bins."""
    allbins = {}
    for r in rd(f"{repo}/{cfg['all_bins']}"):
        allbins[(r["run_accession"], r["bin"])] = r
    if len(allbins) != cfg["expected_all_bins"]:
        die(f"{len(allbins)} bins, expected {cfg['expected_all_bins']}")
    out, root = {}, f"{repo}/{cfg['all_bin_dir']}"
    for (run, name) in allbins:
        fa = f"{root}/{run}/refined_bins/{name}.fa"
        if not os.path.exists(fa):
            die(f"missing bin FASTA {fa}")
        with open(fa) as fh:
            for line in fh:
                if line.startswith(">"):
                    out[(run, line[1:].split()[0])] = name
    return out


def report_genus(path):
    """taxid -> genus, from one Kraken2 report's own tree (the rank-G ancestor, or the taxon)."""
    out, stack = {}, []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            level = (len(name) - len(name.lstrip(" "))) // 2
            stack = stack[:level] + [(f[3], name.strip())]
            out[f[4]] = next((n for rank, n in reversed(stack) if rank == "G"), "")
    return out


def animal_contig_genus(assembly_dir, run, contigs):
    """contig -> Kraken2 genus for the wanted contigs of one animal (the sample's own report)."""
    base = f"{assembly_dir.rstrip('/')}/{run}/kraken2"
    genus = report_genus(f"{base}/report.txt")
    out = {}
    with gzip.open(f"{base}/contigs.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[1] not in contigs:
                continue
            if f[0] == "U":
                out[f[1]] = ""
                continue
            m = TAXID_RE.search(f[2])
            out[f[1]] = genus.get(m.group(1) if m else "0", "")
    return out


# ---------------------------------------------------------------- main


def main():
    settings, outdir = sys.argv[1], sys.argv[2]
    cfg = json.load(open(settings))
    repo = cfg["repo"]
    os.makedirs(f"{outdir}/sequences", exist_ok=True)

    rules_mod = load_module(cfg["rules_module"], "contig_rules_common")
    cr = rules_mod.ContigRules.from_block(cfg["contig_rules"])
    version = cfg["version"]
    min_id, min_qc, min_sc = cfg["min_identity"], cfg["min_query_cover"], cfg["min_subject_cover"]

    panel = panel_of(cfg)

    # ---- the 16 tree candidates of the inventory
    markers = [r["marker"] for r in rd(f"{repo}/{cfg['inventory']}") if r["tree_candidate"] == "yes"]
    if len(markers) != 16:
        die(f"{len(markers)} tree candidates in the inventory, expected 16")
    print(f"tree candidates ({len(markers)}): {' '.join(markers)}", file=sys.stderr)
    wanted = set(markers)

    # ---- our 60 animals -------------------------------------------------
    accepted, rejected = best_markers(f"{repo}/{cfg['ppm_hits']}", panel, cfg["max_evalue"],
                                      min_id, min_qc, min_sc)
    print(f"animals: {len(accepted)} accepted marker genes, {rejected} hits below the rule",
          file=sys.stderr)

    genes = {}
    for r in rd(f"{repo}/{cfg['ppm_genes']}"):
        if r["query"] in accepted and accepted[r["query"]][0] in wanted:
            genes[r["query"]] = (r["run_accession"], r["contig"], int(r["contig_bp"]), r["domain"],
                                 r["gene"])
    contig_bin = bin_membership(cfg, repo)

    animal_hits = []
    dropped = collections.Counter()
    for q, (run, contig, bp, domain, gene) in sorted(genes.items()):
        tier = cr.length_tier(bp)
        if tier != rules_mod.PRIMARY_TIER:
            dropped["not the primary length tier"] += 1
            continue
        if not cr.in_set_b(domain):
            dropped["not in contig set B"] += 1
            continue
        bin_name = contig_bin.get((run, contig), "")
        bin_id = f"{run}{SEP}{bin_name}" if bin_name else ""
        if not cr.keep_contig_in_version(version, run, contig, domain, bp, bin_id, tier):
            dropped[f"dropped by {version}"] += 1
            continue
        marker, accession, ident, qcov, scov, evalue, bits = accepted[q]
        animal_hits.append(dict(cohort="animals", sample=run,
                                sample_id=cfg["animal_sample_id"][run],
                                host=cfg["animal_host"][run], diet_group="NA",
                                contig=contig, contig_bp=bp, domain=domain,
                                bin=bin_id or "NA", genus="", gene=gene, query=q,
                                marker=marker, reference_accession=accession,
                                identity=ident, query_cover=qcov, subject_cover=scov))
    for reason, n in sorted(dropped.items()):
        print(f"  animals, {reason}: {n} genes", file=sys.stderr)

    by_run = collections.defaultdict(set)
    for h in animal_hits:
        by_run[h["sample"]].add(h["contig"])
    genus_of = {}
    for run, contigs in sorted(by_run.items()):
        for c, g in animal_contig_genus(cfg["assembly_dir"], run, contigs).items():
            genus_of[(run, c)] = g
    for h in animal_hits:
        h["genus"] = genus_of.get((h["sample"], h["contig"]), "") or "NA"

    # ---- the 23 public bat samples, set B unfiltered --------------------
    public_hits = []
    for r in rd(f"{repo}/{cfg['public23_sens60']}"):
        if r["marker"] not in wanted:
            continue
        if r["length_class"] != "long":
            die("the public 23 sens60 table should hold the primary length tier only")
        public_hits.append(dict(
            cohort="public_bats", sample=r["sample"], sample_id=r["sample"],
            host=r["host_species"], diet_group=r["diet_group"],
            contig=r["contig"], contig_bp=int(r["contig_bp"]), domain=r["domain"],
            bin=(f"{r['sample']}{SEP}{r['bin']}" if r["bin"] not in ("NA", "") else "NA"),
            genus=r["kraken2_genus"] or "NA", gene=r["gene"],
            query=f"{r['sample']}{SEP}{r['gene']}", marker=r["marker"],
            reference_accession=r["reference_accession"], identity=float(r["identity"]),
            query_cover=float(r["query_cover"]), subject_cover=float(r["subject_cover"])))
    print(f"public bats: {len(public_hits)} marker genes in the 16 markers", file=sys.stderr)

    hits = animal_hits + public_hits

    # ---- hit protein sequences -----------------------------------------
    need = collections.defaultdict(set)
    for h in hits:
        need[(h["cohort"], h["sample"])].add(h["gene"])
    seq_of = {}
    for run in sorted(s for c, s in need if c == "animals"):
        faa = f"{repo}/results/stage3c_assembly/runs/{run}/genes/{run}.faa"
        want = need[("animals", run)]
        for name, seq in read_fasta(faa):
            gene = name.split()[0]
            if gene in want:
                seq_of[f"{run}{SEP}{gene}"] = seq
    src = {}
    for r in rd(f"{repo}/{cfg['public23_sources']}"):
        if r["length_class"] == "long":
            src[r["sample"]] = f"{repo}/{r['path']}"
    for sample in sorted(s for c, s in need if c == "public_bats"):
        want = {f"{sample}{SEP}{g}" for g in need[("public_bats", sample)]}
        for name, seq in read_fasta(src[sample]):
            q = name.split()[0]
            if q in want:
                seq_of[q] = seq
    missing = [h["query"] for h in hits if h["query"] not in seq_of]
    if missing:
        die(f"{len(missing)} hit proteins not found, e.g. {missing[:3]}")

    # ---- the pinned panel references ------------------------------------
    refmeta = {}
    for r in rd(f"{repo}/{cfg['reference_proteins']}"):
        refmeta[f"{r['marker']}|{r['accession']}"] = r
    refseq = {name.split()[0]: seq for name, seq in read_fasta(f"{repo}/{cfg['reference_faa']}")}

    # ---- the 59 pinned plant reference genomes --------------------------
    genomes = {r["label"]: r for r in rd(cfg["ref_genomes"])}
    best_ref = {}
    for row in csv.reader(open(cfg["ref_genome_hits"]), delimiter="\t"):
        q, s_, pid, _l, _ql, _sl, qc, sc, ev, bits = row
        key = (float(ev), -float(bits))
        if q not in best_ref or key < best_ref[q][0]:
            best_ref[q] = (key, s_, float(pid), float(qc), float(sc))
    genome_members = collections.defaultdict(list)   # marker -> [(label, protein id, pid)]
    for q, (_k, s_, pid, qc, sc) in best_ref.items():
        marker = s_.split("|", 1)[0]
        if marker not in wanted or panel[marker][3]:
            continue
        if pid < min_id or qc < min_qc or sc < min_sc:
            continue
        genome_members[marker].append((q.split(SEP)[0], q, pid))
    genome_seq = {}
    for marker, members in genome_members.items():
        for label, _q, _p in members:
            genome_seq.setdefault(label, None)
    for label in list(genome_seq):
        genome_seq[label] = {n.split()[0]: s for n, s in
                             read_fasta(f"{cfg['ref_genome_prot']}/{label}.faa")}

    # ---- the decoy outgroups --------------------------------------------
    decoy_ids = [k for k, r in refmeta.items() if r["decoy"] == "true"]
    work = f"{outdir}/work"
    os.makedirs(work, exist_ok=True)
    write_fasta(f"{work}/decoys.faa", [(k, refseq[k]) for k in decoy_ids])
    marker_ref_ids = {m: [k for k, r in refmeta.items()
                          if r["marker"] == m and r["decoy"] == "false"] for m in markers}
    write_fasta(f"{work}/marker_refs.faa",
                [(k, refseq[k]) for m in markers for k in marker_ref_ids[m]])
    nice = cfg["nice"]
    subprocess.run(nice + [cfg["diamond"], "makedb", "--in", f"{work}/decoys.faa",
                           "-d", f"{work}/decoys", "--quiet"], check=True)
    subprocess.run(nice + [cfg["diamond"], "blastp", "-q", f"{work}/marker_refs.faa",
                           "-d", f"{work}/decoys", "-o", f"{work}/marker_vs_decoy.tsv",
                           "--evalue", "1e-5", "--max-target-seqs", "5", "--very-sensitive",
                           "--threads", str(cfg["threads"]), "--quiet",
                           "--outfmt", "6", "qseqid", "sseqid", "pident", "evalue", "bitscore"],
                   check=True)
    outgroups = collections.defaultdict(dict)   # marker -> decoy id -> best bitscore
    for row in csv.reader(open(f"{work}/marker_vs_decoy.tsv"), delimiter="\t"):
        q, s_, pid, ev, bits = row
        marker = q.split("|", 1)[0]
        if marker in wanted:
            outgroups[marker][s_] = max(outgroups[marker].get(s_, 0.0), float(bits))

    # ---- write one FASTA per marker --------------------------------------
    hits_by_marker = collections.defaultdict(list)
    for h in hits:
        hits_by_marker[h["marker"]].append(h)

    members = []
    summary = []
    for marker in markers:
        recs, mhits = [], hits_by_marker[marker]
        for h in sorted(mhits, key=lambda x: (x["cohort"], x["sample"], x["gene"])):
            label = f"hit|{h['cohort']}|{h['sample']}|{h['gene']}"
            h["tree_label"] = label
            recs.append((label, seq_of[h["query"]]))
        for k in marker_ref_ids[marker]:
            r = refmeta[k]
            label = f"ref|panel|{r['accession']}|{r['organism'].replace(' ', '_')}"
            recs.append((label, refseq[k]))
            members.append(dict(marker=marker, role="panel_reference", tree_label=label,
                                source=r["source"], accession=r["accession"],
                                organism=r["organism"], identity="NA"))
        for label_g, q, pid in sorted(genome_members.get(marker, [])):
            g = genomes[label_g]
            label = f"ref|genome|{label_g}|{q.split(SEP, 1)[1]}"
            recs.append((label, genome_seq[label_g][q]))
            members.append(dict(marker=marker, role="genome_reference", tree_label=label,
                                source=g["source"], accession=g["accession"],
                                organism=g["organism"], identity=f"{pid:.1f}"))
        for d, bits in sorted(outgroups.get(marker, {}).items(), key=lambda kv: -kv[1]):
            r = refmeta[d]
            label = f"out|{r['marker']}|{r['family_id']}|{r['accession']}"
            recs.append((label, refseq[d]))
            members.append(dict(marker=marker, role="outgroup", tree_label=label,
                                source=r["family_id"], accession=r["accession"],
                                organism=r["organism"], identity="NA"))
        write_fasta(f"{outdir}/sequences/{marker}.faa", recs)
        fam = panel[marker]
        summary.append(dict(
            marker=marker, family_id=fam[0], family=fam[1], specific=str(fam[2]).lower(),
            sequences=len(recs),
            hits=len(mhits),
            hits_animals=sum(1 for h in mhits if h["cohort"] == "animals"),
            hits_public_bats=sum(1 for h in mhits if h["cohort"] == "public_bats"),
            animals=len({h["sample"] for h in mhits if h["cohort"] == "animals"}),
            public_samples=len({h["sample"] for h in mhits if h["cohort"] == "public_bats"}),
            bins=len({h["bin"] for h in mhits if h["bin"] != "NA"}),
            panel_references=len(marker_ref_ids[marker]),
            genome_references=len(genome_members.get(marker, [])),
            outgroups=len(outgroups.get(marker, {}))))

    def write(path, rows, cols):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        print(f"wrote {path} ({len(rows)} rows)", file=sys.stderr)

    hit_cols = ["marker", "tree_label", "cohort", "sample", "sample_id", "host", "diet_group",
                "contig", "contig_bp", "domain", "bin", "genus", "gene", "query",
                "reference_accession", "identity", "query_cover", "subject_cover"]
    write(f"{outdir}/tree_sequences.tsv",
          sorted(hits, key=lambda h: (h["marker"], h["cohort"], h["sample"], h["gene"])), hit_cols)
    write(f"{outdir}/tree_members.tsv", members,
          ["marker", "role", "tree_label", "source", "accession", "organism", "identity"])
    write(f"{outdir}/marker_summary.tsv", summary, list(summary[0]))


if __name__ == "__main__":
    main()
