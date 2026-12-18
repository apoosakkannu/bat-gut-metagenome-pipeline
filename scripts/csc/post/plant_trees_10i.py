"""Patch 10i: a protein gene tree per plant marker, of the bat bins and the pinned reference genomes
(scripts/csc/post/rules/p10i_plant_trees.smk, docs/csc/post/p10i_plant_trees.md).

usage: python3 -I plant_trees_10i.py <step> ...

  refs      SETTINGS REF_HITS OUT_DIR
            The reference copy of every marker: the best DIAMOND hit of that marker's panel proteins in each
            reference genome (REF_HITS, written by the rule at identity >= 60 %, query cover >= 80 % and subject
            cover >= 80 %), one copy per genome. Writes refs/<key>.faa, reference_copies.tsv, reference_genomes.tsv.

  reffaa    SETTINGS OUT_FAA OUT_TSV
            The reference proteins of the downloaded genomes in one labelled FASTA (<accession>|<protein>|<organism>)
            and a table of the genomes, read from the folder of scripts/csc/fetch_plant_tree_references.sh.

  query     SETTINGS OUT_FAA
            The panel proteins of every marker of both panels (decoys left out), the DIAMOND query of the reference
            search. Header: <panel>|<marker>|<accession>.

  collect   SETTINGS OUT_DIR
            The bat protein of every marker and bin: the bins of the chosen tier in the combined
            markers_by_bin.tsv, without the bins of the left-out taxa, with the gene of best_contig that has the
            highest bitscore for that marker in the sample's hit table, taken from the sample's pyrodigal proteins.
            Writes bat/<key>.faa, bat_hits.tsv and markers.tsv (every marker with its sequences and whether a tree
            is built; a marker of fewer than MIN_SEQUENCES sequences is skipped and says so).

  tables    SETTINGS TREE_DIR OUT_DIR
            The three supplementary tables from the finished trees: per bat sequence the nearest and second nearest
            reference in the marker's alignment (identity over the columns where both have a residue, at least
            MIN_COLUMNS of them), per marker the sequences, aligned columns and the model ModelFinder chose, and the
            reference genomes with the markers they carry.

Standard library only; every table is tab separated with Unix line endings. Nothing here reads a read-level file.
"""
import csv
import gzip
import json
import os
import re
import sys

PANELS = ("plant_pathogen", "plant_association")


def die(msg):
    sys.exit(f"plant_trees_10i: {msg}")


def rd(path, opener=open):
    with opener(path, "rt", newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("##")), delimiter="\t"))


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "NA") for c in cols] if isinstance(r, dict) else r)


def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s or "").strip("_") or "NA"


def read_faa(path, opener=open):
    """{id: sequence}, the id being the header up to the first blank."""
    out, key, buf = {}, None, []
    with opener(path, "rt") as h:
        for line in h:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if key is not None:
                    out[key] = "".join(buf)
                key, buf = line[1:].split()[0], []
            elif key is not None:
                buf.append(line.strip())
    if key is not None:
        out[key] = "".join(buf)
    return out


def write_faa(path, pairs):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as h:
        for name, seq in pairs:
            h.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                h.write(seq[i:i + 60] + "\n")


def key_of(panel, marker):
    """The name of a marker's tree. Two markers (pehA, pelB) are in both panels, so the panel is always in it."""
    return f"{panel}__{marker}"


def panel_markers(cfg):
    """{(panel, marker): [panel protein accessions]} of both panels, decoys left out."""
    out = {}
    for r in rd(cfg["ppm_reference_tsv"]):
        if r["decoy"] == "false":
            out.setdefault(("plant_pathogen", r["marker"]), []).append(r["accession"])
    for r in rd(cfg["pam_panel_tsv"]):
        if r["role"] == "marker":
            out.setdefault(("plant_association", r["marker"]), []).append(r["accession"])
    if not out:
        die("no marker rows in the two panel tables")
    return out


# ---------------------------------------------------------------------------- query


def step_query(cfg, out_faa):
    markers = panel_markers(cfg)
    faa = {"plant_pathogen": read_faa(cfg["ppm_faa"]), "plant_association": read_faa(cfg["pam_faa"])}
    pairs, missing = [], []
    for (panel, marker), accs in sorted(markers.items()):
        for acc in accs:
            seq = faa[panel].get(f"{marker}|{acc}")
            if seq is None:
                missing.append(f"{panel}|{marker}|{acc}")
                continue
            pairs.append((f"{panel}|{marker}|{acc}", seq))
    if missing:
        die(f"panel proteins named in the panel table but not in its FASTA: {missing[:3]} ({len(missing)} in all)")
    write_faa(out_faa, pairs)
    print(f"query: {len(pairs)} panel proteins of {len(markers)} markers -> {out_faa}", file=sys.stderr)


# ---------------------------------------------------------------------------- reffaa


def reference_dir(cfg):
    d = cfg["reference_dir"]
    prov = f"{d}/provenance.tsv"
    if not os.path.exists(prov):
        die(f"no {prov}: run `bash scripts/csc/fetch_plant_tree_references.sh --i-approve` first (it downloads the "
            f"reference proteins; no rule of this workflow downloads anything)")
    return d, rd(prov)


def step_reffaa(cfg, out_faa, out_tsv):
    d, prov = reference_dir(cfg)
    pairs, rows = [], []
    for r in prov:
        path = os.path.join(d, r["protein_faa"])
        if not os.path.exists(path):
            die(f"{r['accession']}: no {path} (listed in provenance.tsv)")
        seqs = read_faa(path)
        organism = clean(r["organism"])
        for pid, seq in seqs.items():
            pairs.append((f"{r['accession']}|{pid}|{organism}", seq))
        rows.append({"accession": r["accession"], "organism": r["organism"], "source": r["source"],
                     "proteins": len(seqs), "protein_faa": r["protein_faa"]})
    if not rows:
        die(f"no reference genomes in {d}/provenance.tsv")
    write_faa(out_faa, pairs)
    wr(out_tsv, ["accession", "organism", "source", "proteins", "protein_faa"], rows)
    print(f"reffaa: {len(pairs)} proteins of {len(rows)} reference genomes -> {out_faa}", file=sys.stderr)


# ---------------------------------------------------------------------------- refs


REF_COPY_COLS = ["panel", "marker", "tree_key", "accession", "organism", "protein_id", "panel_protein",
                 "identity_to_panel", "query_cover", "subject_cover", "bitscore", "label"]
REF_GENOME_COLS = ["accession", "organism", "source", "proteins", "markers_with_copy", "markers"]


def step_refs(cfg, ref_hits, out_dir):
    """One copy per reference genome and marker: the best hit of the marker's panel proteins in that genome."""
    d, _prov = reference_dir(cfg)
    genomes = {r["accession"]: r for r in rd(f"{out_dir}/reference_genomes_all.tsv")}
    seqs = read_faa(f"{out_dir}/reference_proteins.faa")
    best = {}                                        # (panel, marker, accession) -> row
    with open(ref_hits, newline="") as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or line.startswith("qseqid"):
                continue
            q, s, pident, _length, qcov, scov, bitscore = f[:7]
            panel, marker, panel_acc = q.split("|", 2)
            acc = s.split("|")[0]
            k = (panel, marker, acc)
            if k not in best or float(bitscore) > float(best[k]["bitscore"]):
                best[k] = {"panel": panel, "marker": marker, "accession": acc, "protein_id": s.split("|")[1],
                           "panel_protein": panel_acc, "identity_to_panel": pident, "query_cover": qcov,
                           "subject_cover": scov, "bitscore": bitscore, "sseqid": s}
    rows, per_marker = [], {}
    for (panel, marker, acc), b in sorted(best.items()):
        g = genomes.get(acc)
        if g is None:
            die(f"hit against a genome that is not in reference_genomes_all.tsv: {acc}")
        key = key_of(panel, marker)
        label = "ref_" + clean(g["organism"]) + "_" + acc + "_" + b["protein_id"]
        b = {**b, "tree_key": key, "organism": g["organism"], "label": label}
        rows.append(b)
        per_marker.setdefault(key, []).append((label, seqs[b["sseqid"]]))
    for key, pairs in sorted(per_marker.items()):
        write_faa(f"{out_dir}/refs/{key}.faa", sorted(pairs))
    wr(f"{out_dir}/reference_copies.tsv", REF_COPY_COLS, rows)

    carried = {}
    for r in rows:
        carried.setdefault(r["accession"], []).append(r["tree_key"])
    grows = []
    for acc, g in sorted(genomes.items()):
        mk = sorted(carried.get(acc, []))
        grows.append({**g, "markers_with_copy": len(mk), "markers": ",".join(mk) or "NA"})
    wr(f"{out_dir}/reference_genomes.tsv", REF_GENOME_COLS, grows)
    print(f"refs: {len(rows)} reference copies over {len(per_marker)} markers, "
          f"{sum(1 for g in grows if g['markers_with_copy'])} of {len(grows)} genomes carry at least one",
          file=sys.stderr)


# ---------------------------------------------------------------------------- collect


BAT_COLS = ["panel", "marker", "tree_key", "label", "sample", "batch", "study", "diet", "bin", "gtdb_name",
            "gtdb_genus", "gtdb_lowest_rank", "quality", "completeness", "contamination", "in_analysis_set",
            "best_contig", "gene", "length_aa", "reference_accession", "identity", "query_cover", "subject_cover",
            "bitscore"]
MARKER_COLS = ["panel", "marker", "tree_key", "bat_sequences", "reference_sequences", "sequences", "animals", "bins",
               "reference_genomes", "tree_built", "skip_reason"]


def left_out_bins(path):
    """{(sample, bin)} of patch 10's excluded_bins.tsv. The file is read by path, not as a rule input."""
    if not path or path == "NONE":
        return set()
    if not os.path.exists(path):
        die(f"no {path}: run post_excluded_bins_list (patch 10) first, or set plant_trees_excluded to NONE to "
            f"build the trees on every bin")
    out = set()
    for r in rd(path):
        out.add((r["sample"], r["bin"]))
    return out


def step_collect(cfg, out_dir):
    tier = cfg["tier"]
    min_seq = int(cfg["min_sequences"])
    excluded = left_out_bins(cfg["excluded_bins"])
    markers = panel_markers(cfg)
    samples = {r["sample"]: r for r in rd(cfg["samples_tsv"])} if os.path.exists(cfg["samples_tsv"]) else {}

    by_sample = {}
    skipped_left_out = 0
    for r in rd(cfg["markers_by_bin"]):
        if r["tier"] != tier or r["panel"] not in PANELS:
            continue
        if (r["panel"], r["marker"]) not in markers:
            continue                                  # a decoy row never reaches markers_by_bin, but be explicit
        if (r["sample"], r["bin"]) in excluded:
            skipped_left_out += 1
            continue
        by_sample.setdefault(r["sample"], []).append(r)
    if not by_sample:
        die(f"no rows of tier {tier} in {cfg['markers_by_bin']}")

    rows, per_marker, missing = [], {}, []
    for sample, srows in sorted(by_sample.items()):
        rdir = f"{cfg['runs_dir']}/{sample}"
        prot = {}
        for which in ("long", "short"):
            p = f"{rdir}/genes/{which}/{sample}.faa"
            if os.path.exists(p):
                prot.update(read_faa(p))
        if not prot:
            die(f"{sample}: no proteins in {rdir}/genes/<long|short>/{sample}.faa")
        wanted = {(r["panel"], r["marker"]) for r in srows}
        best = {}                                     # (panel, marker, gene) -> (bitscore, row)
        for panel, hits_name in (("plant_pathogen", "hits_pathogen.tsv.gz"),
                                 ("plant_association", "hits_association.tsv.gz")):
            if not any(p == panel for p, _ in wanted):
                continue
            hp = f"{rdir}/{hits_name}"
            if not os.path.exists(hp):
                die(f"{sample}: no {hp}")
            for h in rd(hp, gzip.open):
                marker = h["sseqid"].split("|")[0]
                if (panel, marker) not in wanted:
                    continue
                k = (panel, marker, h["qseqid"])
                if k not in best or float(h["bitscore"]) > float(best[k][0]):
                    best[k] = (float(h["bitscore"]), h)
        meta = samples.get(sample, {})
        for r in sorted(srows, key=lambda x: (x["panel"], x["marker"], x["bin"])):
            if r["in_analysis_set"] != "yes":  # CSC: only high- and medium-quality bins are analysed
                continue
            prefix = f'{sample}__{r["best_contig"]}_'
            cand = [(bs, gene) for (panel, marker, gene), (bs, _h) in best.items()
                    if panel == r["panel"] and marker == r["marker"] and gene.startswith(prefix) and gene in prot]
            if not cand:
                missing.append((sample, r["panel"], r["marker"], r["bin"], r["best_contig"]))
                continue
            gene = max(cand)[1]
            key = key_of(r["panel"], r["marker"])
            label = "bat_" + clean(f'{sample}|{r["bin"]}|{r["gtdb_name"]}|{r["quality"]}')
            seq = prot[gene]
            rows.append({"panel": r["panel"], "marker": r["marker"], "tree_key": key, "label": label,
                         "sample": sample, "batch": r.get("batch", meta.get("batch", "NA")),
                         "study": meta.get("study", "NA"), "diet": meta.get("diet", "NA"), "bin": r["bin"],
                         "gtdb_name": r["gtdb_name"], "gtdb_genus": r["gtdb_genus"],
                         "gtdb_lowest_rank": r["gtdb_lowest_rank"], "quality": r["quality"],
                         "completeness": r["completeness"], "contamination": r["contamination"],
                         "in_analysis_set": r["in_analysis_set"], "best_contig": r["best_contig"], "gene": gene,
                         "length_aa": len(seq), "reference_accession": r["reference_accession"],
                         "identity": r["identity"], "query_cover": r["query_cover"],
                         "subject_cover": r["subject_cover"], "bitscore": r["bitscore"]})
            per_marker.setdefault(key, []).append((label, seq))

    labels = {}
    for key, pairs in per_marker.items():
        for label, _seq in pairs:
            if labels.setdefault((key, label), 0):
                die(f"{key}: two bat sequences with the label {label}")
            labels[(key, label)] = 1
    for key, pairs in sorted(per_marker.items()):
        write_faa(f"{out_dir}/bat/{key}.faa", sorted(pairs))
    wr(f"{out_dir}/bat_hits.tsv", BAT_COLS, rows)
    wr(f"{out_dir}/bat_hits_without_protein.tsv", ["sample", "panel", "marker", "bin", "best_contig"],
       [list(m) for m in missing])

    refs = {}
    for r in rd(f"{out_dir}/reference_copies.tsv"):
        refs.setdefault(r["tree_key"], []).append(r)
    mrows, built = [], []
    for (panel, marker) in sorted(markers):
        key = key_of(panel, marker)
        bat = per_marker.get(key, [])
        ref = refs.get(key, [])
        n = len(bat) + len(ref)
        reason = "NA"
        if not bat:
            reason = "no bat sequence"
        elif not ref:
            reason = f"no reference sequence ({len(bat)} bat sequences)"
        elif n < min_seq:
            reason = f"fewer than {min_seq} sequences ({len(bat)} bat, {len(ref)} reference)"
        mrows.append({"panel": panel, "marker": marker, "tree_key": key, "bat_sequences": len(bat),
                      "reference_sequences": len(ref), "sequences": n,
                      "animals": len({r["sample"] for r in rows if r["tree_key"] == key}),
                      "bins": len({(r["sample"], r["bin"]) for r in rows if r["tree_key"] == key}),
                      "reference_genomes": len({r["accession"] for r in ref}),
                      "tree_built": "no" if reason != "NA" else "yes", "skip_reason": reason})
        if reason == "NA":
            built.append(key)
    wr(f"{out_dir}/markers.tsv", MARKER_COLS, mrows)
    with open(f"{out_dir}/trees_to_build.txt", "w", newline="") as h:
        h.write("".join(f"{k}\n" for k in sorted(built)))
    print(f"collect: {len(rows)} bat proteins, {len(per_marker)} markers with a bat hit, {len(built)} trees "
          f"(at least {min_seq} sequences); {skipped_left_out} bin rows of left-out taxa not used; "
          f"{len(missing)} bins without a protein", file=sys.stderr)


# ---------------------------------------------------------------------------- tables


NEAREST_COLS = ["panel", "marker", "tree_key", "label", "sample", "batch", "study", "diet", "bin", "gtdb_name",
                "quality", "completeness", "contamination", "nearest_reference", "nearest_accession",
                "identity_percent", "columns_compared", "second_nearest", "second_accession", "second_identity"]
BUILD_COLS = ["panel", "marker", "tree_key", "sequences", "bat_sequences", "reference_sequences",
              "reference_genomes", "animals", "bins", "aligned_columns", "model", "bootstrap_replicates",
              "rooting", "tree_file"]


def identity(a, b, min_columns):
    same = n = 0
    for x, y in zip(a, b):
        if x != "-" and y != "-":
            n += 1
            same += x == y
    return (100.0 * same / n, n) if n >= min_columns else (None, n)


def step_tables(cfg, tree_dir, out_dir):
    min_columns = int(cfg["min_columns"])
    bat = rd(f"{out_dir}/bat_hits.tsv")
    by_key_label = {(r["tree_key"], r["label"]): r for r in bat}
    copies = {}
    for r in rd(f"{out_dir}/reference_copies.tsv"):
        copies[(r["tree_key"], r["label"])] = r
    markers = {r["tree_key"]: r for r in rd(f"{out_dir}/markers.tsv")}
    # How each tree was rooted is what the drawing did (plant_tree_figure_10i.py writes figures.tsv): the outgroup
    # genera when their copies form a clade in that tree, the midpoint when they do not.
    rooted = {r["tree_key"]: r["rooting"] for r in rd(f"{out_dir}/figures/figures.tsv")}

    nearest_rows, build_rows = [], []
    for key, m in sorted(markers.items()):
        if m["tree_built"] != "yes":
            continue
        aln = f"{tree_dir}/{key}.aln.faa"
        iqtree = f"{tree_dir}/{key}.iqtree"
        if not os.path.exists(aln):
            die(f"{key}: no {aln}")
        seqs = {k: v.upper() for k, v in read_faa(aln).items()}
        columns = len(next(iter(seqs.values()))) if seqs else 0
        model = "NA"
        if os.path.exists(iqtree):
            for line in open(iqtree):
                if line.startswith("Best-fit model according to"):
                    model = line.split(":")[-1].strip()
                    break
        genera = " and ".join(cfg["outgroup_genera"])
        rooting = {"outgroup": f"outgroup {genera}",
                   "midpoint": f"midpoint ({genera} do not form a clade here)"}.get(
            rooted.get(key, ""), rooted.get(key, "NA"))
        refs = [lab for lab in seqs if (key, lab) in copies]
        for lab in sorted(lab for lab in seqs if (key, lab) in by_key_label):
            hit = by_key_label[(key, lab)]
            scored = []
            for r in refs:
                pid, n = identity(seqs[lab], seqs[r], min_columns)
                if pid is not None:
                    scored.append((pid, n, r))
            scored.sort(key=lambda t: (-t[0], t[2]))
            first = scored[0] if scored else None
            second = scored[1] if len(scored) > 1 else None
            nearest_rows.append({
                **{c: hit.get(c, "NA") for c in ("panel", "marker", "tree_key", "label", "sample", "batch", "study",
                                                 "diet", "bin", "gtdb_name", "quality", "completeness",
                                                 "contamination")},
                "nearest_reference": copies[(key, first[2])]["organism"] if first else "NA",
                "nearest_accession": copies[(key, first[2])]["accession"] if first else "NA",
                "identity_percent": f"{first[0]:.1f}" if first else "NA",
                "columns_compared": first[1] if first else "NA",
                "second_nearest": copies[(key, second[2])]["organism"] if second else "NA",
                "second_accession": copies[(key, second[2])]["accession"] if second else "NA",
                "second_identity": f"{second[0]:.1f}" if second else "NA"})
        build_rows.append({"panel": m["panel"], "marker": m["marker"], "tree_key": key, "sequences": m["sequences"],
                           "bat_sequences": m["bat_sequences"], "reference_sequences": m["reference_sequences"],
                           "reference_genomes": m["reference_genomes"], "animals": m["animals"], "bins": m["bins"],
                           "aligned_columns": columns, "model": model,
                           "bootstrap_replicates": cfg["bootstrap"], "rooting": rooting,
                           "tree_file": f"trees/{key}.contree"})
    wr(f"{out_dir}/nearest_reference.tsv", NEAREST_COLS, nearest_rows)
    wr(f"{out_dir}/tree_build.tsv", BUILD_COLS, build_rows)
    # The skipped markers stay visible beside the built ones.
    wr(f"{out_dir}/marker_summary.tsv", MARKER_COLS, list(markers.values()))
    print(f"tables: {len(nearest_rows)} bat sequences in {len(build_rows)} trees", file=sys.stderr)


# ---------------------------------------------------------------------------- entry


def main():
    if len(sys.argv) < 3:
        die(__doc__.strip())
    step, args = sys.argv[1], sys.argv[2:]
    cfg = json.loads(args[0])
    if step == "query":
        step_query(cfg, args[1])
    elif step == "reffaa":
        step_reffaa(cfg, args[1], args[2])
    elif step == "refs":
        step_refs(cfg, args[1], args[2])
    elif step == "collect":
        step_collect(cfg, args[1])
    elif step == "tables":
        step_tables(cfg, args[1], args[2])
    else:
        die(f"unknown step {step!r}")


if __name__ == "__main__":
    main()
