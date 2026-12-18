"""The two tables the author asked for, on the collected tree sequences.

  nearest_reference.tsv   every hit with its nearest reference and that reference's species, by
                          DIAMOND blastp of the hit proteins against the marker's own reference set
                          in the tree (the pinned panel references and the proteins of the 59 pinned
                          plant reference genomes; the decoy outgroups are not references and are
                          excluded from the search);
  heatmap_marker_by_animal.tsv
                          marker x animal, the nearest reference species and the identity of that
                          animal's best hit of the marker, the heat map grid;
  bat_diet_comparison.tsv
                          plant-eating against insect-eating public bats per marker: the identity of
                          each sample's best hit, the animal as the unit, Mann-Whitney U without
                          correction beside Holm over the 16 markers (contig rules definition 10,
                          except that the unit here is the public bat sample, since the comparison
                          is between the public bats' two diet groups).

A sample enters a marker's comparison only when it carries the marker, so the test is about how
close the carried copy is to a plant-pathogen reference, not about how often the marker is carried.

usage: tables.py <settings json> <out dir>
"""
import collections
import csv
import importlib.util
import json
import os
import statistics
import subprocess
import sys


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rd(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def write(path, rows, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)", file=sys.stderr)


def main():
    settings, outdir = sys.argv[1], sys.argv[2]
    cfg = json.load(open(settings))
    stats = load_module(cfg["stats_module"], "supplement_s10")
    work = f"{outdir}/work"
    os.makedirs(work, exist_ok=True)

    hits = rd(f"{outdir}/tree_sequences.tsv")
    members = rd(f"{outdir}/tree_members.tsv")
    markers = [r["marker"] for r in rd(f"{outdir}/marker_summary.tsv")]

    organism = {}
    refs_by_marker = collections.defaultdict(list)
    for m in members:
        if m["role"] == "outgroup":
            continue
        organism[m["tree_label"]] = m["organism"]
        refs_by_marker[m["marker"]].append(m["tree_label"])

    # ---- nearest reference, per marker -----------------------------------
    nearest = {}
    for marker in markers:
        seqs = dict(read_fasta(f"{outdir}/sequences/{marker}.faa"))
        hit_labels = [h["tree_label"] for h in hits if h["marker"] == marker]
        qpath, dpath = f"{work}/{marker}.query.faa", f"{work}/{marker}.refs.faa"
        with open(qpath, "w") as fh:
            for lab in hit_labels:
                fh.write(f">{lab}\n{seqs[lab]}\n")
        with open(dpath, "w") as fh:
            for lab in refs_by_marker[marker]:
                fh.write(f">{lab}\n{seqs[lab]}\n")
        subprocess.run(cfg["nice"] + [cfg["diamond"], "makedb", "--in", dpath,
                                      "-d", f"{work}/{marker}.refs", "--quiet"], check=True)
        subprocess.run(cfg["nice"] + [
            cfg["diamond"], "blastp", "-q", qpath, "-d", f"{work}/{marker}.refs",
            "-o", f"{work}/{marker}.nearest.tsv", "--very-sensitive", "--max-target-seqs", "1",
            "--threads", str(cfg["threads"]), "--quiet",
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "evalue",
            "bitscore"], check=True)
        best = {}
        for row in csv.reader(open(f"{work}/{marker}.nearest.tsv"), delimiter="\t"):
            q, s, pid, qc, sc, ev, bits = row
            key = (float(ev), -float(bits))
            if q not in best or key < best[q][0]:
                best[q] = (key, s, float(pid), float(qc), float(sc))
        for lab in hit_labels:
            if lab in best:
                _k, s, pid, qc, sc = best[lab]
                nearest[lab] = (organism[s], s, pid, qc, sc)
            else:
                nearest[lab] = ("NA", "NA", float("nan"), float("nan"), float("nan"))

    rows = []
    for h in hits:
        sp, lab, pid, qc, sc = nearest[h["tree_label"]]
        r = dict(h)
        r["nearest_reference_species"] = sp
        r["nearest_reference"] = lab
        r["nearest_reference_identity"] = "NA" if pid != pid else f"{pid:.1f}"
        r["nearest_reference_query_cover"] = "NA" if qc != qc else f"{qc:.1f}"
        r["nearest_reference_subject_cover"] = "NA" if sc != sc else f"{sc:.1f}"
        rows.append(r)
    write(f"{outdir}/nearest_reference.tsv", rows, list(rows[0]))

    # ---- the heat map grid: marker x animal -------------------------------
    best_hit = {}
    for r in rows:
        if r["nearest_reference_identity"] == "NA":
            continue
        key = (r["marker"], r["cohort"], r["sample"])
        pid = float(r["nearest_reference_identity"])
        if key not in best_hit or pid > best_hit[key][0]:
            best_hit[key] = (pid, r)

    grid = []
    animals = sorted({(r["sample"], r["sample_id"], r["host"])
                      for r in rows if r["cohort"] == "animals"})
    for marker in markers:
        for run, sid, host in animals:
            cell = best_hit.get((marker, "animals", run))
            grid.append(dict(
                marker=marker, run_accession=run, sample_id=sid, host=host,
                hits=sum(1 for r in rows if r["marker"] == marker and r["sample"] == run),
                nearest_reference_species=cell[1]["nearest_reference_species"] if cell else "NA",
                identity=f"{cell[0]:.1f}" if cell else "NA",
                genus=cell[1]["genus"] if cell else "NA",
                bin=cell[1]["bin"] if cell else "NA"))
    write(f"{outdir}/heatmap_marker_by_animal.tsv", grid, list(grid[0]))

    # ---- plant-eating against insect-eating public bats -------------------
    comp, pvals = [], []
    for marker in markers:
        vals = {}
        for r in rows:
            if r["cohort"] != "public_bats" or r["marker"] != marker:
                continue
            if r["nearest_reference_identity"] == "NA":
                continue
            key = (r["diet_group"], r["sample"])
            pid = float(r["nearest_reference_identity"])
            vals[key] = max(vals.get(key, pid), pid)
        plant = [v for (g, _s), v in vals.items() if g == "plant_eating"]
        insect = [v for (g, _s), v in vals.items() if g == "insect_eating"]
        p = stats.mann_whitney(plant, insect)[1] if plant and insect else float("nan")
        delta, lo, hi = (stats.cliffs_delta_ci(plant, insect)
                         if plant and insect else (float("nan"),) * 3)
        pvals.append(p)
        comp.append(dict(
            marker=marker,
            plant_eating_samples=len(plant), insect_eating_samples=len(insect),
            plant_eating_median=stats.fmt(statistics.median(plant), 1) if plant else "NA",
            plant_eating_range=stats.med_range(plant, 1) if plant else "NA",
            insect_eating_median=stats.fmt(statistics.median(insect), 1) if insect else "NA",
            insect_eating_range=stats.med_range(insect, 1) if insect else "NA",
            cliffs_delta=stats.fmt(delta) if delta == delta else "NA",
            cliffs_delta_ci=(f"{stats.fmt(lo)} to {stats.fmt(hi)}" if delta == delta else "NA"),
            p_uncorrected=stats.fmt_p(p) if p == p else "NA"))
    # Holm over the markers a test exists for: a marker no insect-eating sample carries has no
    # p value to correct. The family is recorded in `markers_tested` beside the 16 candidates, and
    # Holm over all 16 with a placeholder p of 1 for the untestable markers is reported too, since
    # the author asked for the correction over the 16.
    tested = [i for i, row in enumerate(comp) if row["p_uncorrected"] != "NA"]
    qs = stats.holm([pvals[i] for i in tested])
    q16 = stats.holm([pvals[i] if i in set(tested) else 1.0 for i in range(len(comp))])
    for row in comp:
        row["markers_tested"] = len(tested)
        row["p_holm"] = "NA"
        row["p_holm_over_16"] = "NA"
    for i, q in zip(tested, qs):
        comp[i]["p_holm"] = stats.fmt_p(q)
        comp[i]["p_holm_over_16"] = stats.fmt_p(q16[i])
    write(f"{outdir}/bat_diet_comparison.tsv", comp, list(comp[0]))


if __name__ == "__main__":
    main()
