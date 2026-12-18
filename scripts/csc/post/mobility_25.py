"""Patch 25: mobility of the acquired resistance genes (Anbu, 2026-12-15; docs/csc/post/p25_mobility.md).

Every contig behind an acquired gene of S15k (column `contigs`, one gene-contig pair per contig) is joined to the
geNomad summaries of its animal and labelled plasmid, virus or `not listed`:

    <stage3c>/runs/<run>/genomad/gn/<run>.contigs_summary/<run>.contigs_plasmid_summary.tsv
    <stage3c>/runs/<run>/genomad/gn/<run>.contigs_summary/<run>.contigs_virus_summary.tsv

A contig in neither summary is `not listed`, which is the pipeline's chromosome call (assembly_tables.py and
bin_omes.py read the same two files and call everything else chromosome; the word `not listed` is kept here because
the summaries are the only evidence the join uses). A contig in both is labelled virus, the precedence those two
readers already use, and every such contig is counted in the check table. geNomad writes a provirus region as
`<contig>|provirus_<start>_<end>`; the part before the `|` is the contig.

Contig length comes from the animal's contig_labels.tsv.gz (the length the rest of patch 12 onwards uses), not from
the geNomad summary; where the summary gives a length as well, the two are compared in the check table. The bin of a
contig comes from the headers of the animal's refined bin FASTAs and its species from the set's GTDB-Tk bin table
(paper/work/S3c_bin_gtdb.tsv, the source of Table S3c), keyed `<run>__<bin>` as S15k's bins column is.

Outputs (OUT_DIR):
- mobility_by_gene_contig.tsv  (S15v) one row per gene and contig: animal, diet, gene unit, drug class, contig,
  contig length, bin and bin species, label, plasmid and virus score, conjugation genes and virus taxonomy;
- mobility_summary.tsv         (S15w) by diet and by gene unit, in the three animal sets: gene-contig pairs, distinct
  contigs and animals per label, with the animals of the group and the animals of the group that carry an acquired
  gene as the two denominators;
- mobility_diet_tests.tsv      (S15x) the share of animals with at least one acquired gene on a plasmid, a virus or
  either, compared between the five diets: Pearson chi-square, asymptotic p and the Benjamini-Hochberg q of that p
  (q_bh_asymptotic, the q the Results cite), with the permutation p and its q beside them, as S12af;
- mobility_checks.tsv          the headline counts of the join, for comparison with the hand-made draft.

usage: mobility_25.py S15K BY_ANIMAL STAGE3C SAMPLES BIN_GTDB SETTINGS OUT_DIR
"""
import csv
import glob
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = load("pathogen_contigs_12", "pathogen_contigs_12.py")
read, write, fmt, bh, diet_tests = P12.read, P12.write, P12.fmt, P12.bh, P12.diet_tests
DIET_ORDER = P12.DIET_ORDER

LABELS = ["plasmid", "virus", "not listed"]
MOBILE = ["plasmid", "virus", "plasmid_or_virus"]
MOBILE_OF = {"plasmid": {"plasmid"}, "virus": {"virus"}, "plasmid_or_virus": {"plasmid", "virus"}}
# The two denominators of the share: every animal of the set, and the animals of the set with an acquired gene.
DENOMINATORS = [("all animals of the set", False), ("animals of the set with an acquired gene", True)]
DEFAULTS = {"n_perm": 9999, "seed": 20261215,
            "sets": [["all", "in_all"], ["set_b_20mb", "in_set_b_20mb"], ["two_studies", "in_two_studies"]]}


def die(msg):
    sys.exit(f"mobility_25: {msg}")


def genomad_labels(stage3c, run):
    """(contig -> label, contig -> summary row) from the two geNomad summaries of one animal."""
    base = f"{stage3c}/runs/{run}/genomad/gn/{run}.contigs_summary"
    label, rows = {}, {}
    for kind in ("plasmid", "virus"):  # virus last: a contig in both summaries is labelled virus
        path = f"{base}/{run}.contigs_{kind}_summary.tsv"
        if not os.path.exists(path):
            die(f"no geNomad {kind} summary for {run}: {path}")
        for r in read(path):
            contig = r["seq_name"].split("|")[0]
            label[contig] = kind
            rows.setdefault(contig, {}).update({k: v for k, v in r.items() if k != "seq_name"})
            # A provirus row's length is the region's, not the contig's, so it is left out of the length check.
            rows[contig]["genomad_region"] = "yes" if "|" in r["seq_name"] else ""
    return label, rows


def contig_lengths(samples, run):
    path = f"{samples}/{run}/contig_labels.tsv.gz"
    if not os.path.exists(path):
        die(f"no contig labels for {run}: {path}")
    out = {}
    with gzip.open(path, "rt", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            out[r["contig"]] = r["length"]
    return out


def bin_of_contig(samples, run):
    out = {}
    for fa in sorted(glob.glob(f"{samples}/{run}/bins/refined_bins/*.fa")):
        name = os.path.basename(fa)[:-3]
        with open(fa) as h:
            for line in h:
                if line.startswith(">"):
                    out[line[1:].split()[0]] = name
    return out


def main():
    s15k_path, by_animal_path, stage3c, samples, bin_gtdb, settings, out = sys.argv[1:8]
    st = {**DEFAULTS, **json.loads(settings)}
    os.makedirs(out, exist_ok=True)

    animals = read(by_animal_path)
    meta = {r["sample"]: r for r in animals}
    sets = [(name, [r["sample"] for r in animals if r[col] == "yes"]) for name, col in st["sets"]]
    for name, members in sets:
        if not members:
            die(f"animal set {name} is empty in {by_animal_path}")
    diet_of = {r["sample"]: r["diet"] for r in animals}

    if not os.path.exists(bin_gtdb):
        die(f"no bin GTDB table {bin_gtdb}")
    species = {r["bin_id"]: r["gtdb_classification"].split(";")[-1].replace("s__", "") for r in read(bin_gtdb)}

    # ---- the join ---------------------------------------------------------------------------------------------
    calls = read(s15k_path)
    runs = sorted({r["run_accession"] for r in calls})
    unknown = [s for s in runs if s not in meta]
    if unknown:
        die(f"{len(unknown)} animals of {s15k_path} are not in {by_animal_path}: {', '.join(unknown[:5])}")
    rows, both_labels, length_mismatch, no_length, regions = [], 0, 0, 0, 0
    for run in runs:
        label, gn = genomad_labels(stage3c, run)
        both_labels += sum(1 for c in gn if gn[c].get("plasmid_score") and gn[c].get("virus_score"))
        lengths = contig_lengths(samples, run)
        bins = bin_of_contig(samples, run)
        for r in sorted((r for r in calls if r["run_accession"] == run), key=lambda r: r["gene_unit"]):
            for contig in [c for c in r["contigs"].split(";") if c]:
                g = gn.get(contig, {})
                length = lengths.get(contig, "")
                no_length += length == ""
                regions += g.get("genomad_region") == "yes"
                if length and g.get("length") and not g.get("genomad_region") and length != g["length"]:
                    length_mismatch += 1
                bid = bins.get(contig, "")
                full = f"{run}__{bid}" if bid else ""
                rows.append({
                    "run_accession": run, "host_group": r["host_group"], "diet": diet_of[run],
                    "study": meta[run]["study"], "species": meta[run]["species"],
                    "gene_unit": r["gene_unit"], "drug_class": r["drug_class"], "contig": contig,
                    "contig_length": length, "genomad_length": g.get("length", ""),
                    "bin": full, "bin_species": species.get(full, ""),
                    "label": label.get(contig, "not listed"),
                    "plasmid_score": g.get("plasmid_score", ""), "virus_score": g.get("virus_score", ""),
                    "genomad_region": g.get("genomad_region", ""),
                    "topology": g.get("topology", ""), "n_hallmarks": g.get("n_hallmarks", ""),
                    "conjugation_genes": g.get("conjugation_genes", ""), "virus_taxonomy": g.get("taxonomy", ""),
                    "in_all": meta[run]["in_all"], "in_set_b_20mb": meta[run]["in_set_b_20mb"],
                    "in_two_studies": meta[run]["in_two_studies"]})
    order = {d: i for i, d in enumerate(DIET_ORDER)}
    rows.sort(key=lambda r: (order.get(r["diet"], len(order)), r["run_accession"], r["gene_unit"], r["contig"]))
    write(f"{out}/mobility_by_gene_contig.tsv",
          ["run_accession", "host_group", "diet", "study", "species", "gene_unit", "drug_class", "contig",
           "contig_length", "genomad_length", "genomad_region", "bin", "bin_species", "label", "plasmid_score",
           "virus_score",
           "topology", "n_hallmarks", "conjugation_genes", "virus_taxonomy", "in_all", "in_set_b_20mb",
           "in_two_studies"], rows)

    # ---- summary by diet and by gene unit ---------------------------------------------------------------------
    carriers = {r["run_accession"] for r in calls}          # animals with at least one acquired gene
    with_label = {lab: {r["run_accession"] for r in rows if r["label"] == lab} for lab in LABELS}
    with_label.update({m: set().union(*(with_label[lab] for lab in MOBILE_OF[m])) for m in MOBILE})
    summary = []
    for set_name, members in sets:
        groups = [("diet", d, [a for a in members if diet_of[a] == d]) for d in DIET_ORDER]
        groups += [("gene_unit", u, members) for u in sorted({r["gene_unit"] for r in calls})]
        for grouping, name, group in groups:
            if not group:
                continue
            gset = set(group)
            mine = [r for r in rows if r["run_accession"] in gset
                    and (grouping != "gene_unit" or r["gene_unit"] == name)]
            if grouping == "gene_unit" and not mine:
                continue
            group_carriers = {r["run_accession"] for r in mine} if grouping == "gene_unit" else carriers & gset
            for lab in LABELS + ["plasmid_or_virus"]:
                sel = [r for r in mine if r["label"] in MOBILE_OF.get(lab, {lab})]
                animals_here = {r["run_accession"] for r in sel}
                summary.append({
                    "animal_set": set_name, "grouping": grouping, "name": name, "label": lab,
                    "gene_contig_pairs": len(sel), "contigs": len({(r["run_accession"], r["contig"]) for r in sel}),
                    "gene_units": len({r["gene_unit"] for r in sel}), "animals": len(animals_here),
                    "animals_in_group": len(group), "carrier_animals_in_group": len(group_carriers),
                    "share_pct_of_animals": f"{100 * len(animals_here) / len(group):.1f}",
                    "share_pct_of_carriers": fmt(100 * len(animals_here) / len(group_carriers), "{:.1f}")
                    if group_carriers else "NA"})
    write(f"{out}/mobility_summary.tsv",
          ["animal_set", "grouping", "name", "label", "gene_contig_pairs", "contigs", "gene_units", "animals",
           "animals_in_group", "carrier_animals_in_group", "share_pct_of_animals", "share_pct_of_carriers"], summary)

    # ---- the diet tests ---------------------------------------------------------------------------------------
    tests = []
    for set_name, members in sets:
        keys, res = [], {}
        for den_name, carriers_only in DENOMINATORS:
            tested = [a for a in members if not carriers_only or a in carriers]
            part = diet_tests(tested, diet_of, [((den_name, m), with_label[m]) for m in MOBILE],
                              st["n_perm"], st["seed"])
            for m in MOBILE:
                keys.append((den_name, m))
                res[(den_name, m)] = (part[(den_name, m)], tested)
        qa = bh([res[k][0]["p_asym"] for k in keys])
        qp = bh([res[k][0]["p_perm"] for k in keys])
        for k, q_a, q_p in zip(keys, qa, qp):
            r, tested = res[k]
            row = {"animal_set": set_name, "denominator": k[0], "measure": k[1],
                   "animals": r["animals"], "carrier_animals": r["carriers"], "diets": r["diets"],
                   "chi_square": fmt(r["statistic"]), "df": "NA" if r["statistic"] is None else r["df"],
                   "p_asymptotic": fmt(r["p_asym"]), "q_bh_asymptotic": fmt(q_a),
                   "p_permutation": fmt(r["p_perm"]), "q_bh": fmt(q_p),
                   "bh_family": "the six rows of the animal set (three measures x two denominators)",
                   "n_perm": st["n_perm"], "seed": st["seed"]}
            for d in DIET_ORDER:
                dm = [a for a in tested if diet_of[a] == d]
                row[f"{d}_carriers_of_n"] = f"{len([a for a in dm if a in with_label[k[1]]])}/{len(dm)}" if dm else "NA"
            tests.append(row)
    write(f"{out}/mobility_diet_tests.tsv",
          ["animal_set", "denominator", "measure", "animals", "carrier_animals", "diets", "chi_square", "df",
           "p_asymptotic", "q_bh_asymptotic", "p_permutation", "q_bh", "bh_family", "n_perm", "seed"]
          + [f"{d}_carriers_of_n" for d in DIET_ORDER], tests)

    # ---- checks -----------------------------------------------------------------------------------------------
    checks = [("gene-contig pairs", len(rows))]
    checks += [(f"pairs labelled {lab}", sum(1 for r in rows if r["label"] == lab)) for lab in LABELS]
    checks += [("distinct contigs", len({(r["run_accession"], r["contig"]) for r in rows})),
               ("animals with an acquired gene", len(carriers)),
               ("animals with an acquired gene on a plasmid contig", len(with_label["plasmid"])),
               ("animals with an acquired gene on a virus contig", len(with_label["virus"])),
               ("contigs of these animals in both geNomad summaries (labelled virus)", both_labels),
               ("contigs with no length in contig_labels.tsv.gz", no_length),
               ("pairs on a geNomad provirus region (length not compared)", regions),
               ("contigs whose geNomad length differs from contig_labels.tsv.gz", length_mismatch)]
    checks += [(f"animals with an acquired gene on a plasmid contig, {d}",
                f"{len([a for a in with_label['plasmid'] if diet_of[a] == d])}/"
                f"{len([a for a in carriers if diet_of[a] == d])}") for d in DIET_ORDER]
    write(f"{out}/mobility_checks.tsv", ["measure", "value"],
          [{"measure": k, "value": v} for k, v in checks])
    for k, v in checks:
        print(f"{k}\t{v}")


if __name__ == "__main__":
    main()
