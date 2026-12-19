"""Patch 35 (scripts/csc/post/rules/p35_phibase_rule.smk; Anbu, 2026-12-17): the PHI-base hit rule of the virulence
host lens moves from identity >= 80 % over >= 60 aa to identity >= 80 % over >= 70 % of the reference protein, and the
current rule is kept as a check. CHECK ONLY (17 December): the paper's lens tables stay on the rule of
`paper_rule` (current) and the other rule is built beside them; nothing here feeds a table of the paper.

usage:
  phibase_rule_35.py counts S3F RUNS_FILE BINNING_DIR PHI_META PHI_FAA GUTREL LENS_BY_BIN CONTIG_LABELS SETTINGS OUT_DIR
  phibase_rule_35.py diets BY_SAMPLE_CURRENT BY_SAMPLE_NEW TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR
  phibase_rule_35.py s14 RULE BY_BIN CONTIGS S4 EXCLUDED P11_SAMPLES TAXA_BY_ANIMAL SAMPLES SAMPLES_DIR SETTINGS OUT_DIR

counts  One pass over <S3F>/runs/<run>/phibase_genes/hits.tsv.gz (DIAMOND: qseqid sseqid pident length qlen slen qstart
        qend sstart send evalue bitscore) of every run.
  hit_rule_counts.tsv        the rows under each rule of `rules` (settings), over all contigs and over the contigs the
                             bacteria-only filter keeps, and the rows only one of the two lens rules keeps; with the
                             counts of `expected_counts` beside them (Anbu's awk counts, all contigs)
  plant_diagnostic_genes.tsv per lens rule (current, new): every PHI-base gene with a plant-lens diagnostic hit (label
                             plant, diagnostic under the filter the plant lens reads), bacteria-only contigs as the
                             text: hits, contigs, animals, analysed bins, the GTDB-Tk genera of those bins with their bin
                             counts, hits on no analysed bin; most hits first
        The label, the diagnostic filters, the bacterial split and the gene names are virulence_lens.py's own
        (virulence_lens_common.host_label / gut_homologs, phibase_domain.protein_domains / protein_gene_species), so a
        hit counted here is a hit of the lens tables.

diets   S14o: for each rule (BY_SAMPLE_CURRENT and BY_SAMPLE_NEW: virulence_lens_by_sample.tsv of the two rules) and contig layer (all; bacteria_only), the measures of `diet_measures` (all
        PHI-base hits, plant-host hits, plant-diagnostic hits, plant-diagnostic hits from bacterial reference genes)
        per Mb of screened contigs (set_b_mb of patch 12's by_animal.tsv, as S14k): per diet the animals, median and
        quartiles, and the tie-corrected Kruskal-Wallis H, df, asymptotic p and permutation p, in each animal set of
        patch 12 (all, set_b_20mb, two_studies); BH q over the measures of a rule, layer and set (q_bh) and over every
        test row (q_bh_all). `expected_check` is Anbu's check on the current rule; the row it names gets agrees yes/no
        and a difference is printed, not fatal.

s14     S14p-S14r, the check versions of S14h, S14k and S14l WITH the plant lens, for one rule (RULE) from that rule's
        virulence_lens_by_bin.tsv and _contigs.tsv: paper_tables_11.py lens and relative_14.py lens / lens_tests run
        unchanged (imported), and the plant lens added beside them here, so the paper's S14h, S14k and S14l and their
        scripts are not touched. Writes s14h.tsv (S14h + {sc}plant_diagnostic_hits{layer}), s14k.tsv (S14k + the plant
        rows: relative_14.py lens run on a copy of the bin table whose human columns hold the plant-lens hits, the rows
        renamed back, so every statistic is relative_14.py's own) and s14l.tsv (relative_14.py lens_tests with the plant
        lens added to settings lens_tests), each with a leading `rule` column, plus lens_by_bin.tsv.

Standard library only (and the first manuscript's helpers under workflow/scripts). Reads only; writes into OUT_DIR.
"""
import csv
import glob
import gzip
import importlib.util
import json
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))
FMS = os.path.join(HERE, "..", "..", "..", "workflow", "scripts")


def load(name, file):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, file))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = load("pathogen_contigs_12", "pathogen_contigs_12.py")
R14 = load("relative_14", "relative_14.py")
read, write, fmt, median, quantile = P12.read, P12.write, P12.fmt, P12.median, P12.quantile
DIET_ORDER = P12.DIET_ORDER
DEFAULTS = {"lens_rules": ["current", "new"], "paper_rule": "current",
            "rules": {"new": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.7,
                              "reference_fraction_of": "alignment"},
                      "current": {"min_identity": 80, "min_aln": 60, "min_reference_fraction": 0,
                                  "reference_fraction_of": "alignment"},
                      "new_span": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.7,
                                    "reference_fraction_of": "span"},
                      "new_reference_80": {"min_identity": 80, "min_aln": 0, "min_reference_fraction": 0.8,
                                       "reference_fraction_of": "alignment"}},
            "expected_counts": {}, "lens_filter": {"plant": "all"}, "commensal_gut_relatives": [],
            "diet_measures": ["phibase_hits", "plant_hits", "plant_diagnostic_hits",
                              "bacterial_plant_diagnostic_hits"],
            "n_perm": 10000, "seed": 7, "expected_check": {}}


def die(msg):
    sys.exit(f"phibase_rule_35: {msg}")


def passes(f, r):
    """virulence_lens.py's phibase_hit() under rule r (the same arithmetic)."""
    if float(f[2]) < float(r["min_identity"]) or int(f[3]) < int(r["min_aln"]):
        return False
    frac = float(r.get("min_reference_fraction", 0))
    if frac:
        covered = int(f[3]) if r.get("reference_fraction_of", "alignment") == "alignment" \
            else abs(int(f[9]) - int(f[8])) + 1
        return covered >= frac * int(f[5])
    return True


# ---- counts ----------------------------------------------------------------------------------------------------------
def counts(s3f, runs_file, binw, phimeta, phifaa, gutrel, lens_by_bin, labels, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    sys.path.insert(0, FMS)
    from virulence_lens_common import host_label, gut_homologs  # noqa: E402
    from phibase_domain import Taxonomy, protein_domains, protein_gene_species  # noqa: E402
    from contig_domain_common import excluded_contigs  # noqa: E402

    rules = st["rules"]
    for k in st["lens_rules"]:
        if k not in rules:
            die(f"lens rule {k} is not in rules {sorted(rules)}")
    runs = [line.strip() for line in open(runs_file) if line.strip()]
    label_of = {r["protein_id"]: host_label(r) for r in csv.DictReader(open(phimeta), delimiter="\t")}
    has_gut, has_com = gut_homologs(gutrel, set(st["commensal_gut_relatives"]))
    plant_filter = st["lens_filter"].get("plant", "all")
    diagnostic = (lambda p: p not in has_gut) if plant_filter == "all" else (lambda p: p not in has_com)
    tax = Taxonomy(st["taxonomy_nodes"], st["taxonomy_names"])
    bacterial = {p for p, d in protein_domains(phifaa, None, None, tax).items() if "Bacteria" in d}
    gene_species = protein_gene_species(phifaa, None, None, tax)
    drop = excluded_contigs(labels) if labels != "none" else {}

    bin_of = {}
    for fa in sorted(glob.glob(f"{binw}/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        label = os.path.basename(fa)[:-3]
        with open(fa) as h:
            for line in h:
                if line.startswith(">"):
                    bin_of[(run, line[1:].split()[0])] = label
    genus_of = {}
    for r in read(lens_by_bin):
        genus_of[(r["run_accession"], r["bin"])] = r.get("gtdb_genus", "") or "(no GTDB-Tk genus)"

    n = Counter()                      # (rule, layer) -> rows
    only = Counter()                   # (which, layer) -> rows kept by one lens rule alone
    genes = {k: defaultdict(lambda: {"hits": 0, "contigs": set(), "animals": set(), "bins": set(), "unbinned": 0})
             for k in st["lens_rules"]}
    missing = []
    for run in runs:
        path = f"{s3f}/runs/{run}/phibase_genes/hits.tsv.gz"
        if not os.path.exists(path):
            missing.append(run)
            continue
        with gzip.open(path, "rt") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                contig = f[0].rsplit("_", 1)[0]
                kept = contig not in drop.get(run, ())
                layers = ("all", "bacteria_only") if kept else ("all",)
                for lay in layers:
                    n[("raw", lay)] += 1
                ok = {k: passes(f, r) for k, r in rules.items()}
                for k, v in ok.items():
                    if v:
                        for lay in layers:
                            n[(k, lay)] += 1
                a, b = st["lens_rules"][:2]
                for lay in layers:
                    if ok[a] and not ok[b]:
                        only[(f"{a}_only", lay)] += 1
                    if ok[b] and not ok[a]:
                        only[(f"{b}_only", lay)] += 1
                protein = f[1].split("#")[0]
                if not kept or label_of.get(protein, "generic") != "plant" or not diagnostic(protein):
                    continue
                key = bin_of.get((run, contig))
                for k in st["lens_rules"]:
                    if not ok[k]:
                        continue
                    for gene, species, domain in sorted(gene_species.get(protein, {("", "", "")})) or [("", "", "")]:
                        g = genes[k][(gene or "(no gene name)", species, "yes" if protein in bacterial else "no")]
                        g["hits"] += 1
                        g["contigs"].add((run, contig))
                        g["animals"].add(run)
                        if key is not None and (run, key) in genus_of:
                            g["bins"].add((run, key))
                        else:
                            g["unbinned"] += 1
    if missing:
        print(f"WARNING: {len(missing)} runs have no phibase_genes/hits.tsv.gz: {missing[:5]}")

    exp = st["expected_counts"]
    rows = []
    for k in ["raw"] + list(rules):
        r = rules.get(k, {})
        desc = "every DIAMOND row (--id 50, e-value 1e-5, one target)" if k == "raw" else (
            f"identity >= {r['min_identity']} %"
            + (f", alignment >= {r['min_aln']} aa" if int(r["min_aln"]) else "")
            + (f", {r['reference_fraction_of']} >= {float(r['min_reference_fraction']):g} of the reference length"
               if float(r.get("min_reference_fraction", 0)) else ""))
        role = ("rule of the paper's lens tables" if k == st["paper_rule"] else
                "built beside the paper's lens tables" if k in st["lens_rules"] else "count only")
        e = exp.get(k, "")
        rows.append({"rule": k, "role": role if k != "raw" else "", "definition": desc,
                     "hits_all_contigs": n[(k, "all")], "hits_bacteria_only": n[(k, "bacteria_only")],
                     "expected_all_contigs": e, "agrees": ("yes" if str(e) == str(n[(k, "all")]) else "no") if e != "" else ""})
    for which in (f"{st['lens_rules'][0]}_only", f"{st['lens_rules'][1]}_only"):
        rows.append({"rule": which, "role": "kept by one lens rule and not the other",
                     "definition": f"rows {which.replace('_only', '')} keeps and the other lens rule drops",
                     "hits_all_contigs": only[(which, "all")], "hits_bacteria_only": only[(which, "bacteria_only")],
                     "expected_all_contigs": "", "agrees": ""})
    os.makedirs(out, exist_ok=True)
    write(f"{out}/hit_rule_counts.tsv", ["rule", "role", "definition", "hits_all_contigs", "hits_bacteria_only",
                                         "expected_all_contigs", "agrees"], rows)
    for r in rows:
        print(f"  {r['rule']}: {r['hits_all_contigs']} rows (bacteria-only {r['hits_bacteria_only']})"
              + (f", expected {r['expected_all_contigs']} ({r['agrees']})" if r["expected_all_contigs"] != "" else ""))
        if r["agrees"] == "no":
            print(f"WARNING: {r['rule']}: {r['hits_all_contigs']} rows, expected {r['expected_all_contigs']}")

    grows = []
    for k in st["lens_rules"]:
        for (gene, species, bact), g in genes[k].items():
            gen = Counter(genus_of[b] for b in g["bins"])
            grows.append({"rule": k, "gene": gene, "source_species": species, "bacterial_reference": bact,
                          "hits": g["hits"], "contigs": len(g["contigs"]), "animals": len(g["animals"]),
                          "analysed_bins": len(g["bins"]), "hits_on_no_analysed_bin": g["unbinned"],
                          "bin_genera": ";".join(f"{x} ({c})" for x, c in sorted(gen.items(), key=lambda t: (-t[1], t[0])))})
    grows.sort(key=lambda r: (st["lens_rules"].index(r["rule"]), -r["hits"], -r["animals"], r["gene"].lower()))
    write(f"{out}/plant_diagnostic_genes.tsv",
          ["rule", "gene", "source_species", "bacterial_reference", "hits", "contigs", "animals", "analysed_bins",
           "hits_on_no_analysed_bin", "bin_genera"], grows)
    for k in st["lens_rules"]:
        top = [r for r in grows if r["rule"] == k][:10]
        print(f"plant-diagnostic genes, {k}: " + "; ".join(f"{r['gene']} ({r['source_species']}) {r['hits']} hits, "
                                                          f"{r['animals']} animals, {r['bin_genera'] or 'no analysed bin'}"
                                                          for r in top))


# ---- diets (S14o) ----------------------------------------------------------------------------------------------------
def diets(first_path, second_path, taxa_by_animal, samples_path, sdir, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    meta, set_names, sheet = R14.animals_of(taxa_by_animal, samples_path, sdir)
    diet_of = {s: meta[s]["diet"] for s in meta}
    rows = []
    for rule, path in zip(st["lens_rules"], (first_path, second_path)):
        tab = read(path)
        layers = [("all", "")] + ([("bacteria_only", "_bacteria_only")]
                                  if tab and all(m + "_bacteria_only" in tab[0] for m in st["diet_measures"]) else [])
        miss = [m for m in st["diet_measures"] if tab and m not in tab[0]]
        if miss:
            die(f"{path} has no column {miss}")
        by_sample = {}
        for r in tab:
            sr = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
            if sr is not None and sr["sample"] in meta:
                by_sample[sr["sample"]] = r
        absent = [s for s in meta if s not in by_sample]
        if absent:
            die(f"{len(absent)} animals of {taxa_by_animal} have no row in {path} (e.g. {absent[:3]})")
        for layer, suf in layers:
            for set_name in set_names:
                members = [s for s in meta if set_name in meta[s]["sets"]]
                if not members:
                    continue
                vals = [(m, {s: float(by_sample[s].get(m + suf) or 0) / meta[s]["screened_mb"] for s in members})
                        for m in st["diet_measures"]]
                res = P12.kw_tests(members, diet_of, vals, st["n_perm"], st["seed"])
                block = []
                for m, v in vals:
                    t = res[m]
                    row = {"rule": rule, "contig_layer": layer, "animal_set": set_name, "measure": m,
                           "source_column": m + suf, "scale": "per Mb of screened contigs (set_b_mb)",
                           "animals": t["animals"], "diets": t["diets"]}
                    for d in DIET_ORDER:
                        dv = [v[s] for s in members if diet_of[s] == d]
                        row[f"{d}_animals"] = len(dv)
                        row[f"{d}_median"] = fmt(median(dv)) if dv else "NA"
                        row[f"{d}_q1"] = fmt(quantile(dv, 0.25)) if dv else "NA"
                        row[f"{d}_q3"] = fmt(quantile(dv, 0.75)) if dv else "NA"
                    row.update({"H": fmt(t["H"]), "df": t["df"] if t["H"] is not None else "NA",
                                "p_asymptotic": fmt(t["p_asym"]), "p_permutation": fmt(t["p_perm"]),
                                "n_perm": st["n_perm"], "_p": t["p_asym"]})
                    block.append(row)
                for row, q in zip(block, P12.bh([r["_p"] for r in block])):
                    row["q_bh"] = fmt(q)
                rows += block
    for row, q in zip(rows, P12.bh([r["_p"] for r in rows])):
        row["q_bh_all"] = fmt(q)
    ex = st["expected_check"]
    for row in rows:
        row["agrees_with_expected_check"] = ""
    if ex:
        hits = [r for r in rows if r["rule"] == ex.get("rule") and r["measure"] == ex.get("measure")
                and r["animal_set"] == ex.get("animal_set")]
        for r in hits:
            got = {d: r[f"{d}_median"] for d in ex.get("medians", {})}
            same = r["H"] != "NA" and all(got[d] != "NA" and abs(float(got[d]) - float(v)) < 0.005
                                          for d, v in ex["medians"].items()) \
                and abs(float(r["H"]) - float(ex["H"])) < 0.05 and abs(float(r["p_asymptotic"]) - float(ex["p"])) < 0.0005
            r["agrees_with_expected_check"] = "yes" if same else "no"
            print(f"expected check ({ex.get('rule')}, {ex.get('measure')}, {ex.get('animal_set')}), layer "
                  f"{r['contig_layer']}: medians {got} H {r['H']} p {r['p_asymptotic']} -> "
                  f"{'agrees' if same else 'DIFFERS from ' + json.dumps(ex)}")
    cols = [c for c in rows[0] if c != "_p" and not c.startswith("q_bh") and c != "agrees_with_expected_check"]
    i = cols.index("p_asymptotic") + 1
    cols = cols[:i] + ["q_bh", "q_bh_all"] + cols[i:] + ["agrees_with_expected_check"]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/phibase_rule_diet_tests.tsv", cols, rows)
    for r in rows:
        if r["animal_set"] == "all":
            print(f"  {r['rule']} {r['contig_layer']} {r['measure']}: "
                  + ", ".join(f"{d} {r[f'{d}_median']}" for d in DIET_ORDER)
                  + f"; H {r['H']}, p {r['p_asymptotic']}, q {r['q_bh']}")


# ---- s14 (S14p-S14r): S14h, S14k and S14l with the plant lens, for one rule -------------------------------------------
PLANT_FROM_HUMAN = ("human", "plant")      # relative_14.py lens counts human and animal; the plant rows borrow human's


def s14(rule, by_bin, contigs, s4, excluded, p11_samples, taxa_by_animal, samples_path, sdir, settings_json, out):
    import shutil
    import tempfile
    st = {**DEFAULTS, **json.loads(settings_json)}
    p11 = load("paper_tables_11", "paper_tables_11.py")
    p11_set, p14_set = st["p11"], st["p14"]
    os.makedirs(out, exist_ok=True)

    def with_rule(rows):
        return [{"rule": rule, **r} for r in rows]

    with tempfile.TemporaryDirectory(dir=out) as tmp:
        # S14g / S14h, paper_tables_11.py lens itself, then the plant lens's diagnostic hits beside human and animal
        p11.lens(by_bin, contigs, s4, excluded, p11_samples, json.dumps(p11_set), tmp)
        bins, diets_ = read(f"{tmp}/lens_by_bin.tsv"), read(f"{tmp}/lens_by_diet.tsv")
        layers = [""] + (["_bacteria_only"] if bins and "vfdb_hits_bacteria_only" in bins[0] else [])
        cols = [p11.diag_col(sc, "plant", p11_set) for sc in p11.SCOPES]
        miss = [c + lay for c in cols for lay in layers if bins and c + lay not in bins[0]]
        if miss:
            die(f"{by_bin} has no column {miss}")
        for d in diets_:
            mine = [b for b in bins if d["diet"] == "all" or b["diet"] == d["diet"]]
            for sc, c in zip(p11.SCOPES, cols):
                for lay in layers:
                    d[f"{sc}plant_diagnostic_hits{lay}"] = sum(int(float(b.get(c + lay) or 0)) for b in mine)
        write(f"{out}/s14h.tsv", ["rule"] + list(diets_[0]), with_rule(diets_))
        shutil.copyfile(f"{tmp}/lens_by_bin.tsv", f"{out}/lens_by_bin.tsv")

        # S14k: relative_14.py lens as it is, then again on a copy whose human columns hold the plant lens
        R14.lens(f"{out}/lens_by_bin.tsv", taxa_by_animal, samples_path, sdir, json.dumps(p14_set), f"{tmp}/k")
        krows = read(f"{tmp}/k/lens_relative_by_diet.tsv")
        swap = {}
        for sc in p11.SCOPES:
            src_h = p11.diag_col(sc, "human", {"lens_filter": {"human": "all"}})
            for lay in layers:
                swap[src_h + lay] = p11.diag_col(sc, "plant", p11_set) + lay
        moved = [{**b, **{h: b[pl] for h, pl in swap.items()}} for b in bins]
        write(f"{tmp}/plant_as_human.tsv", list(bins[0]) + [h for h in swap if h not in bins[0]], moved)
        R14.lens(f"{tmp}/plant_as_human.tsv", taxa_by_animal, samples_path, sdir,
                 json.dumps({**p14_set, "lens_filter": {**p14_set.get("lens_filter", {}), "human": "all"}}), f"{tmp}/kp")
        human_names = {f"{sc}human_diagnostic_hits" for sc in p11.SCOPES}
        plant = []
        for r in read(f"{tmp}/kp/lens_relative_by_diet.tsv"):
            base = r["measure"][:-len("_bacteria_only")] if r["measure"].endswith("_bacteria_only") else r["measure"]
            if base in human_names:
                plant.append({**r, "measure": r["measure"].replace("human_", "plant_"),
                              "source_column": swap.get(r["source_column"], r["source_column"])})
        if not plant:
            die("relative_14.py lens wrote no human-lens row to carry the plant lens")
        write(f"{out}/s14k.tsv", ["rule"] + list(krows[0]), with_rule(krows + plant))

        # S14l: relative_14.py lens_tests with the plant lens in its measures
        R14.lens_tests(f"{out}/lens_by_bin.tsv", taxa_by_animal, samples_path, sdir,
                       json.dumps({**p14_set, "lens_tests": st["lens_tests"]}), f"{tmp}/l")
        lrows = read(f"{tmp}/l/lens_diet_tests.tsv")
        write(f"{out}/s14l.tsv", ["rule"] + list(lrows[0]), with_rule(lrows))
    print(f"s14 ({rule}): S14h {len(diets_)} diet rows with the plant lens, S14k {len(krows)} + {len(plant)} plant rows, "
          f"S14l {len(lrows)} rows -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("counts", "diets", "s14"):
        die(__doc__)
    if sys.argv[1] == "counts" and len(sys.argv) == 12:
        counts(*sys.argv[2:])
    elif sys.argv[1] == "diets" and len(sys.argv) == 9:
        diets(*sys.argv[2:])
    elif sys.argv[1] == "s14" and len(sys.argv) == 13:
        s14(*sys.argv[2:])
    else:
        die(__doc__)
