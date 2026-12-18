"""Bat diet function check, target `bat_diet_function_check`: insect-eating against fruit- or plant-eating bats on the
41 bats (18 Nathusius' bats of this study + 23 public bat samples), exploratory.

Reads only committed tables and the existing gene tables; nothing is annotated, binned or called again, and the
public bat run (results/public_bats, results/public_bat_function_set_b) is read, never written.

1. diet_table.tsv          one row per bat: sample, species, study, wild/captive, diet class and its source,
                           bacterial share of reads and of the assembly, set B megabases, bins.
2. function_per_animal.tsv genes and genes per megabase of set B contig (>= 1.5 kb) for the 13 S5e / S10c marker
                           families (B_clean_density for this study's bats, unfiltered for the public bats), and chitinase
                           (GH18/GH19) genes per megabase on contigs carrying at least 1, 2 or 3 of them.
   chitinase_bins_by_animal.tsv / chitinase_bins_by_group.tsv
                           bins of the analysis set with >= 1/2/3 chitinase genes and with the v2b chitinase-specialist
                           call (bin_function_table.tsv for this study; the same rule recounted from the public gene
                           table for the public bats); chitinase_bin_recount_check.tsv tests that recount on this
                           study's bat bins against bin_function_table.tsv.
3. tests.tsv               insect-eating vs fruit-/plant-eating, animal as the unit, Mann-Whitney U (supplement_s10.py),
                           Holm over the 13 families of the same arm and animal set, Cliff's delta with a stratified
                           percentile bootstrap 95 % interval; two arms (`labelled`: only bats with a diet label in the
                           repository; `nathusius_as_insect`: plus the 18 Nathusius' bats under the constant of
                           cross_cohort_function.py, not a data label) x the fixed animal sets.
4. confounding.tsv         diet class against study, wild/captive, bacterial share band and host species, animals per cell.
   figure: genes_per_mb.png / .pdf

usage: bat_diet_function_check.py <settings.json> <out dir>
"""
import csv
import glob
import gzip
import importlib.util
import json
import math
import os
import statistics
import sys
import zlib
from collections import Counter, defaultdict

csv.field_size_limit(10**9)

OWN_STUDY = "PRJNA1204523"
OWN_HOST = "Nathusius bat"
OWN_SPECIES = "Pipistrellus nathusii"
CLEAN = "B_clean_density"
INSECT, PLANT, OTHER, NOLABEL = "insect-eating", "fruit- or plant-eating", "other", "no diet label in repository"
DIET_CLASS = {"insectivory": INSECT, "frugivory": PLANT, "nectarivory": PLANT}
COPENHAGEN = "PRJNA415003"
GUANGDONG_STUDY = "PRJNA954561"
MIN_MB = 10.0
N_BOOT = 10000
SEED = 20261127
CHIT_FAMILY = "chitin"
CHIT_IDS = ["GH18", "GH19"]
CHIT_SUPPORT = ["CBM5", "CBM12"]
THRESHOLDS = (1, 2, 3)
EXPECT = {"chitin": INSECT, "uric_acid": INSECT, "starch": PLANT, "cellulose": PLANT, "hemicellulose": PLANT,
          "pectin": PLANT, "host_glycan_mucin": "none (no direction stated)"}
SHARE_BANDS = ((5, "< 5 %"), (20, "5 to < 20 %"), (50, "20 to < 50 %"), (101, ">= 50 %"))


def die(msg):
    sys.exit(f"bat_diet_function_check: {msg}")


def rd(path):
    op = gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")
    with op as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write_tsv(path, cols, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})
    print(f"wrote {path} ({len(rows)} rows)")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def f3(x, d=3):
    return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{d}f}"


def fp(p):
    return "NA" if p is None else (f"{p:.2e}" if p < 1e-4 else f"{p:.4f}")


def is_chit(cazys):
    pref = tuple(f"{i}_" for i in CHIT_IDS)
    return sum(1 for t in cazys if t in CHIT_IDS or t.startswith(pref)) > 0


def is_support(cazys):
    pref = tuple(f"{i}_" for i in CHIT_SUPPORT)
    return any(t in CHIT_SUPPORT or t.startswith(pref) for t in cazys)


def bin_fastas(pattern, id_of):
    """(run, contig) -> bin id and bin id -> bp, from refined-bin FASTAs."""
    contig_bin, bin_bp = {}, Counter()
    for fa in sorted(glob.glob(pattern)):
        bid, run = id_of(fa)
        cur = None
        for line in open(fa):
            if line.startswith(">"):
                cur = line[1:].split()[0]
                contig_bin[(run, cur)] = bid
            else:
                bin_bp[bid] += len(line.strip())
    return contig_bin, bin_bp


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    S = json.load(open(sys.argv[1]))
    out = sys.argv[2].rstrip("/")
    os.makedirs(out, exist_ok=True)
    st = load("supplement_s10", S["s10"])
    fb = load("function_b_clean_density", S["fbcd"])
    sys.path.insert(0, os.path.dirname(os.path.abspath(S["fbcd"])))
    from contig_rules_common import ContigRules, PRIMARY_TIER  # noqa: E402
    from contig_domain_common import contig_domains  # noqa: E402
    import numpy as np

    # ---------------- animals ----------------------------------------------------------------------------------
    s1 = [r for r in rd(S["s1"]) if r["host"] == OWN_HOST]
    if len(s1) != 18:
        die(f"{len(s1)} Nathusius' bats in S1, expected 18")
    s11a = list(rd(S["s11a"]))
    if len(s11a) != 23:
        die(f"{len(s11a)} public bats in S11a, expected 23")
    diet_sel = {r["sample_alias"]: r for r in rd(S["diet_table"])}
    animals = {}
    for r in s1:
        animals[r["sample_id"]] = {
            "sample_id": r["sample_id"], "run_accession": r["run_accession"], "cohort": "this study",
            "host_species": OWN_SPECIES, "study": OWN_STUDY, "country_region": f"{r['country']}: {r['site']}",
            "wild_captive": "not labelled in repository",
            "wild_captive_source": "none: S1_samples_508_cleaned_v2.tsv has no wild/captive column (`hunted` is "
                                   f"`{r['hunted']}`); sample_type `{r['sample_type']}`",
            "diet_label": "", "diet_class": NOLABEL,
            "diet_source": "none: no data file holds a diet label for these bats (S1 has no diet column, "
                           "docs/bat_diet_selection.tsv covers only the public bats); the only 'insect' is the "
                           "constant OWN_DIET in workflow/scripts/cross_cohort_function.py",
            "bacterial_read_share_pct": f3(100 * float(r["kraken2_bacterial_share"]), 2),
            "bacterial_read_share_source": "S1_samples_508_cleaned_v2.tsv kraken2_bacterial_share (host-free, "
                                           "blank-cleaned read pairs)",
            "bins_analysis_set": int(r["bins_bacterial_analysis_set"]),
            "bins_source": "S1_samples_508_cleaned_v2.tsv bins_bacterial_analysis_set (508-bin set)",
            "bins_all_qualities": int(r["bins_high_quality"]) + int(r["bins_medium_quality"])
            + int(r["bins_low_quality"]),
        }
    for r in s11a:
        sel = diet_sel.get(r["sample"])
        if sel is None or sel["diet"] != r["diet"]:
            die(f"{r['sample']}: diet in S11a and docs/bat_diet_selection.tsv disagree or missing")
        if r["diet"] not in DIET_CLASS:
            die(f"{r['sample']}: unknown diet {r['diet']}")
        animals[r["sample"]] = {
            "sample_id": r["sample"], "run_accession": r["sra_runs"], "cohort": "public bats",
            "host_species": r["host_species"], "study": r["project"], "country_region": r["country"],
            "wild_captive": r["wild_captive"],
            "wild_captive_source": "docs/bat_diet_selection.tsv wild_captive (= S11a wild_captive)",
            "diet_label": r["diet"], "diet_class": DIET_CLASS[r["diet"]],
            "diet_source": "docs/bat_diet_selection.tsv diet (= S11a diet): diet of the host species from the "
                           "source studies and diet literature (docs/bat_diet_selection.README.md), not observed "
                           "per animal",
            "bacterial_read_share_pct": "NA",
            "bacterial_read_share_source": "not in repository: the public_bats run ran Kraken2 on contigs only "
                                           "(results/public_bats/<s>/kraken2/report.txt counts contigs)",
            "bins_analysis_set": None,
            "bins_source": "S11b_public_bat_bins.tsv in_analysis_set == yes (CheckM2 high + medium)",
            "bins_all_qualities": int(r["bins"]),
            "bacterial_assembly_bp_pct": float(r["bacterial_bp_pct"]),
        }
    s11b = list(rd(S["s11b"]))
    pub_bins = {b["bin_id"] for b in s11b if b["in_analysis_set"] == "yes"}
    for b in s11b:
        if b["in_analysis_set"] == "yes":
            a = animals[b["sample"]]
            a["bins_analysis_set"] = (a["bins_analysis_set"] or 0) + 1
    for a in animals.values():
        if a["bins_analysis_set"] is None:
            a["bins_analysis_set"] = 0
    if len(animals) != 41:
        die(f"{len(animals)} bats, expected 41")
    run_to_own = {a["run_accession"]: s for s, a in animals.items() if a["cohort"] == "this study"}

    # ---------------- bacterial share of the assembly for this study's bats (S11a definition) ------------------
    asm = S["assembly_dir"]
    own_domains = {}
    for run, sid in run_to_own.items():
        doms = contig_domains(asm, run)
        own_domains[run] = doms
        tot = sum(v[4] for v in doms.values())
        bac = sum(v[4] for v in doms.values() if v[0] == "bacteria")
        animals[sid]["bacterial_assembly_bp_pct"] = round(100 * bac / tot, 2)

    # ---------------- 13 families: genes and set B Mb from the committed per-animal tables -----------------------
    families, fam_name = [], {}
    genes, mb = defaultdict(dict), {}
    for r in rd(S["own_s5e"]):
        if r["host"] != OWN_HOST:
            continue
        sid, fid = r["sample_id"], r["family_id"]
        if fid not in fam_name:
            fam_name[fid] = r["family"]
            families.append(fid)
        genes[sid][fid] = int(r[f"genes_{CLEAN}"])
        mb[sid] = float(r[f"kept_mb_{CLEAN}"])
    for r in rd(S["pub_s5e"]):
        sid, fid = r["sample_id"], r["family_id"]
        if fid not in fam_name:
            die(f"public family {fid} not in this study's table")
        genes[sid][fid] = int(r["genes_B"])
        mb[sid] = float(r["kept_mb_B"])
    if len(families) != S["expected_families"] or set(genes) != set(animals):
        die(f"{len(families)} families / {len(genes)} animals in the counts tables")
    for sid, a in animals.items():
        a["set_b_mb"] = mb[sid]
        a["set_b_version"] = (f"{CLEAN} (docs/function_b_clean_density_cleaned)" if a["cohort"] == "this study"
                              else "B, unfiltered (docs/public_bat_function_set_b)")
    # Regression: the genes/Mb of every bat and family equal docs/cross_cohort_function (7bc4db4).
    n_checked = 0
    for r in rd(S["xcf_animals"]):
        sid = r["sample_id"]
        if sid not in animals:
            continue
        for fid in families:
            if int(r[f"S5e_{fid}_genes"]) != genes[sid][fid]:
                die(f"{sid} {fid}: genes differ from cross_cohort_function")
            if abs(float(r["kept_mb_set_b"]) - mb[sid]) > 0.0015:
                die(f"{sid}: set B Mb differs from cross_cohort_function")
            n_checked += 1
    if n_checked != 41 * len(families):
        die(f"regression covered {n_checked} cells")
    print(f"regression vs cross_cohort_function: {n_checked} animal x family cells identical")

    # ---------------- chitinase genes per contig ---------------------------------------------------------------
    cr = ContigRules.from_block(S["contig_rules"])
    all_bins = cr.all_bin_ids()
    own_bin_of, own_bin_bp = bin_fastas(
        f"{S['own_bins_dir']}/*/refined_bins/*.fa",
        lambda fa: (f"{fa.split('/')[-3]}__{os.path.basename(fa)[:-3]}", fa.split("/")[-3]))
    own_bin_of = {k: v for k, v in own_bin_of.items() if k[0] in run_to_own and v in all_bins}
    pub_bin_of, pub_bin_bp = bin_fastas(
        f"{S['pub_bins_dir']}/*/bins/refined_bins/*.fa",
        lambda fa: (f"{fa.split('/')[-4]}__{os.path.basename(fa)[:-3]}", fa.split("/")[-4]))
    pub_bin_of = {k: v for k, v in pub_bin_of.items() if v in pub_bins}
    if len(set(pub_bin_of.values())) != len(pub_bins):
        die(f"FASTAs for {len(set(pub_bin_of.values()))} of {len(pub_bins)} public analysis bins")

    chit_contig = Counter()          # (sample, contig) -> chitinase genes (kept contigs only)
    bin_chit, bin_sup = Counter(), Counter()   # recount per bin (all contigs of the gene table)
    bin_bp_seen = Counter()
    seen_contig = set()
    n_genes_own = 0
    for r in rd(S["own_genes"]):
        run = r["run_accession"]
        if run not in run_to_own:
            continue
        sid = run_to_own[run]
        contig, bp = r["contig"], int(r["contig_bp"])
        key = (run, contig)
        bid = own_bin_of.get(key, "")
        if key not in seen_contig:
            seen_contig.add(key)
            if bid:
                bin_bp_seen[bid] += bp
        if not r["gene"]:
            continue
        n_genes_own += 1
        cz = fb.split_ids(r["cazy_families"])
        chit = is_chit(cz)
        if chit and bid:
            bin_chit[bid] += 1
        if bid and is_support(cz):
            bin_sup[bid] += 1
        if not chit:
            continue
        tier = cr.length_tier(bp)
        if cr.keep_contig_in_version(CLEAN, run, contig, r["domain"], bp, bid, tier):
            chit_contig[(sid, contig)] += 1
    print(f"this study: {n_genes_own} genes on the 18 bats")
    pub_samples = {s for s, a in animals.items() if a["cohort"] == "public bats"}
    for r in rd(S["pub_genes"]):
        sid = r["sample_id"]
        if sid not in pub_samples:
            continue
        if r["length_tier"] != PRIMARY_TIER:
            die(f"{sid}: non-primary row in the public gene table")
        key = (sid, r["contig"])
        bid = pub_bin_of.get(key, "")
        if key not in seen_contig:
            seen_contig.add(key)
            if bid:
                bin_bp_seen[bid] += int(r["contig_bp"])
        if not r["gene"]:
            continue
        cz = fb.split_ids(r["cazy_families"])
        chit = is_chit(cz)
        if chit:
            chit_contig[(sid, r["contig"])] += 1
            if bid:
                bin_chit[bid] += 1
        if bid and is_support(cz):
            bin_sup[bid] += 1
    thr = {sid: {k: [0, 0] for k in THRESHOLDS} for sid in animals}   # genes, contigs
    for (sid, _c), n in chit_contig.items():
        for k in THRESHOLDS:
            if n >= k:
                thr[sid][k][0] += n
                thr[sid][k][1] += 1
    for sid in animals:
        if thr[sid][1][0] != genes[sid][CHIT_FAMILY]:
            die(f"{sid}: chitinase genes at >= 1 per contig ({thr[sid][1][0]}) != chitin family "
                f"({genes[sid][CHIT_FAMILY]})")
    print("chitinase threshold 1 reproduces the chitin family count of all 41 bats")

    # ---------------- table 1: diet table ------------------------------------------------------------------------
    def band(p):
        for hi, lab in SHARE_BANDS:
            if p < hi:
                return lab
    order = sorted(animals, key=lambda s: (animals[s]["cohort"] != "this study", animals[s]["study"],
                                           animals[s]["diet_class"], s))
    t1_cols = ["sample_id", "run_accession", "cohort", "host_species", "study", "country_region", "wild_captive",
               "wild_captive_source", "diet_label", "diet_class", "diet_source", "bacterial_read_share_pct",
               "bacterial_read_share_source", "bacterial_assembly_bp_pct", "bacterial_share_band", "set_b_mb",
               "set_b_version", "bins_analysis_set", "bins_all_qualities", "bins_source"]
    t1 = []
    for s in order:
        a = dict(animals[s])
        a["bacterial_share_band"] = band(a["bacterial_assembly_bp_pct"])
        a["bacterial_assembly_bp_pct"] = f3(a["bacterial_assembly_bp_pct"], 2)
        a["set_b_mb"] = f3(a["set_b_mb"])
        t1.append(a)
    write_tsv(f"{out}/diet_table.tsv", t1_cols, t1)

    # ---------------- table 2: function per animal ---------------------------------------------------------------
    t2_cols = ["sample_id", "cohort", "host_species", "study", "wild_captive", "diet_class", "set_b_mb"]
    for fid in families:
        t2_cols += [f"{fid}_genes", f"{fid}_genes_per_mb"]
    for k in THRESHOLDS:
        t2_cols += [f"chitinase_contigs_ge{k}", f"chitinase_genes_ge{k}", f"chitinase_genes_per_mb_ge{k}"]
    t2, rate = [], defaultdict(dict)
    for s in order:
        a = animals[s]
        row = {c: a.get(c, "") for c in t2_cols[:6]}
        row["set_b_mb"] = f3(mb[s])
        for fid in families:
            rate[s][fid] = genes[s][fid] / mb[s]
            row[f"{fid}_genes"] = genes[s][fid]
            row[f"{fid}_genes_per_mb"] = f"{rate[s][fid]:.4f}"
        for k in THRESHOLDS:
            g, c = thr[s][k]
            rate[s][f"chitinase_ge{k}"] = g / mb[s]
            row[f"chitinase_contigs_ge{k}"] = c
            row[f"chitinase_genes_ge{k}"] = g
            row[f"chitinase_genes_per_mb_ge{k}"] = f"{g / mb[s]:.4f}"
        t2.append(row)
    write_tsv(f"{out}/function_per_animal.tsv", t2_cols, t2)

    # ---------------- chitinase bins ---------------------------------------------------------------------------
    s4 = {r["bin_id"]: r for r in rd(S["s4"]) if r["analysis_set"] == "yes" and r["bacterial"] == "yes"}
    bft = {r["bin_id"]: r for r in rd(S["bin_function"])}
    own_bins = sorted(b for b in s4 if s4[b]["run_accession"] in run_to_own)
    if len(own_bins) != sum(animals[s]["bins_analysis_set"] for s in run_to_own.values()):
        die("508-bin set and S1 bins_bacterial_analysis_set disagree for the bats")
    check_rows, agree = [], 0
    bin_rows = []
    for b in own_bins:
        r = bft[b]
        n, sup, call = int(r["chitinase_genes"]), int(r["chitinase_support_genes"]), r["chitinase_specialist"]
        rc_n, rc_sup = bin_chit[b], bin_sup[b]
        rc_call = "1" if (rc_n >= 2 or (rc_n >= 1 and rc_sup > 0)) else "0"
        same = rc_call == call
        agree += same
        check_rows.append({"bin_id": b, "sample_id": run_to_own[s4[b]["run_accession"]],
                           "bin_function_table_chitinase_genes": n, "bin_function_table_support_genes": sup,
                           "bin_function_table_specialist": call, "recount_chitinase_genes": rc_n,
                           "recount_support_genes": rc_sup, "recount_specialist": rc_call,
                           "bin_bp": own_bin_bp[b], "bin_bp_in_gene_table": bin_bp_seen[b],
                           "specialist_call_agrees": "yes" if same else "no"})
        bin_rows.append((run_to_own[s4[b]["run_accession"]], b, n, call == "1", "bin_function_table.tsv"))
    write_tsv(f"{out}/chitinase_bin_recount_check.tsv", list(check_rows[0].keys()), check_rows)
    print(f"recount check: specialist call agrees on {agree} of {len(own_bins)} Nathusius' bat bins")
    for b in sorted(pub_bins):
        sid = b.split("__")[0]
        n, sup = bin_chit[b], bin_sup[b]
        bin_rows.append((sid, b, n, n >= 2 or (n >= 1 and sup > 0), "recount from public contig_genes"))
    pub_cov = sum(bin_bp_seen[b] for b in pub_bins) / sum(pub_bin_bp[b] for b in pub_bins)
    by_an = defaultdict(lambda: {"bins": 0, "spec": 0, 1: 0, 2: 0, 3: 0, "src": ""})
    for sid, _b, n, spec, src in bin_rows:
        d = by_an[sid]
        d["bins"] += 1
        d["spec"] += spec
        d["src"] = src
        for k in THRESHOLDS:
            d[k] += n >= k
    ba_cols = ["sample_id", "study", "diet_class", "bins_analysis_set", "bins_chitinase_ge1", "bins_chitinase_ge2",
               "bins_chitinase_ge3", "bins_chitinase_specialist", "source"]
    ba = []
    for s in order:
        d = by_an[s]
        ba.append({"sample_id": s, "study": animals[s]["study"], "diet_class": animals[s]["diet_class"],
                   "bins_analysis_set": d["bins"], "bins_chitinase_ge1": d[1], "bins_chitinase_ge2": d[2],
                   "bins_chitinase_ge3": d[3], "bins_chitinase_specialist": d["spec"],
                   "source": d["src"] or "no analysis bin"})
        if d["bins"] != animals[s]["bins_analysis_set"]:
            die(f"{s}: bin count mismatch")
    write_tsv(f"{out}/chitinase_bins_by_animal.tsv", ba_cols, ba)
    groups = [("insect-eating public bats", lambda a: a["diet_class"] == INSECT),
              ("fruit- or plant-eating public bats", lambda a: a["diet_class"] == PLANT),
              ("Nathusius' bats (no diet label in repository)", lambda a: a["diet_class"] == NOLABEL)]
    bg = []
    for lab, test in groups:
        ss = [s for s in order if test(animals[s])]
        tot = {k: sum(by_an[s][k] for s in ss) for k in ("bins", "spec", 1, 2, 3)}
        bg.append({"diet_group": lab, "animals": len(ss),
                   "animals_with_a_specialist_bin": sum(1 for s in ss if by_an[s]["spec"]),
                   "bins_analysis_set": tot["bins"], "bins_chitinase_ge1": tot[1], "bins_chitinase_ge2": tot[2],
                   "bins_chitinase_ge3": tot[3], "bins_chitinase_specialist": tot["spec"],
                   "pct_bins_specialist": f3(100 * tot["spec"] / tot["bins"], 1) if tot["bins"] else "NA"})
    write_tsv(f"{out}/chitinase_bins_by_group.tsv", list(bg[0].keys()), bg)

    # ---------------- tests ----------------------------------------------------------------------------------
    def boot_ci(x, y, key):
        # Seeded per test from the animals and the family, so the same animals give the same interval in every arm.
        rng = np.random.default_rng([SEED, zlib.crc32(key.encode())])
        xs, ys = np.asarray(x), np.asarray(y)
        sign = np.sign(xs[:, None] - ys[None, :])
        cx = rng.multinomial(len(xs), [1 / len(xs)] * len(xs), size=N_BOOT)
        cy = rng.multinomial(len(ys), [1 / len(ys)] * len(ys), size=N_BOOT)
        d = np.einsum("bi,ij,bj->b", cx, sign, cy) / (len(xs) * len(ys))
        return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))

    studies = sorted({a["study"] for a in animals.values()})
    arms = [("labelled", "only bats with a diet label in the repository (23 public bats)",
             lambda a: a["diet_class"]),
            ("nathusius_as_insect", "plus the 18 Nathusius' bats as insect-eating, per the constant OWN_DIET of "
             "cross_cohort_function.py (not a data label)",
             lambda a: INSECT if a["diet_class"] == NOLABEL else a["diet_class"])]
    sets = [("all", "all bats", lambda a: True),
            ("a_guangdong_study", f"within the Guangdong study only ({GUANGDONG_STUDY})",
             lambda a: a["study"] == GUANGDONG_STUDY),
            ("a2_guangdong_sampled", "addition: every bat sampled in Guangdong (PRJNA954561 + the 3 Cynopterus "
             "sphinx of PRJNA1185808)", lambda a: "Guangdong" in a["country_region"]),
            ("b_without_copenhagen", "without the 3 captive Copenhagen Zoo bats (PRJNA415003)",
             lambda a: a["study"] != COPENHAGEN),
            ("c_min_10mb", f"only bats with >= {MIN_MB:g} Mb of set B contig", lambda a: a["set_b_mb"] >= MIN_MB)]
    for s_ in studies:
        sets.append((f"d_without_{s_}", f"leaving out {s_}", lambda a, s_=s_: a["study"] != s_))
    test_rows = []
    medians = {}
    for arm, arm_desc, cls in arms:
        for sid_, sdesc, keep in sets:
            ins = [s for s in order if keep(animals[s]) and cls(animals[s]) == INSECT]
            pla = [s for s in order if keep(animals[s]) and cls(animals[s]) == PLANT]
            dropped = sorted(s for s in order if not keep(animals[s]) and cls(animals[s]) in (INSECT, PLANT))
            base = {"arm": arm, "arm_description": arm_desc, "animal_set": sid_, "animal_set_description": sdesc,
                    "n_insect": len(ins), "n_plant": len(pla), "n_tests_holm": len(families),
                    "animals_left_out": ",".join(dropped) or "none"}
            if not ins or not pla:
                for fid in families:
                    test_rows.append({**base, "family_id": fid, "family": fam_name[fid],
                                      "note": "not testable: a diet group is empty"})
                continue
            res = []
            for fid in families:
                x = [rate[s][fid] for s in ins]
                y = [rate[s][fid] for s in pla]
                u, p, how = st.mann_whitney(x, y)
                d, _l, _h = st.cliffs_delta_ci(x, y)
                lo, hi = boot_ci(x, y, f"{fid}|{','.join(ins)}|{','.join(pla)}") if len(x) > 1 and len(y) > 1 else (float("nan"), float("nan"))
                res.append((fid, x, y, u, p, how, d, lo, hi))
            hp = st.holm([r[4] for r in res])
            for (fid, x, y, u, p, how, d, lo, hi), h in zip(res, hp):
                obs = INSECT if d > 0 else PLANT if d < 0 else "none"
                exp = EXPECT.get(fid, "not stated in the request")
                if exp in (INSECT, PLANT):
                    agrees = "yes" if obs == exp else "no"
                else:
                    agrees = "NA"
                q = lambda v: statistics.quantiles(v, n=4, method="inclusive") if len(v) > 1 else [v[0], v[0], v[0]]
                qx, qy = q(x), q(y)
                medians[(arm, sid_, fid)] = (statistics.median(x), statistics.median(y))
                test_rows.append({
                    **base, "family_id": fid, "family": fam_name[fid],
                    "insect_animals_with_gene": sum(v > 0 for v in x),
                    "plant_animals_with_gene": sum(v > 0 for v in y),
                    "insect_median_genes_per_mb": f"{statistics.median(x):.4f}",
                    "insect_iqr": f"{qx[0]:.4f}-{qx[2]:.4f}",
                    "plant_median_genes_per_mb": f"{statistics.median(y):.4f}",
                    "plant_iqr": f"{qy[0]:.4f}-{qy[2]:.4f}",
                    "U_insect": f"{u:g}", "p_value": fp(p), "p_method": how, "p_holm": fp(h),
                    "holm_below_0_05": "yes" if h < 0.05 else "no",
                    "cliffs_delta_insect_vs_plant": f"{d:.3f}",
                    "delta_boot_ci_low": f3(lo), "delta_boot_ci_high": f3(hi),
                    "higher_group": obs, "expected_higher": exp, "direction_as_expected": agrees,
                    "note": ("cannot reach Holm < 0.05: the smallest attainable two-sided p with these group sizes is "
                             f"{fp(2 / math.comb(len(x) + len(y), len(x)))}, above 0.05 / {len(families)}"
                             if 2 / math.comb(len(x) + len(y), len(x)) > 0.05 / len(families) else "")})
    t_cols = ["arm", "arm_description", "animal_set", "animal_set_description", "n_insect", "n_plant",
              "n_tests_holm", "animals_left_out", "family_id", "family", "insect_animals_with_gene",
              "plant_animals_with_gene", "insect_median_genes_per_mb", "insect_iqr", "plant_median_genes_per_mb",
              "plant_iqr", "U_insect", "p_value", "p_method", "p_holm", "holm_below_0_05",
              "cliffs_delta_insect_vs_plant", "delta_boot_ci_low", "delta_boot_ci_high", "higher_group",
              "expected_higher", "direction_as_expected", "note"]
    write_tsv(f"{out}/tests.tsv", t_cols, test_rows)

    # Chitinase thresholds: descriptive medians per arm / set (not in the Holm family).
    ch_rows = []
    for arm, _d, cls in arms:
        for sid_, sdesc, keep in sets:
            ins = [s for s in order if keep(animals[s]) and cls(animals[s]) == INSECT]
            pla = [s for s in order if keep(animals[s]) and cls(animals[s]) == PLANT]
            if not ins or not pla:
                continue
            for k in THRESHOLDS:
                x = [rate[s][f"chitinase_ge{k}"] for s in ins]
                y = [rate[s][f"chitinase_ge{k}"] for s in pla]
                u, p, how = st.mann_whitney(x, y)
                d, _l, _h = st.cliffs_delta_ci(x, y)
                ch_rows.append({"arm": arm, "animal_set": sid_, "threshold_genes_per_contig": k,
                                "n_insect": len(x), "n_plant": len(y),
                                "insect_median_genes_per_mb": f"{statistics.median(x):.4f}",
                                "plant_median_genes_per_mb": f"{statistics.median(y):.4f}",
                                "insect_animals_with_gene": sum(v > 0 for v in x),
                                "plant_animals_with_gene": sum(v > 0 for v in y),
                                "cliffs_delta_insect_vs_plant": f"{d:.3f}", "p_value_descriptive": fp(p),
                                "note": "descriptive: outside the pre-specified Holm family"})
    write_tsv(f"{out}/chitinase_thresholds_by_group.tsv", list(ch_rows[0].keys()), ch_rows)

    # ---------------- confounding -----------------------------------------------------------------------------
    conf = []
    dims = [("study", lambda a: a["study"]), ("wild_captive", lambda a: a["wild_captive"]),
            ("bacterial_assembly_bp_share", lambda a: band(a["bacterial_assembly_bp_pct"])),
            ("host_species", lambda a: a["host_species"]),
            ("study x wild_captive", lambda a: f"{a['study']} | {a['wild_captive']}")]
    classes = [INSECT, PLANT, NOLABEL]
    for dim, f in dims:
        levels = sorted({f(a) for a in animals.values()})
        for lv in levels:
            row = {"dimension": dim, "level": lv}
            tot = 0
            for c in classes:
                ss = [s for s in order if f(animals[s]) == lv and animals[s]["diet_class"] == c]
                row[f"n_{c}"] = len(ss)
                row[f"samples_{c}"] = ",".join(ss)
                tot += len(ss)
            row["n_total"] = tot
            row["diet_classes_present"] = sum(1 for c in classes[:2] if row[f"n_{c}"])
            conf.append(row)
    # Bacterial share as a per-animal value, summarised by diet class.
    for c in classes:
        v = [animals[s]["bacterial_assembly_bp_pct"] for s in order if animals[s]["diet_class"] == c]
        conf.append({"dimension": "bacterial_assembly_bp_share (median, range)", "level": c, f"n_{c}": len(v),
                     "n_total": len(v),
                     f"samples_{c}": f"median {statistics.median(v):.2f} % (range {min(v):.2f}-{max(v):.2f})"})
    c_cols = ["dimension", "level", "n_total"] + [f"n_{c}" for c in classes] + ["diet_classes_present"] + \
        [f"samples_{c}" for c in classes]
    write_tsv(f"{out}/confounding.tsv", c_cols, conf)

    # ---------------- figure -------------------------------------------------------------------------------------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colours = {"PRJNA1185808": "#2a78b5", "PRJNA415003": "#d9822b", "PRJNA954561": "#3c9e5a", OWN_STUDY: "#8a5ab8"}
    cols = families + ["chitinase_ge2", "chitinase_ge3"]
    fig, axes = plt.subplots(4, 4, figsize=(14, 13))
    xpos = {PLANT: 0, INSECT: 1, NOLABEL: 2}
    for ax, fid in zip(axes.flat, cols):
        for k, s in enumerate(order):
            a = animals[s]
            jitter = ((k * 37) % 11 - 5) * 0.03
            ax.scatter(xpos[a["diet_class"]] + jitter, rate[s][fid], s=16, color=colours[a["study"]],
                       marker="^" if a["study"] == COPENHAGEN else "o", alpha=0.85, linewidths=0)
        for c, x0 in xpos.items():
            v = [rate[s][fid] for s in order if animals[s]["diet_class"] == c]
            ax.hlines(statistics.median(v), x0 - 0.25, x0 + 0.25, color="black", lw=1.2)
        h = medians.get(("labelled", "all", fid))
        title = fam_name.get(fid, fid.replace("chitinase_ge", "chitinase genes on contigs with >= ") + "")
        import textwrap
        ax.set_title("\n".join(textwrap.wrap(title, 34)), fontsize=8)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["fruit/plant", "insect", "Nathusius'\n(no label)"], fontsize=7)
        ax.tick_params(axis="y", labelsize=7)
        ax.set_ylabel("genes / Mb set B", fontsize=7)
        _ = h
    for ax in list(axes.flat)[len(cols):]:
        ax.axis("off")
    handles = [plt.Line2D([], [], marker="o", ls="", color=v, label=k) for k, v in colours.items()]
    handles.append(plt.Line2D([], [], marker="^", ls="", color="grey", label="captive (Copenhagen Zoo)"))
    axes.flat[-1].legend(handles=handles, loc="center", fontsize=9, frameon=False)
    fig.suptitle("Genes per Mb of set B contig (>= 1.5 kb) per bat; line = median. Exploratory.", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(f"{out}/genes_per_mb.png", dpi=150)
    fig.savefig(f"{out}/genes_per_mb.pdf")
    print(f"public bin bp covered by the gene table: {100 * pub_cov:.1f} %")
    json.dump({"public_bin_bp_in_gene_table_pct": round(100 * pub_cov, 2),
               "own_recount_specialist_agree": agree, "own_bins": len(own_bins),
               "families": len(families), "bootstrap": N_BOOT, "seed": SEED},
              open(f"{out}/run_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
