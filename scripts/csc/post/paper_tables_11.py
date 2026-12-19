"""Patch 11: the tables the second paper's Results and Methods cite that no earlier patch numbers
(scripts/csc/post/rules/p11_paper_tables.smk). Standard library only; nothing is computed again from sequences.

usage: python3 -I paper_tables_11.py lens LENS_BY_BIN LENS_CONTIGS S4 EXCLUDED_BINS SAMPLES SETTINGS_JSON OUT_DIR
       python3 -I paper_tables_11.py flag_genera SETTINGS_JSON OUT
       python3 -I paper_tables_11.py methods SHEET LEFT_OUT_RUNS DG_CHECK HOST_GENOMES TOOL_MODULES SOFTWARE_EXTRA POST_SAMPLES OUT_DIR

lens         S14g + S14h. LENS_BY_BIN / LENS_CONTIGS = post/<set>/stage3f_virulence_lens/virulence_lens_by_bin.tsv and
             virulence_lens_contigs.tsv (patch 2); S4 = post/<set>/paper/work/S4_bins.tsv; EXCLUDED_BINS = patch 10's
             excluded_bins/excluded_bins.tsv (the left-out bins, removed paper-wide); SAMPLES = tables/<set>/samples.tsv
             (diet; fruit and nectar merged as plant). Bins kept: analysis_set = yes (high and medium quality) and
             bacterial = yes in S4, and not left out. Writes lens_by_bin.tsv (S14g) and lens_by_diet.tsv (S14h).
flag_genera  S14i: the bin flag's genus list per lens, with its minimum diagnostic hits and the reference length cut.
methods      S18a-e: studies, left-out runs, software, host genomes, species and diet.
"""

import csv
import json
import os
import sys
from collections import defaultdict

DIET5 = {"fruit": "plant", "nectar": "plant", "insect": "insect", "blood": "blood", "meat": "meat", "fish": "fish"}
DIET_ORDER = ["plant", "insect", "blood", "meat", "fish"]
LENSES = ("human", "animal", "plant", "shared")
SCOPES = ("", "bacterial_")
DBS = ("vfdb", "victors", "ecoli_vf")


def die(msg):
    sys.exit(f"paper_tables_11: {msg}")


def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)


def split_list(value):
    return [x for x in value.replace(",", ";").split(";") if x.strip()] if value else []


def sheet_index(rows):
    """sample and every run of the sheet -> its row (CSC post tables key runs by sample name or by run)."""
    idx = {}
    for r in rows:
        for key in [r["sample"]] + split_list(r.get("runs", "")):
            if key in idx and idx[key] is not r:
                die(f"{key} names two rows of the sample sheet")
            idx[key] = r
    return idx


def diag_col(sc, lens, settings):
    kind = "commensal_diagnostic_" if settings["lens_filter"].get(lens, "all") == "commensal" else "diagnostic_"
    return f"{sc}{lens}_{kind}hits"


def lens(by_bin_path, contigs_path, s4_path, excluded_path, samples_path, settings_json, out_dir):
    settings = json.loads(settings_json)
    sheet = sheet_index(read(samples_path))
    s4 = {}
    for r in read(s4_path):
        s4[(r["run_accession"], r["bin"])] = r
    left_out = {r["bin_id"] for r in read(excluded_path)} if os.path.getsize(excluded_path) else set()
    by_bin = read(by_bin_path)
    if not by_bin:
        die(f"{by_bin_path} has no bin")
    need_bin = ["run_accession", "sample_id", "bin", "quality", "kraken2_majority_genus"]
    need_bin += [f"{sc}lens_flag" for sc in SCOPES] + [f"{db}_hits" for db in DBS]
    need_bin += [diag_col(sc, l, settings) for sc in SCOPES for l in ("human", "animal")]
    miss = [c for c in need_bin if c not in by_bin[0]]
    if miss:
        die(f"{by_bin_path} has no column {miss}")
    contigs = read(contigs_path)
    need_ctg = ["run_accession", "contig", "bin"] + [f"{db}_genes" for db in DBS]
    miss = [c for c in need_ctg if contigs and c not in contigs[0]]
    if miss:
        die(f"{contigs_path} has no column {miss}")
    # The bacteria-only contig layer (bacteria_only_merge.py, `<column>_bacteria_only`) is summarised beside the
    # all-contig layer when the lens tables carry it (they do on a CSC set: post_virulence_lens_tables merges both).
    layers = [""] + (["_bacteria_only"] if all(c + "_bacteria_only" in by_bin[0] for c in need_bin[5:]) else [])
    rows, kept = [], set()
    # Log labels (patch 16): bacteria_removed_by_domain_check = GTDB-Tk calls the bin Bacteria but the bin domain check
    # flagged it (eukaryotic contigs or organelle markers); flagged_non_bacterial = flagged and not a GTDB-Tk Bacteria
    # call; non_bacterial_unflagged = not flagged, but not bacterial in S4 (archaea, no GTDB-Tk domain).
    n_meta = {"not_in_s4": 0, "not_analysis_set": 0, "bacteria_removed_by_domain_check": 0,
              "flagged_non_bacterial": 0, "non_bacterial_unflagged": 0, "left_out": 0}
    for r in by_bin:
        b = s4.get((r["run_accession"], r["bin"]))
        if b is None:
            n_meta["not_in_s4"] += 1
            continue
        if b.get("analysis_set") != "yes":
            n_meta["not_analysis_set"] += 1
            continue
        # S4's bacterial = GTDB domain Bacteria and not flagged by the bin domain check (eukaryotic contigs or
        # organelle markers, or a non-bacterial GTDB / Kraken2 call); the flagged bins are counted apart here.
        if b.get("eukaryotic_flag") == "yes":
            gtdb_bacteria = (b.get("gtdb_domain") or "").strip() in ("Bacteria", "d__Bacteria") or \
                (b.get("gtdb_classification") or "").startswith("d__Bacteria")
            n_meta["bacteria_removed_by_domain_check" if gtdb_bacteria else "flagged_non_bacterial"] += 1
            continue
        if b.get("bacterial") != "yes":
            n_meta["non_bacterial_unflagged"] += 1
            continue
        if b["bin_id"] in left_out:
            n_meta["left_out"] += 1
            continue
        if b.get("quality") not in ("high", "medium"):
            die(f"{b['bin_id']} is in the analysis set with quality {b.get('quality')!r}")
        s = sheet.get(r["run_accession"]) or sheet.get(r.get("sample_id", ""))
        if s is None:
            die(f"{r['run_accession']} ({r.get('sample_id')}) is not in {samples_path}")
        if s["diet"] not in DIET5:
            die(f"{s['sample']}: diet {s['diet']!r} is none of {sorted(DIET5)}")
        row = {"bin_id": b["bin_id"], "study": s.get("study", ""), "species": s.get("species", ""),
               "diet_sheet": s["diet"], "diet": DIET5[s["diet"]], "gtdb_genus": b.get("gtdb_genus", ""),
               "gtdb_species": b.get("gtdb_species", ""), **r, "quality": b["quality"]}
        rows.append(row)
        kept.add((r["run_accession"], r["bin"]))
    missing = [k for k, b in s4.items() if b.get("analysis_set") == "yes" and b.get("bacterial") == "yes"
               and b.get("eukaryotic_flag") != "yes" and b["bin_id"] not in left_out and k not in kept]
    if missing:
        die(f"{len(missing)} analysed bacterial bins of S4 have no row in {by_bin_path}, e.g. {missing[:3]}")
    lead = ["bin_id", "run_accession", "sample_id", "study", "species", "diet_sheet", "diet", "bin", "quality",
            "gtdb_genus", "gtdb_species", "kraken2_majority_genus"]
    cols = lead + [c for c in by_bin[0] if c not in lead]
    rows.sort(key=lambda r: (DIET_ORDER.index(r["diet"]), r["bin_id"]))
    write(f"{out_dir}/lens_by_bin.tsv", cols, rows)

    # Distinct genes per diet: the gene names of the contig rows that lie in a kept bin. virulence_lens.py adds a name
    # to a contig's <db>_genes only for a hit on a reference of at least min_reference_length (the same long_ref test
    # as the per-bin <db>_hits), so both counts use the same cut. Names are joined with ';' (names may hold commas).
    genes = defaultdict(lambda: defaultdict(set))
    diet_of = {(r["run_accession"], r["bin"]): r["diet"] for r in rows}
    for c in contigs:
        d = diet_of.get((c["run_accession"], c.get("bin", "")))
        if d:
            for db in DBS:
                for lay in layers:
                    genes[(d, lay)][db].update(g for g in c.get(f"{db}_genes{lay}", "").split(";") if g)

    def num(r, col):
        return int(float(r.get(col) or 0))

    out = []
    for d in DIET_ORDER:
        mine = [r for r in rows if r["diet"] == d]
        if not mine:
            continue
        o = {"diet": d, "animals": len({r["run_accession"] for r in mine}), "bins": len(mine),
             "bins_high": sum(r["quality"] == "high" for r in mine),
             "bins_medium": sum(r["quality"] == "medium" for r in mine)}
        for lay in layers:
            o[f"bins_with_vfdb_hit{lay}"] = sum(num(r, f"vfdb_hits{lay}") > 0 for r in mine)
            for db in DBS:
                o[f"{db}_hits{lay}"] = sum(num(r, f"{db}_hits{lay}") for r in mine)
                o[f"{db}_genes{lay}"] = len(genes[(d, lay)][db])
            for sc in SCOPES:
                for l in ("human", "animal"):
                    o[f"{sc}{l}_diagnostic_hits{lay}"] = sum(num(r, diag_col(sc, l, settings) + lay) for r in mine)
                for l in LENSES:
                    o[f"{sc}bins_flagged_{l}{lay}"] = sum(l in split_list(r.get(f"{sc}lens_flag{lay}", ""))
                                                         for r in mine)
                o[f"{sc}bins_flagged_any{lay}"] = sum(bool(r.get(f"{sc}lens_flag{lay}")) for r in mine)
        out.append(o)
    tot = {"diet": "all", "animals": len({r["run_accession"] for r in rows}), "bins": len(rows)}
    for k in out[0]:
        if k not in tot:
            tot[k] = sum(o[k] for o in out)
    for lay in layers:
        for db in DBS:
            tot[f"{db}_genes{lay}"] = len(set().union(*(genes[(d, lay)][db] for d in DIET_ORDER)))
    for o in out + [tot]:
        for lay in layers:
            for db in DBS:
                if o[f"{db}_genes{lay}"] > o[f"{db}_hits{lay}"]:
                    die(f"{o['diet']}: {o[f'{db}_genes{lay}']} distinct {db} genes{lay} but only "
                        f"{o[f'{db}_hits{lay}']} hits (the gene lists and the hit counts disagree)")
    write(f"{out_dir}/lens_by_diet.tsv", list(out[0]), out + [tot])
    print(f"lens: {len(rows)} analysed bacterial bins kept ({tot['bins_high']} high + {tot['bins_medium']} medium) "
          f"of {len(by_bin)} rows; left aside {n_meta}; layers {layers or ['']}; "
          f"per diet {[(o['diet'], o['bins']) for o in out]}")


def flag_genera(settings_json, out):
    s = json.loads(settings_json)
    fl, ml = s["bin_flag"], s["min_reference_length"]
    rows = []
    for l in sorted(fl["genera"]):
        for i, g in enumerate(fl["genera"][l], 1):
            rows.append({"lens": l, "order": i, "genus": g, "min_diagnostic_hits": fl["min_diagnostic_hits"],
                         "lens_filter": s["lens_filter"].get(l, "all"),
                         **{f"min_reference_length_{db}_bp": ml.get(db, 0) for db in DBS}})
    write(out, list(rows[0]), rows)
    print(f"flag_genera: {len(rows)} rows, {sorted(fl['genera'])}")


def methods(sheet_path, left_out_path, dg_path, hosts_path, tools_path, extra_path, post_samples_path, out_dir):
    sheet = read(sheet_path)
    post = {line.strip() for line in open(post_samples_path) if line.strip()}
    for s in post:
        if s not in {r["sample"] for r in sheet}:
            die(f"post sample {s} is not in {sheet_path}")
    left = read(left_out_path)
    left_samples = {r["sample"] for r in left}

    # S18a: studies.
    by_study = defaultdict(list)
    for r in sheet:
        by_study[r["study"]].append(r)
    rows = []
    for st in sorted(by_study):
        rs = by_study[st]
        analysed = [r for r in rs if r["sample"] in post]
        rows.append({"study": st, "batches": ";".join(sorted({r["batch"] for r in rs})),
                     "animals_in_sheet": len(rs), "runs_in_sheet": sum(len(split_list(r["runs"])) for r in rs),
                     "animals_left_out": sum(r["sample"] in left_samples or r.get("left_out") == "yes" for r in rs),
                     "animals_analysed": len(analysed),
                     "runs_analysed": sum(len(split_list(r["runs"])) for r in analysed),
                     "species": ";".join(sorted({r["species"] for r in rs})),
                     "diets": ";".join(sorted({r["diet"] for r in rs})),
                     "diets_plant_merged": len({DIET5.get(r["diet"], r["diet"]) for r in rs})})
    write(f"{out_dir}/studies.tsv", list(rows[0]), rows)

    # S18b: every run left out, before (batch checks D to J) or after the start (left_out_runs.tsv).
    out = []
    for r in read(dg_path):
        if r.get("include") != "include":
            out.append({"stage": "before the start (batch check)", "batch": r["batch"], "study": r["bioproject"],
                        "run": r["run"], "sample": r.get("sample_alias", ""),
                        "host_species": r.get("host_species_record", ""), "read_pairs": r.get("read_pairs", ""),
                        "reason": r.get("reason", ""), "decided": "batch check (docs/csc/batches_DG_check)"})
    for r in left:
        out.append({"stage": "after the start", "batch": r["batch"], "study": r["study"], "run": r["runs"],
                    "sample": r["sample"], "host_species": "", "read_pairs": r["read_pairs"],
                    "reason": f"{r['reason']}; {r['step']}", "decided": r["decided"]})
    write(f"{out_dir}/left_out_runs.tsv", list(out[0]), out)

    # S18c: software, as written in SOFTWARE (one row per tool); a module row's version must equal tool_modules.tsv.
    modules = {}
    for line in open(tools_path):
        if line.startswith("#") or not line.strip():
            continue
        f = (line.rstrip("\n").split("\t") + [""] * 3)[:3]
        modules[f[1]] = f[2]
    sw = read(extra_path)
    for r in sw:
        if r["module"] and modules.get(r["module"]) != r["version"]:
            die(f"{r['tool']}: version {r['version']} but module {r['module']} is {modules.get(r['module'])!r} in {tools_path}")
        for c in ("source", "used_for"):
            if "first manuscript" in r[c].lower():
                die(f"{r['tool']}: {c} names the first manuscript")
    write(f"{out_dir}/software.tsv", ["tool", "version", "source", "database", "used_for"], sw)

    # S18d: host genomes of the host read removal.
    hcols = ["species_in_study", "ncbi_species_name", "closeness", "accession", "assembly_name", "assembly_level",
             "mito_accession", "mito_organism", "mito_closeness", "n_samples", "batches"]
    write(f"{out_dir}/host_genomes.tsv", hcols, read(hosts_path))

    # S18e: species and their diet annotation.
    sp = defaultdict(list)
    for r in sheet:
        if r["sample"] in post:
            sp[r["species"]].append(r)
    rows = [{"species": s, "animals": len(rs), "studies": ";".join(sorted({r["study"] for r in rs})),
             "diet_sheet": ";".join(sorted({r["diet"] for r in rs})),
             "diet": ";".join(sorted({DIET5.get(r["diet"], r["diet"]) for r in rs})),
             "diet_recorded": " | ".join(sorted({r.get("diet_recorded", "") for r in rs}))} for s, rs in sorted(sp.items())]
    write(f"{out_dir}/species_diet.tsv", list(rows[0]), rows)
    print(f"methods: {len(by_study)} studies, {len(out)} left-out runs, {len(sw)} software rows, {len(rows)} species")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    {"lens": lens, "flag_genera": flag_genera, "methods": methods}.get(cmd, lambda *a: die(f"unknown {cmd}"))(*args)
