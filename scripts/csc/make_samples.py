"""Build config/csc/samples.tsv: the 271 bats of the second paper (81 public: 23 of the first manuscript + 58 new;
18 first-manuscript Nathusius' bats, batch N; 172 public, batches F, G, H, J).

Run once on the workstation (it reads inventory files that exist only there); the TSV is committed. Sources:
  old 23  config/config.yaml public_bats.samples (runs, read pairs, .sra GB) + docs/bat_diet_selection.tsv (host,
          diet, wild/captive, country, compressed GB, Gbp); bases from results/public_bats/<s>/fastp.json
          (before filtering) where present, else the rounded Gbp of the selection table
  new 58  <selected.json> (Step 1 inventory, 2026-12-03, `.resi/work/bats2-1203/selected.json`), all rows except
          PRJNA1011525; Vamp_5085 uses SRR6202135 alone (Anbu, 2026-12-03) with that run's counts from
          <PRJNA415003.tsv> (ENA file report).
  F-J     docs/csc/batches_DG_check/batches_DG_check.tsv (rows with include = include: F PRJNA1253095 10,
          G PRJEB103765 22, H PRJNA1298781 60, J PRJNA739024 80; Anbu 2026-12-04), .sra size = SRA Normalized
          (records/sra_runs.tsv normalized_bytes), fastq.gz size = ENA fastq_bytes (records/ena_<project>.tsv).
          Sample name = the run accession (the record's aliases hold spaces and quotes, e.g. 'Betty ED 6-30 (A/B)').
Batches: old23 = the 23; A = PRJNA1185808, B = PRJNA954561, C = PRJNA415003 (new 58); N = PRJNA1204523;
F = PRJNA1253095, G = PRJEB103765, H = PRJNA1298781, J = PRJNA739024.
Columns added with F-J (2026-12-04), on every row: species_suspected (G host subject id 'Suspected ...'),
care_status (F and G as recorded; 'not recorded' elsewhere), animal_id_uncertain (J Panama mark codes), deep_last
(G ERR15951201, ERR15951196, ERR15951207 and J SRR14860617: over 72 h by the estimate; submitted after all others).
`below_floor` = SRA bases below 3.5 Gbp (a flag only; nothing is filtered). The size estimates use the Step 1 rules:
uncompressed FASTQ = 2.9 x Gbp, peak disk = uncompressed + .sra + compressed FASTQ, hours = 0.8 + 0.55 x Gbp
(workstation, 16 threads).
usage: [FIRST_RUN_RESULTS=<results dir of the first run>] python3 -I scripts/csc/make_samples.py <selected.json> <PRJNA415003.tsv> > config/csc/samples.tsv
Needs PyYAML (workstation only). Runs on Python 3.8+. Reads docs/csc/host_genomes.tsv (host genome per species).
Species labels as recorded are mapped to the sheet label by config/csc/species_spelling.tsv (2026-12-04: 'Megaderma lyr'
-> 'Megaderma lyra', 'Murina aurata/feae' -> 'Murina aurata'); check_samples.py checks the labels for spelling slips.
"""
import csv, json, os, sys
import yaml

K2_LOAD_HOURS = 0.1  # reading Kraken2 PlusPF hash.k2d (103.4 GiB) once per sample job; = K2_LOAD_HOURS of route.env

SEL, ENA = sys.argv[1], sys.argv[2]
DIET = {"frugivory": "fruit", "nectarivory": "nectar", "insectivory": "insect",
        "insect": "insect", "blood": "blood", "fish": "fish", "meat": "meat"}
BATCH = {"PRJNA1185808": "A", "PRJNA954561": "B", "PRJNA415003": "C"}
VAMP = ("Vamp_5085", "SRR6202135")
FLOOR = 3.5e9
COLS = ["sample", "runs", "study", "batch", "species", "diet", "diet_recorded", "wild_captive", "wild_captive_recorded",
        "country", "read_pairs", "bases", "gbp", "below_floor", "sra_gb", "fastq_gz_gb", "peak_disk_gb_est",
        "hours_est_ws", "job_hours", "ncbi_species", "host_index", "host_closeness", "host_mito", "host_mito_closeness",
        "ws_hours", "ws_hours_source", "local_disk_gb", "source",
        "species_suspected", "care_status", "animal_id_uncertain", "deep_last", "left_out_reason", "left_out"]
# left_out_reason / left_out (2026-12-06; the reason first, so that no row ends in an empty field): samples taken out
# of the set after the start, from config/csc/left_out_runs.tsv
# (ERR15951188: too few reads); scripts/csc/common.sh batch_samples and the set tables skip them.
LEFT_OUT = {r["sample"]: r["reason"] for r in csv.DictReader(open("config/csc/left_out_runs.tsv"), delimiter="\t")}
# Time and disk per sample job (Roihu small partition: at most 72 h; shared-node jobs have 20 GiB local disk unless
# more is requested, so every sample job requests disaggregated storage, --bb).
#   ws_hours   = measured first-run wall time on the workstation (results/public_bats/<s>/summary.tsv, the 23), else
#                0.5 + 1.05 h per Gbp (an envelope: above every one of the 23 measured runs, 3.2-14.1 h)
#   host_hours = 0.1 h per Gbp (bowtie2 --sensitive, 16 threads: 3.4-5.0 min per Gbp in Stage 2 of the first
#                manuscript, rounded up to 6 min)
#   job_hours  = ceil(1.5 x (ws_hours + host_hours + 0.1 h Kraken2 PlusPF load)), at least 4, at most 72
#   local_disk_gb = the larger of 1.25 x peak_disk_gb_est + 20 and 11 x sra_gb + fastq_gz_gb + 5 (the download rule
#                   wants tmp_factor 10 x the .sra free next to the .sra itself), rounded up to 10, at least 80
# Batch N (Anbu 2026-12-03): the 18 Nathusius' bats of the first manuscript (resources/samples.tsv batch nathusius_bat,
# PRJNA1204523; the two extraction blanks are not animals and are left out), downloaded again from SRA like the others.
# (resources/samples.tsv spells one site with broken characters, "Bia≈Çowieza"; written here as Białowieża.)
# Their .sra size is not in the repository: sra_gb = 0.79 x the ENA fastq.gz size (the highest ratio among the 81).
SOURCE = {"old23": "public SRA, first manuscript S11", "A": "public SRA, new", "B": "public SRA, new",
          "C": "public SRA, new", "N": "first manuscript data (PRJNA1204523, Nathusius' bats)",
          "F": "public SRA, new", "G": "public ENA/SRA, new", "H": "public SRA, new", "J": "public SRA, new"}
SPELLING = {r["recorded_label"]: r["sheet_label"]
            for r in csv.DictReader(open("config/csc/species_spelling.tsv"), delimiter="\t")}
HOST = {r["species_in_study"]: r for r in csv.DictReader(open("docs/csc/host_genomes.tsv"), delimiter="\t")}


def wild(text):
    return "captive" if text.startswith("captive") else "wild"


def size_cols(bases, sra_gb, fq_gb):
    gbp = bases / 1e9
    return {"gbp": f"{gbp:.2f}", "below_floor": "yes" if bases < FLOOR else "no", "sra_gb": f"{sra_gb:.2f}",
            "fastq_gz_gb": f"{fq_gb:.2f}", "peak_disk_gb_est": f"{2.9 * gbp + sra_gb + fq_gb:.0f}",
            "hours_est_ws": f"{0.8 + 0.55 * gbp:.1f}"}


rows = []
cfg = yaml.safe_load(open("config/config.yaml"))["public_bats"]["samples"]
meta = {r["sample_alias"]: r for r in csv.DictReader(open("docs/bat_diet_selection.tsv"), delimiter="\t")}
for s in cfg:
    m = meta[s["sample"]]
    fj = f"{os.environ.get('FIRST_RUN_RESULTS', 'results')}/public_bats/{s['sample']}/fastp.json"           # exact SRA bases where the first run left it
    try:
        bases = json.load(open(fj))["summary"]["before_filtering"]["total_bases"]
    except OSError:
        bases = round(float(m["gbp"]) * 1e9)
    r = {"sample": s["sample"], "runs": ",".join(s["runs"]), "study": s["project"], "batch": "old23",
         "species": m["host_species"], "diet": DIET[m["diet"]], "diet_recorded": m["diet"],
         "wild_captive": wild(m["wild_captive"]), "wild_captive_recorded": m["wild_captive"], "country": m["country"],
         "read_pairs": s["read_pairs"], "bases": bases}
    r.update(size_cols(bases, s["sra_gb"], float(m["compressed_gb"])))
    rows.append(r)

ena = {r["run_accession"]: r for r in csv.DictReader(open(ENA), delimiter="\t")}
for s in json.load(open(SEL)):
    if s["project"] not in BATCH:
        continue
    runs, pairs, bases, sra_gb, fq_gb = s["runs"], s["read_pairs"], s["bases"], s["sra_gb"], s["fq_gb"]
    if s["sample"] == VAMP[0]:
        e = ena[VAMP[1]]
        runs, pairs, bases = [VAMP[1]], int(e["read_count"]), int(e["base_count"])
        fq_gb = sum(int(x) for x in e["fastq_bytes"].split(";")) / 1e9
        sra_gb = s["sra_gb"] * pairs / s["read_pairs"]          # no per-run .sra size: pro rata
    r = {"sample": s["sample"], "runs": ",".join(runs), "study": s["project"], "batch": BATCH[s["project"]],
         "species": s["species"], "diet": DIET[s["diet"]], "diet_recorded": s["diet"],
         "wild_captive": wild(s["captive"]), "wild_captive_recorded": s["captive"], "country": s["country"],
         "read_pairs": pairs, "bases": bases}
    r.update(size_cols(bases, sra_gb, fq_gb))
    rows.append(r)

# batch N: the first manuscript's Nathusius' bats (one run each)
fm = [r for r in csv.DictReader(open("resources/samples.tsv"), delimiter="\t") if r["batch"] == "nathusius_bat"]
fe = {r["run_accession"]: r for r in csv.DictReader(open("resources/ena_file_report.tsv"), delimiter="\t")}
for m in fm:
    e = fe[m["run_accession"]]
    fq_gb = sum(int(x) for x in e["fastq_bytes"].split(";")) / 1e9
    r = {"sample": m["sample_id"].removesuffix("_shotgun") if hasattr(str, "removesuffix") else m["sample_id"][:-8],
         "runs": m["run_accession"], "study": "PRJNA1204523", "batch": "N", "species": "Pipistrellus nathusii",
         "diet": "insect", "diet_recorded": "insectivory (species; not recorded per animal)", "wild_captive": "wild",
         "wild_captive_recorded": "wild (first manuscript field sampling)", "country": f"{m['country']}: {m['site_16S']}".replace("Bia\u2248\u00c7owieza", "Bia\u0142owie\u017ca"),
         "read_pairs": int(e["read_count"]), "bases": int(e["base_count"])}
    r.update(size_cols(int(e["base_count"]), round(0.79 * fq_gb, 2), fq_gb))
    rows.append(r)

# batches F, G, H, J: the included runs of the batch D-J check (one run = one animal)
CHK = "docs/csc/batches_DG_check"
FGHJ = {"F": "PRJNA1253095", "G": "PRJEB103765", "H": "PRJNA1298781", "J": "PRJNA739024"}
F_DIET = {"F": "insectivory (BioProject PRJNA1253095: 'two insectivorous bat species')",
          "G": "insectivory (species; not recorded per animal)", "H": "insectivory (species; not recorded per animal)",
          "J": "blood (species; not recorded per animal)"}
CAPTIVE = ("rehabilitation centre", "in care", "captive colony", "zoo")     # batches_DG_check wild_captive text
srar = {r["run"]: r for r in csv.DictReader(open(f"{CHK}/records/sra_runs.tsv"), delimiter="\t")}
for b, prj in FGHJ.items():
    enar = {r["run_accession"]: r for r in csv.DictReader(open(f"{CHK}/records/ena_{prj}.tsv"), delimiter="\t")}
    for c in csv.DictReader(open(f"{CHK}/batches_DG_check.tsv"), delimiter="\t"):
        if c["batch"] != b or c["include"] != "include":
            continue
        run = c["run"]
        assert c["bioproject"] == prj and c["layout"] == "PAIRED" and c["library_strategy"] == "WGS", run
        fq_gb = sum(int(x) for x in enar[run]["fastq_bytes"].split(";")) / 1e9
        r = {"sample": run, "runs": run, "study": prj, "batch": b, "species": c["host_species_record"],
             "diet": c["diet"], "diet_recorded": F_DIET[b],
             "wild_captive": "captive" if c["wild_captive"].startswith(CAPTIVE) else "wild",
             "wild_captive_recorded": c["wild_captive"], "country": c["country"],
             "read_pairs": int(c["read_pairs"]), "bases": int(c["bases"]),
             "species_suspected": c["species_suspected"] or "no", "care_status": c["care_status"] or "not recorded",
             "animal_id_uncertain": c["animal_id_uncertain"] or "no", "deep_last": c["deep_last"]}
        r.update(size_cols(int(c["bases"]), int(srar[run]["normalized_bytes"]) / 1e9, fq_gb))
        rows.append(r)

import math
for r in rows:
    for k, v in (("species_suspected", "no"), ("care_status", "not recorded"), ("animal_id_uncertain", "no"),
                 ("deep_last", "no")):
        r.setdefault(k, v)
    g = float(r["gbp"])
    ws, src = None, "envelope 0.5 + 1.05 h/Gbp"
    if r["batch"] == "old23":
        try:
            with open(f"{os.environ.get('FIRST_RUN_RESULTS', 'results')}/public_bats/{r['sample']}/summary.tsv") as h:
                ws, src = float(next(csv.DictReader(h, delimiter="\t"))["wall_h"]), "measured (first run)"
        except OSError:
            pass
    if ws is None:
        ws = 0.5 + 1.05 * g
    r["ws_hours"], r["ws_hours_source"] = f"{ws:.2f}", src
    ws = float(r["ws_hours"])     # the rounded value of the sheet, as check_samples.py recomputes it (4550: 26 h, not 25)
    r["job_hours"] = str(min(72, max(4, math.ceil(1.5 * (ws + 0.1 * g + K2_LOAD_HOURS)))))
    need = max(1.25 * float(r["peak_disk_gb_est"]) + 20, 11 * float(r["sra_gb"]) + float(r["fastq_gz_gb"]) + 5)
    r["local_disk_gb"] = str(max(80, math.ceil(need / 10) * 10))
    r["source"] = SOURCE[r["batch"]]
    r["left_out"], r["left_out_reason"] = ("yes", LEFT_OUT[r["sample"]]) if r["sample"] in LEFT_OUT else ("no", "")
    r["species"] = SPELLING.get(r["species"], r["species"])
    h = HOST[r["species"]]
    r.update(ncbi_species=h["ncbi_species_name"], host_index=h["index_id"], host_closeness=h["closeness"],
             host_mito=h["mito_accession"], host_mito_closeness=h["mito_closeness"])
w = csv.DictWriter(sys.stdout, COLS, delimiter="\t", lineterminator="\n")
w.writeheader()
w.writerows(rows)
