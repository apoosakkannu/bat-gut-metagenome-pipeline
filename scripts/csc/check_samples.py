"""Check config/csc/samples.tsv: 271 rows (81 public bats: 23 old + 58 new; 18 Nathusius' bats, batch N; 172 public bats of
batches F 10, G 22, H 60, J 80), the batches, the required columns, diet groups, deep_last, and agreement with
the earlier inventories (F-J: docs/csc/batches_DG_check/batches_DG_check.tsv). Prints every check and exits 1 on any failure.
  in the repository:  config/config.yaml public_bats.samples (the old 23), config/public_bats_all.yaml (batch A),
                      docs/bat_diet_selection.tsv (old 23 metadata), config/csc/csc.yaml (generated list)
  optional:           --selected <selected.json> (Step 1 inventory of the 58, workstation .resi/work/bats2-1203/)
Species labels: the recorded label maps to the sheet label by config/csc/species_spelling.tsv; the labels of species,
ncbi_species and diet (and docs/csc/host_genomes.tsv species_in_study) must not differ only by case, spaces or one letter.
usage: python3 -I scripts/csc/check_samples.py [--selected <selected.json>]
Needs PyYAML: on Roihu run it with /projappl/<project>/csc_envs/snakemake/bin/python (Python 3.12.8). Runs on Python 3.8+.
"""
import csv, json, sys
import yaml

ok = True


def check(cond, text):
    global ok
    print(("PASS " if cond else "FAIL ") + text)
    ok &= bool(cond)


rows = list(csv.DictReader(open("config/csc/samples.tsv"), delimiter="\t"))
SPELLING = {r["recorded_label"]: r["sheet_label"]
            for r in csv.DictReader(open("config/csc/species_spelling.tsv"), delimiter="\t")}


def sheet_label(recorded):
    return SPELLING.get(recorded, recorded)
by = {r["sample"]: r for r in rows}
need = ["sample", "runs", "study", "batch", "species", "diet", "wild_captive", "country", "read_pairs", "bases",
        "below_floor", "gbp", "sra_gb", "peak_disk_gb_est", "job_hours", "ncbi_species", "host_index", "host_closeness",
        "host_mito", "host_mito_closeness", "ws_hours", "ws_hours_source", "local_disk_gb", "source",
        "species_suspected", "care_status", "animal_id_uncertain", "deep_last", "left_out"]
FGHJ = ("F", "G", "H", "J")
n_pub = sum(r["batch"] not in ("N",) + FGHJ for r in rows); n_n = sum(r["batch"] == "N" for r in rows)
n_f = sum(r["batch"] in FGHJ for r in rows)
check(n_pub == 81 and n_n == 18 and n_f == 172,
      f"{n_pub} public bats + {n_n} Nathusius' bats (batch N) + {n_f} F-J = {len(rows)} rows (81 + 18 + 172 = 271)")
check(len(by) == len(rows), "sample names unique")
runs = [x for r in rows for x in r["runs"].split(",")]
check(len(runs) == len(set(runs)), f"SRA runs unique ({len(runs)} runs)")
count = {b: sum(r["batch"] == b for r in rows) for b in ("old23", "A", "B", "C", "N") + FGHJ}
check(count == {"old23": 23, "A": 14, "B": 28, "C": 16, "N": 18, "F": 10, "G": 22, "H": 60, "J": 80}, f"batches {count}")
study = {"A": "PRJNA1185808", "B": "PRJNA954561", "C": "PRJNA415003", "N": "PRJNA1204523", "F": "PRJNA1253095",
         "G": "PRJEB103765", "H": "PRJNA1298781", "J": "PRJNA739024"}
check(all(study[r["batch"]] == r["study"] for r in rows if r["batch"] != "old23"), "batch A/B/C/N/F/G/H/J = study")
fm = [r for r in csv.DictReader(open("resources/samples.tsv"), delimiter="\t")]
nb = {r["run_accession"]: r for r in fm if r["batch"] == "nathusius_bat"}
check(sorted(r["runs"] for r in rows if r["batch"] == "N") == sorted(nb), "batch N = the 18 Nathusius' bat runs of resources/samples.tsv")
blanks = {r["run_accession"] for r in fm if r["group"] == "control"}
check(len(blanks) == 2 and not blanks & set(x for r in rows for x in r["runs"].split(",")),
      f"the 2 extraction blanks ({', '.join(sorted(blanks))}) are not in the sheet")
check(all(r["source"] == ("first manuscript data (PRJNA1204523, Nathusius' bats)" if r["batch"] == "N" else r["source"])
          and r["source"] for r in rows), "source filled; batch N = first manuscript data")
check(all(int(r["local_disk_gb"]) >= 11 * float(r["sra_gb"]) + float(r["fastq_gz_gb"]) + 5 for r in rows),
      "local_disk_gb leaves the download's 10 x .sra temporary space (tmp_factor) next to the .sra")
check(all(r[c] for r in rows for c in need), "required columns filled on every row")
check(all(r["below_floor"] == ("yes" if int(r["bases"]) < 3.5e9 else "no") for r in rows), "below_floor = bases < 3.5 Gbp")
check(by.get("Vamp_5085", {}).get("runs") == "SRR6202135", "Vamp_5085 uses SRR6202135 alone")
import math
check(all(int(r["job_hours"]) == min(72, max(4, math.ceil(1.5 * (float(r["ws_hours"]) + 0.1 * float(r["gbp"]) + 0.1))))
          for r in rows), "job_hours = ceil(1.5 x (ws_hours + 0.1 h/Gbp + 0.1 h Kraken2 load)), 4-72 h")
check(all(int(r["local_disk_gb"]) >= 80 and int(r["local_disk_gb"]) >= 1.25 * float(r["peak_disk_gb_est"]) + 20
          for r in rows), "local_disk_gb >= 1.25 x peak estimate + 20 and >= 80")
# diet groups (plant_screens.py diet_group reads `diet`): every animal has one of the six; Nathusius' bats are insect
DIETS = {"fruit", "nectar", "insect", "blood", "meat", "fish"}
check(all(r["diet"] in DIETS for r in rows), f"diet of every row in {sorted(DIETS)}")
check(all(r["diet"] == "insect" for r in rows if r["species"] == "Pipistrellus nathusii")
      and sum(r["species"] == "Pipistrellus nathusii" for r in rows) == 18, "the 18 Nathusius' bats: diet insect")
check(all(r["diet"] == "insect" for r in rows if r["batch"] in ("F", "G", "H"))
      and all(r["diet"] == "blood" for r in rows if r["batch"] == "J"), "F, G, H insect; J blood")
for c in ("species_suspected", "animal_id_uncertain", "deep_last"):
    check(all(r[c] in ("yes", "no") for r in rows), f"{c} is yes or no on every row")
DEEP = {"ERR15951201", "ERR15951196", "ERR15951207", "SRR14860617"}
check({r["sample"] for r in rows if r["deep_last"] == "yes"} == DEEP, f"deep_last = {', '.join(sorted(DEEP))}")
check(sum(r["species_suspected"] == "yes" for r in rows) == 10 and all(r["batch"] == "G" for r in rows
      if r["species_suspected"] == "yes"), "species_suspected: 10, all batch G")
check(sum(r["animal_id_uncertain"] == "yes" for r in rows) == 20 and all(r["batch"] == "J" for r in rows
      if r["animal_id_uncertain"] == "yes"), "animal_id_uncertain: 20, all batch J")
check(all(r["care_status"] != "not recorded" for r in rows if r["batch"] in ("F", "G")), "care_status recorded on F and G")
lo = {r["sample"]: r for r in csv.DictReader(open("config/csc/left_out_runs.tsv"), delimiter="\t")}
check(all(r["left_out"] in ("yes", "no") and (r["left_out"] == "yes") == bool(r["left_out_reason"]) for r in rows)
      and {r["sample"] for r in rows if r["left_out"] == "yes"} == set(lo)
      and all(lo[s]["reason"] == by[s]["left_out_reason"] and lo[s]["runs"] == by[s]["runs"] for s in lo),
      f"left_out = config/csc/left_out_runs.tsv ({', '.join(sorted(lo)) or 'none'}), with its reason")
dg = [c for c in csv.DictReader(open("docs/csc/batches_DG_check/batches_DG_check.tsv"), delimiter="\t")
      if c["include"] == "include"]
fr = [r for r in rows if r["batch"] in FGHJ]
dgr = {c["run"]: c for c in dg}
check(sorted(r["runs"] for r in fr) == sorted(dgr) and all(r["sample"] == r["runs"] for r in fr),
      f"F-J = the {len(dg)} included runs of batches_DG_check.tsv; sample name = run")
check(all(dgr[r["runs"]]["batch"] == r["batch"] and sheet_label(dgr[r["runs"]]["host_species_record"]) == r["species"]
          and int(dgr[r["runs"]]["read_pairs"]) == int(r["read_pairs"]) and int(dgr[r["runs"]]["bases"]) == int(r["bases"])
          and dgr[r["runs"]]["diet"] == r["diet"] and dgr[r["runs"]]["deep_last"] == r["deep_last"] for r in fr),
      "F-J batch, species, read pairs, bases, diet, deep_last = batches_DG_check.tsv")
hg = {h["species_in_study"]: h for h in csv.DictReader(open("docs/csc/host_genomes.tsv"), delimiter="\t")}
check(all(r["species"] in hg and hg[r["species"]]["index_id"] == r["host_index"]
          and hg[r["species"]]["ncbi_species_name"] == r["ncbi_species"] for r in rows),
      "host genome per species = docs/csc/host_genomes.tsv")


# spelling slips (Anbu 2026-12-04, after 'Megaderma lyr' next to 'Megaderma lyra')
def norm(label):
    return " ".join(label.split()).casefold()


def one_slip(a, b):
    """True when a and b differ by one letter: one substitution, one insertion or one deletion."""
    if abs(len(a) - len(b)) > 1:
        return False
    if len(a) > len(b):
        a, b = b, a
    i = 0
    while i < len(a) and a[i] == b[i]:
        i += 1
    return a[i + 1:] == b[i + 1:] if len(a) == len(b) else a[i:] == b[i + 1:]


def slips(labels):
    labels = sorted(set(labels))
    return [f"'{a}' / '{b}'" for i, a in enumerate(labels) for b in labels[i + 1:]
            if norm(a) == norm(b) or one_slip(norm(a), norm(b))]


for col, labels in (("species", [r["species"] for r in rows]), ("ncbi_species", [r["ncbi_species"] for r in rows]),
                    ("diet", [r["diet"] for r in rows]), ("host_genomes.tsv species_in_study", list(hg))):
    bad = slips(labels) + [f"'{x}' (spaces)" for x in set(labels) if x != " ".join(x.split())]
    check(not bad, f"{col}: no two labels differ only by case, spaces or one letter"
          + (": " + ", ".join(bad) if bad else f" ({len(set(labels))} labels)"))
# across species and ncbi_species, a near-identical pair is allowed only as one row's own study and NCBI spelling
# (Murina huttoni / Murina huttonii: the study's spelling and NCBI's)
own = {(r["species"], r["ncbi_species"]) for r in rows}
bad = [p for p in slips([r["species"] for r in rows] + [r["ncbi_species"] for r in rows])
       if tuple(x.strip("'") for x in p.split(" / ")) not in own | {(b, a) for a, b in own}]
check(not bad, "species vs ncbi_species: no near-identical labels across the two columns except a row's own pair"
      + (": " + ", ".join(bad) if bad else ""))
pairs = {}
for r in rows:
    pairs.setdefault(r["ncbi_species"], set()).add(r["species"])
two = {k: sorted(v) for k, v in pairs.items() if len(v) > 1}
check(not two and len({r["species"] for r in rows}) == len(pairs),
      "one species label per NCBI species (no species under two names)" + (f": {two}" if two else ""))
left = sorted({r["species"] for r in rows} & set(SPELLING))
check(not left and not set(hg) & set(SPELLING), "no recorded spelling of config/csc/species_spelling.tsv left in the sheet"
      + (f": {left}" if left else ""))

cfg = yaml.safe_load(open("config/config.yaml"))["public_bats"]["samples"]
old = [r for r in rows if r["batch"] == "old23"]
check(sorted(s["sample"] for s in cfg) == sorted(r["sample"] for r in old), "old23 = config.yaml public_bats.samples")
check(all(",".join(s["runs"]) == by[s["sample"]]["runs"] and int(s["read_pairs"]) == int(by[s["sample"]]["read_pairs"])
          for s in cfg), "old23 runs and read pairs = config.yaml")
diet = {r["sample_alias"]: r for r in csv.DictReader(open("docs/bat_diet_selection.tsv"), delimiter="\t")}
check(all(sheet_label(diet[r["sample"]]["host_species"]) == r["species"] for r in old),
      "old23 species = docs/bat_diet_selection.tsv (with config/csc/species_spelling.tsv)")
pa = yaml.safe_load(open("config/public_bats_all.yaml"))["public_bats"]
check(sorted(pa["run_samples"]) == sorted(r["sample"] for r in rows if r["batch"] == "A"),
      "batch A = config/public_bats_all.yaml run_samples")
pas = {s["sample"]: s for s in pa["samples"]}
check(all(",".join(pas[s]["runs"]) == by[s]["runs"] for s in pa["run_samples"]), "batch A runs = public_bats_all.yaml")
csc = yaml.safe_load(open("config/csc/csc.yaml"))["public_bats"]["samples"]
check([s["sample"] for s in csc] == [r["sample"] for r in rows]
      and all(",".join(s["runs"]) == by[s["sample"]]["runs"] for s in csc), "config/csc/csc.yaml list = samples.tsv")
ch = yaml.safe_load(open("config/csc/csc.yaml"))["csc_host"]["samples"]
check(sorted(ch) == sorted(by) and all(ch[s]["index"] == by[s]["host_index"] and ch[s]["mito"] == by[s]["host_mito"]
                                       for s in ch), "config/csc/csc.yaml csc_host.samples = samples.tsv")

if "--selected" in sys.argv:
    sel = [s for s in json.load(open(sys.argv[sys.argv.index("--selected") + 1]))
           if s["project"] in ("PRJNA1185808", "PRJNA954561", "PRJNA415003")]
    new = [r for r in rows if r["batch"] not in ("old23", "N") + FGHJ]
    check(sorted(s["sample"] for s in sel) == sorted(r["sample"] for r in new), f"58 new = selected.json ({len(sel)})")
    same = [s for s in sel if s["sample"] != "Vamp_5085"]
    check(all(",".join(s["runs"]) == by[s["sample"]]["runs"] and s["read_pairs"] == int(by[s["sample"]]["read_pairs"])
              and sheet_label(s["species"]) == by[s["sample"]]["species"] and s["country"] == by[s["sample"]]["country"] for s in same),
          "57 new rows: runs, read pairs, species (with species_spelling.tsv), country = selected.json (Vamp_5085: one run by decision)")
print("ALL CHECKS PASS" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
