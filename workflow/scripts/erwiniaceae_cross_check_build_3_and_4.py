#!/usr/bin/env python3
"""Item 3: link each of our 60 animals (plus the 2 blanks) to the 16S survey PRJNA977964.
Item 4: the committed plant-marker, ams, hrp/hrc, effector and lens content for the
Erwiniaceae-genus bins of the bats, one row per bin."""
import csv, os, sys
from collections import defaultdict

W = sys.argv[1]
E = os.path.join(W, "export")

# ---------------- item 3 ----------------
S = list(csv.DictReader(open(os.path.join(E, "supplement/S1_samples_508_cleaned_v2.tsv")), delimiter="\t"))
R = list(csv.DictReader(open(os.path.join(W, "work/runinfo_raw.csv"))))
by_name = {r["SampleName"]: r for r in R}
by_lower = {k.lower(): v for k, v in by_name.items()}

rows3 = []
for s in S:
    sid = s["sample_id"]
    base = sid[:-len("_shotgun")] if sid.endswith("_shotgun") else sid
    m = by_name.get(base) or by_lower.get(base.lower())
    rows3.append(dict(
        shotgun_run_accession=s["run_accession"], shotgun_sample_id=sid,
        shotgun_biosample=s["biosample_accession"], host=s["host"], group=s["group"],
        country=s["country"], site=s["site"], collection_date=s["collection_date"],
        survey_key_tried=base,
        matched="yes" if m else "no",
        survey_run_accession=m["Run"] if m else "",
        survey_sample_name=m["SampleName"] if m else "",
        survey_biosample=m["BioSample"] if m else "",
        survey_scientific_name=m["ScientificName"] if m else "",
        match_rule="exact SampleName == shotgun sample_id without the '_shotgun' suffix" if m else "no SampleName in PRJNA977964 equals this key"))
with open(os.path.join(W, "out", "T3_link_to_16S_survey_PRJNA977964.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows3[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows3)
print("item 3: matched", sum(1 for r in rows3 if r["matched"] == "yes"), "of", len(rows3))

# ---------------- item 4 ----------------
bins1a = {r["bin_id"]: r for r in
          csv.DictReader(open(os.path.join(W, "out", "T1a_T2_bins_gtdb_silva_ani.tsv")), delimiter="\t")}
erw_bins = [b for b, r in bins1a.items() if r["in_ncbi_family_erwiniaceae"] == "yes"]

# results/blank_filtered_plant_markers/hit_flags.tsv: one row per plant-marker gene hit,
# with the bin it sits in. Primary length class only; blank-derived hits reported separately.
hits = defaultdict(list)
p = os.path.join(E, "results/blank_filtered_plant_markers/hit_flags.tsv")
for r in csv.DictReader(open(p), delimiter="\t"):
    if r["cohort"] != "animals" or r["length_class"] != "long" or r["bin"] in ("NA", ""):
        continue
    hits[(r["sample_id"], r["bin"])].append(r)

# amylovoran_by_bin.tsv: the ams operon
ams = {}
p = os.path.join(E, "docs/plant_markers_b_clean_density/amylovoran_by_bin.tsv")
for r in csv.DictReader(open(p), delimiter="\t"):
    if r["version"] == "B_clean_density" and r["length_tier"] == "primary" and r["panel_tier"] == "primary":
        ams[r["bin_id"]] = r

# lens flag, S7b
lens = {r["bin_id"]: r for r in
        csv.DictReader(open(os.path.join(E, "supplement/S7b_lens_by_bin_508.tsv")), delimiter="\t")}
# plant taxa screen, S7e
screen = {}
for r in csv.DictReader(open(os.path.join(E, "supplement/S7e_plant_taxa_bin_screen_508.tsv")), delimiter="\t"):
    screen[r["run_accession"] + "__" + r["bin"]] = r
# Table 7 v2: ams / CAZy / secretion systems as published
t7 = {}
for r in csv.DictReader(open(os.path.join(E, "results/manuscript/table7_v2.tsv")), delimiter="\t"):
    t7[r["bin"]] = r
# plant interaction profile
pip = {r["bin_id"]: r for r in
       csv.DictReader(open(os.path.join(E, "results/plant_interaction_profile/plant_interaction_bins_508.tsv")), delimiter="\t")}
flagged = {r["bin_id"] for r in
           csv.DictReader(open(os.path.join(E, "results/plant_interaction_profile/plant_interaction_flagged_bins_508.tsv")), delimiter="\t")}

def hits_of(sample_id, binname, panel):
    return [h for h in hits.get((sample_id, binname), []) if h["search"] == panel]

rows4 = []
for b in sorted(erw_bins):
    base = bins1a[b]
    pp = hits_of(base["sample_id"], base["bin"], "plant_pathogen")
    pa = hits_of(base["sample_id"], base["bin"], "plant_association")
    ids = sorted({h["marker"] for h in pp})
    ids_clean = sorted({h["marker"] for h in pp if h["blank_derived"] == "no"})
    a = ams.get(b, {})
    l = lens.get(b, {})
    sc = screen.get(b, {})
    t = t7.get(b, {})
    pi = pip.get(b, {})
    rows4.append(dict(
        bin_id=b, run_accession=base["run_accession"], sample_id=base["sample_id"],
        host=base["host"], gtdb_genus=base["gtdb_genus"], gtdb_species=base["gtdb_species"],
        quality=base["quality"], checkm2_completeness_pct=base["checkm2_completeness_pct"],
        # hrp / hrc / effectors, from docs/plant_markers_b_clean_density/named_bins.tsv
        plant_pathogen_markers=len(ids),
        plant_pathogen_gene_hits=len(pp),
        plant_pathogen_markers_not_blank_derived=len(ids_clean),
        plant_pathogen_families=";".join(sorted({h["family_id"] for h in pp})),
        hrp_genes=";".join(sorted(x for x in ids if x.startswith("hrp"))) or "none",
        hrc_genes=";".join(sorted(x for x in ids if x.startswith("hrc"))) or "none",
        type_iii_effectors=";".join(sorted(x for x in ids if x.startswith(("avr", "dsp", "hop")))) or "none",
        other_plant_pathogen_markers=";".join(sorted(
            x for x in ids if not x.startswith(("hrp", "hrc", "avr", "dsp", "hop", "ams")))) or "none",
        # ams operon
        ams_markers_of_12=a.get("ams_markers", "0"), ams_gene_ids=a.get("ams_marker_ids", "none"),
        ams_operon_share=a.get("operon_share", "0"), ams_best_identity=a.get("best_identity", ""),
        amsD_present=t.get("amsD_present", ""), amsE_present=t.get("amsE_present", ""),
        table7v2_ams_genes_present_of_12=t.get("ams_genes_present_of_12", ""),
        # plant-association markers
        plant_association_markers=len({h["marker"] for h in pa}),
        plant_association_gene_hits=len(pa),
        plant_association_markers_not_blank_derived=len({h["marker"] for h in pa if h["blank_derived"] == "no"}),
        plant_association_families=";".join(sorted({h["family_id"] for h in pa})),
        plant_interaction_families_total=pi.get("families_total", ""),
        plant_interaction_reaches_reference=pi.get("reaches_reference_adjusted", ""),
        plant_interaction_flagged_bin=("yes" if b in flagged else "no"),
        plant_cell_wall_cazyme_genes=t.get("plant_cell_wall_cazyme_genes", ""),
        secretion_systems_present=t.get("secretion_systems_present", ""),
        # lens flag, S7b
        lens_plant_hits=l.get("bacterial_plant_hits", ""),
        lens_animal_hits=l.get("bacterial_animal_hits", ""),
        lens_human_hits=l.get("bacterial_human_hits", ""),
        lens_plant_diagnostic_hits=l.get("bacterial_plant_diagnostic_hits", ""),
        lens_animal_diagnostic_hits=l.get("bacterial_animal_diagnostic_hits", ""),
        # plant-pathogen taxon screen, S7e
        screen_skani_best_species=sc.get("skani_best_species", ""),
        screen_skani_best_ani=sc.get("skani_best_ani", ""),
        screen_species_level_match_ge95=sc.get("species_level_match_ge95", ""),
        screen_reported_plant_role=sc.get("skani_best_reported_plant_role", ""),
    ))
with open(os.path.join(W, "out", "T4_bat_erwiniaceae_bins_committed_evidence.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows4[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows4)
print("item 4: rows", len(rows4))
