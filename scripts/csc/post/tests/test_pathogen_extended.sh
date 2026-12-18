#!/usr/bin/env bash
# scripts/csc/post/pathogen_extended.py on a small built tree: the alias name fixes, the new groups, the
# no-double-count guard, rule A's three conditions, rule B, the optional bin-depth rule C, the per-diet shares
# and the contaminant audit. Standard library, nothing downloaded, no CSC file read.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$HERE/../../../.." && pwd)
PY=${PY:-python3}
W=$(mktemp -d); trap 'rm -rf "$W"' EXIT
cd "$TOP"

# A sheet with the five diet groups, two studies and samples on both sides of the 5 Gbp floor.
{ printf 'sample\truns\tstudy\tdiet\tgbp\n'
  printf 'A1\tRUN_A1\tPRJ1\tinsect\t12.0\n'
  printf 'A2\tRUN_A2\tPRJ1\tinsect\t11.0\n'
  printf 'A3\tRUN_A3\tPRJ1\tinsect\t2.0\n'
  printf 'A4\tRUN_A4\tPRJ2\tfruit\t9.0\n'
  printf 'A5\tRUN_A5\tPRJ2\tnectar\t1.5\n'
  printf 'A6\tRUN_A6\tPRJ2\tblood\t3.0\n'
  printf 'A7\tRUN_A7\tPRJ3\tfish\t8.0\n'
  printf 'A8\tRUN_A8\tPRJ3\tmeat\t7.0\n'
  # PRJ4: five animals of one study, every one below the 5 Gbp floor. This is the shape of the real
  # Staphylococcus chromogenes carriers, and it fires rule A conditions a AND c -- but only if the genus is on
  # the Salter list. Staphylococcus is not in Table 1, so the target must survive.
  printf 'A9\tRUN_A9\tPRJ4\tblood\t1.0\n'
  printf 'A10\tRUN_A10\tPRJ4\tblood\t2.0\n'
  printf 'A11\tRUN_A11\tPRJ4\tblood\t3.0\n'
  printf 'A12\tRUN_A12\tPRJ4\tblood\t4.0\n'
  printf 'A13\tRUN_A13\tPRJ4\tblood\t2.5\n'; } > "$W"/samples.tsv

# S4. One bin per line; the columns pathogen_extended.py reads plus the ones it copies through.
s4=$W/S4_bins.tsv
printf 'bin_id\trun_accession\tsample_id\thost\tbin\tquality\tcheckm2_completeness\tcheckm2_contamination\tsize_bp\tcontigs\tmean_depth\tgtdb_genus\tgtdb_species\thas_gtdb_species\tbacterial\tanalysis_set\n' > "$s4"
b() { printf '%s__%s\t%s\t%s\thost\t%s\thigh\t95\t1\t4000000\t100\t%s\tg__%s\ts__%s\t%s\tyes\t%s\n' \
        "$1" "$2" "$1" "$1" "$2" "$3" "$4" "$5" "$([ -n "$5" ] && echo yes || echo no)" "${6:-yes}" >> "$s4"; }
#  run       bin     depth genus          species
b RUN_A1 bin.1 40 Sarcina       "Sarcina perfringens"          # the renamed C. perfringens: alias must catch it
b RUN_A2 bin.1 35 Sarcina       "Sarcina perfringens"
b RUN_A3 bin.1  3 Escherichia   "Escherichia boydii"           # Shigella through the patch 8 alias, renamed on output
b RUN_A1 bin.2 50 Escherichia   "Escherichia coli"             # kept: 3 animals, 2 studies
b RUN_A3 bin.2 20 Escherichia   "Escherichia coli"
b RUN_A7 bin.1 25 Escherichia   "Escherichia coli"
b RUN_A3 bin.3  4 Escherichia   "Escherichia fergusonii"       # rule A (b): one animal, 2.0 Gbp
b RUN_A1 bin.3 30 Bradyrhizobium ""                            # a contaminant genus, a target since patch 9c
b RUN_A2 bin.2 28 Bradyrhizobium ""
b RUN_A3 bin.4 10 Bradyrhizobium ""
b RUN_A1 bin.4 18 Yersinia      "Yersinia entomophaga"         # rule B
b RUN_A4 bin.1 22 Edwardsiella  "Edwardsiella tarda"           # new animal_human target, plant + blood diets
b RUN_A6 bin.1  9 Edwardsiella  "Edwardsiella tarda"
b RUN_A5 bin.1  2 Pantoea       "Pantoea ananatis"             # plant group, nectar -> plant
b RUN_A4 bin.2 15 Pantoea       ""                             # genus-level Pantoea: pathogen side only, no target
b RUN_A8 bin.1 12 Rosenbergiella ""                            # plant_associated, meat diet
b RUN_A7 bin.2  7 Asaia         ""                             # plant_associated, fish diet
b RUN_A2 bin.3 16 Kluyvera      ""                             # human_opportunist
b RUN_A6 bin.2 11 Xylella       ""                             # plant, genus_fallback
b RUN_A6 bin.3  6 Escherichia   "Escherichia coli"       no    # outside the analysis set: must not count
# Staphylococcus chromogenes in 5 animals of one study, all below the floor: rule A must NOT touch it, because
# Staphylococcus is not a genus of Salter et al. 2014 Table 1 (checked against the paper, 12 December 2026).
b RUN_A9  bin.1 20 Staphylococcus "Staphylococcus chromogenes"
b RUN_A10 bin.1 20 Staphylococcus "Staphylococcus chromogenes"
b RUN_A11 bin.1 20 Staphylococcus "Staphylococcus chromogenes"
b RUN_A12 bin.1 20 Staphylococcus "Staphylococcus chromogenes"
b RUN_A13 bin.1 20 Staphylococcus "Staphylococcus chromogenes"
# Enterobacter IS in Table 1 and is a genus target, so it must be audited; over two studies it is kept.
b RUN_A7  bin.3 20 Enterobacter  ""
b RUN_A9  bin.2 20 Enterobacter  ""

run() { $PY -I scripts/csc/post/pathogen_extended.py \
          config/csc/post/pathogen_taxa_second_paper.tsv \
          config/csc/post/pathogen_taxa_second_paper_extension.tsv \
          config/csc/post/reagent_contaminants_salter_2014.tsv \
          config/csc/post/rule_b_non_pathogen_species.tsv \
          config/csc/post/group_genus_pathogen_side_only.tsv \
          "$s4" "$W"/samples.tsv "$1" "$2"; }

run '{}' "$W"/out > "$W"/log.txt
cat "$W"/log.txt
run '{"bin_mean_depth_floor":10}' "$W"/out_c > "$W"/log_c.txt

$PY - "$W" <<'PY'
import csv, sys
W = sys.argv[1]
def rd(d, name, key=None):
    rows = list(csv.DictReader(open(f"{W}/{d}/{name}"), delimiter="\t"))
    return {r[key]: r for r in rows} if key else rows

ok = True
def check(label, got, want):
    global ok
    if str(got) != str(want):
        print(f"FAIL {label}: got {got!r}, want {want!r}"); ok = False
    else:
        print(f"ok   {label}: {got}")

tx = rd("out", "pathogen_taxa_extended.tsv", "label")

# 1. The alias name fix. Without `Sarcina perfringens` in gtdb_aliases this target has no bin at all.
check("C. perfringens bins", tx["Clostridium perfringens"]["bins"], 2)
check("C. perfringens animals", tx["Clostridium perfringens"]["animals"], 2)
check("C. perfringens reported species", tx["Clostridium perfringens"]["gtdb_species_seen"],
      "Clostridium perfringens")

# 2. The second name fix is reporting only: the Shigella genus row already matched Escherichia boydii.
check("Shigella bins", tx["Shigella"]["bins"], 1)
check("Shigella reported species", tx["Shigella"]["gtdb_species_seen"], "Shigella boydii")

# 3. Rule A. E. coli is kept (3 animals over 2 studies, not all shallow); E. fergusonii goes on condition b.
check("E. coli left out", tx["Escherichia coli"]["left_out"], "no")
check("E. coli studies", tx["Escherichia coli"]["studies"], 2)
check("E. coli animals below the floor", tx["Escherichia coli"]["animals_below_gbp_floor"], 1)
check("E. fergusonii left out", tx["Escherichia fergusonii"]["left_out"], "yes")
check("E. fergusonii rule", tx["Escherichia fergusonii"]["left_out_rule"], "A")
check("E. fergusonii condition", tx["Escherichia fergusonii"]["rule_a_conditions"], "b_single_shallow_animal")

# 4. Rule A does not touch a target whose genus is not on the Salter list.
check("Edwardsiella tarda rule A genus", tx["Edwardsiella tarda"]["rule_a_genus"], "")
check("Edwardsiella tarda left out", tx["Edwardsiella tarda"]["left_out"], "no")

# 5. Rule B: the Yersinia entomophaga bin is out, and Yersinia is not a genus target anyway (patch 8 split it).
exc = [r for r in rd("out", "pathogen_taxa_excluded.tsv") if r["rule"] == "B"]
check("rule B rows", len(exc), 0)   # no Yersinia genus target exists, so the species never matches a target
bins = rd("out", "pathogen_bins_extended.tsv")
check("no Yersinia entomophaga bin row", sum(1 for r in bins if r["gtdb_species"] == "s__Yersinia entomophaga"), 0)

# 6. The new groups, and the genus-level Pantoea bin that must not reach the plant group.
check("Pantoea ananatis group", tx["Pantoea ananatis"]["group"], "plant")
check("Pantoea ananatis bins", tx["Pantoea ananatis"]["bins"], 1)
check("Xylella grain", tx["Xylella"]["grain"], "genus_fallback")
check("Xylella genus_level_only", tx["Xylella"]["genus_level_only"], "yes")
check("Kluyvera group", tx["Kluyvera"]["group"], "human_opportunist")
check("Rosenbergiella group", tx["Rosenbergiella"]["group"], "plant_associated")
plant = {r["label"] for r in rd("out", "plant_taxa_table.tsv")}
check("plant table holds both groups", ("Pantoea ananatis" in plant and "Rosenbergiella" in plant), True)
check("plant table excludes the pathogen side", "Escherichia coli" in plant, False)
# the genus-level Pantoea bin is in no plant row
check("genus-level Pantoea not in a plant row",
      sum(1 for r in bins if r["gtdb_genus"] == "g__Pantoea" and r["gtdb_species"] == "s__"), 0)

# 7. Per diet. A4 is fruit and A5 nectar, both merged to plant; the denominator is the animals of that diet that
#    have an analysis bin (A4 and A5), so one carrier of two is 50.0 %.
diet = {(r["label"], r["diet_group"]): r for r in rd("out", "taxa_by_diet.tsv")}
check("E. tarda plant animals", diet[("Edwardsiella tarda", "plant")]["animals"], 1)
check("E. tarda plant denominator", diet[("Edwardsiella tarda", "plant")]["animals_in_diet_with_bins"], 2)
check("E. tarda plant share", diet[("Edwardsiella tarda", "plant")]["share_of_diet_animals_pct"], "50.0")
check("E. tarda blood animals", diet[("Edwardsiella tarda", "blood")]["animals"], 1)
check("E. tarda blood median Gbp", diet[("Edwardsiella tarda", "blood")]["median_sample_gbp_of_carriers"], "3.00")
check("P. ananatis plant median Gbp", diet[("Pantoea ananatis", "plant")]["median_sample_gbp_of_carriers"], "1.50")
check("Asaia fish animals", diet[("Asaia", "fish")]["animals"], 1)
# the patch 8 pathogen rows are not in the per-diet table, only the new rows and plant_associated
check("E. coli not in the per-diet table", ("Escherichia coli", "insect") in diet, False)

# 8. The contaminant audit sees Bradyrhizobium, a plant_associated target row since patch 9c.
ct = rd("out", "reagent_contaminant_genera.tsv", "genus")
check("Bradyrhizobium audited", ct["Bradyrhizobium"]["is_target"], "yes")
check("Bradyrhizobium animals", ct["Bradyrhizobium"]["animals"], 3)
check("Bradyrhizobium studies", ct["Bradyrhizobium"]["studies"], 1)
check("Bradyrhizobium would be left out", ct["Bradyrhizobium"]["would_be_left_out"], "yes")
check("Bradyrhizobium condition", ct["Bradyrhizobium"]["rule_a_conditions"], "a_one_study")
check("the Salter list is verified", ct["Bradyrhizobium"]["verified"], "yes")

# 9. The bin outside the analysis set is in no table.
check("non-analysis bin absent", sum(1 for r in bins if r["bin_id"] == "RUN_A6__bin.3"), 0)

# 10. Rule C, off by default and on when a floor is given. At 10, the two Pantoea/Asaia/E. fergusonii-grade bins
#     below 10x drop; the default run keeps them.
check("rule C off by default", sum(1 for r in bins if r["left_out_rule"] == "C"), 0)
bins_c = rd("out_c", "pathogen_bins_extended.tsv")
dropped = sorted(r["label"] for r in bins_c if r["left_out_rule"] == "C")
check("rule C drops the shallow bins", dropped,
      ['Asaia', 'Edwardsiella tarda', 'Escherichia fergusonii', 'Pantoea ananatis', 'Shigella'])

# 11. Group totals count each bin once, and a target rule A left out contributes none of them. The five insect
#     pathogen bins are the two Sarcina perfringens, the two E. coli and the E. boydii/Shigella bin; the
#     E. fergusonii bin of RUN_A3 is not among them, because rule A left that target out. 13 bins in all, the
#     14 (target, bin) matches less that one.
gd = {(r["group"], r["diet_group"]): r for r in rd("out", "group_by_diet.tsv")}
check("plant_associated in meat", gd[("plant_associated", "meat")]["bins"], 1)
check("pathogen bins in insect", gd[("pathogen", "insect")]["bins"], 5)
check("left-out bins stay out of the group totals",
      sum(int(r["bins"]) for r in rd("out", "group_by_diet.tsv")), 20)

# 12. The Salter list after the 12 December transcription of Table 1 (patch 9b).
#     Staphylococcus is NOT in Table 1, so Staphylococcus chromogenes survives rule A even though its five
#     carriers are one study and all below the floor -- the shape that would otherwise fire conditions a and c.
salter = {r["genus"]: r for r in csv.DictReader(
    (l for l in open("config/csc/post/reagent_contaminants_salter_2014.tsv") if not l.startswith("#")),
    delimiter="\t")}
check("Staphylococcus is not on the Salter list", "Staphylococcus" in salter, False)
sc = tx["Staphylococcus chromogenes"]
check("S. chromogenes animals", sc["animals"], 5)
check("S. chromogenes studies", sc["studies"], 1)
check("S. chromogenes animals below the floor", sc["animals_below_gbp_floor"], 5)
check("S. chromogenes rule A genus", sc["rule_a_genus"], "")
check("S. chromogenes conditions", sc["rule_a_conditions"], "")
check("S. chromogenes NOT left out", sc["left_out"], "no")
check("S. chromogenes stays in the group totals",
      sum(1 for r in bins if r["label"] == "Staphylococcus chromogenes" and r["left_out"] == "no"), 5)

# Enterobacter is in Table 1 and is a genus target, so it is audited; over two studies it is kept.
check("Enterobacter audited", ct["Enterobacter"]["is_target"], "yes")
check("Enterobacter audit targets", ct["Enterobacter"]["targets"], "Enterobacter")
check("Enterobacter audited bins", ct["Enterobacter"]["bins"], 2)
check("Enterobacter audited studies", ct["Enterobacter"]["studies"], 2)
check("Enterobacter not left out by the audit", ct["Enterobacter"]["would_be_left_out"], "no")
check("Enterobacter target not left out", tx["Enterobacter"]["left_out"], "no")
check("Enterobacter rule A entry names Table 1", tx["Enterobacter"]["rule_a_entry"], "Enterobacter (table_1)")
check("every Salter row is verified",
      sorted({r["verified"] for r in salter.values()}), ["yes"])
check("Table 1 rows", sum(1 for r in salter.values() if r["source"] == "table_1"), 92)

print("PASS" if ok else "FAILED"); sys.exit(0 if ok else 1)
PY
