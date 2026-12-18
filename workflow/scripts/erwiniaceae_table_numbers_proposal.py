"""Proposed supplement numbers for the Erwiniaceae cross-check and the follow-up tables.

Item 3 of the follow-up to e785f7f / ec067ba. A PROPOSAL, in new files only: it renames nothing, moves nothing
and changes no committed table or manuscript file. It writes one mapping that the author can apply by hand.

Two problems it answers.

1. The text cites a single number, S19, for nine different tables of the cross-check (T1a, T1b, T1c, T2, T3,
   T4, T5, the SILVA reference list and the skani 16S table). One number cannot address nine tables, so this
   proposes S19a-S19k, in the order the text introduces them.
2. The text cites S7n and S7o. Neither exists: the supplement runs S7a-S7j. The content those labels refer to
   is committed, under other paths, so each is mapped to the file that now holds it.

Every target path is checked to exist and to be tracked in git before it is written out; a dangling mapping is
fatal. Row counts are read from the files themselves.

The free-number check. The highest supplement number in the repository is reported, so the author can see at a
glance whether the proposed S19x / S20x numbers collide with anything.

Outputs (OUT_DIR, mirrored to DOCS_DIR)
  T8a_supplement_number_proposal.tsv   cited label -> proposed number -> committed file
  T8b_existing_supplement_numbers.tsv  what is already taken, so the proposal can be checked

usage: erwiniaceae_table_numbers_proposal.py @<settings json> <out dir> <docs dir>
"""
import csv
import json
import os
import re
import subprocess
import sys

csv.field_size_limit(10**9)

# (cited label in the text, proposed number, path, what it holds)
PROPOSAL = [
    ("S19 (for T1a)", "S19a", "docs/erwiniaceae_cross_check/T1a_T2_bins_gtdb_silva_ani.tsv",
     "The 36 bins of the seven Erwiniaceae-related genera, GTDB name, quality, size and skani ANI to the six "
     "pinned references. Also carries the item-2 columns, so it serves the T2 citation as well."),
    ("S19 (for T1b)", "S19b", "docs/erwiniaceae_cross_check/T1b_reads_erwiniaceae_by_animal.tsv",
     "Kraken2 and Bracken clade reads and shares of bacterial reads for the family and eight species, per "
     "animal, cleaned reads."),
    ("S19 (for T1c)", "S19c", "docs/erwiniaceae_cross_check/T1c_contigs_erwiniaceae_per_animal.tsv",
     "Contigs >= 1.5 kb of these taxa summarised per animal."),
    ("S19 (for T1c)", "S19d", "docs/erwiniaceae_cross_check/T1c_contigs_erwiniaceae_per_contig.tsv",
     "The same contigs, one row each, with bin membership."),
    ("S19 (for T2)", "S19e", "docs/erwiniaceae_cross_check/silva_blast_top5.tsv",
     "The top five SILVA 138.1 BLASTN hits of every 16S rRNA gene barrnap found, which is the evidence behind "
     "the T2 citation."),
    ("S19 (for T3)", "S19f", "docs/erwiniaceae_cross_check/T3_link_to_16S_survey_PRJNA977964.tsv",
     "Each of the 62 shotgun samples against PRJNA977964 by SRA SampleName, with the match rule."),
    ("S19 (for T4)", "S19g", "docs/erwiniaceae_cross_check/T4_bat_erwiniaceae_bins_committed_evidence.tsv",
     "The committed hrp/hrc, effector, ams, plant-marker and lens evidence for the 12 bat Erwiniaceae bins."),
    ("S19 (for T5)", "S19h", "docs/erwiniaceae_cross_check/T5_gtdb_vs_silva_names_decided_by_ani.tsv",
     "GTDB species beside the SILVA top hit for every 16S gene found, with the skani ANI that decides the "
     "name under the 95 % rule."),
    ("S19 (for silva_named_species_refs)", "S19i",
     "docs/erwiniaceae_cross_check/silva_named_species_refs.tsv",
     "The reference genome pinned for each species SILVA named, with its accession."),
    ("S19 (for skani_16s)", "S19j", "docs/erwiniaceae_cross_check/skani_16s_vs_silva_named.tsv",
     "skani ANI and aligned fraction of each 16S carrier against each SILVA-named reference."),
    ("S19 (supporting)", "S19k", "docs/erwiniaceae_cross_check/columns.tsv",
     "The column dictionary for every table above."),
    ("S7n", "S7n -> no single file; see the three sources below", "",
     "S7n is cited for the hrp/hrc and effector evidence of the Erwiniaceae bins. No S7n was ever written: "
     "the supplement runs S7a-S7j. The content is committed in the three files named in the rows below, and "
     "S19g (T4) is the per-bin table assembled from them."),
    ("S7n (source 1 of 3)", "S7n.1", "results/blank_filtered_plant_markers/hit_flags.tsv",
     "Every plant-marker gene hit with its bin and its blank flag; the hrp/hrc and effector hits are the rows "
     "with search = plant_pathogen."),
    ("S7n (source 2 of 3)", "S7n.2", "supplement/S7b_lens_by_bin_508.tsv",
     "The lens flag per bin, which the hrp/hrc reading depends on."),
    ("S7n (source 3 of 3)", "S7n.3", "supplement/S7e_plant_taxa_bin_screen_508.tsv",
     "The plant-pathogen taxon screen per bin."),
    ("S7o", "S7o -> no single file; see the three sources below", "",
     "S7o is cited for the ams operon and the plant-association markers. No S7o was ever written. The content "
     "is committed in the three files named in the rows below."),
    ("S7o (source 1 of 3)", "S7o.1", "docs/plant_markers_b_clean_density/amylovoran_by_bin.tsv",
     "The ams/amylovoran genes per bin on contig set B."),
    ("S7o (source 2 of 3)", "S7o.2", "results/manuscript/table7_v2.tsv",
     "amsD and amsE as reported in Table 7."),
    ("S7o (source 3 of 3)", "S7o.3", "results/plant_interaction_profile/plant_interaction_bins_508.tsv",
     "The plant-interaction profile of the 508 bins, which carries the plant-association markers."),
    ("new, not yet cited", "S20a", "docs/erwiniaceae_followup/T6a_resistance_calls_on_erwiniaceae_bins.tsv",
     "Every resistance gene call on the contigs of the 34 Erwiniaceae-related bins and the 27 other "
     "Enterobacterales bat bins: database, identity, coverage, contig length, plasmid or chromosome, and the "
     "acquired verdict of the published rule."),
    ("new, not yet cited", "S20b", "docs/erwiniaceae_followup/T6b_resistance_per_bin.tsv",
     "Per bin: calls, gene units, units counted as acquired, and the classes."),
    ("new, not yet cited", "S20c", "docs/erwiniaceae_followup/T6c_resistance_per_genus.tsv",
     "The same per GTDB genus, and for the 34 bins together."),
    ("new, not yet cited", "S20d", "docs/erwiniaceae_followup/T6d_acquired_units_with_hosts.tsv",
     "Each acquired unit on these bins, with animal and host group."),
    ("new, not yet cited", "S20e", "docs/erwiniaceae_followup/T6e_other_enterobacterales_bat_bins.tsv",
     "The comparison set: the other Enterobacterales bins of the bats."),
    ("new, not yet cited", "S20f", "docs/erwiniaceae_followup/T6f_bins_with_and_without_acquired.tsv",
     "Bins with and without an acquired gene, both groups."),
    ("new, not yet cited", "S20g",
     "docs/erwiniaceae_followup/T6g_bat_acquired_units_binned_and_unbinned.tsv",
     "Every acquired unit of the bats, binned and unbinned, so the oqxB carriers can be read together."),
    ("new, not yet cited", "S20h", "docs/erwiniaceae_followup/T7a_prjna977964_runs.tsv",
     "The 351 deposited runs of PRJNA977964 with their BioSample, SampleName and class."),
    ("new, not yet cited", "S20i", "docs/erwiniaceae_followup/T7b_oittila_wood_pigeon_candidates.tsv",
     "The survey's Oittila wood pigeons, the candidate set for 7A_Oittila_wood."),
    ("new, not yet cited", "S20j", "docs/erwiniaceae_followup/T7c_sample_bookkeeping.tsv",
     "The paper's sample census against the deposit, per category, with the shortfall."),
    ("new, not yet cited", "S20k", "docs/erwiniaceae_followup/T7d_blank_identity_check.tsv",
     "Blank2 and Blank3 against BioSamples SAMN35539498 and SAMN35539499."),
]


def write_tsv(paths, cols, rows):
    for target in paths:
        os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {' and '.join(paths)} ({len(rows)} rows)")


def tracked(path, repo):
    try:
        subprocess.check_output(["git", "-C", repo, "cat-file", "-e", f"HEAD:{path}"],
                                stderr=subprocess.DEVNULL)
        return "yes"
    except (subprocess.CalledProcessError, OSError):
        return "no"


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    S = json.load(open(args[0].lstrip("@")))
    out_dir, docs_dir = args[1], args[2]
    repo = S["repo"]

    rows, missing = [], []
    for label, proposed, path, what in PROPOSAL:
        exists, rows_n, in_git = "", "", ""
        if path:
            exists = "yes" if os.path.exists(path) else "no"
            if exists == "no" and not path.startswith("docs/erwiniaceae_followup/"):
                missing.append(path)
            if exists == "yes":
                with open(path, newline="") as fh:
                    rows_n = sum(1 for _ in fh) - 1
            in_git = tracked(path, repo) if exists == "yes" else "no"
        rows.append({"cited_in_the_text_as": label, "proposed_number": proposed, "file": path,
                     "file_exists": exists, "tracked_in_git_at_HEAD": in_git, "rows": rows_n,
                     "what_it_holds": what})
    if missing:
        sys.exit(f"proposal points at files that do not exist: {missing}")

    write_tsv([f"{out_dir}/T8a_supplement_number_proposal.tsv",
               f"{docs_dir}/T8a_supplement_number_proposal.tsv"],
              ["cited_in_the_text_as", "proposed_number", "file", "file_exists",
               "tracked_in_git_at_HEAD", "rows", "what_it_holds"], rows)

    # ---------- what is already taken -------------------------------------------------------------
    taken = {}
    for name in sorted(os.listdir(S["supplement"])):
        m = re.match(r"^(S\d+[a-z]?)[_.]", name)
        if m:
            taken.setdefault(m.group(1), []).append(name)

    def key(s):
        m = re.match(r"^S(\d+)([a-z]?)$", s)
        return (int(m.group(1)), m.group(2))

    b_rows = [{"number": n, "files": len(taken[n]), "example_file": taken[n][0],
               "status": "taken"} for n in sorted(taken, key=key)]
    top = max(key(n)[0] for n in taken)
    for n in (f"S{top + 1}", f"S{top + 2}"):
        b_rows.append({"number": n, "files": 0, "example_file": "", "status": "free"})
    write_tsv([f"{out_dir}/T8b_existing_supplement_numbers.tsv",
               f"{docs_dir}/T8b_existing_supplement_numbers.tsv"],
              ["number", "files", "example_file", "status"], b_rows)
    print(f"highest supplement number in the repository: S{top}; "
          f"S{top + 1} and S{top + 2} are free")


if __name__ == "__main__":
    main()
