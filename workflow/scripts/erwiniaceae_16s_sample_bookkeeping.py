"""Sample bookkeeping for the link between this study and the 16S survey PRJNA977964.

Item 2 of the follow-up to e785f7f / ec067ba. Two questions:

  1. Which samples of the companion 16S paper are not among the runs deposited in PRJNA977964?
  2. Are our Blank2 and Blank3 the same extracts as the survey's two sequenced extraction controls,
     BioSamples SAMN35539498 and SAMN35539499?

Inputs
------
`runinfo` is the SRA RunInfo table of PRJNA977964 retrieved with the NCBI E-utilities on 2026-11-27 by the run
of e785f7f (`efetch -db sra`; `-db biosample` returns nothing for this project, which is why the run accession
route is used). The derived four-column table this script writes, T7a, is the committed copy of it; the 167 kB
raw CSV is not committed.

`paper_counts` is the sample census of the companion paper as stated in the request - 263 birds, 88 bats,
3 extraction controls, 1 PCR control. It is NOT read from the manuscript and is NOT derivable from this
repository: it is a parameter, recorded in the settings so the arithmetic below is auditable.

What the script can and cannot answer
-------------------------------------
The deposited runs can be counted and classified exactly, so the SHORTFALL per category is exact. Naming the
individual missing bird and bat is not possible here: the companion paper's per-sample list is not in this
repository, and PRJNA977964's RunInfo carries no collection date, site or animal identifier beyond SampleName.
The script reports the shortfall and leaves the identification open rather than guessing.

Why the four are missing (author, 2026-11-28): they are the samples of the paper for which no sequences were
obtained, so they have no run. The column `no_sequences_obtained` and the text `what_is_missing` say so; the numbers
(351 deposited of 355) are unchanged.

The wood pigeon. T3 of e785f7f left `7A_Oittila_wood_shotgun` as the one shotgun sample with no SampleName
match in the survey. The request states it is the same bird as one of the survey's Oittila wood pigeons under a
different name. T7b lists every Oittila wood pigeon run of the survey as the candidate set. Nothing committed
decides which one it is; that needs the BioSample attributes or a sequence comparison, neither of which is here.

Outputs (OUT_DIR, mirrored to DOCS_DIR)
  T7a_prjna977964_runs.tsv            the 351 deposited runs: run, BioSample, SampleName, ScientificName, class
  T7b_oittila_wood_pigeon_candidates.tsv   the survey's Oittila wood pigeons, the candidate set for 7A
  T7c_sample_bookkeeping.tsv          the paper's census against the deposit, per category, with the shortfall
  T7d_blank_identity_check.tsv        Blank2 / Blank3 against SAMN35539498 / SAMN35539499

usage: erwiniaceae_16s_sample_bookkeeping.py @<settings json> <out dir> <docs dir>
"""
import csv
import json
import os
import re
import sys
from collections import Counter

csv.field_size_limit(10**9)

BIRD, BAT, OTHER = "bird metagenome", "bat gut metagenome", "metagenome"


def rd_tsv(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def write_tsv(paths, cols, rows):
    for target in paths:
        os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {' and '.join(paths)} ({len(rows)} rows)")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    S = json.load(open(args[0].lstrip("@")))
    out_dir, docs_dir = args[1], args[2]

    runs = list(csv.DictReader(open(S["runinfo"], newline="")))
    projects = {r["BioProject"] for r in runs}
    if projects != {"PRJNA977964"}:
        sys.exit(f"runinfo holds {projects}, expected only PRJNA977964")
    if len(runs) != S["expected_runs"]:
        sys.exit(f"expected {S['expected_runs']} runs, found {len(runs)}")

    def classify(r):
        if re.fullmatch(r"Blank\d+", r["SampleName"]):
            return "sequenced control (blank)"
        return {BIRD: "bird", BAT: "bat"}.get(r["ScientificName"], "other")

    # ---------- T7a: the deposit ------------------------------------------------------------------
    a_cols = ["run_accession", "biosample", "sample_name", "scientific_name", "sample_class",
              "library_name", "spots", "bases"]
    a_rows = [{"run_accession": r["Run"], "biosample": r["BioSample"], "sample_name": r["SampleName"],
               "scientific_name": r["ScientificName"], "sample_class": classify(r),
               "library_name": r["LibraryName"], "spots": r["spots"], "bases": r["bases"]}
              for r in sorted(runs, key=lambda r: (classify(r), r["SampleName"]))]
    write_tsv([f"{out_dir}/T7a_prjna977964_runs.tsv", f"{docs_dir}/T7a_prjna977964_runs.tsv"],
              a_cols, a_rows)
    counts = Counter(r["sample_class"] for r in a_rows)
    if len({r["biosample"] for r in a_rows}) != len(a_rows):
        sys.exit("a BioSample is used by more than one run; the one-run-per-sample assumption fails")

    # ---------- T7b: the Oittila wood pigeons -----------------------------------------------------
    b_cols = ["run_accession", "biosample", "sample_name", "scientific_name", "note"]
    b_rows = [{"run_accession": r["run_accession"], "biosample": r["biosample"],
               "sample_name": r["sample_name"], "scientific_name": r["scientific_name"],
               "note": "candidate for the shotgun sample 7A_Oittila_wood_shotgun; "
                       "nothing committed decides which"}
              for r in a_rows if re.search(r"oittila", r["sample_name"], re.I)]
    write_tsv([f"{out_dir}/T7b_oittila_wood_pigeon_candidates.tsv",
               f"{docs_dir}/T7b_oittila_wood_pigeon_candidates.tsv"], b_cols, b_rows)

    # ---------- T7c: the census against the deposit -----------------------------------------------
    paper = S["paper_counts"]
    c_cols = ["category", "in_the_paper", "deposited_in_PRJNA977964", "no_sequences_obtained",
              "deposited_sample_names", "how_the_deposited_runs_were_classified", "what_is_missing"]
    c_rows = []
    ctrl_in_paper = paper["extraction_controls"] + paper["pcr_controls"]
    rows_spec = [
        ("birds", paper["birds"], counts["bird"], "",
         f"SRA ScientificName == '{BIRD}'"),
        ("bats", paper["bats"], counts["bat"], "",
         f"SRA ScientificName == '{BAT}'"),
        ("controls (3 extraction + 1 PCR)", ctrl_in_paper, counts["sequenced control (blank)"],
         ";".join(r["sample_name"] for r in a_rows if r["sample_class"] == "sequenced control (blank)"),
         f"SampleName matches 'Blank<n>'; both carry ScientificName '{OTHER}'"),
    ]
    for label, in_paper, deposited, names, how in rows_spec:
        short = in_paper - deposited
        c_rows.append({
            "category": label, "in_the_paper": in_paper, "deposited_in_PRJNA977964": deposited,
            "no_sequences_obtained": short, "deposited_sample_names": names,
            "how_the_deposited_runs_were_classified": how,
            "what_is_missing": "none" if short == 0 else (
                f"{short} sample(s) of the paper: no sequences obtained, so no run in PRJNA977964"
                if label != "controls (3 extraction + 1 PCR)" else
                f"{short} of the 4 controls: no sequences obtained, so no run; the deposit holds the two "
                f"sequenced blanks only")})
    total_paper = paper["birds"] + paper["bats"] + ctrl_in_paper
    c_rows.append({"category": "TOTAL", "in_the_paper": total_paper,
                   "deposited_in_PRJNA977964": len(a_rows), "no_sequences_obtained": total_paper - len(a_rows),
                   "deposited_sample_names": "", "how_the_deposited_runs_were_classified":
                       "one run per BioSample, verified", "what_is_missing":
                       f"{total_paper - len(a_rows)} samples of the paper: no sequences obtained, so no run in PRJNA977964"})
    write_tsv([f"{out_dir}/T7c_sample_bookkeeping.tsv", f"{docs_dir}/T7c_sample_bookkeeping.tsv"],
              c_cols, c_rows)

    # ---------- T7d: the blanks -------------------------------------------------------------------
    shot = {r["shotgun_sample_id"]: r for r in rd_tsv(S["t3"])}
    d_cols = ["shotgun_sample_id", "shotgun_run_accession", "shotgun_biosample", "survey_run_accession",
              "survey_sample_name", "survey_biosample", "survey_scientific_name", "expected_biosample",
              "biosample_matches_expected", "link_rule", "verdict"]
    d_rows = []
    for sid, expected in S["expected_blank_biosamples"].items():
        r = shot.get(sid)
        if r is None:
            sys.exit(f"{sid} is not in T3")
        ok = r["survey_biosample"] == expected
        d_rows.append({
            "shotgun_sample_id": sid, "shotgun_run_accession": r["shotgun_run_accession"],
            "shotgun_biosample": r["shotgun_biosample"],
            "survey_run_accession": r["survey_run_accession"],
            "survey_sample_name": r["survey_sample_name"],
            "survey_biosample": r["survey_biosample"],
            "survey_scientific_name": r["survey_scientific_name"],
            "expected_biosample": expected,
            "biosample_matches_expected": "yes" if ok else "NO",
            "link_rule": r["match_rule"],
            "verdict": ("same name, same deposit: the survey's sequenced blank of this name is this "
                        "BioSample. The link is by sample name, not by a recorded extract identifier, so "
                        "it identifies the same named control, and the paper's statement that they are "
                        "the same extracts cannot be verified further from deposited metadata."
                        if ok else "BioSample does not match the expected one")})
    write_tsv([f"{out_dir}/T7d_blank_identity_check.tsv", f"{docs_dir}/T7d_blank_identity_check.tsv"],
              d_cols, d_rows)

    print(f"deposit: {dict(counts)}")
    print(f"paper {total_paper} samples, deposit {len(a_rows)} runs, shortfall {total_paper - len(a_rows)}")


if __name__ == "__main__":
    main()
