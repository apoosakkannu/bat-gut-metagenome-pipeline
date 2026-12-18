"""Checks between the steps of the parallel redo (patch R2, docs/csc/redo_parallel.md). Each exits non-zero on the
first failed check, so its Slurm job fails and every job that waits for it is cancelled (--kill-on-invalid-dep=yes).

usage (from the repository top):
  python -I scripts/csc/redo_check.py group  <plan dir> <set ALL_gNN> <s1,s2,...>   check A, before a GTDB-Tk group
  python -I scripts/csc/redo_check.py gtdbtk <plan dir>                              check B, after all groups
  python -I scripts/csc/redo_check.py join   <plan dir>                              check D, after post P1

A  per animal of the group: refined bins present, CheckM2 rows = bin FASTAs, no contig (first word of the header) in
   two refined bins, analysis bins (CheckM2 high + medium, config binning.quality) against the replay: deviations
   outside [unchanged - 1, unchanged + changed + 1] are listed; the job fails if an animal the replay gives bins has
   none, or if the group's analysis total is outside [sum unchanged x 0.95, sum (unchanged + changed) x 1.05].
B  animals with and without refined bins must be exactly those with and without bins in the replay (first run: 261
   and 9; the list without bins goes to checks/animals_without_bins.tsv); every planned group with bins has out/; no GTDB-Tk folder of the set outside the plan (ALL/out, older ALL_gNN); per group the
   summary genomes (bac120 + ar53) = <sample>__<bin> of its animals' CheckM2 tables; no genome in two groups; every
   bac120 genome of the analysis set is in the group's bac120 alignment; the reference part of the alignment is the same
   in every group; set analysis total within [sum unchanged x 0.98, sum (unchanged + changed) x 1.02]. Writes
   checks/expected_join.tsv (references + user genomes = sequences the p3 join must hold).
D  the p3 join (post/ALL/bin_phylogeny/work/gtdbtk.bac120.msa.fasta.gz) holds exactly the expected sequences, it read
   exactly the planned group folders, and post/ALL/bin_domain_check/bin_domain_check.tsv exists.
Reports: <plan dir>/checks/check_<A_set|B|D>.tsv.
"""
import csv
import glob
import gzip
import hashlib
import os
import re
import sys

import yaml

MODE, PD = sys.argv[1], sys.argv[2]
CK = f"{PD}/checks"
os.makedirs(CK, exist_ok=True)
RES = "results/public_bats_csc"
Q = yaml.safe_load(open("config/config.yaml"))["binning"]["quality"]


def fail(msg):
    print(f"CHECK FAILED ({MODE}): {msg}", flush=True)
    sys.exit(1)


def rd(path):
    with open(path, newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def wtsv(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def tier(comp, cont):
    for t in ("high", "medium"):
        if comp >= Q[t]["completeness"] and cont <= Q[t]["contamination"]:
            return t
    return "low"


def checkm2(s):
    p = f"{RES}/samples/{s}/bins/refined_bins.checkm2.tsv"
    if not os.path.exists(p):
        fail(f"{s}: no {p}")
    return {r["Name"]: tier(float(r["Completeness"]), float(r["Contamination"])) for r in rd(p)}


expect = {r["sample"]: r for r in rd(f"{PD}/replay_expect.tsv")}
groups = rd(f"{PD}/groups.tsv")


def lo_hi(s):
    e = expect.get(s, {"analysis_lo": 0, "analysis_hi": 0, "kept_all_tiers": 0})
    return int(e["analysis_lo"]), int(e["analysis_hi"]), int(e["kept_all_tiers"])


if MODE == "group":
    gset, samples = sys.argv[3], sys.argv[4].split(",")
    rows, dev, t_an, t_lo, t_hi = [], [], 0, 0, 0
    for s in samples:
        d = f"{RES}/samples/{s}/bins/refined_bins"
        if not os.path.isdir(d):
            fail(f"{s}: no {d}")
        fas = sorted(glob.glob(f"{d}/*.fa"))
        tiers = checkm2(s)
        if len(tiers) != len(fas):
            fail(f"{s}: {len(fas)} bin FASTAs but {len(tiers)} CheckM2 rows")
        seen, shared = {}, 0
        for f in fas:
            b = os.path.basename(f)[:-3]
            if b not in tiers:
                fail(f"{s}: {b} has no CheckM2 row")
            with open(f) as h:
                for line in h:
                    if line.startswith(">"):
                        c = line[1:].split()[0]
                        if c in seen:
                            shared += 1
                        seen[c] = b
        if shared:
            fail(f"{s}: {shared} contigs in more than one refined bin")
        an = sum(t in ("high", "medium") for t in tiers.values())
        lo, hi, kept = lo_hi(s)
        if kept > 0 and not fas:
            fail(f"{s}: no refined bin, the replay expects {kept}")
        ok = lo - 1 <= an <= hi + 1
        if not ok:
            dev.append(f"{s} {an} (replay {lo}-{hi})")
        t_an, t_lo, t_hi = t_an + an, t_lo + lo, t_hi + hi
        rows.append([s, len(fas), an, lo, hi, "yes" if ok else "no"])
    wtsv(f"{CK}/check_A_{gset}.tsv", ["sample", "refined_bins", "analysis_bins", "replay_lo", "replay_hi", "within"], rows)
    print(f"check A {gset}: {len(samples)} animals, {sum(r[1] for r in rows)} refined bins, 0 shared contigs, "
          f"{t_an} analysis bins (replay {t_lo}-{t_hi})")
    if dev:
        print(f"  {len(dev)} animal(s) outside the replay range by more than 1: {'; '.join(dev)}")
    if not t_lo * 0.95 <= t_an <= t_hi * 1.05:
        fail(f"{gset}: {t_an} analysis bins, outside {t_lo} x 0.95 .. {t_hi} x 1.05")

elif MODE == "gtdbtk":
    top = f"{RES}/gtdbtk_set"
    planned = {g["set"] for g in groups}
    extra = [os.path.basename(os.path.dirname(p)) for p in glob.glob(f"{top}/ALL*/out")
             if os.path.basename(os.path.dirname(p)) not in planned
             and (os.path.basename(os.path.dirname(p)) in ("ALL", "ALL_deep_last")
                  or re.fullmatch(r"ALL_g\d+", os.path.basename(os.path.dirname(p))))]
    if extra:
        fail(f"GTDB-Tk folders outside the plan would be read by Snakefile_post: {', '.join(sorted(extra))}")
    owner, rows, refsig, n_user, t_an, t_lo, t_hi = {}, [], None, 0, 0, 0, 0
    with_bins, without, lost_animals = [], [], []
    for g in groups:
        o = f"{top}/{g['set']}/out"
        want, an_ids = set(), set()
        for s in g["samples"].split(","):
            bins = checkm2(s)
            (with_bins if bins else without).append(s)
            if not bins and lo_hi(s)[2] > 0:
                lost_animals.append(s)
            for b, t in bins.items():
                want.add(f"{s}__{b}")
                if t in ("high", "medium"):
                    an_ids.add(f"{s}__{b}")
            lo, hi, _ = lo_hi(s)
            t_lo, t_hi = t_lo + lo, t_hi + hi
        t_an += len(an_ids)
        if not want:  # only animals without bins: csc_gtdbtk_set writes the header-only table and no out/
            rows.append([g["set"], 0, 0, 0, 0, ""])
            continue
        if not os.path.isdir(o):
            fail(f"{g['set']}: no {o}")
        got, bac = set(), set()
        for tab in ("gtdbtk.bac120.summary.tsv", "gtdbtk.ar53.summary.tsv"):
            p = f"{o}/{tab}"
            if os.path.exists(p):
                ids = [r["user_genome"] for r in rd(p)]
                if tab.startswith("gtdbtk.bac120"):
                    bac.update(ids)
                for i in ids:
                    if i in got:
                        fail(f"{g['set']}: {i} twice in the summaries")
                    got.add(i)
        if got != want:
            fail(f"{g['set']}: summary genomes != refined bins of its animals ({len(got - want)} extra, "
                 f"{len(want - got)} missing, e.g. {sorted((got ^ want))[:3]})")
        for i in got:
            if i in owner:
                fail(f"{i} in two groups: {owner[i]} and {g['set']}")
            owner[i] = g["set"]
        msa = f"{o}/align/gtdbtk.bac120.msa.fasta.gz"
        if not os.path.exists(msa):
            fail(f"{g['set']}: no {msa}")
        users, refs = set(), []
        with gzip.open(msa, "rt") as h:
            for line in h:
                if line.startswith(">"):
                    k = line[1:].split()[0]
                    if k in want:
                        users.add(k)
                    else:
                        refs.append(line.rstrip("\n"))
        sig = (len(refs), hashlib.sha256("\n".join(sorted(refs)).encode()).hexdigest())
        if refsig is None:
            refsig = sig
        elif sig != refsig:
            fail(f"{g['set']}: reference part of the bac120 alignment differs from the first group "
                 f"({sig[0]} vs {refsig[0]} references)")
        lost = sorted((bac & an_ids) - users)
        if lost:
            fail(f"{g['set']}: {len(lost)} analysis bin(s) with a bac120 summary row are not in the alignment "
                 f"(the p3 MSA step would stop): {', '.join(lost[:5])}")
        n_user += len(users)
        rows.append([g["set"], len(want), len(an_ids), len(bac), len(users), sig[0]])
    if lost_animals:
        fail(f"{len(lost_animals)} animal(s) without refined bins that the replay gives bins: {', '.join(lost_animals)}")
    new_bins = sorted(s for s in with_bins if lo_hi(s)[2] == 0)
    if new_bins:
        fail(f"{len(new_bins)} animal(s) with refined bins that had none in the first run (replay): {', '.join(new_bins)}")
    wtsv(f"{CK}/animals_without_bins.tsv", ["sample"], [[s] for s in sorted(without)])
    print(f"check B: {len(with_bins)} animals with refined bins, {len(without)} without "
          f"({', '.join(sorted(without)) or 'none'}); every animal without bins also had none in the replay")
    if refsig is None:
        fail("no group has bins")
    wtsv(f"{CK}/check_B.tsv", ["set", "bins", "analysis_bins", "bac120_rows", "bac120_alignment_bins", "references"], rows)
    wtsv(f"{CK}/expected_join.tsv", ["references", "user_genomes", "expected_sequences", "groups"],
         [[refsig[0], n_user, refsig[0] + n_user, ",".join(g["set"] for g in groups)]])
    print(f"check B: {len(groups)} groups, {len(owner)} genomes (none in two groups), {t_an} analysis bins "
          f"(replay {t_lo}-{t_hi}); join must hold {refsig[0]} references + {n_user} bins = {refsig[0] + n_user}")
    if not t_lo * 0.98 <= t_an <= t_hi * 1.02:
        fail(f"set: {t_an} analysis bins, outside {t_lo} x 0.98 .. {t_hi} x 1.02")

elif MODE == "join":
    e = rd(f"{CK}/expected_join.tsv")[0]
    w = f"{RES}/post/ALL/bin_phylogeny"
    n = 0
    with gzip.open(f"{w}/work/gtdbtk.bac120.msa.fasta.gz", "rt") as h:
        for line in h:
            n += line.startswith(">")
    if n != int(e["expected_sequences"]):
        fail(f"p3 join holds {n} sequences, check B expected {e['expected_sequences']} "
             f"({e['references']} references + {e['user_genomes']} bins)")
    used = sorted(os.path.basename(os.path.dirname(r["gtdbtk_out"].rstrip("/"))) for r in rd(f"{w}/gtdbtk_sets_joined.tsv"))
    if used != sorted(e["groups"].split(",")):
        fail(f"p3 join read {used}, planned {e['groups']}")
    if not os.path.exists(f"{RES}/post/ALL/bin_domain_check/bin_domain_check.tsv"):
        fail("post/ALL/bin_domain_check/bin_domain_check.tsv is missing")
    wtsv(f"{CK}/check_D.tsv", ["join_sequences", "expected", "groups"], [[n, e["expected_sequences"], e["groups"]]])
    print(f"check D: join {n} sequences = {e['references']} references + {e['user_genomes']} bins, from {len(used)} groups")
else:
    sys.exit(f"unknown check {MODE}")
