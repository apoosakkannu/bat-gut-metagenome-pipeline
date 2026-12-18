"""The bins that patch 9's leaving-out rules leave out, and their contigs, out of the whole second paper (patch 10).

Patch 9 leaves taxa out of the pathogen and plant tables only. This step turns its result into a list of bins and
contigs and writes a filtered copy of every bin- or contig-listing table, so the whole paper can read the filtered
version while the unfiltered tables stay exactly as they are. Nothing is re-binned, re-assembled or re-classified.

Which bins (`build`)
--------------------
The list is read from patch 9's outputs, never typed in, so it follows the rules and the data:

  rule A   every target row of pathogen_taxa_excluded.tsv with rule A. Its bins are the bins whose GTDB name matches
           the target exactly as patch 9 matches it (pathogen_extended.load_targets / norm: suffixes such as _A
           removed, aliases included).
  rule B   bins GTDB names to a species of config/csc/post/rule_b_non_pathogen_species.tsv that match a target
           (patch 9's bin-level rule). Rule C the same, if `bin_mean_depth_floor` is switched on in patch 9.
  audit    reagent_contaminant_genera.tsv rows with is_target = no and would_be_left_out = yes: a Salter et al.
           2014 genus that is a row of neither taxon list but whose carriers meet rule A (Bradyrhizobium is one).
           OFF by default (setting `audit_genera`): the decided scope is the target rows. Switched on, it takes
           EVERY such genus of the audit, not only Bradyrhizobium.

A bin is matched over every refined bin of S4, not only over the analysis set patch 9 counts, so an excluded
taxon's low-quality bins leave S4 and S11b too. A contig is left out when every refined bin holding it is left out
(metaWRAP bins are disjoint; identical duplicate bins of one animal carry the same GTDB name).

Outputs of `build` (in <out dir>):
  excluded_bins.tsv             one row per bin left out: sample, bin, taxon, rule, condition, GTDB classification,
                                contigs, bases (from the bin FASTA), with diet group, study, quality, analysis set
  excluded_taxa.tsv             one row per taxon left out: where the decision comes from, bins, animals, contigs,
                                bases (all refined bins and the analysis set)
  excluded_contigs.tsv.gz       every contig left out: sample, run, bin, contig, length, taxon
  bins_before_after.tsv         bins, animals, contigs and bases before and after, total and per diet group, for
                                every refined bin and for the analysis set; identical bins of one animal once
  duplicate_bins.tsv            pairs of bins of one animal with the same contigs, and whether they are left out
  unbinned_excluded_taxa.tsv    contigs in no refined bin that Kraken2 (the screens job's contig labels) places
                                inside an excluded taxon: kept in every table, counted here as information only.
                                A species matches its strains and NCBI subspecies; a contig Kraken2 stops at the
                                genus is not counted under a species
  excluded_bins_summary.json    the counts printed at the end

`filter` writes one filtered table: rows of a left-out bin, of a left-out contig or of a left-out target removed,
every other row and every column byte-for-byte as in the source. `kraken_profile` recounts the tables job's Kraken2
contig profile without the left-out contigs (contig_tables.py's arithmetic) for the samples that have one.

usage:
  excluded_bins.py build <base taxa> <extension> <side-only genera> <rule B> <p9 excluded> <p9 audit> <S4 bins>
                         <samples sheet> <settings json> <samples dir> <samples list> <stage3c runs dir>
                         <out dir>
  excluded_bins.py filter <kind> <columns> <source> <excluded dir> <samples sheet> <output>
  excluded_bins.py kraken_profile <source profile> <excluded dir> <samples sheet> <samples dir> <output>

Standard library only.
"""
import csv
import gzip
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathogen_extended import load_animals, load_targets, norm, rd, write, DEFAULTS as P9_DEFAULTS  # noqa: E402

csv.field_size_limit(1 << 30)
DEFAULTS = {**P9_DEFAULTS, "audit_genera": False}

EXCLUDED_COLS = ["sample", "run_accession", "sample_id", "bin_id", "bin", "taxon", "rule", "condition",
                 "decided_in", "gtdb_classification", "contigs", "bases", "s4_contigs", "s4_size_bp", "diet_group",
                 "study", "quality", "analysis_set", "bacterial", "also_matches_kept_targets", "duplicate_of"]
TAXA_COLS = ["taxon", "rank", "rule", "condition", "decided_in", "bins", "animals", "contigs", "bases",
             "analysis_bins", "analysis_animals", "analysis_contigs", "analysis_bases", "studies_list",
             "diet_groups"]
CONTIG_COLS = ["sample", "run_accession", "bin_id", "bin", "contig", "length", "taxon"]
BEFORE_AFTER_COLS = ["scope", "diet_group", "bins_before", "bins_after", "bins_left_out", "animals_before",
                     "animals_after", "animals_left_without_bins", "contigs_before", "contigs_after",
                     "contigs_left_out", "bases_before", "bases_after", "duplicate_bins_counted_once"]
DUP_COLS = ["sample", "run_accession", "bin_a", "bin_b", "contigs", "bases", "analysis_set_a", "analysis_set_b",
            "left_out", "taxon"]
UNBINNED_COLS = ["taxon", "sample", "run_accession", "diet_group", "contigs", "bp", "contigs_ge500", "bp_ge500",
                 "contigs_ge1500", "bp_ge1500", "kraken2_names"]


def fasta_contigs(path):
    """contig -> length of one bin FASTA."""
    out, name, n = {}, None, 0
    with open(path) as h:
        for line in h:
            if line.startswith(">"):
                if name is not None:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name is not None:
        out[name] = n
    return out


def bin_fasta(samples_dir, sample, b):
    return f"{samples_dir}/{sample}/bins/refined_bins/{b}.fa"


def split_bin_id(bin_id):
    run, _, b = bin_id.rpartition("__")
    return run, b


class Animals:
    """Every name an animal goes by (sheet sample, its SRA runs, S4's sample_id) -> the sheet sample."""

    def __init__(self, sheet_path, settings):
        self.meta = load_animals(sheet_path, settings)

    def sample(self, *names):
        for n in names:
            if n and n in self.meta:
                return self.meta[n]["sample"]
        return None


# ---- build ---------------------------------------------------------------------------------------------------
def kraken_tree(report):
    """taxid -> list of names from the root to the taxon itself (Kraken2 report indentation)."""
    stack, out = [], {}      # (indent, name) from the root down to the current line
    if not os.path.exists(report):
        return out
    with open(report) as h:
        for line in h:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            raw = f[5]
            indent = len(raw) - len(raw.lstrip(" "))
            while stack and stack[-1][0] >= indent:
                stack.pop()
            stack.append((indent, raw.strip()))
            out[f[4].strip()] = [n for _i, n in stack]
    return out


def kraken_matches(names, taxon, rank):
    """A Kraken2 (NCBI) lineage inside an excluded taxon. A species also matches the NCBI subspecies spelling
    `<genus> <species> subsp. <epithet>` (NCBI ranks Streptococcus pasteurianus as S. gallolyticus subsp.
    pasteurianus)."""
    if rank == "genus":
        return any(n == taxon for n in names)
    genus, _, epithet = taxon.partition(" ")
    sub = re.compile(rf"^{re.escape(genus)} \S+ subsp\. {re.escape(epithet)}$")
    return any(n == taxon or sub.match(n) for n in names)


def build(base, ext, side_only, ruleb_path, p9_excluded, p9_audit, s4_path, sheet, settings_json, samples_dir,
          samples_list, s3c_runs, out):
    settings = {**DEFAULTS, **(json.loads(settings_json) if settings_json.strip() else {})}
    animals = Animals(sheet, settings)
    targets, _renames = load_targets(base, ext, side_only)
    by_label = {t["label"]: t for t in targets}
    non_pathogen = {norm(r["species"]): r for r in rd(ruleb_path)}
    depth_floor = settings.get("bin_mean_depth_floor")
    depth_floor = None if depth_floor in (None, "", "null") else float(depth_floor)

    # The taxa: from patch 9's tables only.
    taxa = []          # dicts: taxon, rank, rule, condition, decided_in, match(bin) -> bool
    p9x = rd(p9_excluded)
    for r in p9x:
        if r["rule"] != "A":
            continue
        t = by_label.get(r["taxon"])
        if t is None:
            sys.exit(f"{p9_excluded} names a rule A taxon that is not in the target lists: {r['taxon']!r}")
        taxa.append({"taxon": t["label"], "rank": t["rank"], "rule": "A", "condition": r["rule_a_conditions"],
                     "decided_in": "pathogen_taxa_excluded.tsv", "target": t,
                     "kraken": sorted(t["names"])})
    rule_bc = sorted({(r["taxon"], r["rule"]) for r in p9x if r["rule"] in ("B", "C")})
    if settings["audit_genera"]:
        for r in rd(p9_audit):
            if r["is_target"] == "no" and r["would_be_left_out"] == "yes":
                taxa.append({"taxon": r["genus"], "rank": "genus", "rule": "A", "condition": r["rule_a_conditions"],
                             "decided_in": "reagent_contaminant_genera.tsv (not a target row)", "target": None,
                             "kraken": [r["genus"]]})
    rule_a_labels = {x["taxon"] for x in taxa if x["target"] is not None}

    bins = rd(s4_path)
    meta = {}
    for b in bins:
        s = animals.sample(b["run_accession"], b.get("sample_id"))
        if s is None:
            sys.exit(f"bin {b['bin_id']}: animal {b['run_accession']} is not in {sheet}")
        meta[b["bin_id"]] = s

    def target_hits(b):
        genus, species = norm(b.get("gtdb_genus", "")), norm(b.get("gtdb_species", ""))
        return [t for t in targets if (t["rank"] == "genus" and genus in t["names"])
                or (species and species in t["names"])]

    # Every refined bin, the same matching as patch 9 (which matches the analysis set only).
    left = {}          # bin_id -> row
    for b in bins:
        genus, species = norm(b.get("gtdb_genus", "")), norm(b.get("gtdb_species", ""))
        hits = target_hits(b)
        why = None
        for x in taxa:
            if x["target"] is not None and x["target"] in hits:
                why = x
                break
            if x["target"] is None and genus == x["taxon"]:
                why = x
                break
        if why is None and hits and species in non_pathogen:
            why = {"taxon": species, "rule": "B", "condition": non_pathogen[species]["reason"],
                   "decided_in": "pathogen_taxa_excluded.tsv (rule B, bin level)"}
        if (why is None and hits and depth_floor is not None and b.get("mean_depth", "") not in ("", "NA")
                and float(b["mean_depth"]) < depth_floor):
            why = {"taxon": hits[0]["label"], "rule": "C", "condition": f"mean_depth below {depth_floor}",
                   "decided_in": "pathogen_taxa_excluded.tsv (rule C, bin level)"}
        if why is None:
            continue
        s = meta[b["bin_id"]]
        a = animals.meta[s]
        kept = sorted(t["label"] for t in hits if t["label"] not in rule_a_labels and why["rule"] == "A")
        left[b["bin_id"]] = {"sample": s, "run_accession": b["run_accession"], "sample_id": b.get("sample_id", ""),
                             "bin_id": b["bin_id"], "bin": b["bin"], "taxon": why["taxon"], "rule": why["rule"],
                             "condition": why["condition"], "decided_in": why["decided_in"],
                             "gtdb_classification": b.get("gtdb_classification", ""),
                             "s4_contigs": b.get("contigs", ""), "s4_size_bp": b.get("size_bp", ""),
                             "diet_group": a["diet_group"], "study": a["study"], "quality": b.get("quality", ""),
                             "analysis_set": b.get("analysis_set", ""), "bacterial": b.get("bacterial", ""),
                             "also_matches_kept_targets": ";".join(kept), "duplicate_of": ""}
    # Rule B/C taxa patch 9 reported must be found again (same matching, so a miss is a wiring error).
    for label, rule in rule_bc:
        if not any(r["rule"] == rule for r in left.values()):
            sys.exit(f"patch 9 leaves out bins of {label} by rule {rule}, none found here")

    # Contigs of the left-out bins, and every bin of those animals (a contig stays if a kept bin holds it).
    holders, lengths = {}, {}
    for s in sorted({r["sample"] for r in left.values()}):
        for b in bins:
            if meta[b["bin_id"]] != s:
                continue
            path = bin_fasta(samples_dir, s, b["bin"])
            if not os.path.exists(path):
                sys.exit(f"bin FASTA missing: {path}")
            for c, n in fasta_contigs(path).items():
                holders.setdefault((s, c), set()).add(b["bin_id"])
                lengths[(s, c)] = n
    contig_rows = []
    for bin_id, r in sorted(left.items()):
        cs = fasta_contigs(bin_fasta(samples_dir, r["sample"], r["bin"]))
        r["contigs"], r["bases"] = len(cs), sum(cs.values())
        for c in sorted(cs):
            if all(h in left for h in holders[(r["sample"], c)]):
                contig_rows.append({"sample": r["sample"], "run_accession": r["run_accession"], "bin_id": bin_id,
                                    "bin": r["bin"], "contig": c, "length": cs[c], "taxon": r["taxon"]})

    # Identical bins of one animal: candidates by (animal, contigs, size), confirmed on the contig names.
    cand = {}
    for b in bins:
        cand.setdefault((meta[b["bin_id"]], b.get("contigs"), b.get("size_bp")), []).append(b)
    dup_rows, dup_of = [], {}
    for (s, _n, _bp), group in sorted(cand.items()):
        if len(group) < 2:
            continue
        sets = {b["bin_id"]: frozenset(fasta_contigs(bin_fasta(samples_dir, s, b["bin"])))
                for b in group if os.path.exists(bin_fasta(samples_dir, s, b["bin"]))}
        ids = sorted(sets)
        for i, x in enumerate(ids):
            for y in ids[i + 1:]:
                if sets[x] != sets[y]:
                    continue
                bx = next(b for b in group if b["bin_id"] == x)
                by = next(b for b in group if b["bin_id"] == y)
                dup_of.setdefault(y, dup_of.get(x, x))
                state = ("both" if x in left and y in left else "one" if x in left or y in left else "no")
                dup_rows.append({"sample": s, "run_accession": bx["run_accession"], "bin_a": x, "bin_b": y,
                                 "contigs": bx.get("contigs", ""), "bases": bx.get("size_bp", ""),
                                 "analysis_set_a": bx.get("analysis_set", ""),
                                 "analysis_set_b": by.get("analysis_set", ""), "left_out": state,
                                 "taxon": (left.get(x) or left.get(y) or {}).get("taxon", "")})
    for bin_id, r in left.items():
        r["duplicate_of"] = dup_of.get(bin_id, "")

    # Before / after, every refined bin and the analysis set; a duplicate counts once.
    diets = settings["diet_groups"]
    ba = []
    for scope, keep in (("all_refined_bins", lambda b: True),
                        ("analysis_bins", lambda b: b.get("analysis_set") == "yes" and b.get("bacterial") == "yes")):
        for d in ["total"] + diets:
            sel = [b for b in bins if keep(b) and b["bin_id"] not in dup_of
                   and (d == "total" or animals.meta[meta[b["bin_id"]]]["diet_group"] == d)]
            after = [b for b in sel if b["bin_id"] not in left]

            def n(rows, col):
                return sum(int(float(b.get(col) or 0)) for b in rows)
            an_b, an_a = {meta[b["bin_id"]] for b in sel}, {meta[b["bin_id"]] for b in after}
            ba.append({"scope": scope, "diet_group": d, "bins_before": len(sel), "bins_after": len(after),
                       "bins_left_out": len(sel) - len(after), "animals_before": len(an_b),
                       "animals_after": len(an_a), "animals_left_without_bins": len(an_b - an_a),
                       "contigs_before": n(sel, "contigs"), "contigs_after": n(after, "contigs"),
                       "contigs_left_out": n(sel, "contigs") - n(after, "contigs"),
                       "bases_before": n(sel, "size_bp"), "bases_after": n(after, "size_bp"),
                       "duplicate_bins_counted_once": sum(1 for b in bins if keep(b) and b["bin_id"] in dup_of
                                                          and (d == "total" or animals.meta[meta[b["bin_id"]]]
                                                               ["diet_group"] == d))})

    # Per taxon.
    taxa_rows = []
    names = sorted({(r["taxon"], r["rule"]) for r in left.values()} |
                   {(x["taxon"], x["rule"]) for x in taxa})
    for taxon, rule in names:
        rows = [r for r in left.values() if r["taxon"] == taxon and r["rule"] == rule]
        an = [r for r in rows if r["analysis_set"] == "yes" and r["bacterial"] == "yes"]
        x = next((x for x in taxa if x["taxon"] == taxon and x["rule"] == rule), None)
        taxa_rows.append({"taxon": taxon, "rank": x["rank"] if x else "species", "rule": rule,
                          "condition": x["condition"] if x else (rows[0]["condition"] if rows else ""),
                          "decided_in": x["decided_in"] if x else (rows[0]["decided_in"] if rows else ""),
                          "bins": len(rows), "animals": len({r["sample"] for r in rows}),
                          "contigs": sum(r["contigs"] for r in rows), "bases": sum(r["bases"] for r in rows),
                          "analysis_bins": len(an), "analysis_animals": len({r["sample"] for r in an}),
                          "analysis_contigs": sum(r["contigs"] for r in an),
                          "analysis_bases": sum(r["bases"] for r in an),
                          "studies_list": ";".join(sorted({r["study"] for r in rows})),
                          "diet_groups": ";".join(sorted({r["diet_group"] for r in rows}))})

    # Contigs in no refined bin that Kraken2 places inside an excluded taxon: information only, nothing removed.
    kr = [(x["taxon"], x["rank"]) for x in taxa] + sorted({(r["taxon"], "species") for r in left.values()
                                                           if r["rule"] in ("B", "C")})
    # Source: the screens job's Kraken2 contig labels (<stage3c runs>/<sample>/kraken2/contigs.tsv.gz, the file
    # contig_domain.py reads; contig_domain.tsv itself lists only the eukaryotic, archaeal and viral contigs).
    unb, binned = {}, {}
    taxid_re = re.compile(r"\(taxid (\d+)\)")
    for s in [x.strip() for x in open(samples_list) if x.strip()]:
        path = f"{s3c_runs}/{s}/kraken2/contigs.tsv.gz"
        if s not in animals.meta or not os.path.exists(path):
            continue
        tree = kraken_tree(f"{s3c_runs}/{s}/kraken2/report.txt")
        inside = {}       # taxid -> excluded taxa it sits in
        with gzip.open(path, "rt") as h:
            for line in h:
                f = line.rstrip("\n").split("\t")
                if f[0] == "U" or len(f) < 4:
                    continue
                m = taxid_re.search(f[2])
                taxid = m.group(1) if m else f[2].strip()
                if taxid not in inside:
                    lineage = tree.get(taxid, [f[2].rsplit(" (taxid ", 1)[0]])
                    inside[taxid] = [t for t, rank in kr if kraken_matches(lineage, t, rank)]
                if not inside[taxid]:
                    continue
                if s not in binned:
                    binned[s] = set()
                    d = f"{samples_dir}/{s}/bins/refined_bins"
                    for fa in sorted(os.listdir(d)) if os.path.isdir(d) else []:
                        if fa.endswith(".fa"):
                            binned[s] |= set(fasta_contigs(f"{d}/{fa}"))
                if f[1] in binned[s]:
                    continue
                L = int(f[3])
                for taxon in inside[taxid]:
                    u = unb.setdefault((taxon, s), {"taxon": taxon, "sample": s, "run_accession": s,
                                                    "diet_group": animals.meta[s]["diet_group"], "contigs": 0,
                                                    "bp": 0, "contigs_ge500": 0, "bp_ge500": 0, "contigs_ge1500": 0,
                                                    "bp_ge1500": 0, "_names": set()})
                    u["contigs"] += 1
                    u["bp"] += L
                    if L >= 500:
                        u["contigs_ge500"] += 1
                        u["bp_ge500"] += L
                    if L >= 1500:
                        u["contigs_ge1500"] += 1
                        u["bp_ge1500"] += L
                    u["_names"].add(f[2].rsplit(" (taxid ", 1)[0])
    unb_rows = []
    for k in sorted(unb):
        u = unb[k]
        u["kraken2_names"] = ";".join(sorted(n for n in u.pop("_names") if n))
        unb_rows.append(u)
    for taxon, _rank in kr:
        rows = [u for u in unb_rows if u["taxon"] == taxon and u["sample"] != "all"]
        unb_rows.append({"taxon": taxon, "sample": "all", "run_accession": "", "diet_group": "",
                         **{c: sum(u[c] for u in rows) for c in ("contigs", "bp", "contigs_ge500", "bp_ge500",
                                                                 "contigs_ge1500", "bp_ge1500")},
                         "kraken2_names": f"{len(rows)} animals"})

    os.makedirs(out, exist_ok=True)
    write(f"{out}/excluded_bins.tsv", EXCLUDED_COLS, [left[k] for k in sorted(left)])
    write(f"{out}/excluded_taxa.tsv", TAXA_COLS, taxa_rows)
    with gzip.open(f"{out}/excluded_contigs.tsv.gz.part", "wt", newline="") as h:
        w = csv.DictWriter(h, CONTIG_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(contig_rows)
    os.replace(f"{out}/excluded_contigs.tsv.gz.part", f"{out}/excluded_contigs.tsv.gz")
    write(f"{out}/bins_before_after.tsv", BEFORE_AFTER_COLS, ba)
    write(f"{out}/duplicate_bins.tsv", DUP_COLS, dup_rows)
    write(f"{out}/unbinned_excluded_taxa.tsv", UNBINNED_COLS, unb_rows)
    summary = {"taxa": [f"{r['taxon']} ({r['rule']})" for r in taxa_rows], "bins": len(left),
               "animals": len({r["sample"] for r in left.values()}), "contigs": len(contig_rows),
               "bases": sum(r["bases"] for r in left.values()),
               "duplicate_pairs": len(dup_rows),
               "duplicate_pairs_left_out": sum(1 for r in dup_rows if r["left_out"] != "no"),
               "unbinned_contigs_of_excluded_taxa": sum(u["contigs"] for u in unb_rows if u["sample"] == "all")}
    json.dump(summary, open(f"{out}/excluded_bins_summary.json", "w"), indent=1)
    print(json.dumps(summary))


# ---- filter --------------------------------------------------------------------------------------------------
def opener(path, mode="rt"):
    return gzip.open(path, mode, newline="") if path.endswith(".gz") else open(path, mode.replace("t", ""),
                                                                                newline="")


def load_left(excluded_dir, animals):
    bins = {}
    for r in rd(f"{excluded_dir}/excluded_bins.tsv"):
        bins[(r["sample"], r["bin"])] = r
    contigs = set()
    with gzip.open(f"{excluded_dir}/excluded_contigs.tsv.gz", "rt", newline="") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            contigs.add((r["sample"], r["contig"]))
    taxa = {r["taxon"] for r in rd(f"{excluded_dir}/excluded_taxa.tsv")}
    return bins, contigs, taxa


def filter_table(kind, cols_spec, src, excluded_dir, sheet, dst):
    """kind: bin (bin_id=<col>, or run=<col>;bin=<col>), contig (run=<col>;contig=<col>), target (label=<col>), as in
    config/csc/post/excluded_bins_tables.tsv. Comment lines and
    the header are copied as they are; a bin_id that is not a bin (a genus tip of the tree) is kept."""
    cols = dict(kv.split("=", 1) for kv in cols_spec.split(";") if kv.strip())
    animals = Animals(sheet, DEFAULTS)
    left_bins, left_contigs, left_taxa = load_left(excluded_dir, animals)
    seen_b = {(s, b) for (s, b) in left_bins}
    os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)
    n_in = n_out = 0
    with opener(src) as h, opener(dst + ".part", "wt") as o:
        header = None
        for line in h:
            if header is None:
                if line.startswith("#"):
                    o.write(line)
                    continue
                header = line.rstrip("\r\n").split("\t")
                idx = {c: header.index(c) for c in cols.values() if c in header}
                miss = [c for c in cols.values() if c not in header]
                if miss:
                    sys.exit(f"{src}: columns {miss} not in the header")
                o.write(line)
                continue
            n_in += 1
            f = line.rstrip("\r\n").split("\t")
            drop = False
            if kind == "bin":
                if "bin_id" in cols:
                    run, b = split_bin_id(f[idx[cols["bin_id"]]])
                else:
                    run, b = f[idx[cols["run"]]], f[idx[cols["bin"]]]
                s = animals.sample(run)
                drop = s is not None and (s, b) in seen_b
            elif kind == "contig":
                s = animals.sample(f[idx[cols["run"]]])
                drop = s is not None and (s, f[idx[cols["contig"]]]) in left_contigs
            elif kind == "target":
                drop = f[idx[cols["label"]]] in left_taxa
            else:
                sys.exit(f"unknown kind {kind!r}")
            if drop:
                n_out += 1
            else:
                o.write(line)
    os.replace(dst + ".part", dst)
    print(f"{src}: {n_in} rows, {n_out} left out, {n_in - n_out} kept -> {dst}")
    with open(dst + ".filter.tsv", "w") as h:
        h.write("source\tkind\trows\tleft_out\tkept\n")
        h.write(f"{src}\t{kind}\t{n_in}\t{n_out}\t{n_in - n_out}\n")


# ---- kraken_profile ------------------------------------------------------------------------------------------
def kraken_profile(src, excluded_dir, sheet, samples_dir, dst):
    """contig_tables.py's Kraken2 contig profile (one row per sample x tier x taxid) without the left-out contigs.
    Samples without a left-out contig are copied unchanged; the others are recounted from the sample's own
    contig_labels.tsv.gz, coverage.tsv.gz and kraken2/report.txt exactly as contig_tables.py counts them."""
    animals = Animals(sheet, DEFAULTS)
    _bins, left_contigs, _taxa = load_left(excluded_dir, animals)
    touched = {s for s, _c in left_contigs}
    rows = rd(src) if not src.endswith(".gz") else list(csv.DictReader(gzip.open(src, "rt"), delimiter="\t"))
    with open(src) as h:
        cols = h.readline().rstrip("\n").split("\t")
    out, done = [], set()
    tier_of = {"all": "all contigs (>= 200 bp)", "ge500": "contigs >= 500 bp"}
    tier = next((k for k, v in tier_of.items() if rows and rows[0]["tier"] == v), None)
    for r in rows:
        s = r["sample"]
        if s not in touched:
            out.append(r)
            continue
        if s in done:
            continue
        done.add(s)
        base = f"{samples_dir}/{s}"
        names = {}
        for line in open(f"{base}/kraken2/report.txt") if os.path.exists(f"{base}/kraken2/report.txt") else []:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6:
                names[f[4]] = (f[3], f[5].strip())
        reads = {}
        if os.path.exists(f"{base}/coverage.tsv.gz"):
            with gzip.open(f"{base}/coverage.tsv.gz", "rt") as h:
                for line in h:
                    if not line.startswith("#"):
                        f = line.split("\t")
                        reads[f[0]] = int(f[3])
        agg = {}
        with gzip.open(f"{base}/contig_labels.tsv.gz", "rt") as h:
            for c in csv.DictReader(h, delimiter="\t"):
                L = int(c["length"])
                if (tier == "ge500" and L < 500) or (s, c["contig"]) in left_contigs:
                    continue
                a = agg.setdefault(c["kraken2_taxid"], [0, 0, 0, "no"])
                a[0] += 1
                a[1] += L
                a[2] += reads.get(c["contig"], 0)
                a[3] = c["host_eukaryotic"]
        tc = sum(v[0] for v in agg.values()) or 1
        tb = sum(v[1] for v in agg.values()) or 1
        tr = sum(v[2] for v in agg.values()) or 1
        for taxid, (c, b, rds, euk) in sorted(agg.items(), key=lambda x: -x[1][1]):
            rank, name = names.get(taxid, ("U" if taxid == "0" else "", "unclassified" if taxid == "0" else ""))
            out.append({**{k: r[k] for k in cols if k not in ("tier", "taxid", "rank", "name", "host_eukaryote",
                                                              "contigs", "bp", "reads", "contigs_share_pct",
                                                              "bp_share_pct", "reads_share_pct")},
                        "tier": r["tier"], "taxid": taxid, "rank": rank, "name": name, "host_eukaryote": euk,
                        "contigs": c, "bp": b, "reads": rds, "contigs_share_pct": round(100 * c / tc, 4),
                        "bp_share_pct": round(100 * b / tb, 4), "reads_share_pct": round(100 * rds / tr, 4)})
    write(dst, cols, out)
    print(f"{src}: {len(done)} samples recounted without their left-out contigs -> {dst}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "build" and len(sys.argv) == 15:
        build(*sys.argv[2:15])
    elif cmd == "filter" and len(sys.argv) == 8:
        filter_table(*sys.argv[2:8])
    elif cmd == "kraken_profile" and len(sys.argv) == 7:
        kraken_profile(*sys.argv[2:7])
    else:
        sys.exit(__doc__)
