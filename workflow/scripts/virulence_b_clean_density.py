"""Virulence results of our 60 animals in two versions: B and B-clean-density.

The same shape of rebuild as resistome_b_clean_density.py (02a2e88), under the shared contig rules v5 (634b9b6),
restricted to the two versions the author kept: `B` (set B unfiltered) and `B_clean_density` (B without the contigs
graded strong_by_density - at least 1.0 blank read per kb or two or more rules - AND without every contig of a bin
the bin rule drops, `ContigRules.keep_contig_in_version`).

Nothing is re-searched. Every hit is read from the existing Stage 3f hit tables exactly as the Stage 3f steps left
them (`blastn_<db>/hits.tsv.gz`, `phibase_genes/hits.tsv.gz`), the clusters and reference members from the existing
virulence_families step, and the diagnostic filter from the existing DIAMOND gut-relative table. Only the contig set
changes. Nothing under results/public_bats is read or written, and no original table is overwritten: every output
goes to its own directory.

What is rebuilt, per version and length tier:

- the virulence-family calls (the strict families rule of virulence_families.py: VFDB alone at >= 80 % identity over
  >= 80 % of the reference, or agreement of >= 2 of phibase / victors / ecoli_vf at their own route cut-offs), per
  animal, per bin and per host group;
- the host-lens tables (virulence_lens.py: PHI-base blastp >= 80 % identity over >= 60 aa, labelled by the host of
  the reference entry, counted all / diagnostic under the `all` filter / diagnostic under the `commensal` filter, in
  the all-sources and the bacterial-source scopes), per animal and per host group - the human and animal lenses read
  their configured commensal filter, as in the published tables;
- Table 6 (version 4 shape: the bacterial-source diagnostic hits and their three-lens shares under both filters,
  the shared-label hits, the distinct diagnostic gene names at contig and 509-bin level, and the flagged bins);
- the bins flagged for a lens, on both routes: the lens-route flag (>= 3 diagnostic hits of the lens under that
  lens's filter plus a fitting Kraken2 majority genus) and the family-route human / animal / plant lens flags;
- the gene-level plant lens: the distinct PHI-base gene names behind the plant-labelled diagnostic hits, beside the
  human and animal lenses at the same grain, per animal, host group and bin, plus the family-route plant lens
  (a family with a PHI-base member on a contig the Stage 3n plant-taxa screen assigns to a plant-pathogen taxon);
- the contig and bin counts behind all of them, with the kept megabases recomputed on the same contig set as every
  numerator.

Length floor: the main result is the `primary` tier (>= 1500 bp); the `short` tier (500-1,499 bp, partial genes, no
blank evidence, so not blank-cleaned) is reported beside it and never pooled into it. `all_tiers` is the published
scope - the assemblies start at 500 bp, so B / all_tiers is every contig the published tables used - and serves as
the regression check only.

The bin rule acts on the version as a whole (v5): a contig of a dropped bin leaves B_clean_density at the contig
level too, flagged or not, in either tier. Bin membership for that rule is read from all 538 refined bins; the
bin-level columns stay on the 509 bacterial analysis bins of the bin function table.

Host group: both routes are keyed on the sample sheet `batch`, so the family route and the lens route (which spells
its groups from the `host` column) report the same four groups and the same all-animals union. The two blanks are
never in a version count; the published blank rows are left as they are.

Regression checks (`--check` makes them fatal): B / all_tiers reproduces the published
virulence_families_by_host_group.tsv, virulence_families.tsv, virulence_families_bin_flags.tsv, the bacteria-only
columns of virulence_lens_by_host_group.tsv and virulence_lens_by_sample.tsv, and table6_v4.tsv.

Outputs (OUT_DIR = results/virulence_b_clean_density, mirrored to docs/virulence_b_clean_density)
  families_by_animal.tsv, families_by_host_group.tsv, families_bin_flags.tsv, lens_by_animal.tsv,
  lens_by_host_group.tsv, lens_bin_flags.tsv, table6_b_clean_density.tsv, plant_lens_genes.tsv,
  contig_bin_counts.tsv, comparison.tsv, change_summary.tsv, versions.tsv.

usage: virulence_b_clean_density.py @<settings json> <out dir> [<docs dir>] [--check]
"""
import csv
import glob
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import (ContigRules, PRIMARY_TIER, SHORT_TIER,  # noqa: E402
                                 VERSION_B_CLEAN_DENSITY)
from contig_domain_common import contig_domains  # noqa: E402
from virulence_source_species import source, ref_id  # noqa: E402
from phibase_domain import Taxonomy, protein_domains, protein_gene_species  # noqa: E402
from virulence_lens_common import (DB_LABELS, LABELS, gene_name, gut_homologs,  # noqa: E402
                                   host_label, species_lens)

csv.field_size_limit(10**9)

ALL_TIERS = "all_tiers"
# (sample sheet `batch`, manuscript label, the spelling the lens tables use for the same group)
HOSTS = [("mallard", "Mallard", "Mallard"),
         ("nathusius_bat", "Nathusius' bat", "Nathusius bat"),
         ("blackbird", "Blackbird", "Black bird"),
         ("wood_pigeon", "Wood pigeon", "Wood pigeon")]
ALL_ANIMALS = "All animals"
CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = ["B", CLEAN]
N_BINS, N_ANIMALS, N_ALL_BINS = 509, 60, 538
DBS = ("vfdb", "victors", "ecoli_vf")
# The Stage 3f contig rule the lens and family tables apply to the blastn routes, and the PHI-base gene-call rule.
BLASTN_MIN_IDENTITY, BLASTN_MIN_COVERAGE = 90.0, 80.0
PHI_MIN_IDENTITY, PHI_MIN_ALN = 80.0, 60
FAM_LENSES = ("human", "animal", "plant", "shared", "generic", "unknown")
T6_LENSES = ("human", "animal", "plant")
FILTERS = [("strict", "diagnostic"), ("commensal", "commensal_diagnostic")]
SCOPES = ("", "bacterial_")

MIRROR = {"dir": None, "under": None}


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def j(xs):
    return ";".join(sorted(set(xs), key=str.lower))


def write_tsv(path, cols, rows):
    """Write one table, and mirror it into the docs directory when one was given.

    results/ is git-ignored for these outputs, so the committed copy of every table lives under
    docs/<analysis>/ - the mirror keeps the two from drifting.
    """
    targets = [path]
    if MIRROR["dir"] and os.path.dirname(os.path.abspath(path)) == MIRROR["under"]:
        targets.append(os.path.join(MIRROR["dir"], os.path.basename(path)))
    for target in targets:
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {' and '.join(targets)} ({len(rows)} rows)")


def pct(hits, total):
    return f"{100 * hits / total:.1f}" if total else "0.0"


def main():
    args = [a for a in sys.argv[1:] if a != "--check"]
    check = "--check" in sys.argv[1:]
    if len(args) not in (2, 3) or not args[0].startswith("@"):
        sys.exit(__doc__)
    S = json.load(open(args[0][1:]))
    out_dir = args[1].rstrip("/")
    os.makedirs(out_dir, exist_ok=True)
    if len(args) == 3:
        MIRROR["dir"] = args[2].rstrip("/")
        MIRROR["under"] = os.path.dirname(os.path.abspath(out_dir + "/x"))
        os.makedirs(MIRROR["dir"], exist_ok=True)

    cr = ContigRules.from_block(S["contig_rules"])
    cr.assert_not_public_write(out_dir)
    if not set(VERSIONS) <= set(cr.versions()):
        sys.exit(f"contig_rules has versions {cr.versions()}, this analysis needs {VERSIONS}")
    if CLEAN not in cr.bin_rule_versions():
        sys.exit("contig_rules v5 applies the bin rule to B_clean_density; this block does not "
                 "(blank_similar.density_grade.apply_bin_rule)")
    versions, tiers = VERSIONS, [PRIMARY_TIER, SHORT_TIER, ALL_TIERS]
    res = S["results"].rstrip("/")
    vr = f"{res}/stage3f_virulence"

    # ---------- animals, host groups ---------------------------------------------------------------
    batch_of, lens_group_of, animals, sample_id = {}, {}, {}, {}
    for r in rd(S["sample_sheet"]):
        run = r["run_accession"]
        sample_id[run] = r["sample_id"]
        if r["group"] == "control" or r["sample_id"].startswith("Blank"):
            continue
        batch_of[run] = r["batch"]
        lens_group_of[run] = r["host"]
        animals[run] = r["batch"]
    if len(animals) != N_ANIMALS:
        sys.exit(f"expected {N_ANIMALS} animals in the sample sheet, found {len(animals)}")
    host_label_of = {k: lab for k, lab, _ in HOSTS}
    lens_spelling = {k: sp for k, _lab, sp in HOSTS}
    unknown = sorted({b for b in animals.values() if b not in host_label_of})
    if unknown:
        sys.exit(f"sample sheet batches with no host group: {unknown}")
    runs = sorted(animals, key=lambda x: ([k for k, _l, _s in HOSTS].index(animals[x]), sample_id[x]))
    all_runs = [l.strip() for l in open(S["lens_runs"]) if l.strip()]   # 60 animals + the 2 blanks

    # ---------- bins: the 509 bacterial analysis bins and all 538 ------------------------------------
    bin_meta = {r["bin_id"]: r for r in rd(S["bin_function"])}
    if any(r["gtdb_domain"] != "Bacteria" for r in bin_meta.values()):
        sys.exit("non-bacterial bin in the function table")
    bins509 = set(bin_meta)
    if len(bins509) != N_BINS:
        sys.exit(f"expected {N_BINS} bacterial analysis bins, found {len(bins509)}")
    bin_of = {}                      # (run, contig) -> bin_id, the 509 bacterial analysis bins only
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/analysis/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in bins509:
            continue
        for line in open(fa):
            if line.startswith(">"):
                bin_of[(run, line[1:].split()[0])] = bin_id
    if len(set(bin_of.values())) != N_BINS:
        sys.exit(f"found FASTAs for {len(set(bin_of.values()))} of the {N_BINS} bacterial bins")
    # the bin rule acts over all 538 refined bins, at the contig level
    all_bins = cr.all_bin_ids()
    any_bin_of = {}
    for fa in sorted(glob.glob(f"{res}/stage3m_binning/runs/*/refined_bins/*.fa")):
        run = fa.split("/runs/")[1].split("/")[0]
        bin_id = f"{run}__{os.path.basename(fa)[:-3]}"
        if bin_id not in all_bins:
            continue
        for line in open(fa):
            if line.startswith(">"):
                any_bin_of[(run, line[1:].split()[0])] = bin_id
    if len(set(any_bin_of.values())) != N_ALL_BINS:
        sys.exit(f"found FASTAs for {len(set(any_bin_of.values()))} of the {N_ALL_BINS} bins")
    rule_dropped_bins = sorted(b for b in all_bins if not cr.keep_bin(CLEAN, b))
    bin_kept = {(v, b): cr.keep_bin(v, b) for v in versions for b in bins509}
    # the Kraken2 majority genus of each bin, bin metadata that no contig filter recomputes
    bin_genus = {}
    for run in all_runs:
        table = f"{res}/stage3m_binning/analysis/runs/{run}/bins.tsv"
        if os.path.exists(table):
            for r in rd(table):
                bin_genus[f"{run}__{r['bin']}"] = r.get("kraken2_majority_genus", "").strip()

    # ---------- the PHI-base reference annotation ----------------------------------------------------
    label_of = {r["protein_id"]: host_label(r) for r in rd(S["phibase_meta"])}
    tax = Taxonomy(S["taxonomy_nodes"], S["taxonomy_names"])
    bacterial = {p for p, doms in protein_domains(S["phibase_faa"], None, None, tax).items()
                 if "Bacteria" in doms}
    gene_species = protein_gene_species(S["phibase_faa"], None, None, tax)
    bact_names = {p: {g for g, _s, d in v if d == "Bacteria" and g} for p, v in gene_species.items()}
    has_gut, has_com = gut_homologs(S["gutrel"], set(S["commensal_gut_relatives"]))
    lens_filter = S["lens_filter"]
    diagnostic = {"all": lambda p: p not in has_gut, "commensal": lambda p: p not in has_com}
    sp_lens = species_lens(S["species_lens"])
    min_ref_len = {k: int(v) for k, v in S["min_reference_length"].items()}
    flag_genera = {lens: set(g) for lens, g in S["bin_flag"]["genera"].items()}
    flag_min = int(S["bin_flag"]["min_diagnostic_hits"])

    # ---------- the family definition ---------------------------------------------------------------
    family_of = {}
    for line in open(S["clusters"]):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 2:
            family_of[f[1]] = f[0]
    fam_dbs, fam_genes, fam_n = defaultdict(set), defaultdict(set), Counter()
    ref_species, ref_phibase = {}, set()
    for m in rd(S["reference_members"]):
        key = f"{m['database']}|{m['reference_id']}"
        fam = family_of.setdefault(key, key)
        fam_dbs[fam].add(m["database"])
        fam_n[fam] += 1
        if m["gene"]:
            fam_genes[fam].add(m["gene"])
        ref_species[key] = {s.strip() for s in m["source_species"].split(";") if s.strip()}
        if m["database"] == "phibase":
            ref_phibase.add(fam)

    def ref_lens(key):
        db, rid = key.split("|", 1)
        if db == "phibase":
            return label_of.get(rid, "generic")
        for s in sorted(ref_species.get(key, ())):
            hit = sp_lens.get(s.lower())
            if hit and hit != "not_bacterial":
                return hit
        return "unknown"

    plant_contigs = {(r["run_accession"], r["contig"]) for r in rd(S["plant_hits"])}

    # ---------- one pass over the Stage 3f hit tables -------------------------------------------------
    # Per (run, contig) atoms. Every later number is an aggregate of these over a version's contig set, so the
    # hit tables are read exactly once and no threshold is applied twice.
    fam_calls = {}        # (run, contig, family) -> {"vfdb", "other", "best", "species"}
    # phi[(run, contig)][scope] -> {"hits"/"diag"/"com": Counter(label)}
    phi = defaultdict(lambda: {sc: {k: Counter() for k in ("hits", "diag", "com")} for sc in SCOPES})
    # bacterial-source gene names on the contig: all hits, lens-diagnostic hits, and per label
    phi_names = defaultdict(lambda: {"all": set(), "diag": set(), "lens": defaultdict(set)})
    db_hits = defaultdict(Counter)       # (run, contig) -> `<db>_<lens>_hits[_all_lengths]`
    db_names = defaultdict(lambda: defaultdict(set))   # (run, contig) -> `<db>_genes[_all_lengths]`
    missing_species, skipped = Counter(), Counter()

    def record_family(run, contig, key, bits, strong_vfdb):
        fam = family_of.get(key)
        if fam is None:
            return
        db = key.split("|", 1)[0]
        call = fam_calls.get((run, contig, fam))
        if call is None:
            call = fam_calls[(run, contig, fam)] = {"vfdb": False, "other": set(),
                                                    "best": [-1.0, set()], "species": set()}
        if db == "vfdb":
            call["vfdb"] = call["vfdb"] or strong_vfdb
        else:
            call["other"].add(db)
        call["species"] |= ref_species.get(key, set())
        lens = ref_lens(key)
        if bits > call["best"][0]:
            call["best"] = [bits, {lens}]
        elif bits == call["best"][0]:
            call["best"][1].add(lens)

    for run in all_runs:
        path = f"{vr}/runs/{run}/phibase_genes/hits.tsv.gz"
        if not os.path.exists(path):
            skipped["missing phibase_genes"] += 1
        else:
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    try:
                        ident, aln, bits = float(f[2]), int(f[3]), float(f[11])
                    except ValueError:
                        continue
                    if ident < PHI_MIN_IDENTITY or aln < PHI_MIN_ALN:
                        continue
                    protein = f[1].split("#")[0].strip()
                    contig = f[0].rsplit("_", 1)[0]
                    label = label_of.get(protein, "generic")
                    is_bact = protein in bacterial
                    lens_diag = diagnostic[lens_filter.get(label, "all")](protein)
                    c = phi[(run, contig)]
                    for sc in SCOPES if is_bact else ("",):
                        c[sc]["hits"][label] += 1
                        if diagnostic["all"](protein):
                            c[sc]["diag"][label] += 1
                        if diagnostic["commensal"](protein):
                            c[sc]["com"][label] += 1
                    if is_bact:
                        names = bact_names.get(protein, set())
                        n = phi_names[(run, contig)]
                        n["all"] |= names
                        if lens_diag:
                            n["diag"] |= names
                            n["lens"][label] |= names
                    record_family(run, contig, f"phibase|{protein}", bits, False)

        for db in DBS:
            path = f"{vr}/runs/{run}/blastn_{db}/hits.tsv.gz"
            if not os.path.exists(path):
                skipped[f"missing blastn_{db}"] += 1
                continue
            seen = set()
            with gzip.open(path, "rt") as handle:
                for line in handle:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    try:
                        ident, aln, slen, bits = float(f[2]), int(f[3]), int(f[5]), float(f[11])
                    except ValueError:
                        continue
                    if not slen:
                        continue
                    contig, cov = f[0], 100.0 * aln / slen
                    title = f[12] if len(f) > 12 else f[1]
                    # the family route: VFDB alone is sufficient, the others feed the agreement branch
                    key = f"{db}|{ref_id(f[1])}"
                    if db == "vfdb":
                        if ident >= float(S["vfdb_min_identity"]) and cov >= float(S["vfdb_min_coverage"]):
                            record_family(run, contig, key, bits, True)
                    elif ident >= BLASTN_MIN_IDENTITY and cov >= BLASTN_MIN_COVERAGE:
                        record_family(run, contig, key, bits, False)
                    # the lens route: one hit per (contig, reference), its own cut-off and length cut
                    if not (ident >= BLASTN_MIN_IDENTITY and cov >= BLASTN_MIN_COVERAGE):
                        continue
                    ref = f[1].split()[0]
                    if (contig, ref) in seen:
                        continue
                    seen.add((contig, ref))
                    _genus, species, _basis = source(db, title)
                    lens = sp_lens.get(species.lower())
                    if lens is None:
                        missing_species[(db, species or title)] += 1
                        continue
                    if lens == "not_bacterial":
                        continue
                    long_ref = slen >= min_ref_len.get(db, 0)
                    db_names[(run, contig)][f"{db}_genes_all_lengths"].add(gene_name(title))
                    db_hits[(run, contig)][f"{db}_{lens}_hits_all_lengths"] += 1
                    if long_ref:
                        db_names[(run, contig)][f"{db}_genes"].add(gene_name(title))
                        db_hits[(run, contig)][f"{db}_{lens}_hits"] += 1
    if missing_species:
        sys.exit("species with no lens in the species-to-lens table: "
                 + ", ".join(f"{db} {sp} ({n} hits)" for (db, sp), n in sorted(missing_species.items())))
    if skipped:
        print("missing hit tables: " + "  ".join(f"{k}={v}" for k, v in sorted(skipped.items())))

    # ---------- apply the family rule once, per (contig, family) --------------------------------------
    min_other = int(S["min_other_databases"])
    fam_kept = {}
    for (run, contig, fam), call in fam_calls.items():
        if not (call["vfdb"] or len(call["other"]) >= min_other):
            continue
        lenses = call["best"][1]
        fam_kept[(run, contig, fam)] = {
            "branch": "vfdb" if call["vfdb"] else "agreement",
            "lens": next(iter(lenses)) if len(lenses) == 1 else "shared",
            "dbs": set(call["other"]) | ({"vfdb"} if call["vfdb"] else set()),
            "species": call["species"],
            "plant": fam in ref_phibase and (run, contig) in plant_contigs,
        }

    # ---------- contig lengths, domains and the recomputed denominators --------------------------------
    wanted = set(phi) | set(db_hits) | {(r, c) for r, c, _f in fam_kept}
    contig_bp, contig_dom = {}, {}
    kept_bp, kept_contigs = defaultdict(int), defaultdict(int)   # (run, version, tier) -> bases / contigs
    bin_rule_bp = defaultdict(int)                               # (run, tier) -> bases lost to the bin rule alone
    for run in all_runs:
        asm = S["assembly_dir"].rstrip("/")
        for contig, (dom, _group, _name, _taxid, bp) in contig_domains(asm, run).items():
            tier = cr.length_tier(bp)
            if (run, contig) in wanted:
                contig_bp[(run, contig)] = bp
                contig_dom[(run, contig)] = dom
            if tier is None or not cr.in_set_b(dom):
                continue
            bid = any_bin_of.get((run, contig), "")
            if (cr.keep_contig(CLEAN, run, contig, dom, bp, tier)
                    and not cr.keep_contig_in_version(CLEAN, run, contig, dom, bp, bid, tier)):
                bin_rule_bp[(run, tier)] += bp
            for v in versions:
                if cr.keep_contig_in_version(v, run, contig, dom, bp, bid, tier):
                    for t in (tier, ALL_TIERS):
                        kept_bp[(run, v, t)] += bp
                        kept_contigs[(run, v, t)] += 1
    missing = [k for k in wanted if k not in contig_bp]
    if missing:
        sys.exit(f"{len(missing)} hit contigs have no assembly length, e.g. {sorted(missing)[:3]}")

    def keeps(version, tier, run, contig):
        """Does this version keep this hit contig in this tier? Contig filter AND the v5 bin rule."""
        bp, dom = contig_bp[(run, contig)], contig_dom[(run, contig)]
        t = cr.length_tier(bp) if tier == ALL_TIERS else tier
        if t is None or (tier != ALL_TIERS and t != tier):
            return False
        return cr.keep_contig_in_version(version, run, contig, dom, bp, any_bin_of.get((run, contig), ""), t)

    # ---------- aggregate the family route per version and tier ----------------------------------------
    # fam_sel[(v, tier)] = the kept calls; every family / contig / bin count is read off it.
    fam_sel = {(v, t): {k: c for k, c in fam_kept.items() if keeps(v, t, k[0], k[1])}
               for v in versions for t in tiers}

    def fam_stats(v, tier, run_set):
        """Families, contigs, bins, branches, lenses and the plant lens over a set of runs."""
        out = {"families": set(), "contigs": set(), "bins": set(), "runs": set(),
               "branch": defaultdict(set), "lens": defaultdict(set),
               "p_families": set(), "p_contigs": set(), "p_bins": set(), "p_runs": set(),
               "bin_lens": defaultdict(lambda: defaultdict(set))}
        for (run, contig, fam), call in fam_sel[(v, tier)].items():
            if run not in run_set:
                continue
            bid = bin_of.get((run, contig))
            if bid is not None and not bin_kept[(v, bid)]:
                bid = None
            out["families"].add(fam)
            out["contigs"].add((run, contig))
            out["runs"].add(run)
            out["branch"][fam].add(call["branch"])
            out["lens"][call["lens"]].add(fam)
            if bid:
                out["bins"].add(bid)
                out["bin_lens"][bid]["all"].add(fam)
                out["bin_lens"][bid][call["lens"]].add(fam)
            if call["plant"]:
                out["p_families"].add(fam)
                out["p_contigs"].add((run, contig))
                out["p_runs"].add(run)
                if bid:
                    out["p_bins"].add(bid)
                    out["bin_lens"][bid]["plant_lens"].add(fam)
        return out

    # ---------- aggregate the lens route per version and tier -------------------------------------------
    def lens_counts(v, tier, run_set, scope):
        """Label counters (all / `all`-diagnostic / commensal-diagnostic) over a set of runs, one scope."""
        got = {k: Counter() for k in ("hits", "diag", "com")}
        for (run, contig), c in phi.items():
            if run in run_set and keeps(v, tier, run, contig):
                for k in got:
                    got[k].update(c[scope][k])
        return got

    def lens_genes(v, tier, run_set, bins_only=False):
        """Bacterial-source gene names: all, lens-diagnostic, and per label (the gene-level lenses)."""
        out = {"all": set(), "diag": set(), "lens": defaultdict(set)}
        for (run, contig), n in phi_names.items():
            if run not in run_set or not keeps(v, tier, run, contig):
                continue
            if bins_only:
                bid = bin_of.get((run, contig))
                if bid is None or not bin_kept[(v, bid)]:
                    continue
            out["all"] |= n["all"]
            out["diag"] |= n["diag"]
            for lab, names in n["lens"].items():
                out["lens"][lab] |= names
        return out

    def db_totals(v, tier, run_set):
        counts, names = Counter(), defaultdict(set)
        for (run, contig), c in db_hits.items():
            if run in run_set and keeps(v, tier, run, contig):
                counts.update(c)
        for (run, contig), c in db_names.items():
            if run in run_set and keeps(v, tier, run, contig):
                for col, g in c.items():
                    names[col] |= g
        return counts, names

    # (run, contig) keys of the hit tables, indexed by the bin they belong to, so the per-bin loops below
    # walk one bin's contigs instead of all 18,000 of them.
    phi_by_bin, names_by_bin = defaultdict(list), defaultdict(list)
    for k in phi:
        bid = bin_of.get(k)
        if bid:
            phi_by_bin[bid].append(k)
    for k in phi_names:
        bid = bin_of.get(k)
        if bid:
            names_by_bin[bid].append(k)

    def bin_lens_counts(v, tier, bin_id, scope="bacterial_"):
        """Per lens, the diagnostic hits of that lens under the filter the lens reads, for one bin."""
        got = {k: Counter() for k in ("diag", "com")}
        for (run, contig) in phi_by_bin.get(bin_id, ()):
            if keeps(v, tier, run, contig):
                for k in got:
                    got[k].update(phi[(run, contig)][scope][k])
        counts = {"all": got["diag"], "commensal": got["com"]}
        return {lens: counts[lens_filter.get(lens, "all")][lens] for lens in flag_genera}

    group_runs = {k: {r for r in runs if animals[r] == k} for k, _l, _s in HOSTS}
    group_runs[None] = set(runs)
    scopes_of = [(key, lab) for key, lab, _s in HOSTS] + [(None, ALL_ANIMALS)]

    def vcols(q):
        return [f"{q}_{v}" for v in versions]

    short_note = (cr.short_tier_note() + "; the bin rule still removes the short contigs of a dropped bin from "
                  "B_clean_density")

    def tier_label(tier):
        return (cr.tier_label(tier) if tier != ALL_TIERS
                else "primary and short tier pooled (the published scope)")

    # ---------- (a) the family calls per animal ------------------------------------------------------
    acols = ["host_group", "run_accession", "sample_id", "length_tier", "length_tier_label", "contig_set",
             "blank_evidence"]
    for q in ["families", "contigs_with_a_call", "bins_with_a_call", "families_vfdb_branch",
              "families_agreement_branch", "families_both_branches"]:
        acols += vcols(q)
    for lens in FAM_LENSES:
        acols += vcols(f"families_{lens}_lens")
    for q in ["plant_lens_families", "plant_lens_contigs", "plant_lens_bins", "kept_contigs", "kept_mb",
              "families_per_mb"]:
        acols += vcols(q)
    acols += ["families_lost_B_clean_density", "plant_lens_families_lost_B_clean_density",
              "mb_removed_by_bin_rule_alone", "note"]
    acols = list(dict.fromkeys(acols))
    arows = []
    for run in runs:
        for tier in tiers:
            row = {"host_group": host_label_of[animals[run]], "run_accession": run,
                   "sample_id": sample_id[run], "length_tier": tier, "length_tier_label": tier_label(tier),
                   "contig_set": cr.set_label(),
                   "blank_evidence": "yes" if tier != SHORT_TIER else "no",
                   "note": short_note if tier == SHORT_TIER else ""}
            per_v, plant_v = {}, {}
            for v in versions:
                st = fam_stats(v, tier, {run})
                per_v[v], plant_v[v] = st["families"], st["p_families"]
                mb = kept_bp[(run, v, tier)] / 1e6
                row[f"families_{v}"] = len(st["families"])
                row[f"contigs_with_a_call_{v}"] = len(st["contigs"])
                row[f"bins_with_a_call_{v}"] = len(st["bins"])
                row[f"families_vfdb_branch_{v}"] = sum(1 for b in st["branch"].values() if b == {"vfdb"})
                row[f"families_agreement_branch_{v}"] = sum(1 for b in st["branch"].values()
                                                            if b == {"agreement"})
                row[f"families_both_branches_{v}"] = sum(1 for b in st["branch"].values() if len(b) > 1)
                for lens in FAM_LENSES:
                    row[f"families_{lens}_lens_{v}"] = len(st["lens"].get(lens, ()))
                row[f"plant_lens_families_{v}"] = len(st["p_families"])
                row[f"plant_lens_contigs_{v}"] = len(st["p_contigs"])
                row[f"plant_lens_bins_{v}"] = len(st["p_bins"])
                row[f"kept_contigs_{v}"] = kept_contigs[(run, v, tier)]
                row[f"kept_mb_{v}"] = f"{mb:.3f}"
                row[f"families_per_mb_{v}"] = f"{len(st['families']) / mb:.4f}" if mb else "NA"
            row["families_lost_B_clean_density"] = j(per_v["B"] - per_v[CLEAN])
            row["plant_lens_families_lost_B_clean_density"] = j(plant_v["B"] - plant_v[CLEAN])
            row["mb_removed_by_bin_rule_alone"] = (
                f"{bin_rule_bp[(run, tier)] / 1e6:.3f}" if tier != ALL_TIERS
                else f"{(bin_rule_bp[(run, PRIMARY_TIER)] + bin_rule_bp[(run, SHORT_TIER)]) / 1e6:.3f}")
            arows.append(row)
    write_tsv(f"{out_dir}/families_by_animal.tsv", acols, arows)

    # ---------- (b) the family calls per host group ---------------------------------------------------
    hcols = ["host_group", "animals_n", "length_tier", "length_tier_label"]
    for q in ["samples_with_a_call", "contigs_with_a_call", "bins_with_a_call", "families",
              "families_vfdb_branch", "families_agreement_branch", "families_both_branches"]:
        hcols += vcols(q)
    for lens in FAM_LENSES:
        hcols += vcols(f"families_{lens}_lens")
    for q in ["plant_lens_families", "plant_lens_contigs", "plant_lens_bins", "plant_lens_samples",
              "kept_contigs", "kept_mb"]:
        hcols += vcols(q)
    hcols += ["families_lost_B_clean_density", "family_list_plant_lens_B",
              f"family_list_plant_lens_{CLEAN}", "published_families_B_all_tiers", "note"]
    hcols = list(dict.fromkeys(hcols))
    pub_fam_hg = {r["host_group"]: r for r in rd(S["original_families_by_host_group"])}
    pub_key = {k: k for k, _l, _s in HOSTS}
    pub_key[None] = "all animals"
    hrows = []
    for key, lab in scopes_of:
        rr = group_runs[key]
        for tier in tiers:
            row = {"host_group": lab, "animals_n": len(rr), "length_tier": tier,
                   "length_tier_label": tier_label(tier),
                   "published_families_B_all_tiers": pub_fam_hg[pub_key[key]]["families"],
                   "note": short_note if tier == SHORT_TIER else ""}
            fams = {}
            for v in versions:
                st = fam_stats(v, tier, rr)
                fams[v] = st["families"]
                row[f"samples_with_a_call_{v}"] = len(st["runs"])
                row[f"contigs_with_a_call_{v}"] = len(st["contigs"])
                row[f"bins_with_a_call_{v}"] = len(st["bins"])
                row[f"families_{v}"] = len(st["families"])
                row[f"families_vfdb_branch_{v}"] = sum(1 for b in st["branch"].values() if b == {"vfdb"})
                row[f"families_agreement_branch_{v}"] = sum(1 for b in st["branch"].values()
                                                            if b == {"agreement"})
                row[f"families_both_branches_{v}"] = sum(1 for b in st["branch"].values() if len(b) > 1)
                for lens in FAM_LENSES:
                    row[f"families_{lens}_lens_{v}"] = len(st["lens"].get(lens, ()))
                row[f"plant_lens_families_{v}"] = len(st["p_families"])
                row[f"plant_lens_contigs_{v}"] = len(st["p_contigs"])
                row[f"plant_lens_bins_{v}"] = len(st["p_bins"])
                row[f"plant_lens_samples_{v}"] = len(st["p_runs"])
                row[f"kept_contigs_{v}"] = sum(kept_contigs[(r, v, tier)] for r in rr)
                row[f"kept_mb_{v}"] = f"{sum(kept_bp[(r, v, tier)] for r in rr) / 1e6:.3f}"
                row[f"family_list_plant_lens_{v}"] = j(st["p_families"])
            row["families_lost_B_clean_density"] = j(fams["B"] - fams[CLEAN])
            hrows.append(row)
    write_tsv(f"{out_dir}/families_by_host_group.tsv", hcols, hrows)

    # ---------- (c) the family-route bin flags ---------------------------------------------------------
    bf_cols = ["bin_id", "run_accession", "sample_id", "host_group", "bin", "quality", "gtdb_genus",
               "kraken2_majority_genus", "checkm2_completeness", "length_tier", f"bin_kept_{CLEAN}"]
    for q in ["families", "human_lens_flag", "human_lens_families", "animal_lens_flag",
              "animal_lens_families", "plant_lens_flag", "plant_lens_families"]:
        bf_cols += vcols(q)
    bf_cols += ["flags_lost_B_clean_density", "families_lost_B_clean_density", "note"]
    bf_cols = list(dict.fromkeys(bf_cols))
    bf_rows = []
    bin_lens_by = {(v, t): fam_stats(v, t, set(runs))["bin_lens"] for v in versions for t in tiers}
    for tier in tiers:
        for bid in sorted(bin_meta):
            r = bin_meta[bid]
            run = r["run_accession"]
            if run not in animals:
                continue
            row = {"bin_id": bid, "run_accession": run, "sample_id": sample_id.get(run, ""),
                   "host_group": host_label_of[animals[run]], "bin": r["bin"], "quality": r.get("quality", ""),
                   "gtdb_genus": r.get("gtdb_genus", ""), "kraken2_majority_genus": bin_genus.get(bid, ""),
                   "checkm2_completeness": r.get("checkm2_completeness", ""), "length_tier": tier,
                   f"bin_kept_{CLEAN}": "yes" if bin_kept[(CLEAN, bid)] else "no",
                   "note": short_note if tier == SHORT_TIER else ""}
            flags, fams = {}, {}
            for v in versions:
                f = bin_lens_by[(v, tier)].get(bid, {})
                fams[v] = set(f.get("all", ()))
                row[f"families_{v}"] = len(f.get("all", ()))
                got = []
                for lens in ("human", "animal", "plant"):
                    sel = f.get("plant_lens" if lens == "plant" else lens, set())
                    row[f"{lens}_lens_flag_{v}"] = int(bool(sel))
                    row[f"{lens}_lens_families_{v}"] = len(sel)
                    if sel:
                        got.append(lens)
                flags[v] = set(got)
            row["flags_lost_B_clean_density"] = j(flags["B"] - flags[CLEAN])
            row["families_lost_B_clean_density"] = j(fams["B"] - fams[CLEAN])
            bf_rows.append(row)
    write_tsv(f"{out_dir}/families_bin_flags.tsv", bf_cols, bf_rows)

    # ---------- (d) the lens tables per animal ----------------------------------------------------------
    def lens_cols(prefix):
        cols = []
        for sc in SCOPES:
            cols += [f"{sc}phibase_hits", f"{sc}phibase_diagnostic_hits",
                     f"{sc}phibase_commensal_diagnostic_hits"]
            for kind in ("", "diagnostic_", "commensal_diagnostic_"):
                cols += [f"{sc}{l}_{kind}hits" for l in LABELS]
        return [f"{prefix}{c}" for c in cols]

    def lens_values(v, tier, run_set):
        row = {}
        for sc in SCOPES:
            got = lens_counts(v, tier, run_set, sc)
            for kind, key in (("", "hits"), ("diagnostic_", "diag"), ("commensal_diagnostic_", "com")):
                total = sum(got[key][l] for l in LABELS)
                row[f"{sc}phibase_{kind}hits"] = total
                for l in LABELS:
                    row[f"{sc}{l}_{kind}hits"] = got[key][l]
        return row

    lcols = ["host_group", "run_accession", "sample_id", "length_tier", "length_tier_label", "contig_set",
             "blank_evidence"]
    base_lens_cols = lens_cols("")
    for c in base_lens_cols:
        lcols += vcols(c)
    for q in ["phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names",
              "human_lens_genes", "animal_lens_genes", "plant_lens_genes",
              "contigs_with_a_hit", "bins_with_a_hit", "kept_contigs", "kept_mb"]:
        lcols += vcols(q)
    for db in DBS:
        for q in [f"{db}_hits", f"{db}_genes"] + [f"{db}_{l}_hits" for l in DB_LABELS]:
            lcols += vcols(q)
    lcols += ["human_lens_genes_lost_B_clean_density", "animal_lens_genes_lost_B_clean_density",
              "plant_lens_genes_lost_B_clean_density", "note"]
    lcols = list(dict.fromkeys(lcols))
    lrows = []
    for run in runs:
        for tier in tiers:
            row = {"host_group": host_label_of[animals[run]], "run_accession": run,
                   "sample_id": sample_id[run], "length_tier": tier, "length_tier_label": tier_label(tier),
                   "contig_set": cr.set_label(),
                   "blank_evidence": "yes" if tier != SHORT_TIER else "no",
                   "note": short_note if tier == SHORT_TIER else ""}
            genes_v = {}
            for v in versions:
                vals = lens_values(v, tier, {run})
                for c in base_lens_cols:
                    row[f"{c}_{v}"] = vals[c]
                g = lens_genes(v, tier, {run})
                genes_v[v] = g
                row[f"phibase_bacterial_gene_names_{v}"] = len(g["all"])
                row[f"phibase_bacterial_diagnostic_gene_names_{v}"] = len(g["diag"])
                for lens in T6_LENSES:
                    row[f"{lens}_lens_genes_{v}"] = len(g["lens"].get(lens, ()))
                hit_contigs = {(r, c) for (r, c) in set(phi) | set(db_hits)
                               if r == run and keeps(v, tier, r, c)}
                row[f"contigs_with_a_hit_{v}"] = len(hit_contigs)
                row[f"bins_with_a_hit_{v}"] = len({b for b in (bin_of.get(k) for k in hit_contigs)
                                                   if b and bin_kept[(v, b)]})
                row[f"kept_contigs_{v}"] = kept_contigs[(run, v, tier)]
                row[f"kept_mb_{v}"] = f"{kept_bp[(run, v, tier)] / 1e6:.3f}"
                counts, names = db_totals(v, tier, {run})
                for db in DBS:
                    row[f"{db}_hits_{v}"] = sum(counts[f"{db}_{l}_hits"] for l in DB_LABELS)
                    row[f"{db}_genes_{v}"] = len(names[f"{db}_genes"])
                    for l in DB_LABELS:
                        row[f"{db}_{l}_hits_{v}"] = counts[f"{db}_{l}_hits"]
            for lens in T6_LENSES:
                row[f"{lens}_lens_genes_lost_B_clean_density"] = j(
                    genes_v["B"]["lens"].get(lens, set()) - genes_v[CLEAN]["lens"].get(lens, set()))
            lrows.append(row)
    write_tsv(f"{out_dir}/lens_by_animal.tsv", lcols, lrows)

    # ---------- (e) the lens tables per host group --------------------------------------------------------
    gcols = ["host_group", "animals_n", "length_tier", "length_tier_label"]
    for c in base_lens_cols:
        gcols += vcols(c)
    for q in ["phibase_bacterial_gene_names", "phibase_bacterial_diagnostic_gene_names",
              "human_lens_genes", "animal_lens_genes", "plant_lens_genes",
              "contigs_with_a_hit", "bins_with_a_hit", "kept_contigs", "kept_mb"]:
        gcols += vcols(q)
    for db in DBS:
        for q in [f"{db}_hits", f"{db}_genes"] + [f"{db}_{l}_hits" for l in DB_LABELS]:
            gcols += vcols(q)
    gcols += ["published_bacterial_human_commensal_diagnostic_hits_B_all_tiers",
              "published_bacterial_animal_commensal_diagnostic_hits_B_all_tiers", "note"]
    gcols = list(dict.fromkeys(gcols))
    pub_lens_hg = {r["host_group"]: r for r in rd(S["original_lens_by_host_group"])}
    grows = []
    for key, lab in scopes_of:
        rr = group_runs[key]
        spelled = lens_spelling.get(key)
        pub = pub_lens_hg.get(spelled, {}) if spelled else {}
        for tier in tiers:
            row = {"host_group": lab, "animals_n": len(rr), "length_tier": tier,
                   "length_tier_label": tier_label(tier),
                   "published_bacterial_human_commensal_diagnostic_hits_B_all_tiers":
                       pub.get("bacterial_human_commensal_diagnostic_hits_bacteria_only", "NA"),
                   "published_bacterial_animal_commensal_diagnostic_hits_B_all_tiers":
                       pub.get("bacterial_animal_commensal_diagnostic_hits_bacteria_only", "NA"),
                   "note": short_note if tier == SHORT_TIER else ""}
            for v in versions:
                vals = lens_values(v, tier, rr)
                for c in base_lens_cols:
                    row[f"{c}_{v}"] = vals[c]
                g = lens_genes(v, tier, rr)
                row[f"phibase_bacterial_gene_names_{v}"] = len(g["all"])
                row[f"phibase_bacterial_diagnostic_gene_names_{v}"] = len(g["diag"])
                for lens in T6_LENSES:
                    row[f"{lens}_lens_genes_{v}"] = len(g["lens"].get(lens, ()))
                hit_contigs = {(r, c) for (r, c) in set(phi) | set(db_hits)
                               if r in rr and keeps(v, tier, r, c)}
                row[f"contigs_with_a_hit_{v}"] = len(hit_contigs)
                row[f"bins_with_a_hit_{v}"] = len({b for b in (bin_of.get(k) for k in hit_contigs)
                                                   if b and bin_kept[(v, b)]})
                row[f"kept_contigs_{v}"] = sum(kept_contigs[(r, v, tier)] for r in rr)
                row[f"kept_mb_{v}"] = f"{sum(kept_bp[(r, v, tier)] for r in rr) / 1e6:.3f}"
                counts, names = db_totals(v, tier, rr)
                for db in DBS:
                    row[f"{db}_hits_{v}"] = sum(counts[f"{db}_{l}_hits"] for l in DB_LABELS)
                    row[f"{db}_genes_{v}"] = len(names[f"{db}_genes"])
                    for l in DB_LABELS:
                        row[f"{db}_{l}_hits_{v}"] = counts[f"{db}_{l}_hits"]
            grows.append(row)
    write_tsv(f"{out_dir}/lens_by_host_group.tsv", gcols, grows)

    # ---------- (f) Table 6 in the two versions -------------------------------------------------------------
    t6_cols = ["version", "version_label", "length_tier", "length_tier_label", "host_group", "animals_n",
               "bins_509"]
    for lens in T6_LENSES:
        for name, _ in FILTERS:
            t6_cols += [f"{lens}_hits_{name}", f"{lens}_share_{name}_pct"]
    t6_cols += [f"shared_hits_{name}" for name, _ in FILTERS]
    t6_cols += ["distinct_genes_contig", "distinct_genes_bin_509"]
    t6_cols += [f"bins_flagged_{lens}" for lens in T6_LENSES]
    t6_cols += ["published_table6_v4_note", "note"]
    pub_t6 = {r["host_group"]: r for r in rd(S["original_table6_v4"])}

    # the lens-route bin flag, per version and tier
    lens_flags = {}
    for v in versions:
        for tier in tiers:
            got = {}
            for bid in bins509:
                run = bin_meta[bid]["run_accession"]
                if run not in animals or not bin_kept[(v, bid)]:
                    continue
                genus = bin_genus.get(bid, "")
                hits = bin_lens_counts(v, tier, bid)
                got[bid] = [lens for lens in sorted(flag_genera)
                            if genus and genus in flag_genera[lens] and hits[lens] >= flag_min]
            lens_flags[(v, tier)] = got

    t6_rows = []
    for v in versions:
        for tier in tiers:
            for key, lab in scopes_of:
                rr = group_runs[key]
                counts = {sc: lens_counts(v, tier, rr, sc) for sc in ("bacterial_",)}["bacterial_"]
                row = {"version": v, "version_label": cr.version_label(v), "length_tier": tier,
                       "length_tier_label": tier_label(tier), "host_group": lab, "animals_n": len(rr),
                       "bins_509": sum(1 for b in bins509 if bin_meta[b]["run_accession"] in rr
                                       and bin_kept[(v, b)]),
                       "published_table6_v4_note": "published v4 (B, published scope): "
                       + "; ".join(f"{lens} {pub_t6[lab][f'{lens}_hits_commensal']}"
                                   for lens in T6_LENSES) if lab in pub_t6 else "NA",
                       "note": short_note if tier == SHORT_TIER else ""}
                for name, infix in FILTERS:
                    key_name = "diag" if infix == "diagnostic" else "com"
                    total = sum(counts[key_name][lens] for lens in T6_LENSES)
                    for lens in T6_LENSES:
                        n = counts[key_name][lens]
                        row[f"{lens}_hits_{name}"] = n
                        row[f"{lens}_share_{name}_pct"] = pct(n, total)
                    row[f"shared_hits_{name}"] = counts[key_name]["shared"]
                g = lens_genes(v, tier, rr)
                gb = lens_genes(v, tier, rr, bins_only=True)
                row["distinct_genes_contig"] = len(g["diag"])
                row["distinct_genes_bin_509"] = len(gb["diag"])
                flags = lens_flags[(v, tier)]
                for lens in T6_LENSES:
                    row[f"bins_flagged_{lens}"] = sum(1 for b, fl in flags.items()
                                                      if bin_meta[b]["run_accession"] in rr and lens in fl)
                t6_rows.append(row)
    write_tsv(f"{out_dir}/table6_b_clean_density.tsv", t6_cols, t6_rows)

    # ---------- (g) the bins flagged for a lens, the lens route ------------------------------------------
    lb_cols = ["bin_id", "run_accession", "sample_id", "host_group", "bin", "gtdb_genus",
               "kraken2_majority_genus", "genus_group", "quality", "checkm2_completeness", "length_tier",
               f"bin_kept_{CLEAN}"]
    for q in ["lens_flag", "human_diagnostic_hits", "animal_diagnostic_hits", "plant_diagnostic_hits",
              "families"]:
        lb_cols += vcols(q)
    lb_cols += ["flags_lost_B_clean_density", "note"]
    lb_cols = list(dict.fromkeys(lb_cols))
    named = ("Escherichia", "Vibrio", "Campylobacter", "Streptococcus")
    lb_rows = []
    for tier in tiers:
        for bid in sorted(bins509):
            run = bin_meta[bid]["run_accession"]
            if run not in animals:
                continue
            genus = bin_genus.get(bid, "")
            row = {"bin_id": bid, "run_accession": run, "sample_id": sample_id.get(run, ""),
                   "host_group": host_label_of[animals[run]], "bin": bin_meta[bid]["bin"],
                   "gtdb_genus": bin_meta[bid].get("gtdb_genus", ""), "kraken2_majority_genus": genus,
                   "genus_group": genus if genus in named else "other", "length_tier": tier,
                   "quality": bin_meta[bid].get("quality", ""),
                   "checkm2_completeness": bin_meta[bid].get("checkm2_completeness", ""),
                   f"bin_kept_{CLEAN}": "yes" if bin_kept[(CLEAN, bid)] else "no",
                   "note": short_note if tier == SHORT_TIER else ""}
            fl = {}
            for v in versions:
                hits = bin_lens_counts(v, tier, bid) if bin_kept[(v, bid)] else {l: 0 for l in flag_genera}
                flags = lens_flags[(v, tier)].get(bid, [])
                fl[v] = set(flags)
                row[f"lens_flag_{v}"] = ";".join(flags)
                for lens in T6_LENSES:
                    row[f"{lens}_diagnostic_hits_{v}"] = hits.get(lens, 0)
                row[f"families_{v}"] = len(bin_lens_by[(v, tier)].get(bid, {}).get("all", ()))
            row["flags_lost_B_clean_density"] = j(fl["B"] - fl[CLEAN])
            lb_rows.append(row)
    write_tsv(f"{out_dir}/lens_bin_flags.tsv", lb_cols, lb_rows)

    # ---------- (h) the gene-level plant lens (and the human and animal lenses at the same grain) ---------
    pg_cols = ["scope", "host_group", "run_accession", "sample_id", "bin_id", "length_tier",
               "length_tier_label"]
    for q in ["plant_lens_genes_n", "human_lens_genes_n", "animal_lens_genes_n",
              "plant_lens_families_n", "plant_lens_contigs_n", "plant_lens_bins_n"]:
        pg_cols += vcols(q)
    pg_cols += vcols("plant_lens_genes") + ["plant_lens_genes_lost_B_clean_density", "note"]
    pg_cols = list(dict.fromkeys(pg_cols))
    pg_rows = []

    def plant_row(scope, lab, run, bid, run_set, tier, bins_only=False):
        row = {"scope": scope, "host_group": lab, "run_accession": run or "", "bin_id": bid or "",
               "sample_id": sample_id.get(run, "") if run else "", "length_tier": tier,
               "length_tier_label": tier_label(tier),
               "note": short_note if tier == SHORT_TIER else ""}
        gv = {}
        for v in versions:
            g = lens_genes(v, tier, run_set, bins_only=bins_only)
            if bid:
                g = {"lens": defaultdict(set)}
                if bin_kept[(v, bid)]:
                    for (r, c) in names_by_bin.get(bid, ()):
                        if keeps(v, tier, r, c):
                            for lab2, names in phi_names[(r, c)]["lens"].items():
                                g["lens"][lab2] |= names
            gv[v] = set(g["lens"].get("plant", ()))
            for lens in T6_LENSES:
                row[f"{lens}_lens_genes_n_{v}"] = len(g["lens"].get(lens, ()))
            if bid:
                fams = bin_lens_by[(v, tier)].get(bid, {}).get("plant_lens", set())
                row[f"plant_lens_families_n_{v}"] = len(fams)
                row[f"plant_lens_contigs_n_{v}"] = ""
                row[f"plant_lens_bins_n_{v}"] = int(bool(fams))
            else:
                st = fam_stats(v, tier, run_set)
                row[f"plant_lens_families_n_{v}"] = len(st["p_families"])
                row[f"plant_lens_contigs_n_{v}"] = len(st["p_contigs"])
                row[f"plant_lens_bins_n_{v}"] = len(st["p_bins"])
            row[f"plant_lens_genes_{v}"] = j(gv[v])
        row["plant_lens_genes_lost_B_clean_density"] = j(gv["B"] - gv[CLEAN])
        return row

    for tier in tiers:
        for key, lab in scopes_of:
            pg_rows.append(plant_row("host group", lab, None, None, group_runs[key], tier))
        for run in runs:
            pg_rows.append(plant_row("animal", host_label_of[animals[run]], run, None, {run}, tier))
        for bid in sorted(bins509):
            run = bin_meta[bid]["run_accession"]
            if run not in animals:
                continue
            pg_rows.append(plant_row("bin", host_label_of[animals[run]], run, bid, {run}, tier))
    write_tsv(f"{out_dir}/plant_lens_genes.tsv", pg_cols, pg_rows)

    # ---------- (i) the contig and bin counts behind every table -------------------------------------------
    ccols = ["scope", "host_group", "run_accession", "sample_id", "length_tier", "length_tier_label",
             "contig_set", "blank_evidence"]
    for q in ["kept_contigs", "kept_mb", "contigs_with_a_family_call", "contigs_with_a_lens_hit",
              "bins_with_a_family_call", "bins_with_a_lens_hit", "bins_509_kept"]:
        ccols += vcols(q)
    ccols += ["mb_removed_by_bin_rule_alone", "bins_dropped_by_bin_rule", "note"]
    ccols = list(dict.fromkeys(ccols))
    crows_counts = []
    for scope, items in (("animal", [(run, host_label_of[animals[run]], {run}) for run in runs]),
                         ("host group", [(None, lab, group_runs[key]) for key, lab in scopes_of])):
        for run, lab, rr in items:
            for tier in tiers:
                row = {"scope": scope, "host_group": lab, "run_accession": run or "",
                       "sample_id": sample_id.get(run, "") if run else "", "length_tier": tier,
                       "length_tier_label": tier_label(tier), "contig_set": cr.set_label(),
                       "blank_evidence": "yes" if tier != SHORT_TIER else "no",
                       "bins_dropped_by_bin_rule": j(b for b in rule_dropped_bins
                                                     if b.split("__")[0] in rr),
                       "note": short_note if tier == SHORT_TIER else ""}
                row["mb_removed_by_bin_rule_alone"] = (
                    f"{sum(bin_rule_bp[(r, tier)] for r in rr) / 1e6:.3f}" if tier != ALL_TIERS
                    else f"{sum(bin_rule_bp[(r, t)] for r in rr for t in (PRIMARY_TIER, SHORT_TIER)) / 1e6:.3f}")
                for v in versions:
                    st = fam_stats(v, tier, rr)
                    hit_contigs = {(r, c) for (r, c) in set(phi) | set(db_hits)
                                   if r in rr and keeps(v, tier, r, c)}
                    row[f"kept_contigs_{v}"] = sum(kept_contigs[(r, v, tier)] for r in rr)
                    row[f"kept_mb_{v}"] = f"{sum(kept_bp[(r, v, tier)] for r in rr) / 1e6:.3f}"
                    row[f"contigs_with_a_family_call_{v}"] = len(st["contigs"])
                    row[f"contigs_with_a_lens_hit_{v}"] = len(hit_contigs)
                    row[f"bins_with_a_family_call_{v}"] = len(st["bins"])
                    row[f"bins_with_a_lens_hit_{v}"] = len({b for b in (bin_of.get(k) for k in hit_contigs)
                                                            if b and bin_kept[(v, b)]})
                    row[f"bins_509_kept_{v}"] = sum(1 for b in bins509
                                                    if bin_meta[b]["run_accession"] in rr and bin_kept[(v, b)])
                crows_counts.append(row)
    write_tsv(f"{out_dir}/contig_bin_counts.tsv", ccols, crows_counts)

    # ---------- (j) the regression check against the published tables ---------------------------------------
    problems = []
    for key, lab in scopes_of:
        got = next(r for r in hrows if r["host_group"] == lab and r["length_tier"] == ALL_TIERS)
        p = pub_fam_hg[pub_key[key]]
        for col in ("families", "contigs_with_a_call", "bins_with_a_call", "families_vfdb_branch",
                    "families_agreement_branch", "families_both_branches", "plant_lens_families",
                    "plant_lens_contigs", "plant_lens_bins"):
            if str(got[f"{col}_B"]) != p[col]:
                problems.append(f"families {lab}: {col}_B {got[f'{col}_B']} vs published {p[col]}")
        for lens in FAM_LENSES:
            if str(got[f"families_{lens}_lens_B"]) != p[f"families_{lens}_lens"]:
                problems.append(f"families {lab}: families_{lens}_lens_B "
                                f"{got[f'families_{lens}_lens_B']} vs published {p[f'families_{lens}_lens']}")
    for key, lab in scopes_of:
        spelled = lens_spelling.get(key)
        if spelled is None:
            continue
        got = next(r for r in grows if r["host_group"] == lab and r["length_tier"] == ALL_TIERS)
        p = pub_lens_hg[spelled]
        for sc in SCOPES:
            for kind in ("", "diagnostic_", "commensal_diagnostic_"):
                for l in LABELS:
                    want = p.get(f"{sc}{l}_{kind}hits_bacteria_only")
                    if want is not None and str(got[f"{sc}{l}_{kind}hits_B"]) != want:
                        problems.append(f"lens {lab}: {sc}{l}_{kind}hits_B "
                                        f"{got[f'{sc}{l}_{kind}hits_B']} vs published {want}")
    for lab, p in pub_t6.items():
        got = next((r for r in t6_rows if r["version"] == "B" and r["length_tier"] == ALL_TIERS
                    and r["host_group"] == lab), None)
        if got is None:
            continue
        for lens in T6_LENSES:
            for name, _ in FILTERS:
                if str(got[f"{lens}_hits_{name}"]) != p[f"{lens}_hits_{name}"]:
                    problems.append(f"table6 {lab}: {lens}_hits_{name} {got[f'{lens}_hits_{name}']} "
                                    f"vs published {p[f'{lens}_hits_{name}']}")
        for col in ("animals_n", "bins_509", "distinct_genes_contig", "distinct_genes_bin_509",
                    "bins_flagged_human", "bins_flagged_animal", "bins_flagged_plant"):
            if str(got[col]) != p[col]:
                problems.append(f"table6 {lab}: {col} {got[col]} vs published {p[col]}")
    if problems:
        msg = ("regression check against the published virulence tables failed:\n  "
               + "\n  ".join(problems[:40]) + (f"\n  ... {len(problems)} in total" if len(problems) > 40 else ""))
        if check:
            sys.exit(msg)
        print("WARNING: " + msg)
    else:
        print("regression check: B / all_tiers reproduces virulence_families_by_host_group.tsv, the "
              "bacteria-only lens columns and table6_v4.tsv")

    # ---------- (k) the one comparison table -----------------------------------------------------------------
    cmp_cols = ["quantity", "category", "scope", "length_tier"] + vcols("value") + [
        f"difference_{CLEAN}_minus_B", "changed", "what_changed"]
    cmp_rows = []

    def add_cmp(quantity, category, scope, tier, values, what=""):
        vb, vc = values["B"], values[CLEAN]
        row = {"quantity": quantity, "category": category, "scope": scope, "length_tier": tier,
               "value_B": vb, f"value_{CLEAN}": vc}
        if isinstance(vb, (int, float)) and isinstance(vc, (int, float)):
            diff = vc - vb
            row[f"difference_{CLEAN}_minus_B"] = round(diff, 6) if isinstance(diff, float) else diff
        else:
            row[f"difference_{CLEAN}_minus_B"] = "same" if vb == vc else f"{vb} -> {vc}"
        row["changed"] = "yes" if str(vb) != str(vc) else "no"
        row["what_changed"] = what if row["changed"] == "yes" else ""
        cmp_rows.append(row)

    def lost(a, b):
        return "lost: " + j(a - b) if a - b else ""

    for key, lab in scopes_of:
        rr = group_runs[key]
        for tier in tiers:
            st = {v: fam_stats(v, tier, rr) for v in versions}
            add_cmp("virulence families", "families", lab, tier,
                    {v: len(st[v]["families"]) for v in versions},
                    lost(st["B"]["families"], st[CLEAN]["families"]))
            for which, name in (("contigs", "contigs with a family call"),
                                ("bins", "bins with a family call"), ("runs", "animals with a family call")):
                add_cmp(name, "families", lab, tier, {v: len(st[v][which]) for v in versions})
            for lens in FAM_LENSES:
                add_cmp(f"families, {lens} lens", "families", lab, tier,
                        {v: len(st[v]["lens"].get(lens, ())) for v in versions},
                        lost(st["B"]["lens"].get(lens, set()), st[CLEAN]["lens"].get(lens, set())))
            add_cmp("plant-lens families (family route)", "plant lens", lab, tier,
                    {v: len(st[v]["p_families"]) for v in versions},
                    lost(st["B"]["p_families"], st[CLEAN]["p_families"]))
            add_cmp("plant-lens contigs (family route)", "plant lens", lab, tier,
                    {v: len(st[v]["p_contigs"]) for v in versions})
            add_cmp("plant-lens bins (family route)", "plant lens", lab, tier,
                    {v: len(st[v]["p_bins"]) for v in versions})
            # the lens route
            lv = {v: lens_values(v, tier, rr) for v in versions}
            for l in LABELS:
                add_cmp(f"{l} lens, bacterial commensal-diagnostic hits", "lens", lab, tier,
                        {v: lv[v][f"bacterial_{l}_commensal_diagnostic_hits"] for v in versions})
                add_cmp(f"{l} lens, bacterial diagnostic hits (strict)", "lens", lab, tier,
                        {v: lv[v][f"bacterial_{l}_diagnostic_hits"] for v in versions})
            gv = {v: lens_genes(v, tier, rr) for v in versions}
            gbv = {v: lens_genes(v, tier, rr, bins_only=True) for v in versions}
            for lens in T6_LENSES:
                add_cmp(f"{lens} lens, distinct gene names", "gene-level lens", lab, tier,
                        {v: len(gv[v]["lens"].get(lens, ())) for v in versions},
                        lost(gv["B"]["lens"].get(lens, set()), gv[CLEAN]["lens"].get(lens, set())))
            add_cmp("distinct diagnostic gene names, contig level", "gene-level lens", lab, tier,
                    {v: len(gv[v]["diag"]) for v in versions}, lost(gv["B"]["diag"], gv[CLEAN]["diag"]))
            add_cmp("distinct diagnostic gene names, 509 bins", "gene-level lens", lab, tier,
                    {v: len(gbv[v]["diag"]) for v in versions}, lost(gbv["B"]["diag"], gbv[CLEAN]["diag"]))
            # Table 6 shares
            t6 = {v: next(r for r in t6_rows if r["version"] == v and r["length_tier"] == tier
                          and r["host_group"] == lab) for v in versions}
            for lens in T6_LENSES:
                for name, _ in FILTERS:
                    add_cmp(f"Table 6 {lens} share ({name}) %", "Table 6", lab, tier,
                            {v: t6[v][f"{lens}_share_{name}_pct"] for v in versions})
                    add_cmp(f"Table 6 {lens} hits ({name})", "Table 6", lab, tier,
                            {v: t6[v][f"{lens}_hits_{name}"] for v in versions})
                add_cmp(f"Table 6 bins flagged {lens}", "Table 6", lab, tier,
                        {v: t6[v][f"bins_flagged_{lens}"] for v in versions})
            add_cmp("Table 6 bins (509)", "Table 6", lab, tier, {v: t6[v]["bins_509"] for v in versions})
            # denominators
            add_cmp("kept megabases (recomputed denominator)", "denominator", lab, tier,
                    {v: round(sum(kept_bp[(r, v, tier)] for r in rr) / 1e6, 3) for v in versions})
            add_cmp("kept contigs (recomputed denominator)", "denominator", lab, tier,
                    {v: sum(kept_contigs[(r, v, tier)] for r in rr) for v in versions})
    # the bin flags: every bacterial analysis bin, then the four named genus groups on their own
    ROUTES = (("lens route", lambda v, t, b: set(lens_flags[(v, t)].get(b, []))),
              ("family route", lambda v, t, b: {l for l in T6_LENSES
                                                if bin_lens_by[(v, t)].get(b, {}).get(
                                                    "plant_lens" if l == "plant" else l)}))
    all_bin_ids = [b for b in sorted(bins509) if bin_meta[b]["run_accession"] in animals]
    for scope_label, sel in [("All bins", all_bin_ids)] + [
            (genus, [b for b in all_bin_ids if bin_genus.get(b) == genus]) for genus in named]:
        for tier in tiers:
            for route, getter in ROUTES:
                flagged = {v: {b for b in sel if getter(v, tier, b)} for v in versions}
                add_cmp(f"bins flagged for a lens, {route}", "flagged bins", scope_label, tier,
                        {v: len(flagged[v]) for v in versions}, lost(flagged["B"], flagged[CLEAN]))
                for lens in T6_LENSES:
                    per = {v: {b for b in sel if lens in getter(v, tier, b)} for v in versions}
                    add_cmp(f"bins flagged {lens}, {route}", "flagged bins", scope_label, tier,
                            {v: len(per[v]) for v in versions}, lost(per["B"], per[CLEAN]))

    # ---------- (l) the change summary -----------------------------------------------------------------------
    primary = [r for r in cmp_rows if r["length_tier"] == PRIMARY_TIER]

    def ev(rows, empty):
        return "; ".join(f"{r['quantity']} [{r['scope']}]: {r['value_B']} -> {r[f'value_{CLEAN}']}"
                         + (f" ({r['what_changed']})" if r["what_changed"] else "")
                         for r in rows) or empty

    def question(q, scope, rows, empty):
        moved = [r for r in rows if r["changed"] == "yes"]
        return {"question": q, "answer": "yes" if moved else "no", "scope": scope,
                "evidence": ev(moved, empty)}

    fam_rows_c = [r for r in primary if r["category"] == "families"]
    lens_rows_c = [r for r in primary if r["category"] == "lens"]
    gene_rows_c = [r for r in primary if r["category"] == "gene-level lens"]
    t6_rows_c = [r for r in primary if r["category"] == "Table 6"]
    flag_rows_c = [r for r in primary if r["category"] == "flagged bins"]
    plant_rows_c = [r for r in primary if r["category"] == "plant lens"]
    lost_fams = sorted({f"{r['sample_id']} ({r['run_accession']}): {g}" for r in arows
                        if r["length_tier"] == PRIMARY_TIER
                        for g in r["families_lost_B_clean_density"].split(";") if g})
    qrows = [
        question("Does any virulence family change (any host group, contig or bin level)?",
                 "primary tier, family route, all host groups", fam_rows_c,
                 f"all {len(fam_rows_c)} family rows identical in B and B-clean-density"),
        question("Does any lens change (human, animal, plant, shared, generic hits, either filter)?",
                 "primary tier, lens route, all host groups", lens_rows_c,
                 f"all {len(lens_rows_c)} lens rows identical in B and B-clean-density"),
        question("Does the gene-level plant lens change (or the human and animal lenses at gene grain)?",
                 "primary tier, distinct gene names, all host groups", gene_rows_c,
                 f"all {len(gene_rows_c)} gene-level rows identical in B and B-clean-density"),
        question("Does any Table 6 figure change (hits, shares or flagged bins)?",
                 "primary tier, Table 6, all host groups", t6_rows_c,
                 f"all {len(t6_rows_c)} Table 6 rows identical in B and B-clean-density"),
        question("Does any flagged bin change?",
                 "primary tier, both routes, the four named genus groups", flag_rows_c,
                 f"all {len(flag_rows_c)} flagged-bin rows identical in B and B-clean-density"),
        question("Does the plant lens change on the family route?",
                 "primary tier, family route plant lens, all host groups", plant_rows_c,
                 f"all {len(plant_rows_c)} plant-lens rows identical in B and B-clean-density"),
        {"question": "Does any named finding change (an animal loses a virulence family)?",
         "answer": "yes" if lost_fams else "no", "scope": "primary tier, family route, per animal",
         "evidence": "; ".join(lost_fams) or "no animal loses a virulence family"},
        question("Does any group comparison change (mallard, bat, blackbird, wood pigeon against all "
                 "animals)?", "primary tier, every per-host-group quantity",
                 [r for r in primary if r["scope"] in [lab for _k, lab in scopes_of]],
                 "every host-group quantity is identical in B and B-clean-density"),
    ]
    for genus in named:
        rows = [r for r in flag_rows_c if r["scope"] == genus]
        qrows.append(question(f"Do the flagged bins of the {genus} group change?",
                              "primary tier, both routes", rows,
                              "same in both versions: "
                              + "; ".join(f"{r['quantity']} {r['value_B']}" for r in rows)))
    # what the 1.5 kb floor alone does, in version B
    floor_moves = []
    for key, lab in scopes_of:
        a = next(r for r in hrows if r["host_group"] == lab and r["length_tier"] == ALL_TIERS)
        p = next(r for r in hrows if r["host_group"] == lab and r["length_tier"] == PRIMARY_TIER)
        if a["families_B"] != p["families_B"] or a["contigs_with_a_call_B"] != p["contigs_with_a_call_B"]:
            floor_moves.append(f"{lab}: families {a['families_B']} -> {p['families_B']}, contigs "
                               f"{a['contigs_with_a_call_B']} -> {p['contigs_with_a_call_B']}")
    qrows.append({"question": "Does the 1.5 kb floor alone (B, published scope -> primary tier) change "
                              "anything?",
                  "answer": "yes" if floor_moves else "no", "scope": "version B, all host groups",
                  "evidence": "; ".join(floor_moves) or "the published scope and the primary tier agree in B"})
    write_tsv(f"{out_dir}/change_summary.tsv", ["question", "answer", "scope", "evidence"], qrows)
    for q in qrows:
        cmp_rows.append({"quantity": "CHANGE: " + q["question"], "category": "change summary",
                         "scope": q["scope"],
                         "length_tier": ALL_TIERS if "floor" in q["question"] else PRIMARY_TIER,
                         "value_B": "", f"value_{CLEAN}": "", f"difference_{CLEAN}_minus_B": "",
                         "changed": q["answer"], "what_changed": q["evidence"]})
    write_tsv(f"{out_dir}/comparison.tsv", cmp_cols, cmp_rows)

    # ---------- (m) the definitions this run used ---------------------------------------------------------
    vcols2 = ["version_id", "label", "contig_set", "length_tier", "partial_genes", "drops_grades",
              "blank_cleaned", "bins_dropped", "note"]
    vrows = []
    for tier in (PRIMARY_TIER, SHORT_TIER):
        for row in cr.version_rows(tier):
            if row["version_id"] not in versions:
                continue
            note = row["note"] + ("; " if row["note"] else "") + (
                "bin rule applied (v5): its bins' contigs are removed at the contig level too"
                if row["version_id"] == CLEAN else "")
            vrows.append(dict(row, bins_dropped=j(rule_dropped_bins) if row["version_id"] == CLEAN else "",
                              note=note))
    write_tsv(f"{out_dir}/versions.tsv", vcols2, vrows)

    print("bins dropped by the bin rule:", j(rule_dropped_bins) or "none")
    for q in qrows:
        print(f"{q['question']} {q['answer'].upper()} - {q['evidence'][:400]}")


if __name__ == "__main__":
    main()
