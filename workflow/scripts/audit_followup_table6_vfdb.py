"""The VFDB row of Table 6, rebuilt on the final contig set.

Audit follow-up job 5. `docs/audit_followup/job1_final_tables.md` (d2e294f) lists "the VFDB row of Table 6 (only on
the earlier contig set)" as not rebuilt: `supplement/Table6_virulence_lens_final.tsv` carries the literal
`not rebuilt at the final rules` in its `vfdb_hits` column. This script rebuilds it.

Nothing is re-searched and nothing is re-binned. Every hit is read from the existing Stage 3f
`blastn_vfdb/hits.tsv.gz` tables exactly as Stage 3f left them, and the contig set comes from the shared contig
rules v5 (634b9b6), as in `virulence_b_clean_density.py` (e38d766). Only the contig set changes.

The counting rule is the one `virulence_b_clean_density.py` applies to the per-database columns, reproduced here
from its own helpers (`virulence_source_species.source`, `virulence_lens_common.gene_name` / `species_lens`):

- one hit per (contig, reference accession) - the first in the file wins, as in the original;
- the blastn route cut-offs: >= 90 % identity over >= 80 % of the reference;
- the reference species must have a lens in the species-to-lens table; `not_bacterial` species are dropped;
- the reference must be at least `min_reference_length["vfdb"]` bp long (the `long_ref` cut, 450 bp);
- `vfdb_hits` is the sum over the lens labels, `vfdb_genes` the distinct `gene_name(title)` of the same hits.

Versions and tiers are the published ones: `B` (set B unfiltered) and `B_clean_density` (B without the contigs
graded `strong_by_density` and without every contig of a bin the v5 bin rule drops), in the `primary` (>= 1.5 kb),
`short` (500-1,499 bp) and `all_tiers` scopes. **The final rules are `primary` / `B_clean_density`**; the printed
row is `all_tiers` / `B`, which is every contig the published tables used.

Regression check (fatal): every version / tier / host-group cell must equal the corresponding `vfdb_*` column of
`docs/virulence_b_clean_density/lens_by_host_group.tsv` @ e38d766, and the `all_tiers` / `B` hits and genes must
equal the printed Table 6 VFDB row. The script refuses to overwrite any existing file.

The public bat run (`results/public_bats`) is neither read nor written.

usage: audit_followup_table6_vfdb.py @<settings json> <repo root>

The settings json is the one `virulence_b_clean_density.py` used (the v5 `contig_rules` block with absolute paths,
`results`, `assembly_dir`, `sample_sheet`, `lens_runs`, `species_lens`, `min_reference_length`).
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
from virulence_source_species import source  # noqa: E402
from virulence_lens_common import DB_LABELS, gene_name, species_lens  # noqa: E402

csv.field_size_limit(10**9)

ALL_TIERS = "all_tiers"
CLEAN = VERSION_B_CLEAN_DENSITY
VERSIONS = ["B", CLEAN]
HOSTS = [("mallard", "Mallard"),
         ("nathusius_bat", "Nathusius' bat"),
         ("blackbird", "Blackbird"),
         ("wood_pigeon", "Wood pigeon")]
ALL_ANIMALS = "All animals"
N_ANIMALS, N_ALL_BINS = 60, 538
BLASTN_MIN_IDENTITY, BLASTN_MIN_COVERAGE = 90.0, 80.0
DB = "vfdb"
TIER_LABEL = {PRIMARY_TIER: "primary (>= 1.5 kb)",
              SHORT_TIER: "short (500-1,499 bp, partial genes, not blank-cleaned)",
              ALL_TIERS: "all tiers (>= 500 bp, the published scope)"}
# The printed Table 6 VFDB row (docs/manuscript_assembly/manuscript_full_v1.md, Results 5): hits (distinct genes).
PRINTED = {"Mallard": (148, 124), "Nathusius' bat": (560, 252),
           "Blackbird": (261, 150), "Wood pigeon": (108, 75)}


def rd(path):
    return csv.DictReader(open(path, newline=""), delimiter="\t")


def write_new_tsv(path, cols, rows):
    """Write one table, refusing to overwrite an existing file."""
    if os.path.exists(path):
        sys.exit(f"refusing to overwrite {path}")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def main():
    args = [a for a in sys.argv[1:]]
    settings = [a[1:] for a in args if a.startswith("@")]
    rest = [a for a in args if not a.startswith("@")]
    if len(settings) != 1 or len(rest) != 1:
        sys.exit("usage: audit_followup_table6_vfdb.py @<settings json> <repo root>")
    S = json.load(open(settings[0]))
    root = rest[0].rstrip("/")

    cr = ContigRules.from_block(S["contig_rules"])
    if CLEAN not in cr.bin_rule_versions():
        sys.exit("contig_rules does not apply the bin rule to B_clean_density; this needs the v5 block")
    versions, tiers = VERSIONS, [PRIMARY_TIER, SHORT_TIER, ALL_TIERS]
    res = S["results"].rstrip("/")
    vr = f"{res}/stage3f_virulence"
    if "public_bats" in res:
        sys.exit("refusing to read the public bat run")

    # ---------- animals and host groups ---------------------------------------------------------------
    batch_of, sample_id = {}, {}
    for r in rd(S["sample_sheet"]):
        run = r["run_accession"]
        sample_id[run] = r["sample_id"]
        if r["group"] == "control" or r["sample_id"].startswith("Blank"):
            continue
        batch_of[run] = r["batch"]
    if len(batch_of) != N_ANIMALS:
        sys.exit(f"expected {N_ANIMALS} animals in the sample sheet, found {len(batch_of)}")
    label_of = dict(HOSTS)
    unknown = sorted({b for b in batch_of.values() if b not in label_of})
    if unknown:
        sys.exit(f"sample sheet batches with no host group: {unknown}")
    runs_of = {lab: {r for r, b in batch_of.items() if label_of[b] == lab} for _k, lab in HOSTS}
    runs_of[ALL_ANIMALS] = set(batch_of)
    all_runs = [l.strip() for l in open(S["lens_runs"]) if l.strip()]   # 60 animals + the 2 blanks

    # ---------- bin membership for the v5 bin rule (all 538 refined bins) ------------------------------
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

    # ---------- the VFDB hits, exactly as the lens tables count them ----------------------------------
    sp_lens = species_lens(S["species_lens"])
    min_ref_len = int(S["min_reference_length"][DB])
    hits = defaultdict(Counter)     # (run, contig) -> lens -> hits
    names = defaultdict(set)        # (run, contig) -> distinct gene names
    missing_species, skipped = Counter(), 0
    for run in all_runs:
        path = f"{vr}/runs/{run}/blastn_{DB}/hits.tsv.gz"
        if not os.path.exists(path):
            skipped += 1
            continue
        seen = set()
        with gzip.open(path, "rt") as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                try:
                    ident, aln, slen = float(f[2]), int(f[3]), int(f[5])
                except ValueError:
                    continue
                if not slen:
                    continue
                contig, cov = f[0], 100.0 * aln / slen
                title = f[12] if len(f) > 12 else f[1]
                if not (ident >= BLASTN_MIN_IDENTITY and cov >= BLASTN_MIN_COVERAGE):
                    continue
                ref = f[1].split()[0]
                if (contig, ref) in seen:
                    continue
                seen.add((contig, ref))
                _genus, species, _basis = source(DB, title)
                lens = sp_lens.get(species.lower())
                if lens is None:
                    missing_species[species or title] += 1
                    continue
                if lens == "not_bacterial" or slen < min_ref_len:
                    continue
                hits[(run, contig)][lens] += 1
                names[(run, contig)].add(gene_name(title))
    if missing_species:
        sys.exit("VFDB species with no lens: "
                 + ", ".join(f"{s} ({n})" for s, n in sorted(missing_species.items())))
    if skipped:
        print(f"missing blastn_{DB} tables: {skipped}")

    # ---------- the contig set --------------------------------------------------------------------
    contig_bp, contig_dom = {}, {}
    for run in all_runs:
        for contig, (dom, _group, _name, _taxid, bp) in contig_domains(S["assembly_dir"].rstrip("/"), run).items():
            if (run, contig) in hits:
                contig_bp[(run, contig)] = bp
                contig_dom[(run, contig)] = dom
    missing = [k for k in hits if k not in contig_bp]
    if missing:
        sys.exit(f"{len(missing)} hit contigs have no assembly length, e.g. {sorted(missing)[:3]}")

    def keeps(version, tier, run, contig):
        bp, dom = contig_bp[(run, contig)], contig_dom[(run, contig)]
        t = cr.length_tier(bp) if tier == ALL_TIERS else tier
        if t is None or (tier != ALL_TIERS and t != tier):
            return False
        return cr.keep_contig_in_version(version, run, contig, dom, bp, any_bin_of.get((run, contig), ""), t)

    def totals(version, tier, run_set):
        c, g = Counter(), set()
        for (run, contig), per_lens in hits.items():
            if run in run_set and keeps(version, tier, run, contig):
                c.update(per_lens)
                g |= names[(run, contig)]
        return c, g

    # ---------- the table ----------------------------------------------------------------------------
    cols = ["length_tier", "length_tier_label", "version", "host_group", "animals_n",
            "vfdb_hits", "vfdb_genes"] + [f"vfdb_{l}_hits" for l in DB_LABELS]
    rows = []
    cell = {}
    for tier in tiers:
        for v in versions:
            for lab in [l for _k, l in HOSTS] + [ALL_ANIMALS]:
                c, g = totals(v, tier, runs_of[lab])
                n_hits = sum(c[l] for l in DB_LABELS)
                cell[(tier, v, lab)] = (n_hits, len(g))
                row = {"length_tier": tier, "length_tier_label": TIER_LABEL[tier], "version": v,
                       "host_group": lab, "animals_n": len(runs_of[lab]),
                       "vfdb_hits": n_hits, "vfdb_genes": len(g)}
                for l in DB_LABELS:
                    row[f"vfdb_{l}_hits"] = c[l]
                rows.append(row)

    # ---------- regression checks --------------------------------------------------------------------
    pub = {}
    for r in rd(f"{root}/docs/virulence_b_clean_density/lens_by_host_group.tsv"):
        pub[(r["length_tier"], r["host_group"])] = r
    problems = []
    for (tier, v, lab), (n_hits, n_genes) in cell.items():
        p = pub.get((tier, lab))
        if not p:
            problems.append(f"no e38d766 row for {tier} {lab}")
            continue
        if str(n_hits) != p[f"vfdb_hits_{v}"]:
            problems.append(f"{tier} {v} {lab}: hits {n_hits} vs e38d766 {p[f'vfdb_hits_{v}']}")
        if str(n_genes) != p[f"vfdb_genes_{v}"]:
            problems.append(f"{tier} {v} {lab}: genes {n_genes} vs e38d766 {p[f'vfdb_genes_{v}']}")
    for lab, (h, g) in PRINTED.items():
        got = cell[(ALL_TIERS, "B", lab)]
        if got != (h, g):
            problems.append(f"printed row {lab}: {got} vs printed {(h, g)}")
    if problems:
        sys.exit("regression check failed:\n  " + "\n  ".join(problems))
    print(f"regression check passed ({len(cell)} cells against e38d766, "
          f"{len(PRINTED)} against the printed row)")

    # ---------- the deliverable: the VFDB row, old beside new ----------------------------------------
    srows = []
    for lab in [l for _k, l in HOSTS] + [ALL_ANIMALS]:
        old_h, old_g = cell[(ALL_TIERS, "B", lab)]
        new_h, new_g = cell[(PRIMARY_TIER, CLEAN, lab)]
        sh, sg = cell[(SHORT_TIER, "B", lab)]
        pb_h, pb_g = cell[(PRIMARY_TIER, "B", lab)]
        srows.append({
            "host_group": lab,
            "animals_n": len(runs_of[lab]),
            "vfdb_hits_printed_all_tiers_B": old_h,
            "vfdb_genes_printed_all_tiers_B": old_g,
            "vfdb_printed_cell": f"{old_h} ({old_g})",
            "vfdb_hits_final": new_h,
            "vfdb_genes_final": new_g,
            "vfdb_final_cell": f"{new_h} ({new_g})",
            "hits_delta": new_h - old_h,
            "genes_delta": new_g - old_g,
            "changed": "yes" if (new_h, new_g) != (old_h, old_g) else "no",
            "hits_lost_to_short_tier": old_h - pb_h,
            "hits_lost_to_blank_cleaning": pb_h - new_h,
            "genes_primary_B": pb_g,
            "vfdb_hits_short_tier_B": sh,
            "vfdb_genes_short_tier_B": sg,
            "why": ("the printed cell pooled the short tier (500-1,499 bp); "
                    + (f"{old_h - pb_h} hits are short-tier"
                       if old_h != pb_h else "no short-tier hits")
                    + (f" and {pb_h - new_h} more leave with the blank-density cleaning"
                       if pb_h != new_h else "; blank-density cleaning removes none")),
        })
    scols = list(srows[0].keys())

    write_new_tsv(f"{root}/supplement/Table6_vfdb_row_final.tsv", scols, srows)
    write_new_tsv(f"{root}/docs/audit_followup/table6_vfdb_all_versions.tsv", cols, rows)
    return srows


if __name__ == "__main__":
    main()
