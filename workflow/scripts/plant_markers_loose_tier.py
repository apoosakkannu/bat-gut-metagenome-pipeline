"""The plant-pathogen marker panel at the published loose-cover 40 % tier, with its per-bin detail.

The committed tier table (`docs/plant_markers_b_clean_density/tier_summary.tsv`) carries three acceptance
tiers, all of them at the contig-rules covers: `primary` 80/80/80, `sens60` 60/80/80 and `sens40` 40/80/80.
The text quotes a fourth, looser one. Its threshold IS recoverable: the published plant-pathogen run of
commit `a429c2e` accepted a hit at **40 % identity with both covers at 50 %**, and
`docs/plant_markers_b_clean_density/regression_checks.tsv` already replays exactly that and reproduces the
713 marker genes of 52 markers the text quotes. This script writes that tier out in full - the contigs, the
animals and the bins the committed regression check never counted - and adds the per-bin, per-marker
identities, which no committed table holds at any tier.

Nothing is re-searched. Every hit is read from the DIAMOND hit table the a429c2e run already wrote
(`results/plant_pathogen_markers/hits.tsv.gz`), with the gene -> contig table of the same run. The acceptance
rule, the decoy rule and the panel are the code and the config of that run, reached through
`plant_markers_b_clean_density.py` (the B / B-clean-density rebuild), so no threshold and no marker list is
restated here. Only the cover threshold changes.

Two versions, as everywhere else: `B` (contig set B, unfiltered) and `B_clean_density` (B under the shared
contig rules v5). Public-bat genes are read only and are reported in their own cohort column; nothing under
`results/public_bats` is written.

usage: plant_markers_loose_tier.py @<settings json> <out dir> [<docs dir>]
"""
import collections
import csv
import importlib.util
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contig_rules_common import ContigRules, PRIMARY_TIER, VERSION_B, VERSION_B_CLEAN_DENSITY  # noqa: E402

csv.field_size_limit(10 ** 9)
SEP = "__"
TIER_ID = "sens40_loose"
TIER_LABEL = "sens40 at the published loose cover (40 % identity, both covers 50 %)"


def load_sibling(name):
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location(name, os.path.join(here, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PM = load_sibling("plant_markers_b_clean_density")


def wr(path, cols, rows, docs_dir):
    for target in [path] + ([os.path.join(docs_dir, os.path.basename(path))] if docs_dir else []):
        os.makedirs(os.path.dirname(target) or ".", exist_ok=True)
        with open(target, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="raise")
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)", file=sys.stderr)


def sample_names(path):
    """run accession -> sample_id, so a bin can be read without the accession table beside it."""
    out = {}
    if path and os.path.exists(path):
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("run_accession") and r.get("sample_id"):
                    out[r["run_accession"]] = r["sample_id"]
    return out


def main(cfg, out_dir, docs_dir):
    panel = PM.pathogen_panel(cfg["ppm_panel"])
    names = sample_names(cfg.get("samples"))
    pub = cfg["ppm_published"]
    cr = ContigRules.from_block(cfg["contig_rules"])

    # The published acceptance, replayed on the unchanged hit file by the a429c2e decoy rule.
    kept, to_decoy, rejected = PM.best_markers(
        cfg["ppm_hits"], panel, float(cfg["max_evalue"]),
        float(pub["min_identity"]), float(pub["min_query_cover"]), float(pub["min_subject_cover"]))
    genes = PM.pathogen_genes({"ppm_genes": cfg["ppm_genes"],
                               "ppm_public_genes_dir": cfg["ppm_public_genes_dir"]}, set(kept))

    # Bin membership over all refined bins, and the 509/508 analysis set as a flag, never a pre-filter.
    allbins, contig_bin, analysis = PM.bin_membership(cfg)

    rows = []
    for query, call in kept.items():
        g = genes.get(query)
        if not g:
            continue
        cohort, unit, contig, bp, domain = g
        marker, accession, pident, qcov, scov, evalue, bits = call
        family_id, family, specific, _decoy = panel[marker]
        run = unit
        bin_name = contig_bin.get((run, contig), "")
        bin_id = f"{run}{SEP}{bin_name}" if bin_name else ""
        keep = {}
        for version in (VERSION_B, VERSION_B_CLEAN_DENSITY):
            if cohort == "public_bats":
                # Contig rules definition 7: public bats are set B, unfiltered, in every version.
                keep[version] = ContigRules.in_set_b(domain) and bp >= cfg["primary_min_bp"]
            else:
                keep[version] = cr.keep_contig(version, run, contig, domain, bp, PRIMARY_TIER)
        rows.append(dict(
            cohort=cohort, unit=unit, run_accession=run, contig=contig, contig_bp=bp, domain=domain,
            query=query, marker=marker, family_id=family_id, family=family,
            specific="yes" if specific else "no", reference_accession=accession,
            identity=f"{pident:.1f}", query_cover=f"{qcov:.1f}", subject_cover=f"{scov:.1f}",
            evalue=f"{evalue:.3g}", bitscore=f"{bits:.1f}",
            bin=bin_name, bin_id=bin_id,
            in_analysis_bins="yes" if (run, bin_name) in analysis else "no",
            in_B="yes" if keep[VERSION_B] else "no",
            in_B_clean_density="yes" if keep[VERSION_B_CLEAN_DENSITY] else "no"))
    rows.sort(key=lambda r: (r["cohort"], r["unit"], r["marker"], r["contig"]))
    wr(f"{out_dir}/loose_tier_genes.tsv",
       ["cohort", "unit", "run_accession", "contig", "contig_bp", "domain", "query", "marker",
        "family_id", "family", "specific", "reference_accession", "identity", "query_cover",
        "subject_cover", "evalue", "bitscore", "bin", "bin_id", "in_analysis_bins", "in_B",
        "in_B_clean_density"], rows, docs_dir)

    # The tier row, in the layout of the committed tier_summary.tsv, for the animal cohort.
    summary = []
    for version, col in [(VERSION_B, "in_B"), (VERSION_B_CLEAN_DENSITY, "in_B_clean_density")]:
        sub = [r for r in rows if r["cohort"] == "animals" and r[col] == "yes"]
        bins = {r["bin_id"] for r in sub if r["bin_id"]}
        summary.append(dict(
            panel="plant_pathogen", version=version, version_label=cr.version_label(version),
            length_tier=PRIMARY_TIER, panel_tier=TIER_ID, panel_tier_label=TIER_LABEL,
            min_identity=pub["min_identity"], min_query_cover=pub["min_query_cover"],
            min_subject_cover=pub["min_subject_cover"],
            genes=len(sub), markers=len({r["marker"] for r in sub}),
            specific_markers=len({r["marker"] for r in sub if r["specific"] == "yes"}),
            panel_markers=len(panel),
            contigs=len({(r["run_accession"], r["contig"]) for r in sub}),
            bins=len(bins),
            analysis_bins=len({r["bin_id"] for r in sub if r["in_analysis_bins"] == "yes"}),
            animals=len({r["unit"] for r in sub}),
            hits_rejected_by_thresholds=rejected,
            genes_lost_to_a_decoy=sum(to_decoy.values()),
            note=("the acceptance of the published a429c2e run; the committed sens40 tier is the same "
                  "identity floor at the contig-rules 80 % covers")))
    wr(f"{out_dir}/loose_tier_summary.tsv",
       ["panel", "version", "version_label", "length_tier", "panel_tier", "panel_tier_label",
        "min_identity", "min_query_cover", "min_subject_cover", "genes", "markers", "specific_markers",
        "panel_markers", "contigs", "bins", "analysis_bins", "animals", "hits_rejected_by_thresholds",
        "genes_lost_to_a_decoy", "note"], summary, docs_dir)

    # The per-bin, per-marker identities: the detail no committed table holds at any tier.
    by = collections.defaultdict(list)
    for r in rows:
        if r["bin_id"]:
            by[(r["cohort"], r["unit"], r["bin_id"], r["marker"])].append(r)
    detail = []
    for (cohort, unit, bin_id, marker), rs in sorted(by.items()):
        ident = sorted(float(r["identity"]) for r in rs)
        detail.append(dict(
            cohort=cohort, unit=unit, sample_id=names.get(unit, unit), bin_id=bin_id,
            bin=rs[0]["bin"], marker=marker,
            family_id=rs[0]["family_id"], family=rs[0]["family"], specific=rs[0]["specific"],
            genes=len(rs), contigs=len({r["contig"] for r in rs}),
            identity_min=f"{ident[0]:.1f}", identity_max=f"{ident[-1]:.1f}",
            identity_values=";".join(f"{v:.1f}" for v in ident),
            reference_accessions=";".join(sorted({r["reference_accession"] for r in rs})),
            in_analysis_bins=rs[0]["in_analysis_bins"],
            genes_in_B=sum(1 for r in rs if r["in_B"] == "yes"),
            genes_in_B_clean_density=sum(1 for r in rs if r["in_B_clean_density"] == "yes")))
    wr(f"{out_dir}/loose_tier_by_bin_marker.tsv",
       ["cohort", "unit", "sample_id", "bin_id", "bin", "marker", "family_id", "family", "specific", "genes",
        "contigs", "identity_min", "identity_max", "identity_values", "reference_accessions",
        "in_analysis_bins", "genes_in_B", "genes_in_B_clean_density"], detail, docs_dir)

    # Per marker, over the animal cohort, in each version.
    per_marker = []
    for version, col in [(VERSION_B, "in_B"), (VERSION_B_CLEAN_DENSITY, "in_B_clean_density")]:
        sub = [r for r in rows if r["cohort"] == "animals" and r[col] == "yes"]
        for marker in sorted({r["marker"] for r in sub}):
            rs = [r for r in sub if r["marker"] == marker]
            ident = sorted(float(r["identity"]) for r in rs)
            per_marker.append(dict(
                version=version, marker=marker, family_id=rs[0]["family_id"], family=rs[0]["family"],
                specific=rs[0]["specific"], genes=len(rs),
                contigs=len({(r["run_accession"], r["contig"]) for r in rs}),
                animals=len({r["unit"] for r in rs}),
                bins=len({r["bin_id"] for r in rs if r["bin_id"]}),
                identity_min=f"{ident[0]:.1f}", identity_max=f"{ident[-1]:.1f}"))
    wr(f"{out_dir}/loose_tier_by_marker.tsv",
       ["version", "marker", "family_id", "family", "specific", "genes", "contigs", "animals", "bins",
        "identity_min", "identity_max"], per_marker, docs_dir)

    # The decoy rule, counted out: a gene whose best hit is a decoy is not a marker gene however well it
    # also hits a marker. `candidate` is every gene the thresholds accept before the decoy rule.
    rank = {mk: i for i, mk in enumerate(panel)}
    decoys = {mk for mk, v in panel.items() if v[3]}
    best, best_marker = {}, {}
    with (__import__("gzip").open(cfg["ppm_hits"], "rt", newline="")
          if cfg["ppm_hits"].endswith(".gz") else open(cfg["ppm_hits"], newline="")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            evalue, pident = float(r["evalue"]), float(r["pident"])
            qcov, scov = float(r["qcovhsp"]), float(r["scovhsp"])
            if (evalue > float(cfg["max_evalue"]) or pident < float(pub["min_identity"])
                    or qcov < float(pub["min_query_cover"]) or scov < float(pub["min_subject_cover"])):
                continue
            marker = r["sseqid"].split("|", 1)[0]
            key = (evalue, -float(r["bitscore"]), rank[marker])
            q = r["qseqid"]
            if q not in best or key < best[q][0]:
                best[q] = (key, marker)
            if marker not in decoys and (q not in best_marker or key < best_marker[q][0]):
                best_marker[q] = (key, marker)
    lost = collections.Counter()
    for q, (_k, marker) in best.items():
        if marker in decoys and q in best_marker:
            lost[marker] += 1
    loss_rows = [dict(decoy_marker=mk, family_id=panel[mk][0], family=panel[mk][1],
                      genes_removed=n,
                      share_of_removed=f"{n / sum(lost.values()) * 100:.1f}" if lost else "")
                 for mk, n in sorted(lost.items(), key=lambda kv: (-kv[1], kv[0]))]
    loss_rows.append(dict(decoy_marker="TOTAL", family_id="", family="every decoy",
                          genes_removed=sum(lost.values()), share_of_removed="100.0"))
    loss_rows.append(dict(decoy_marker="CANDIDATES", family_id="", family=(
        "genes the thresholds accept before the decoy rule: the marker genes kept plus the genes removed"),
        genes_removed=len(kept) + sum(lost.values()), share_of_removed=""))
    wr(f"{out_dir}/loose_tier_decoy_losses.tsv",
       ["decoy_marker", "family_id", "family", "genes_removed", "share_of_removed"], loss_rows, docs_dir)

    # The panel itself, so its size and its decoy count are a table and not a sentence.
    panel_rows = [dict(marker=mk, family_id=v[0], family=v[1],
                       specific="yes" if v[2] else "no", role="decoy" if v[3] else "marker",
                       reference_proteins=sum(1 for ref in cfg["ppm_panel"]["references"]
                                              if ref["marker"] == mk))
                  for mk, v in panel.items()]
    wr(f"{out_dir}/loose_tier_panel.tsv",
       ["marker", "family_id", "family", "specific", "role", "reference_proteins"], panel_rows, docs_dir)

    # The regression check the committed table already carries, repeated here so the tier is anchored.
    checks = []
    b = [r for r in rows if r["cohort"] == "animals" and r["in_B"] == "yes"]
    for name, got, want in [
            ("plant_pathogen B/primary at the published 40/50/50: marker genes", len(b), pub["genes"]),
            ("plant_pathogen B/primary at the published 40/50/50: markers found",
             len({r["marker"] for r in b}), pub["markers"])]:
        checks.append(dict(check=name, got=got, expected=want,
                           result="PASS" if str(got) == str(want) else "FAIL"))
    wr(f"{out_dir}/loose_tier_checks.tsv", ["check", "got", "expected", "result"], checks, docs_dir)
    failed = [c for c in checks if c["result"] == "FAIL"]
    if failed:
        sys.exit("loose tier regression checks FAILED: "
                 + "; ".join(f"{c['check']} got {c['got']} want {c['expected']}" for c in failed))
    print(f"all {len(checks)} regression checks pass", file=sys.stderr)


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or not args[0].startswith("@"):
        sys.exit(__doc__)
    with open(args[0][1:]) as fh:
        settings = json.load(fh)
    main(settings, args[1], args[2] if len(args) > 2 else None)
