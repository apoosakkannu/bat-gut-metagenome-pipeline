"""Virulence genes per refined bin and the E. coli pathotype call of a CSC set (patch 8).

Patch 7 writes `virulence_merged_bins.tsv`, one row per refined bin with a virulence call from any of the five
sources, but only the counts and the database names: the gene names stay on the contig rows. This script rolls the
gene names up to the bin, so the bin -> gene join no longer has to be made by hand from the bin FASTA files, and
then makes the E. coli pathotype call on top of that roll-up.

Nothing is re-screened and no sample job is read: the only inputs are patch 7's `virulence_merged_contigs.tsv`, the
marker list (config/csc/post/pathotype_markers.tsv) and the set's S4 bin table. Patch 7's own outputs are not
changed.

The call (decision of 11 December)

  Scope      only bins GTDB-Tk places in Escherichia, including the Shigella species names that GTDB r220 keeps
             inside the genus (Escherichia boydii, flexneri, sonnei, dysenteriae). Markers in any other bin are
             written to the gene tables with `escherichia = no` and get no call, so they stay visible.
  stx        STEC when stx1 or stx2 is present; EHEC when eae is present as well.
  eae        typical EPEC with bfpA, atypical EPEC without it, and neither when stx is present (that bin is EHEC).
  elt / est  ETEC.
  EAEC       aggR, or at least `eaec_accessory_min` (default 2) of aap, aaiC and aatA. aatA alone is not a call:
             an unrelated avian adhesin carries the same symbol, and in this set aatA occurs in 19 vampire bats of
             a single study. The marker columns are written either way, so a lower threshold can be read off the
             table without re-running anything.
  ipaH       EIEC / Shigella.
  ExPEC      at least two distinct systems of pap, sfa/foc/afa/dra, the aerobactin locus (iucA-iucD and iutA
             together), ibeA and hlyA/cnf1. The systems come from the `system` column of the marker list, so the
             aerobactin receptor and its biosynthesis genes count once.

A bin can carry more than one call; `pathotypes` holds them all, semicolon separated, and `pathotype_n` their
number. PHI-base never sets a marker: its hits are protein identifiers with no gene symbol.

usage: pathotype.py <merged contigs tsv> <markers tsv> <S4 bins tsv> <settings json> <out dir>
  virulence_bin_genes.tsv       one row per (bin, gene): the sources that called it and its contigs
  virulence_bin_gene_summary.tsv  one row per bin: every virulence gene of the bin, and its marker genes
  pathotype_bins.tsv            one row per Escherichia bin: the marker columns, the systems and the calls
  pathotype_markers_other_bins.tsv  marker genes found in bins outside Escherichia, with no call
  pathotype_samples.tsv         one row per sample: its Escherichia bins and the bins called per pathotype

Standard library only; runs on Python 3.9.
"""
import csv
import json
import os
import re
import sys
from collections import defaultdict

csv.field_size_limit(10 ** 9)

# GTDB r220 keeps the four Shigella species inside Escherichia, so the genus alone is the scope test; the species
# names are listed only so the table can say which of them a bin is.
SHIGELLA_IN_ESCHERICHIA = ("Escherichia boydii", "Escherichia flexneri", "Escherichia sonnei",
                           "Escherichia dysenteriae")
SUFFIX = re.compile(r"_[A-Z]+$")
DEFAULTS = {"genus": "Escherichia", "eaec_accessory_min": 2, "expec_systems_min": 2}


def rd(path):
    with open(path, newline="") as h:
        return [r for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t")]


def write(path, cols, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def j(xs):
    return ";".join(sorted(xs, key=str.lower))


def norm(name):
    """GTDB name without its alphabet suffixes (`Escherichia_C coli` -> `Escherichia coli`)."""
    return " ".join(SUFFIX.sub("", p) for p in (name or "").replace("s__", "").replace("g__", "").split() if p)


def load_markers(path):
    """[(marker, system, role, compiled pattern)] of the marker list, in file order."""
    out = []
    for r in rd(path):
        if not r.get("marker"):
            continue
        out.append((r["marker"], r["system"], r["role"], re.compile(r["match"], re.IGNORECASE)))
    if not out:
        sys.exit(f"no markers in {path}")
    return out


def markers_of(gene, markers):
    """{(marker, system, role)} the gene symbol matches; a gene may match more than one row."""
    return {(m, s, role) for m, s, role, pat in markers if pat.fullmatch(gene)}


BIN_GENE_COLS = ["bin_id", "run_accession", "sample_id", "host_group", "bin", "gene", "sources", "databases",
                 "contigs", "contigs_bacteria_only", "marker", "marker_system", "marker_role"]
BIN_SUMMARY_COLS = ["bin_id", "run_accession", "sample_id", "host_group", "bin", "escherichia", "gtdb_genus",
                    "gtdb_species", "genes", "gene_names", "marker_genes", "marker_systems"]
SAMPLE_COLS = ["run_accession", "sample_id", "host_group", "bins_with_virulence_genes", "escherichia_bins",
               "escherichia_bins_with_a_call", "pathotypes"]
PATHOTYPES = ["STEC", "EHEC", "typical EPEC", "atypical EPEC", "ETEC", "EAEC", "EIEC/Shigella", "ExPEC"]


def gene_rows(contigs):
    """(bin -> gene -> record) from patch 7's merged contig table. A contig with no bin is skipped here: the bin
    roll-up is what this patch adds, and the contig rows are already in patch 7's table.

    `databases` is the set of databases that called the contig the gene sits on, not a per-gene attribution: patch 7
    writes the gene list and the database list of a contig side by side and a contig can carry several genes."""
    per_bin = defaultdict(lambda: defaultdict(lambda: {"sources": set(), "databases": set(), "contigs": set(),
                                                       "contigs_bacteria_only": set()}))
    for r in contigs:
        if not r.get("bin"):
            continue
        key = (r["run_accession"], r["bin"])
        for field, source in (("main_genes", "main"), ("virulencefinder_genes", "virulencefinder")):
            for gene in (g for g in (r.get(field) or "").split(";") if g):
                rec = per_bin[key][gene]
                rec["sources"].add(source)
                rec["databases"] |= {d for d in (r.get("main_databases" if source == "main"
                                                      else "virulencefinder_databases") or "").split(";") if d}
                rec["contigs"].add(r["contig"])
                if r.get("bacteria_only") == "1":
                    rec["contigs_bacteria_only"].add(r["contig"])
    return per_bin


def main(contigs_path, markers_path, s4_path, settings_json, out):
    cfg = {**DEFAULTS, **(json.loads(settings_json) if settings_json not in ("", "-", "{}") else {})}
    markers = load_markers(markers_path)
    contigs = rd(contigs_path)
    s4 = {r["bin_id"]: r for r in rd(s4_path)}
    per_bin = gene_rows(contigs)

    # One row per (bin, gene), and the per-bin summary.
    gene_table, summary, marker_hits = [], [], defaultdict(lambda: defaultdict(set))
    other_bins = []
    for (run, b), genes in sorted(per_bin.items()):
        bin_id = f"{run}__{b}"
        meta = s4.get(bin_id, {})
        escherichia = norm(meta.get("gtdb_genus", "")) == cfg["genus"]
        base = {"bin_id": bin_id, "run_accession": run, "sample_id": meta.get("sample_id", ""),
                "host_group": meta.get("host_group", ""), "bin": b}
        bin_markers = set()
        for gene, rec in sorted(genes.items(), key=lambda x: x[0].lower()):
            hit = markers_of(gene, markers)
            bin_markers |= hit
            row = {**base, "gene": gene, "sources": j(rec["sources"]), "databases": j(rec["databases"]),
                   "contigs": len(rec["contigs"]), "contigs_bacteria_only": len(rec["contigs_bacteria_only"]),
                   "marker": j({m for m, _s, _r in hit}), "marker_system": j({s for _m, s, _r in hit}),
                   "marker_role": j({r for _m, _s, r in hit})}
            gene_table.append(row)
            if hit and not escherichia:
                other_bins.append({**row, "gtdb_genus": meta.get("gtdb_genus", ""),
                                   "gtdb_species": meta.get("gtdb_species", "")})
        summary.append({**base, "escherichia": "yes" if escherichia else "no",
                        "gtdb_genus": meta.get("gtdb_genus", ""), "gtdb_species": meta.get("gtdb_species", ""),
                        "genes": len(genes), "gene_names": j(genes),
                        "marker_genes": j({m for m, _s, _r in bin_markers}),
                        "marker_systems": j({s for _m, s, _r in bin_markers})})
        if escherichia:
            for m, s, _role in bin_markers:
                marker_hits[bin_id][m].add(s)

    # The call, per Escherichia bin. Every Escherichia bin of S4 is a row, marker or not, so the table is the
    # denominator of the call as well as its numerator.
    marker_names = list(dict.fromkeys(m for m, _s, _r, _p in markers))
    # The ExPEC systems are the systems of the markers whose role is `expec`, so the rule follows the marker list.
    expec_systems = {m: s for m, s, role, _p in markers if role == "expec"}
    call_rows, per_sample = [], defaultdict(lambda: {"escherichia_bins": set(), "called": set(),
                                                     "pathotypes": set(), "with_genes": set()})
    for bin_id, meta in sorted(s4.items()):
        if norm(meta.get("gtdb_genus", "")) != cfg["genus"]:
            continue
        if meta.get("analysis_set") != "yes" or meta.get("bacterial") != "yes":
            continue
        run = meta["run_accession"]
        present = set(marker_hits.get(bin_id, {}))
        has = lambda *ms: any(m in present for m in ms)  # noqa: E731
        systems = {expec_systems[m] for m in present if m in expec_systems}
        eaec_accessory = sum(1 for m in ("aap", "aaiC", "aatA") if m in present)
        stx, eae = has("stx1", "stx2"), has("eae")
        calls = []
        if stx:
            calls.append("STEC")
            if eae:
                calls.append("EHEC")
        elif eae:
            calls.append("typical EPEC" if has("bfpA") else "atypical EPEC")
        if has("elt", "est"):
            calls.append("ETEC")
        if has("aggR") or eaec_accessory >= int(cfg["eaec_accessory_min"]):
            calls.append("EAEC")
        if has("ipaH"):
            calls.append("EIEC/Shigella")
        if len(systems) >= int(cfg["expec_systems_min"]):
            calls.append("ExPEC")
        species = norm(meta.get("gtdb_species", ""))
        row = {"bin_id": bin_id, "run_accession": run, "sample_id": meta.get("sample_id", ""),
               "host": meta.get("host", ""), "host_group": meta.get("host_group", ""),
               "quality": meta.get("quality", ""), "gtdb_species": meta.get("gtdb_species", ""),
               "shigella_name": "yes" if species in SHIGELLA_IN_ESCHERICHIA else "no",
               "checkm2_completeness": meta.get("checkm2_completeness", ""),
               "checkm2_contamination": meta.get("checkm2_contamination", ""),
               **{f"marker_{m}": int(m in present) for m in marker_names},
               "expec_systems": len(systems), "expec_system_names": j(systems),
               "eaec_accessory_markers": eaec_accessory,
               "pathotypes": ";".join(calls), "pathotype_n": len(calls)}
        call_rows.append(row)
        acc = per_sample[run]
        acc["escherichia_bins"].add(bin_id)
        acc["pathotypes"] |= set(calls)
        if calls:
            acc["called"].add(bin_id)
    for (run, b) in per_bin:
        per_sample[run]["with_genes"].add(f"{run}__{b}")

    sample_rows = []
    for run, acc in sorted(per_sample.items()):
        meta = next((s4[b] for b in sorted(acc["escherichia_bins"] | acc["with_genes"]) if b in s4), {})
        sample_rows.append({"run_accession": run, "sample_id": meta.get("sample_id", ""),
                            "host_group": meta.get("host_group", ""),
                            "bins_with_virulence_genes": len(acc["with_genes"]),
                            "escherichia_bins": len(acc["escherichia_bins"]),
                            "escherichia_bins_with_a_call": len(acc["called"]),
                            "pathotypes": j(acc["pathotypes"])})

    call_cols = (["bin_id", "run_accession", "sample_id", "host", "host_group", "quality", "gtdb_species",
                  "shigella_name", "checkm2_completeness", "checkm2_contamination"]
                 + [f"marker_{m}" for m in marker_names]
                 + ["expec_systems", "expec_system_names", "eaec_accessory_markers", "pathotypes", "pathotype_n"])
    write(f"{out}/virulence_bin_genes.tsv", BIN_GENE_COLS, gene_table)
    write(f"{out}/virulence_bin_gene_summary.tsv", BIN_SUMMARY_COLS, summary)
    write(f"{out}/pathotype_bins.tsv", call_cols, call_rows)
    write(f"{out}/pathotype_markers_other_bins.tsv",
          BIN_GENE_COLS + ["gtdb_genus", "gtdb_species"], other_bins)
    write(f"{out}/pathotype_samples.tsv", SAMPLE_COLS, sample_rows)
    counted = defaultdict(int)
    for r in call_rows:
        for c in r["pathotypes"].split(";"):
            if c:
                counted[c] += 1
    print(f"{len(per_bin)} bins with a virulence gene, {len(gene_table)} (bin, gene) rows; "
          f"{len(call_rows)} {cfg['genus']} bins in the analysis set, "
          f"{sum(1 for r in call_rows if r['pathotype_n'])} with a call "
          + ", ".join(f"{k} {counted[k]}" for k in PATHOTYPES if counted[k])
          + f"; {len(other_bins)} marker rows in bins outside {cfg['genus']} -> {out}")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:6])
