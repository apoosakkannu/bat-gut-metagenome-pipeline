"""Patch 30 (request D2): the bin, strain-sharing and virulence results of the second paper rebuilt on the species
of the new screens instead of the 71-taxon list of Table S12a (Anbu, 2026-12-16; docs/csc/post/p30_bin_groups.md).
Patch 34 (2026-12-17) moved the human group to patch 33's combined list, so the paper holds one human-pathogen
classification (docs/csc/post/p34_one_human_group.md).

usage: python3 -I bin_groups_30.py MAP LENS_BY_BIN S4_BINS S12BF S12BH SKANI SAMPLES SETTINGS_JSON OUT_DIR

Three species groups, each read from the tables AS THEY STAND AFTER THE RUN, never from a list in this repository:

  human    S12BF, patch 33's human_pathogens_combined.tsv: the COUNTED species of the combined human-pathogen list
           (established or emerging in `combined_call`). Patch 34 (17 December): the Methods classify human
           pathogens by the combined list, so this group is that list and the Bartlett list alone (S12ao, which
           patch 33 replaced) is read nowhere any more; `call` is the combined call, established or emerging
  animal   S12BH, patch 33's pathogen_calls_animal_plant.tsv, host_group animal, called established or emerging
  plant    the same table, host_group plant, called established or emerging

S12BH is S12at without its human rows: its animal and plant rows are patch 27's byte for byte, so the animal and
plant groups are exactly the ones patch 30 built.

A species is in a group by its NCBI TAXON NUMBER, and a bin belongs to a species through MAP,
patch 29's bin_species_map.tsv. That map is the only place a GTDB-Tk name is carried to an NCBI species, and this
step never does it again: a bin whose map row has no `ncbi_taxid` is counted as unmapped and named in
bins_unmapped.tsv with the map's own reason, so the share of the bin set this patch can speak about is visible.

The bin set is LENS_BY_BIN, the analysed bacterial bins, which is the set the paper analyses and the set the map
covers. S4_BINS lends each bin its size, the denominator of the per-megabase virulence numbers; the first of
`size_bp`, `genome_size`, `total_length`, `length` that the table has is used and the step says which.

Strain sharing: SKANI is the skani table of the bin phylogeny (post/<set>/bin_phylogeny/work/skani.tsv), already
computed - NOTHING IS ALIGNED HERE. The method is the one of Tables S12r-S12t, unchanged: two bins of the same
taxon from different animals whose ANI reaches a threshold (`ani_thresholds`, 99.9 and 99) are joined, the
connected components of that graph are the strain clusters, and a cluster counts when it holds at least two
animals. The ONLY change is what "the same taxon" means: the NCBI species of the map, not the hand-written label
of the 71-taxon list.

Virulence: the per-bin hit columns of LENS_BY_BIN, summed over a species' bins and divided by the megabases of
those bins. The lenses and their column names are patch 11's, taken from `lens_measures`.

Tables (numbered in config/csc/post/paper_numbering_patch30.tsv)
  species_bins.tsv        S12ax  one row per species and group: bins, animals, studies, whether it has bins in at
                                 least two animals, and its strain clusters at each threshold
  strain_clusters.tsv     S12ay  one row per strain cluster: group, species, threshold, animals, bins, studies,
                                 countries, bat species and the best between-study ANI
  strain_pairs.tsv        S12az  the between-study pairs of bins of the same species at the lower threshold
  virulence_by_species.tsv S12ba the virulence hits per species: per lens, in total and per megabase of binned
                                 sequence
  group_summary.tsv              not numbered: the headline counts per group, which is what the text quotes
  bins_unmapped.tsv              not numbered: the analysed bins the map cannot place, with the map's reason

The tables this replaces (S12a, S12q, S12r, S12s, S12t, S12ag, S14k, S14l) are NOT touched and keep their numbers,
so the two can be read side by side.

Standard library only. Reads only; writes into OUT_DIR.
"""
import csv
import importlib.util
import json
import os
import re
import sys

csv.field_size_limit(10 ** 9)

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, f"{name}.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P12 = _load("pathogen_contigs_12")
read, write, fmt = P12.read, P12.write, P12.fmt

BIN_PATH = re.compile(r"/runs/([^/]+)/refined_bins/bin\.(\d+)\.fa")
SIZE_COLS = ["size_bp", "genome_size", "total_length", "length"]
GROUPS = ["human", "animal", "plant"]
DEFAULTS = {"ani_thresholds": [99.9, 99.0],
            "combined_calls": ["established", "emerging"],
            "pathogen_calls": ["established", "emerging"],
            "lens_measures": ["vfdb_hits", "victors_hits", "ecoli_vf_hits",
                              "human_diagnostic_hits", "animal_diagnostic_hits",
                              "bacterial_human_diagnostic_hits", "bacterial_animal_diagnostic_hits"],
            "lens_layer": "_bacteria_only"}


def die(msg):
    sys.exit(f"bin_groups_30: {msg}")


def header(path):
    """The column names of a table, read from its first line that is not a # comment (as read() does)."""
    with open(path, newline="") as h:
        for line in h:
            if not line.startswith("#"):
                return line.rstrip("\r\n").split("\t")
    return []


def need(path, cols, what):
    """Stop when a column this step reads is not in the table: a missing column must never read as empty (patch 29
    read a has_gtdb_species column lens_by_bin.tsv does not have and named no bin at all)."""
    have = header(path)
    miss = [c for c in cols if c not in have]
    if miss:
        die(f"{path} ({what}) has no column {miss}; its columns are {have[:15]}{' ...' if len(have) > 15 else ''}")


# every column the step reads, per input (the lens measures and the size column are checked where they are chosen)
NEED = {"map": ["bin_id", "ncbi_taxid", "ncbi_name", "gtdb_genus", "gtdb_species", "gtdb_only", "reason_unmatched"],
        "lens": ["bin_id", "run_accession"],
        "s4": ["bin_id"],
        "s12bf": ["taxid", "ncbi_name", "combined_call"],
        "s12bh": ["species", "taxid", "host_group", "call"],
        "skani": ["Ref_file", "Query_file", "ANI", "Align_fraction_ref", "Align_fraction_query"],
        "samples": ["sample", "study", "country", "species"]}


def clean(s):
    return " ".join((s or "").replace(" ", " ").split())


def num(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return 0.0


def bin_id_of(path):
    m = BIN_PATH.search(path or "")
    return f"{m.group(1)}__bin.{m.group(2)}" if m else None


# ---- the three groups ------------------------------------------------------------------------------------------------
def groups(s12bf_path, s12bh_path, st):
    """{(group, taxid): {species, call}}, read from the two tables as they stand."""
    out = {}
    rows = read(s12bf_path)
    if rows and "combined_call" not in rows[0]:
        die(f"{s12bf_path} has no column combined_call (is it Table S12bf, the combined human-pathogen list?)")
    for r in rows:
        call, taxid = clean(r.get("combined_call", "")), clean(r.get("taxid", ""))
        if taxid and call in st["combined_calls"]:
            out[("human", taxid)] = {"species": clean(r.get("ncbi_name", "")), "call": call}
    rows = read(s12bh_path)
    if rows and not {"host_group", "call", "taxid"} <= set(rows[0]):
        die(f"{s12bh_path} has no host_group / call / taxid column (is it Table S12bh?)")
    for r in rows:
        hg, call, taxid = clean(r.get("host_group", "")), clean(r.get("call", "")), clean(r.get("taxid", ""))
        if hg in ("animal", "plant") and call in st["pathogen_calls"] and taxid:
            out[(hg, taxid)] = {"species": clean(r.get("species", "")), "call": call}
    if not out:
        die("neither table names a species of any group; nothing to do")
    return out


# ---- the bins --------------------------------------------------------------------------------------------------------
def bins_by_taxid(map_path, lens_path, s4_path, st):
    """(bins kept by bin_id, taxid -> [bin_id], the unmapped rows, the size column used)."""
    analysed = {r["bin_id"]: r for r in read(lens_path)}
    if not analysed:
        die(f"{lens_path} has no bin")
    mapping = {r["bin_id"]: r for r in read(map_path)}
    missing = [b for b in analysed if b not in mapping]
    if missing:
        die(f"{len(missing)} analysed bins have no row in {map_path} "
            f"(e.g. {missing[:3]}); the map is built on the analysed bins, so the two are out of step")
    s4 = {r["bin_id"]: r for r in read(s4_path)} if s4_path != "-" else {}
    size_col = ""
    for c in SIZE_COLS:
        if s4 and c in next(iter(s4.values())):
            size_col = c
            break
    if s4 and not size_col:
        die(f"{s4_path} has none of the size columns {SIZE_COLS}; it has "
            f"{sorted(next(iter(s4.values())))[:12]}")
    kept, by_taxid, unmapped = {}, {}, []
    for bid, b in analysed.items():
        m = mapping[bid]
        taxid = clean(m.get("ncbi_taxid", ""))
        if not taxid:
            unmapped.append({"bin_id": bid, "run_accession": b.get("run_accession", ""),
                             "gtdb_genus": m.get("gtdb_genus", ""), "gtdb_species": m.get("gtdb_species", ""),
                             "gtdb_only": m.get("gtdb_only", ""),
                             "reason_unmatched": m.get("reason_unmatched", "")})
            continue
        row = {**b, "ncbi_taxid": taxid, "ncbi_name": m.get("ncbi_name", ""),
               "size_bp": num(s4.get(bid, {}).get(size_col)) if size_col else 0.0}
        kept[bid] = row
        by_taxid.setdefault(taxid, []).append(bid)
    return kept, by_taxid, unmapped, size_col


# ---- strain sharing: the method of S12r-S12t, on the NCBI species -----------------------------------------------------
def clusters(kept, by_taxid, members, skani_path, samples, st):
    """[cluster dicts] over the bins of `members` (a set of taxids), at each ANI threshold."""
    mine = {b for t in members for b in by_taxid.get(t, [])}
    pairs, parsed, rows = [], 0, 0
    for r in read(skani_path):
        rows += 1
        a, b = bin_id_of(r["Ref_file"]), bin_id_of(r["Query_file"])
        parsed += bool(a and b)
        if a in mine and b in mine and a != b:
            pairs.append((a, b, num(r.get("ANI")),
                          min(num(r.get("Align_fraction_ref")), num(r.get("Align_fraction_query")))))
    if rows and not parsed:
        die(f"none of the {rows} rows of {skani_path} has a Ref_file and Query_file the bin identifier can be read "
            f"from (pattern {BIN_PATH.pattern}); the strain clusters would all be empty")
    run = {b: kept[b].get("run_accession", "") for b in mine}
    study = {b: clean(samples.get(run[b], {}).get("study", "")) for b in mine}
    out, cross = [], []
    for th in st["ani_thresholds"]:
        parent = {b: b for b in mine}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        edges = []
        for a, b, ani, af in pairs:
            if ani >= th and kept[a]["ncbi_taxid"] == kept[b]["ncbi_taxid"] and run[a] != run[b]:
                parent[find(a)] = find(b)
                edges.append((a, b, ani, af))
        comp = {}
        for b in mine:
            comp.setdefault(find(b), []).append(b)
        for c in comp.values():
            if len({run[b] for b in c}) < 2:
                continue
            cs = set(c)
            between = [(ani, af) for a, b, ani, af in edges
                       if a in cs and b in cs and study[a] != study[b]]
            out.append({"ani_threshold": th, "taxid": kept[c[0]]["ncbi_taxid"],
                        "species": kept[c[0]]["ncbi_name"], "animals": len({run[b] for b in c}), "bins": len(c),
                        "studies": len({study[b] for b in c}),
                        "study_ids": ";".join(sorted({study[b] for b in c if study[b]})),
                        "countries": ";".join(sorted({clean(samples.get(run[b], {}).get("country", ""))
                                                      for b in c} - {""})),
                        "bat_species": ";".join(sorted({clean(samples.get(run[b], {}).get("species", ""))
                                                        for b in c} - {""})),
                        "best_between_study_ani": fmt(max((x[0] for x in between), default=None)),
                        "best_between_study_aligned_fraction_pct":
                            fmt(max((x[1] for x in between), default=None)),
                        "bin_ids": ";".join(sorted(c))})
        if th == min(st["ani_thresholds"]):
            cross = [{"taxid": kept[a]["ncbi_taxid"], "species": kept[a]["ncbi_name"], "bin_a": a, "bin_b": b,
                      "animal_a": run[a], "animal_b": run[b], "study_a": study[a], "study_b": study[b],
                      "ani": fmt(ani), "aligned_fraction_pct": fmt(af), "ani_threshold": th}
                     for a, b, ani, af in edges if study[a] != study[b]]
    return out, cross


# ---- the run ---------------------------------------------------------------------------------------------------------
def main(map_path, lens_path, s4_path, s12bf_path, s12bh_path, skani_path, samples_path, settings_json, out):
    st = {**DEFAULTS, **json.loads(settings_json)}
    for what, path in (("map", map_path), ("lens", lens_path), ("s4", s4_path), ("s12bf", s12bf_path),
                       ("s12bh", s12bh_path), ("skani", skani_path), ("samples", samples_path)):
        if path != "-":
            need(path, NEED[what], what)
    os.makedirs(out, exist_ok=True)
    gr = groups(s12bf_path, s12bh_path, st)
    kept, by_taxid, unmapped, size_col = bins_by_taxid(map_path, lens_path, s4_path, st)
    samples = {r["sample"]: r for r in read(samples_path)} if samples_path != "-" else {}
    for r in list(samples.values()):
        if r.get("run_accession"):
            samples.setdefault(r["run_accession"], r)

    layer = st["lens_layer"] if kept and all(m + st["lens_layer"] in next(iter(kept.values()))
                                             for m in st["lens_measures"]) else ""
    miss = [m + layer for m in st["lens_measures"] if kept and m + layer not in next(iter(kept.values()))]
    if miss:
        die(f"{lens_path} has no column {miss}")

    all_clusters, all_pairs, species_rows, summary = [], [], [], []
    for g in GROUPS:
        members = {t for (gg, t) in gr if gg == g}
        if not members:
            continue
        cl, cross = clusters(kept, by_taxid, members, skani_path, samples, st)
        for c in cl:
            c["group"] = g
            c["call"] = gr[(g, c["taxid"])]["call"]
        for c in cross:
            c["group"] = g
            c["call"] = gr[(g, c["taxid"])]["call"]
        all_clusters += cl
        all_pairs += cross
        for t in sorted(members, key=lambda x: gr[(g, x)]["species"].lower()):
            mine = by_taxid.get(t, [])
            runs = {kept[b].get("run_accession", "") for b in mine}
            mb = sum(kept[b]["size_bp"] for b in mine) / 1e6
            row = {"group": g, "call": gr[(g, t)]["call"], "species": gr[(g, t)]["species"], "taxid": t,
                   "bins": len(mine), "animals": len(runs),
                   "studies": len({clean(samples.get(r, {}).get("study", "")) for r in runs} - {""}),
                   "has_bin": "yes" if mine else "no",
                   "bins_in_at_least_two_animals": "yes" if len(runs) >= 2 else "no",
                   "binned_mb": fmt(mb) if mine else "NA",
                   **{f"clusters_ani_{th}": sum(1 for c in cl if c["taxid"] == t and c["ani_threshold"] == th)
                      for th in st["ani_thresholds"]},
                   **{f"clusters_two_studies_ani_{th}":
                      sum(1 for c in cl if c["taxid"] == t and c["ani_threshold"] == th and c["studies"] >= 2)
                      for th in st["ani_thresholds"]},
                   **{m: (fmt(sum(num(kept[b][m + layer]) for b in mine), "{:g}") if mine else "NA")
                      for m in st["lens_measures"]}}
            species_rows.append(row)
        g_rows = [r for r in species_rows if r["group"] == g]
        for call in sorted({r["call"] for r in g_rows}) + ["all"]:
            sel = [r for r in g_rows if call == "all" or r["call"] == call]
            summary.append({
                "group": g, "call": call, "species": len(sel),
                "species_with_a_bin": sum(1 for r in sel if r["has_bin"] == "yes"),
                "species_with_bins_in_two_animals": sum(1 for r in sel
                                                        if r["bins_in_at_least_two_animals"] == "yes"),
                "bins": sum(r["bins"] for r in sel), "animals": len({kept[b].get("run_accession", "")
                                                                     for r in sel
                                                                     for b in by_taxid.get(r["taxid"], [])}),
                **{f"clusters_ani_{th}": sum(1 for c in cl if c["ani_threshold"] == th
                                             and (call == "all" or c["call"] == call))
                   for th in st["ani_thresholds"]},
                **{f"clusters_two_studies_ani_{th}":
                   sum(1 for c in cl if c["ani_threshold"] == th and c["studies"] >= 2
                       and (call == "all" or c["call"] == call))
                   for th in st["ani_thresholds"]},
                "between_study_pairs": sum(1 for p in cross if call == "all" or p["call"] == call)})

    write_tables(species_rows, all_clusters, all_pairs, summary, unmapped, kept, layer, size_col, st, out)


def write_tables(species_rows, all_clusters, all_pairs, summary, unmapped, kept, layer, size_col, st, out):
    th_cols = [f"clusters_ani_{th}" for th in st["ani_thresholds"]] \
        + [f"clusters_two_studies_ani_{th}" for th in st["ani_thresholds"]]
    write(f"{out}/species_bins.tsv",
          ["group", "call", "species", "taxid", "has_bin", "bins", "animals", "studies",
           "bins_in_at_least_two_animals", "binned_mb"] + th_cols + st["lens_measures"], species_rows)
    all_clusters.sort(key=lambda c: (GROUPS.index(c["group"]), -c["ani_threshold"], -c["animals"],
                                     c["species"].lower()))
    write(f"{out}/strain_clusters.tsv",
          ["group", "call", "ani_threshold", "species", "taxid", "animals", "bins", "studies", "study_ids",
           "countries", "bat_species", "best_between_study_ani", "best_between_study_aligned_fraction_pct",
           "bin_ids"], all_clusters)
    all_pairs.sort(key=lambda p: (GROUPS.index(p["group"]), p["species"].lower(), p["bin_a"]))
    write(f"{out}/strain_pairs.tsv",
          ["group", "call", "species", "taxid", "bin_a", "bin_b", "animal_a", "animal_b", "study_a", "study_b",
           "ani", "aligned_fraction_pct", "ani_threshold"], all_pairs)

    vir = []
    for r in species_rows:
        if r["has_bin"] != "yes":
            continue
        mb = num(r["binned_mb"])
        for m in st["lens_measures"]:
            vir.append({"group": r["group"], "call": r["call"], "species": r["species"], "taxid": r["taxid"],
                        "measure": m, "contig_layer": "bacteria_only" if layer else "all_contigs",
                        "source_column": m + layer, "bins": r["bins"], "animals": r["animals"],
                        "binned_mb": r["binned_mb"], "hits": r[m],
                        "hits_per_mb": fmt(num(r[m]) / mb) if mb else "NA"})
    vir.sort(key=lambda r: (GROUPS.index(r["group"]), r["measure"], -num(r["hits"]), r["species"].lower()))
    write(f"{out}/virulence_by_species.tsv",
          ["group", "call", "species", "taxid", "measure", "contig_layer", "source_column", "bins", "animals",
           "binned_mb", "hits", "hits_per_mb"], vir)

    write(f"{out}/group_summary.tsv",
          ["group", "call", "species", "species_with_a_bin", "species_with_bins_in_two_animals", "bins", "animals"]
          + th_cols + ["between_study_pairs"], summary)
    write(f"{out}/bins_unmapped.tsv",
          ["bin_id", "run_accession", "gtdb_genus", "gtdb_species", "gtdb_only", "reason_unmatched"], unmapped)

    print(f"analysed bins: {len(kept) + len(unmapped)}; placed on an NCBI species: {len(kept)}; "
          f"unmapped: {len(unmapped)} (bins_unmapped.tsv)")
    print(f"virulence columns: the {'bacteria_only' if layer else 'all_contigs'} layer; "
          f"bin size from {size_col or '(no size table: per-Mb columns are NA)'}")
    for r in summary:
        if r["call"] == "all":
            print(f"  {r['group']}: {r['species']} species, {r['species_with_a_bin']} with a bin, "
                  f"{r['species_with_bins_in_two_animals']} with bins in at least two animals, "
                  + ", ".join(f"{r[f'clusters_ani_{th}']} clusters at ANI >= {th}" for th in st["ani_thresholds"])
                  + f", {r['between_study_pairs']} between-study pairs")


if __name__ == "__main__":
    if len(sys.argv) != 10:
        die(__doc__)
    main(*sys.argv[1:])
