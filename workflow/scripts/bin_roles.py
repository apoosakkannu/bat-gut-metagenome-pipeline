"""Bin role profiles: one row per Stage 3m refined bin with role tags and the evidence behind each, and a per-host-group
summary. Joins existing tables only; nothing is recomputed:
- results/funcgen/funcgen_bins.tsv: host group, sample, CheckM2 quality, GTDB taxonomy, eggNOG-annotated genes;
- results/funcgen/ko_counts.tsv: KO presence (butyrate, propionate and plant-benefit genes);
- results/funcgen/kegg_modules.tsv: complete B-vitamin and menaquinone (K2) modules (funcgen's `complete` column);
- results/funcgen/cazy_families.tsv: chitinase, plant cell wall and starch CAZy families (eggNOG CAZy column);
- results/bin_omes/bin_omes.tsv: acquired resistance genes with the `native_on_mobile_element` mark and the Stage 3f
  host-lens bin flags.

Tags (settings `bin_roles:` in config/config.yaml, README docs/bin_roles/README.md):
- host_beneficial: any of butyrate route, propionate route, vitamin modules, chitinase, plant cell wall CAZymes,
  starch CAZymes;
- lens_flagged: the existing lens flag (`lens_flag`) is set;
- acquired_resistance: at least one acquired (headline) resistance gene in the bin;
- plant_benefit: at least `min_plant_benefit_items` distinct plant-benefit genes (siderophore synthesis is one item);
- insufficient_evidence: completeness below `min_completeness`, no GTDB genus, or fewer than `min_annotated_genes`
  eggNOG-annotated genes. The other tags are still computed for these bins, but the summary counts them apart.

usage: bin_roles.py <funcgen bins> <ko counts> <kegg modules> <cazy families> <bin_omes bins> <settings json>
                    <out bins> <out groups>
"""
import csv
import json
import sys
from collections import defaultdict

csv.field_size_limit(sys.maxsize)

GROUP_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
HB_CRITERIA = ["butyrate", "propionate", "vitamins", "chitinase", "plant_cell_wall", "starch"]
TAGS = ["host_beneficial", "lens_flagged", "acquired_resistance", "plant_benefit"]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def ko_routes(kos, routes):
    """Routes whose every KO is present, as `name(K1+K2)`; and the genes carrying them."""
    hit = []
    for name, need in routes.items():
        if all(k in kos for k in need):
            hit.append(f"{name}({'+'.join(f'{k}:{kos[k]}' for k in need)})")
    return hit


def cazy_evidence(fams, wanted):
    present = [(f, fams[f]) for f in wanted if f in fams]
    return sum(n for _, n in present), ";".join(f"{f}:{n}" for f, n in present)


def main():
    (fg_path, ko_path, mod_path, cazy_path, bo_path, settings, out_bins, out_groups) = sys.argv[1:9]
    s = json.loads(settings)

    bins = read(fg_path)
    kos = defaultdict(dict)
    for r in read(ko_path):
        kos[r["bin_id"]][r["ko"]] = int(r["genes"])
    module_vitamin = {m: v for v, ms in s["vitamin_modules"].items() for m in ms}
    complete = defaultdict(list)
    for r in read(mod_path):
        if r["complete"] == "1" and r["module"] in module_vitamin:
            complete[r["bin_id"]].append(r["module"])
    cazy = defaultdict(dict)
    for r in read(cazy_path):
        cazy[r["bin_id"]][r["cazy_family"]] = int(r["genes"])
    omes = {f"{r['run_accession']}__{r['bin']}": r for r in read(bo_path)}
    missing = [b["bin_id"] for b in bins if b["bin_id"] not in omes]
    if missing or len(omes) != len(bins):
        sys.exit(f"bin tables disagree: {len(bins)} funcgen bins, {len(omes)} bin_omes bins, missing {missing[:5]}")

    vit_order = list(s["vitamin_modules"])
    rows = []
    for b in bins:
        bid = b["bin_id"]
        k = kos.get(bid, {})
        o = omes[bid]
        row = {c: b[c] for c in ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin",
                                 "checkm2_completeness", "checkm2_contamination", "quality", "gtdb_phylum",
                                 "gtdb_family", "gtdb_genus", "gtdb_species", "kraken2_majority_genus", "genes",
                                 "genes_eggnog", "genes_ko"]}

        # insufficient evidence
        reasons = []
        if float(b["checkm2_completeness"]) < s["min_completeness"]:
            reasons.append(f"completeness<{s['min_completeness']:g}")
        if not b["gtdb_genus"]:
            reasons.append("no_gtdb_genus")
        if int(b["genes_eggnog"]) < s["min_annotated_genes"]:
            reasons.append(f"annotated_genes<{s['min_annotated_genes']}")

        # host-beneficial criteria
        but = ko_routes(k, s["butyrate_route"])
        prop = ko_routes(k, s["propionate_routes"])
        mods = sorted(complete.get(bid, []), key=lambda m: (vit_order.index(module_vitamin[m]), m))
        vit = [module_vitamin[m] for m in mods]
        chit_n, chit_ev = cazy_evidence(cazy.get(bid, {}), s["chitinase_families"])
        pcw_n, pcw_ev = cazy_evidence(cazy.get(bid, {}), s["plant_cell_wall_families"])
        sta_n, sta_ev = cazy_evidence(cazy.get(bid, {}), s["starch_families"])
        hb = {
            "butyrate": bool(but),
            "propionate": bool(prop),
            "vitamins": len(mods) >= s["min_vitamin_modules"],
            "chitinase": chit_n >= s["min_chitinase_genes"],
            "plant_cell_wall": pcw_n >= s["min_plant_cell_wall_genes"],
            "starch": sta_n >= s["min_starch_genes"],
        }

        # plant benefit
        pb = [f"{g}({'+'.join(f'{x}:{k[x]}' for x in need if x in k)})"
              for g, need in s["plant_benefit_kos"].items() if any(x in k for x in need)]
        sid = [x for x in s["siderophore_kos"] if x in k]
        sid_item = len(sid) >= s["min_siderophore_kos"]
        pb_items = len(pb) + (1 if sid_item else 0)

        acquired = o["acquired_gene_list"]
        tags = {
            "host_beneficial": any(hb.values()),
            "lens_flagged": bool(o["lens_flag"]),
            "acquired_resistance": int(o["acquired_genes"]) > 0,
            "plant_benefit": pb_items >= s["min_plant_benefit_items"],
        }
        tag_list = [t for t in TAGS if tags[t]] + (["insufficient_evidence"] if reasons else [])
        row.update({
            "role_tags": ";".join(tag_list),
            "insufficient_evidence": int(bool(reasons)),
            "insufficient_evidence_reasons": ";".join(reasons),
            "host_beneficial": int(tags["host_beneficial"]),
            "host_beneficial_criteria": ";".join(c for c in HB_CRITERIA if hb[c]),
            "butyrate_route": int(hb["butyrate"]),
            "butyrate_evidence": ";".join(but),
            "propionate_route": int(hb["propionate"]),
            "propionate_evidence": ";".join(prop),
            "vitamin_modules_complete": len(mods),
            "vitamin_modules": int(hb["vitamins"]),
            "vitamins_covered": ";".join(dict.fromkeys(vit)),
            "vitamin_modules_evidence": ";".join(f"{m}:{module_vitamin[m]}" for m in mods),
            "chitinase_genes": chit_n,
            "chitinase": int(hb["chitinase"]),
            "chitinase_evidence": chit_ev,
            "plant_cell_wall_cazy_genes": pcw_n,
            "plant_cell_wall_cazy": int(hb["plant_cell_wall"]),
            "plant_cell_wall_cazy_evidence": pcw_ev,
            "starch_cazy_genes": sta_n,
            "starch_cazy": int(hb["starch"]),
            "starch_cazy_evidence": sta_ev,
            "lens_flagged": int(tags["lens_flagged"]),
            "lens_flag": o["lens_flag"],
            "lens_flag_hits": o["lens_flag_hits"],
            "bacterial_lens_flag": o["bacterial_lens_flag"],
            "bacterial_lens_flag_hits": o["bacterial_lens_flag_hits"],
            "lens_diagnostic_hits": ";".join(f"{l}:{o[f'{l}_lens_diagnostic_hits']}"
                                             for l in ["human", "animal", "plant", "shared"]
                                             if o[f"{l}_lens_diagnostic_hits"] not in ("", "0")),
            "acquired_resistance": int(tags["acquired_resistance"]),
            "acquired_genes": o["acquired_genes"],
            "acquired_gene_list": acquired,
            "acquired_native_on_mobile_element": o["acquired_native_on_mobile_element"],
            "acquired_classes": o["acquired_classes"],
            "acquired_contigs": o["acquired_contigs"],
            "acquired_contigs_plasmid": o["acquired_contigs_plasmid"],
            "acquired_contigs_virus": o["acquired_contigs_virus"],
            "plant_benefit": int(tags["plant_benefit"]),
            "plant_benefit_items": pb_items,
            "plant_benefit_evidence": ";".join(pb + ([f"siderophore({'+'.join(f'{x}:{k[x]}' for x in sid)})"]
                                                     if sid_item else [])),
            "siderophore_kos_below_min": "" if sid_item else "+".join(sid),
        })
        rows.append(row)

    rows.sort(key=lambda r: (GROUP_ORDER.index(r["host_group"]) if r["host_group"] in GROUP_ORDER else 99,
                             r["sample_id"], int(r["bin"].split(".")[1])))
    write(out_bins, rows, list(rows[0]))

    # per host group
    out = []
    groups = [g for g in GROUP_ORDER if any(r["host_group"] == g for r in rows)]
    groups += sorted({r["host_group"] for r in rows} - set(groups))
    for g in groups + ["all"]:
        rs = [r for r in rows if g == "all" or r["host_group"] == g]
        ok = [r for r in rs if r["insufficient_evidence"] == 0]
        d = {"host_group": g, "bins": len(rs), "high_quality_bins": sum(r["quality"] == "high" for r in rs),
             "insufficient_evidence_bins": len(rs) - len(ok), "evaluable_bins": len(ok)}
        for reason in ["completeness", "no_gtdb_genus", "annotated_genes"]:
            d[f"insufficient_{reason}"] = sum(reason in r["insufficient_evidence_reasons"] for r in rs)
        for col in TAGS + ["butyrate_route", "propionate_route", "vitamin_modules", "chitinase",
                           "plant_cell_wall_cazy", "starch_cazy"]:
            n = sum(r[col] == 1 for r in ok)
            d[f"{col}_bins"] = n
            d[f"{col}_pct"] = f"{100 * n / len(ok):.1f}" if ok else ""
            d[f"{col}_bins_insufficient"] = sum(r[col] == 1 for r in rs if r["insufficient_evidence"])
        for col in ["lens_flagged", "acquired_resistance", "plant_benefit"]:
            genera = defaultdict(int)
            for r in ok:
                if r[col] == 1:
                    genera[r["gtdb_genus"]] += 1
            d[f"{col}_genera"] = "; ".join(f"{x} ({n})" for x, n in sorted(genera.items(), key=lambda t: (-t[1], t[0])))
        hb = defaultdict(int)
        for r in ok:
            if r["host_beneficial"]:
                hb[r["gtdb_genus"]] += 1
        d["host_beneficial_top_genera"] = "; ".join(
            f"{x} ({n})" for x, n in sorted(hb.items(), key=lambda t: (-t[1], t[0]))[:10])
        out.append(d)
    write(out_groups, out, list(out[0]))
    print(f"{len(rows)} bins; " + "; ".join(f"{d['host_group']}: {d['evaluable_bins']}/{d['bins']} evaluable"
                                             for d in out))


if __name__ == "__main__":
    main()
