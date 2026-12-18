"""Per-bin function table: one row per retained Stage 3m refined bin with identity, quality, COG category counts and
the curated function-group counts of config/function_catalogue.tsv, raw and per 1,000 predicted genes, each group
carrying its own valence label. Joins existing tables only; nothing is recomputed:
- results/funcgen/funcgen_bins.tsv: identity, host group, CheckM2 quality, GTDB taxonomy, genes, eggNOG/KO coverage,
  the `cog_<letter>` counts;
- results/funcgen/ko_counts.tsv: genes per KO (the `ko` functions);
- results/funcgen/kegg_modules.tsv: complete KEGG modules, funcgen's `complete` column (the `kegg_module` functions);
- results/funcgen/cazy_families.tsv: genes per CAZy family (the `cazy_family` functions);
- results/bin_omes/bin_omes.tsv: acquired resistance, host-lens diagnostic hits and flags, plasmid / virus contigs
  (the `table_column` functions);
- results/bin_roles/bin_roles.tsv: the existing insufficient-evidence call and its reasons;
- results/bin_domain_check/bin_domain_check.tsv: the domain call that decides exclusion and the eukaryotic-contig mark.

Exclusions (settings `bin_function_table:` in config/config.yaml): bins whose GTDB domain is Archaea and bins whose
`eukaryotic_flag` is set. Both sets are written to the excluded table with their reason instead of being dropped
silently. Retained bins whose `domain_call` is `bacterial_with_eukaryotic_contigs` are kept and marked.

The eight groups are never combined into one score: each group keeps its own count, rate, valence and
functions-present columns, and the per-bin summary columns are lists of group names, not numbers.

Carbohydrate use is resolved per substrate (catalogue v2a): cellulose, hemicellulose, pectin, chitin and host
glycan / mucin are separate functions. GH13 and the other general families are no longer a function of their own;
they are kept only in the overall CAZyme density columns (`cazyme_genes`, `cazyme_families`,
`cazyme_per_1k_genes`), which cover every CAZy family of the bin and enter no group total. On top of them each bin
gets three independent specialist calls (settings `specialist:`): plant polymer (cellulose + hemicellulose +
pectin genes), chitinase and mucin foraging, each a gene count against its own threshold, never summed.

Catalogue v2b adds three things and removes no column:
- a specialist call may also fire on a lower gene count when a supporting CAZy family is in the same bin
  (`support_families` / `min_genes_with_support`): the chitinase call needs 2 GH18/GH19 genes, or 1 with a CBM5 or
  CBM12 beside it;
- a group may carry its own presence rule (settings `group_presence:`) instead of "any function present":
  `plant_growth_benefit` needs nitrogen fixation, or at least 2 of PQQ, acdS, siderophore NRPS and ipdC, so that
  `gcd` alone no longer calls the group present;
- per-bin `specialist_classes`, `complete_modules` / `complete_modules_list` (every complete KEGG module of the
  bin, not only the ones a catalogue function names) and `top<n>_functions_vs_other_bins`, the functions whose
  per-1,000-gene rate in this bin most exceeds the mean rate of the other retained bins.

usage: bin_function_table.py <catalogue> <funcgen bins> <ko counts> <kegg modules> <cazy families> <bin_omes>
                             <bin_roles> <bin_domain_check> <settings json>
                             <out bins> <out excluded> <out groups> <out shortlist>
"""
import csv
import json
import sys
from collections import defaultdict

csv.field_size_limit(sys.maxsize)

HOST_GROUP_ORDER = ["mallard", "nathusius_bat", "blackbird", "wood_pigeon"]
VALENCE_ORDER = ["beneficial", "neutral", "concerning", "context"]
COG_LETTERS = list("JAKLBDYVTMNZWUOXCGEFHIPQRS")
# (settings key, gene-count column, call column); the substrate functions and thresholds come from config.
SPECIALISTS = [("plant_polymer", "plant_polymer_genes", "plant_polymer_specialist"),
               ("chitinase", "chitinase_genes", "chitinase_specialist"),
               ("mucin", "mucin_genes", "mucin_specialist")]


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(path, rows, fields):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def num(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def rate(count, genes):
    """Count per 1,000 predicted genes, blank when the bin has no genes."""
    return "" if not genes else round(1000.0 * count / genes, 2)


def mean_rate(total, n):
    return total / n if n else 0.0


def describe_presence_rule(rule):
    """The group presence rule as one readable string for the `<group>_presence_rule` column."""
    if not rule:
        return "any_function_present"
    parts = []
    if rule.get("any_of"):
        parts.append("any of " + ",".join(rule["any_of"]))
    if rule.get("min_of"):
        m = rule["min_of"]
        parts.append(f">={int(m['min_functions'])} of " + ",".join(m["functions"]))
    return " or ".join(parts)


def group_present(rule, present_fns):
    """Whether a group counts as present: its own rule when it has one, else any function present."""
    if not rule:
        return bool(present_fns)
    have = set(present_fns)
    if any(f in have for f in rule.get("any_of", [])):
        return True
    m = rule.get("min_of")
    return bool(m) and sum(1 for f in m["functions"] if f in have) >= int(m["min_functions"])


def load_catalogue(path):
    """The catalogue, grouped, with the identifier lists split. One identifier belongs to one function only."""
    functions = [dict(r) for r in read(path)]
    seen = {}
    for fn in functions:
        fn["ids"] = [i for i in fn["identifiers"].split(";") if i] if fn["evidence"] != "table_column" else []
        fn["min_count"] = int(fn["min_count"])
        fn["in_total"] = fn["counts_in_group_total"] == "yes"
        for i in fn["ids"]:
            if i in seen:
                raise SystemExit(f"{path}: identifier {i} is in both {seen[i]} and {fn['function_id']}")
            seen[i] = fn["function_id"]
    groups = []
    valence = {}
    for fn in functions:
        if fn["group"] not in valence:
            groups.append(fn["group"])
            valence[fn["group"]] = fn["group_valence"]
        elif valence[fn["group"]] != fn["group_valence"]:
            raise SystemExit(f"{path}: group {fn['group']} has two valences")
    return functions, groups, valence


def function_value(fn, kos, modules, cazy, omes):
    """(count, present, evidence) for one catalogue function in one bin."""
    if fn["evidence"] == "ko":
        per = [(i, kos.get(i, 0)) for i in fn["ids"]]
    elif fn["evidence"] == "cazy_family":
        per = [(i, cazy.get(i, 0)) for i in fn["ids"]]
    elif fn["evidence"] == "kegg_module":
        per = [(i, 1 if i in modules else 0) for i in fn["ids"]]
    elif fn["evidence"] == "table_column":
        per = [(fn["identifiers"], int(num(omes.get(fn["identifiers"], 0))))]
    else:
        raise SystemExit(f"unknown evidence {fn['evidence']} for {fn['function_id']}")

    hits = [(i, n) for i, n in per if n > 0]
    count = sum(n for _, n in hits)
    if fn["presence_rule"] == "all_identifiers":
        present = len(hits) == len(per)
    elif fn["presence_rule"] in ("min_distinct_identifiers", "min_complete_modules"):
        present = len(hits) >= fn["min_count"]
    else:
        present = count >= fn["min_count"]
    if fn["evidence"] == "kegg_module":
        evidence = ";".join(i for i, _ in hits)
    elif fn["evidence"] == "table_column":
        evidence = str(count)
    else:
        evidence = ";".join(f"{i}:{n}" for i, n in hits)
    return count, present, evidence


def main():
    (catalogue_path, bins_path, kos_path, modules_path, cazy_path, omes_path, roles_path, domain_path,
     settings_json, out_bins, out_excluded, out_groups, out_shortlist) = sys.argv[1:]
    s = json.loads(settings_json)
    functions, groups, valence = load_catalogue(catalogue_path)

    bins = read(bins_path)
    omes_by_bin = {f"{r['run_accession']}__{r['bin']}": r for r in read(omes_path)}
    roles_by_bin = {r["bin_id"]: r for r in read(roles_path)}
    domain_by_bin = {r["bin_id"]: r for r in read(domain_path)}

    kos = defaultdict(dict)
    for r in read(kos_path):
        kos[r["bin_id"]][r["ko"]] = int(num(r["genes"]))
    cazy = defaultdict(dict)
    for r in read(cazy_path):
        cazy[r["bin_id"]][r["cazy_family"]] = int(num(r["genes"]))
    modules = defaultdict(set)
    for r in read(modules_path):
        if r["complete"] == "1":
            modules[r["bin_id"]].add(r["module"])

    fields = ["bin_id", "host_group", "run_accession", "sample_id", "host", "bin", "quality",
              "checkm2_completeness", "checkm2_contamination", "contigs", "size_bp", "mean_depth",
              "gtdb_domain", "gtdb_phylum", "gtdb_family", "gtdb_genus", "gtdb_species", "kraken2_majority_genus",
              "genes", "genes_eggnog", "genes_eggnog_pct", "genes_ko", "genes_ko_pct", "distinct_kos"]
    fields += [f"cog_{c}" for c in COG_LETTERS] + [f"cog_{c}_per_1k_genes" for c in COG_LETTERS]
    fields += ["cazyme_genes", "cazyme_families", "cazyme_per_1k_genes"]
    support_keys = [k for k, _, _ in SPECIALISTS if s["specialist"][k].get("support_families")]
    top_n = int(s["top_functions"])
    top_col = f"top{top_n}_functions_vs_other_bins"
    fields += [col for _, col, _ in SPECIALISTS]
    fields += [f"{k}_support_genes" for k in support_keys]
    fields += [col for _, _, col in SPECIALISTS]
    fields += ["specialist_calls", "specialist_classes", "complete_modules", "complete_modules_list", top_col]
    presence_rules = s.get("group_presence", {})
    for g in groups:
        fields += [f"{g}_valence", f"{g}_genes", f"{g}_per_1k_genes", f"{g}_functions_present",
                   f"{g}_functions_present_list", f"{g}_present", f"{g}_presence_rule"]
        if any(fn["group"] == g and fn["evidence"] == "kegg_module" for fn in functions):
            fields += [f"{g}_complete_modules", f"{g}_complete_modules_list"]
    for fn in functions:
        fields += [f"fn_{fn['function_id']}_count", f"fn_{fn['function_id']}_evidence"]
    fields += ["groups_present", "beneficial_groups_present", "neutral_groups_present", "concerning_groups_present",
               "context_groups_present", "valence_labels",
               "eukaryotic_contigs_flag", "eukaryotic_contig_share", "domain_call",
               "insufficient_evidence", "insufficient_evidence_reasons", "lens_flag", "lens_flag_hits",
               "acquired_resistance", "acquired_gene_list", "flags"]

    out_rows, excluded_rows = [], []
    for b in bins:
        bid = b["bin_id"]
        dom = domain_by_bin.get(bid, {})
        reasons = []
        if dom.get("gtdb_domain") == "Archaea":
            reasons.append("gtdb_domain_archaea")
        if dom.get("eukaryotic_flag") == "yes":
            reasons.append(f"eukaryotic_contig_share_ge_{s['eukaryotic_contig_share_min']}")
        if reasons:
            excluded_rows.append({
                "bin_id": bid, "host_group": b["host_group"], "sample_id": b["sample_id"], "bin": b["bin"],
                "quality": b["quality"], "gtdb_domain": dom.get("gtdb_domain", ""),
                "gtdb_classification": dom.get("gtdb_classification", ""),
                "domain_call": dom.get("domain_call", ""),
                "eukaryotic_contig_share": dom.get("eukaryotic_contig_share", ""),
                "eggnog_eukaryotic_level_share": dom.get("eggnog_eukaryotic_level_share", ""),
                "exclusion_reasons": ";".join(reasons)})
            continue

        omes = omes_by_bin.get(bid, {})
        roles = roles_by_bin.get(bid, {})
        genes = int(num(b["genes"]))
        row = {f: "" for f in fields}
        for f in fields[:24]:
            row[f] = b.get(f, "")
        row["bin_id"] = bid
        for c in COG_LETTERS:
            n = int(num(b.get(f"cog_{c}", 0)))
            row[f"cog_{c}"] = n
            row[f"cog_{c}_per_1k_genes"] = rate(n, genes)

        # Overall CAZyme density: every CAZy family of the bin, including GH13 and the other general families that
        # are no longer their own catalogue function. Density only; it is not added to any group total.
        bin_cazy = cazy.get(bid, {})
        cazyme_genes = sum(bin_cazy.values())
        row["cazyme_genes"] = cazyme_genes
        row["cazyme_families"] = sum(1 for n in bin_cazy.values() if n > 0)
        row["cazyme_per_1k_genes"] = rate(cazyme_genes, genes)

        present_groups = defaultdict(list)
        for g in groups:
            total = 0
            present_fns, complete_modules = [], []
            for fn in functions:
                if fn["group"] != g:
                    continue
                count, present, evidence = function_value(
                    fn, kos.get(bid, {}), modules.get(bid, set()), cazy.get(bid, {}), omes)
                row[f"fn_{fn['function_id']}_count"] = count
                row[f"fn_{fn['function_id']}_evidence"] = evidence
                if fn["in_total"]:
                    total += count
                if fn["evidence"] == "kegg_module":
                    complete_modules += [i for i in fn["ids"] if i in modules.get(bid, set())]
                if present:
                    present_fns.append(fn["function_id"])
            row[f"{g}_valence"] = valence[g]
            row[f"{g}_genes"] = total
            row[f"{g}_per_1k_genes"] = rate(total, genes)
            row[f"{g}_functions_present"] = len(present_fns)
            row[f"{g}_functions_present_list"] = ";".join(present_fns)
            # The group's own presence rule where it has one (v2b); otherwise any function present.
            rule = presence_rules.get(g)
            is_present = group_present(rule, present_fns)
            row[f"{g}_present"] = 1 if is_present else 0
            row[f"{g}_presence_rule"] = describe_presence_rule(rule)
            if f"{g}_complete_modules" in row:
                row[f"{g}_complete_modules"] = len(complete_modules)
                row[f"{g}_complete_modules_list"] = ";".join(complete_modules)
            if is_present:
                present_groups[valence[g]].append(g)

        # Per-bin specialist calls from the substrate functions, each kept apart (settings `specialist:`).
        calls = []
        for key, out_genes, out_call in SPECIALISTS:
            spec = s["specialist"][key]
            n = sum(int(num(row[f"fn_{f}_count"], 0)) for f in spec["functions"])
            row[out_genes] = n
            call = n >= int(spec["min_genes"])
            # A supporting CAZy family in the same bin lets the call fire on a lower gene count (v2b): a single
            # GH18/GH19 gene beside a CBM5 or CBM12 chitin-binding module is the chitinase case.
            if spec.get("support_families"):
                support = sum(int(num(bin_cazy.get(fam, 0))) for fam in spec["support_families"])
                row[f"{key}_support_genes"] = support
                if not call and support > 0 and n >= int(spec["min_genes_with_support"]):
                    call = True
            row[out_call] = 1 if call else 0
            if call:
                calls.append(key)
        row["specialist_calls"] = ";".join(calls)
        row["specialist_classes"] = ";".join(calls) if calls else "none"

        # Every complete KEGG module of the bin, including the ones no catalogue function names.
        bin_modules = sorted(modules.get(bid, set()))
        row["complete_modules"] = len(bin_modules)
        row["complete_modules_list"] = ";".join(bin_modules)

        row["groups_present"] = ";".join(g for g in groups if row[f"{g}_present"] == 1)
        for v in VALENCE_ORDER:
            row[f"{v}_groups_present"] = ";".join(present_groups.get(v, []))
        row["valence_labels"] = " | ".join(
            f"{v}: {', '.join(present_groups[v])}" for v in VALENCE_ORDER if present_groups.get(v))

        row["eukaryotic_contigs_flag"] = 1 if dom.get("domain_call") == "bacterial_with_eukaryotic_contigs" else 0
        row["eukaryotic_contig_share"] = dom.get("eukaryotic_contig_share", "")
        row["domain_call"] = dom.get("domain_call", "")
        row["insufficient_evidence"] = roles.get("insufficient_evidence", "")
        row["insufficient_evidence_reasons"] = roles.get("insufficient_evidence_reasons", "")
        row["lens_flag"] = omes.get("lens_flag", "")
        row["lens_flag_hits"] = omes.get("lens_flag_hits", "")
        row["acquired_resistance"] = roles.get("acquired_resistance", "")
        row["acquired_gene_list"] = omes.get("acquired_gene_list", "")

        flags = []
        if row["eukaryotic_contigs_flag"]:
            flags.append("eukaryotic_contigs")
        if row["insufficient_evidence"] == "1":
            flags.append("insufficient_evidence")
        if b["quality"] != "high":
            flags.append(f"quality_{b['quality']}")
        if row["lens_flag"]:
            flags.append("lens_flagged")
        if row["acquired_resistance"] == "1":
            flags.append("acquired_resistance")
        if not b.get("gtdb_species"):
            flags.append("no_gtdb_species")
        row["flags"] = ";".join(flags)
        out_rows.append(row)

    # Per-bin enrichment (v2b): for every catalogue function, this bin's per-1,000-gene rate minus the mean rate of
    # all the OTHER retained bins with predicted genes. A difference, not a ratio, because most functions are zero
    # in most bins and a ratio would need an arbitrary pseudocount. Only functions the bin actually carries, and
    # only positive differences, are listed; the top `top_functions` are written as `function:+delta`.
    rated = [r for r in out_rows if num(r["genes"]) > 0]
    fn_rate_totals = {}
    for fn in functions:
        key = f"fn_{fn['function_id']}_count"
        fn_rate_totals[fn["function_id"]] = sum(
            1000.0 * num(r[key]) / num(r["genes"]) for r in rated)
    others = len(rated) - 1
    for r in out_rows:
        if num(r["genes"]) <= 0:
            r[top_col] = ""
            continue
        deltas = []
        for fn in functions:
            fid = fn["function_id"]
            count = num(r[f"fn_{fid}_count"])
            if count <= 0:
                continue
            own = 1000.0 * count / num(r["genes"])
            delta = own - mean_rate(fn_rate_totals[fid] - own, others)
            if delta > 0:
                deltas.append((delta, fid))
        deltas.sort(key=lambda t: (-t[0], t[1]))
        r[top_col] = ";".join(f"{fid}:+{d:.2f}" for d, fid in deltas[:top_n])

    write(out_bins, out_rows, fields)
    write(out_excluded, excluded_rows,
          ["bin_id", "host_group", "sample_id", "bin", "quality", "gtdb_domain", "gtdb_classification",
           "domain_call", "eukaryotic_contig_share", "eggnog_eukaryotic_level_share", "exclusion_reasons"])

    # Per host group, over the retained bins of `group_qualities`, counted apart for insufficient evidence.
    gfields = ["host_group", "bins", "bins_summarised", "insufficient_evidence_bins", "eukaryotic_contigs_bins",
               "median_cazyme_per_1k_genes", "plant_polymer_specialist_bins", "chitinase_specialist_bins",
               "mucin_specialist_bins", "universal_groups"]
    for g in groups:
        gfields += [f"{g}_valence", f"{g}_bins_present", f"{g}_pct_present", f"{g}_universal",
                    f"{g}_median_per_1k_genes"]
    for fn in functions:
        gfields += [f"fn_{fn['function_id']}_bins_present", f"fn_{fn['function_id']}_pct_present"]
    universal_min_pct = float(s["universal_min_pct"])
    grows = []
    for name in HOST_GROUP_ORDER + ["all"]:
        sel = [r for r in out_rows if name == "all" or r["host_group"] == name]
        use = [r for r in sel if r["quality"] in s["group_qualities"] and r["insufficient_evidence"] != "1"]
        gr = {"host_group": name, "bins": len(sel), "bins_summarised": len(use),
              "insufficient_evidence_bins": sum(1 for r in sel if r["insufficient_evidence"] == "1"),
              "eukaryotic_contigs_bins": sum(r["eukaryotic_contigs_flag"] for r in sel)}
        caz = sorted(num(r["cazyme_per_1k_genes"]) for r in use if r["cazyme_per_1k_genes"] != "")
        gr["median_cazyme_per_1k_genes"] = round(
            (caz[len(caz) // 2] if len(caz) % 2 else (caz[len(caz) // 2 - 1] + caz[len(caz) // 2]) / 2),
            2) if caz else ""
        for _, _, call in SPECIALISTS:
            gr[f"{call}_bins"] = sum(r[call] for r in use)
        universal = []
        for g in groups:
            n = sum(1 for r in use if r[f"{g}_present"] == 1)
            vals = sorted(num(r[f"{g}_per_1k_genes"]) for r in use if r[f"{g}_per_1k_genes"] != "")
            pct = round(100.0 * n / len(use), 1) if use else ""
            gr[f"{g}_valence"] = valence[g]
            gr[f"{g}_bins_present"] = n
            gr[f"{g}_pct_present"] = pct
            # `universal` is a reading label on prevalence only: the group is in more than `universal_min_pct` of
            # the summarised bins, so its presence does not distinguish bins. It says nothing about the valence.
            gr[f"{g}_universal"] = 1 if pct != "" and pct > universal_min_pct else 0
            if gr[f"{g}_universal"]:
                universal.append(g)
            gr[f"{g}_median_per_1k_genes"] = round(
                (vals[len(vals) // 2] if len(vals) % 2 else (vals[len(vals) // 2 - 1] + vals[len(vals) // 2]) / 2),
                2) if vals else ""
        gr["universal_groups"] = ";".join(universal)
        for fn in functions:
            fn_n = sum(
                1 for r in use if r[f"fn_{fn['function_id']}_count"] and num(r[f"fn_{fn['function_id']}_count"]) > 0)
            gr[f"fn_{fn['function_id']}_bins_present"] = fn_n
            gr[f"fn_{fn['function_id']}_pct_present"] = round(100.0 * fn_n / len(use), 1) if use else ""
        grows.append(gr)
    write(out_groups, grows, gfields)

    # Shortlist: retained bins of `group_qualities` with sufficient evidence that meet at least one key criterion.
    # Ranked, not scored: the groups stay separate and the reason of every bin is written out.
    key_fns = s["shortlist_functions"]
    short = []
    for r in out_rows:
        if r["quality"] not in s["group_qualities"] or r["insufficient_evidence"] == "1":
            continue
        have = set()
        for g in groups:
            have.update(f for f in r[f"{g}_functions_present_list"].split(";") if f)
        why = [f for f in key_fns if f in have]
        if r["lens_flag"]:
            why.append("lens_flagged")
        if not why:
            continue
        short.append((len(why), -num(r["checkm2_completeness"]), r["bin_id"], r, why))
    short.sort(key=lambda t: (-t[0], t[1], t[2]))
    sfields = ["rank", "bin_id", "host_group", "sample_id", "bin", "quality", "checkm2_completeness",
               "gtdb_genus", "gtdb_species", "shortlist_reasons", "groups_present", "valence_labels",
               "virulence_related_genes", "virulence_related_per_1k_genes",
               "defence_and_resistance_genes", "defence_and_resistance_per_1k_genes",
               "host_interface_genes", "host_interface_per_1k_genes", "acquired_gene_list", "lens_flag",
               "lens_flag_hits", "flags"]
    srows = []
    for i, (_, _, _, r, why) in enumerate(short[:int(s["shortlist_max"])], start=1):
        sr = {f: r.get(f, "") for f in sfields}
        sr["rank"] = i
        sr["shortlist_reasons"] = ";".join(why)
        srows.append(sr)
    write(out_shortlist, srows, sfields)


if __name__ == "__main__":
    main()
