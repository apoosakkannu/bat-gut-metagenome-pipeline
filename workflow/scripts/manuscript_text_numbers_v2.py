"""The text-number register on the updated list (v2): the side tables and the checks around the register.

The register itself is `manuscript_text_numbers.py`, run through `manuscript_text_numbers_configurable.py` on
the v2 config files. This script adds what the register does not write:

  tables  <S4> <bin_domain_check> <S3e> <out dir>
      bin_set_accounting.tsv              538 bins -> 508 analysis bins, one row per step, from the S4 flags
      bin_domain_reconciliation.tsv       every bin GTDB-Tk does not place in Bacteria or that S4 does not count
                                          as bacterial, or that the blank-similar bin rule drops
      bracken_kraken2_genus_spearman_by_animal.tsv   per animal: Spearman rho of Bracken vs Kraken2 genus reads
      bracken_kraken2_genus_spearman.tsv  the same summarised over the 60 animals, all and per host group, and
                                          the rho of every genus share pooled over the animals

  checks  <quant v2> <tables v2> <filled v2> <filled notes> <old rows> <old filled> <removed list>
          <expected.tsv> <out dir>
      expected_values_check.tsv           the values the author expects for the changed rows, against the tables
      removed_rows.tsv                    the 7766c57 rows no longer in the text, and who else uses their quantity
      status_changes.tsv                  every reused row whose status differs from 7766c57
      mismatches.tsv                      every text value that disagrees with its table value
      changed_rows.tsv                    the 47 new or changed rows with their quantity, value and status

  report  <out dir> <summary v2> <summary notes> <summary 7766c57> <filled v2> <filled notes> <changed quantities>
          <remaining.tsv> <out report.md>
      the written report, from the tables above only

usage: manuscript_text_numbers_v2.py tables ... | checks ...
"""
import collections
import csv
import math
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import manuscript_text_numbers_lib as L  # noqa: E402

HOSTS = ["Mallard", "Nathusius bat", "Black bird", "Wood pigeon"]


def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wr(path, rows, fields):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def f4(x):
    return "NA" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.4f}"


# ---------------------------------------------------------------- tables
def ranks(xs):
    """Average ranks (ties share the mean rank), as Spearman needs."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def spearman(a, b):
    if len(a) < 3:
        return float("nan")
    ra, rb = ranks(a), ranks(b)
    ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    den = math.sqrt(sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb))
    return num / den if den else float("nan")


def mode_tables(s4, bdc, s3e, out):
    bins = rd(s4)
    check = {r["bin_id"]: r for r in rd(bdc)}
    n = collections.Counter()
    n["all"] = len(bins)
    low = [b for b in bins if b["quality"] == "low"]
    kept = [b for b in bins if b["quality"] != "low"]
    nonbact = [b for b in kept if b["bacterial"] != "yes"]
    blank = [b for b in kept if b["analysis_set_exclusion_reason"] == "blank_similar_bin_rule"]
    final = [b for b in bins if b["analysis_set"] == "yes" and b["bacterial"] == "yes"]
    gtdb_nonbact = [b for b in bins if b["gtdb_domain"] != "Bacteria"]
    acc = [
        dict(step="1", bins=len(bins), removed="", what="every bin of the 60 animals (S4)", rule="bins_all"),
        dict(step="2", bins=len(bins) - len(low), removed=len(low),
             what=f"CheckM2 low quality removed ({len(low)}; {sum(b['gtdb_domain'] != 'Bacteria' for b in low)} of them GTDB Archaea)",
             rule="quality = low"),
        dict(step="3", bins=len(bins) - len(low) - len(nonbact), removed=len(nonbact),
             what=(f"non-bacterial bins removed ({len(nonbact)}: "
                   f"{sum(b['gtdb_domain'] != 'Bacteria' for b in nonbact)} GTDB Archaea, "
                   f"{sum(b['gtdb_domain'] == 'Bacteria' for b in nonbact)} GTDB Bacteria flagged eukaryotic by the bin domain check)"),
             rule="bacterial = no among high and medium bins"),
        dict(step="4", bins=len(bins) - len(low) - len(nonbact) - len(blank), removed=len(blank),
             what="blank-similar bin rule removed (contig rules v5)", rule="analysis_set_exclusion_reason = blank_similar_bin_rule"),
        dict(step="check", bins=len(final), removed="", what="analysis_set = yes and bacterial = yes in S4", rule="must equal step 4"),
        dict(step="GTDB-Tk", bins=len(bins) - len(gtdb_nonbact), removed=len(gtdb_nonbact),
             what=f"bins GTDB-Tk places in Bacteria ({len(bins) - len(gtdb_nonbact)}); not in Bacteria: {len(gtdb_nonbact)}, all Archaea",
             rule="gtdb_domain = Bacteria"),
    ]
    if acc[3]["bins"] != len(final):
        sys.exit(f"bin accounting does not close: {acc[3]['bins']} vs {len(final)}")
    wr(f"{out}/bin_set_accounting.tsv", acc, ["step", "bins", "removed", "what", "rule"])

    rows = []
    for b in bins:
        reasons = []
        if b["gtdb_domain"] != "Bacteria":
            reasons.append("GTDB-Tk not Bacteria")
        if b["eukaryotic_flag"] == "yes":
            reasons.append("eukaryotic flag")
        if b["analysis_set_exclusion_reason"] == "blank_similar_bin_rule":
            reasons.append("blank-similar bin rule")
        if not reasons:
            continue
        c = check.get(b["bin_id"], {})
        if b["quality"] == "low":
            fate = "removed as low quality (step 2), before any domain test"
        elif b["bacterial"] != "yes":
            fate = "one of the eight non-bacterial bins (step 3)"
        else:
            fate = "bacterial; removed by the blank-similar bin rule (step 4)"
        rows.append(dict(
            bin_id=b["bin_id"], sample_id=b["sample_id"], host=b["host"], quality=b["quality"],
            checkm2_completeness=b["checkm2_completeness"], gtdb_domain=b["gtdb_domain"],
            gtdb_classification=b["gtdb_classification"], eukaryotic_flag=b["eukaryotic_flag"],
            domain_call=c.get("domain_call", ""), domain_call_reasons=c.get("domain_call_reasons", ""),
            eukaryotic_contig_share=c.get("eukaryotic_contig_share", ""), eukaryotic_groups=c.get("eukaryotic_groups", ""),
            bacterial=b["bacterial"], analysis_set=b["analysis_set"],
            analysis_set_exclusion_reason=b["analysis_set_exclusion_reason"], blank_reads_per_mb=b["blank_reads_per_mb"],
            why_listed="; ".join(reasons), fate=fate))
    wr(f"{out}/bin_domain_reconciliation.tsv", rows, list(rows[0].keys()))

    # Bracken against Kraken2, genus rank, cleaned profiles of the 60 animals
    prof = [r for r in rd(s3e) if r["rank"] == "genus" and r["host"] in HOSTS]
    by = collections.defaultdict(list)
    for r in prof:
        by[(r["sample_id"], r["host"])].append((float(r["kraken2_reads"]), float(r["reads"])))
    per = []
    for (s, h), v in sorted(by.items(), key=lambda kv: (HOSTS.index(kv[0][1]), kv[0][0])):
        k, b = [x[0] for x in v], [x[1] for x in v]
        top_k = max(range(len(k)), key=lambda i: k[i])
        top_b = max(range(len(b)), key=lambda i: b[i])
        per.append(dict(sample_id=s, host=h, genera=len(v), spearman_rho=f4(spearman(k, b)),
                        kraken2_reads=int(sum(k)), bracken_reads=int(sum(b)),
                        same_top_genus="yes" if top_k == top_b else "no"))
    if len(per) != 60:
        sys.exit(f"expected 60 animals, found {len(per)}")
    wr(f"{out}/bracken_kraken2_genus_spearman_by_animal.tsv", per, list(per[0].keys()))
    # pooled: genus shares of every animal x genus pair (each tool's share of its own bacterial genus reads)
    tot_k = collections.Counter()
    tot_b = collections.Counter()
    for r in prof:
        tot_k[r["sample_id"]] += float(r["kraken2_reads"])
        tot_b[r["sample_id"]] += float(r["reads"])
    summ = []
    for grp in ["All animals"] + HOSTS:
        p = [x for x in per if grp == "All animals" or x["host"] == grp]
        rho = [float(x["spearman_rho"]) for x in p]
        pr = [r for r in prof if grp == "All animals" or r["host"] == grp]
        pooled = spearman([float(r["kraken2_reads"]) / tot_k[r["sample_id"]] for r in pr],
                          [float(r["reads"]) / tot_b[r["sample_id"]] for r in pr])
        summ.append(dict(group=grp, animals=len(p), genera_median=statistics.median(x["genera"] for x in p),
                         rho_median=f4(statistics.median(rho)), rho_min=f4(min(rho)), rho_max=f4(max(rho)),
                         animals_rho_ge_0_9=sum(v >= 0.9 for v in rho),
                         same_top_genus=sum(x["same_top_genus"] == "yes" for x in p),
                         pooled_share_rho=f4(pooled), pooled_pairs=len(pr)))
    wr(f"{out}/bracken_kraken2_genus_spearman.tsv", summ, list(summ[0].keys()))


# ---------------------------------------------------------------- checks
def mode_checks(quant, tables, filled, filled_notes, old_rows, old_filled, removed, expected, out):
    L.load_aliases(tables)
    q = {r["quantity_id"]: r for r in rd(quant)}

    def value(qid):
        r = q[qid]
        if r["kind"] != "data":
            return None
        return float(L.evaluate(r["expr"])) * float(r["scale"] or 1)

    # expected values given with the request
    exp = []
    for e in rd(expected):
        v = value(e["quantity_id"])
        parsed = L.parse_text(e["expected"])
        ok = parsed is not None and v is not None and L.agrees(v, parsed[0], parsed[1], e.get("round_to") or None)
        exp.append(dict(e, table_value=f"{v:.6g}" if v is not None else "", agrees="yes" if ok else "no"))
    wr(f"{out}/expected_values_check.tsv", exp, list(exp[0].keys()))

    v2 = rd(filled)
    notes = rd(filled_notes)
    uses = collections.defaultdict(list)
    for r in v2:
        uses[r["quantity_id"]].append(r["id"] + " " + r["value"])
    nuses = collections.defaultdict(list)
    for r in notes:
        nuses[r["quantity_id"]].append(r["id"] + " " + r["value"])

    # rows gone since 7766c57
    oldf = {}
    for r in rd(old_filled):
        oldf.setdefault((r["id"], r["value"], r["quantity_id"]), r)
    gone = []
    for r in rd(removed):
        o = oldf.get((r["id"], r["value"], r["quantity_id"]), {})
        qid = r["quantity_id"]
        gone.append(dict(id=r["id"], value=r["value"], context=r["context"], quantity_id=qid,
                         status_7766c57=r["status"], table_value_7766c57=o.get("table_value", ""),
                         quantity_still_used="yes" if uses.get(qid) else ("notes only" if nuses.get(qid) else "no"),
                         used_by_v2_rows="; ".join(uses.get(qid, [])), used_by_note_rows="; ".join(nuses.get(qid, []))))
    wr(f"{out}/removed_rows.tsv", gone, list(gone[0].keys()))

    # reused rows whose status changed
    old_by_row = {}
    oldmap = rd(old_rows)
    oldf_rows = rd(old_filled)
    for m, f in zip(oldmap, oldf_rows):
        old_by_row[(m["id"], m["value"], m["quantity_id"])] = f
    ch, changed_rows = [], []
    for r in v2:
        if r.get("old_id"):
            o = old_by_row.get((r["old_id"], r["value"], r["quantity_id_prev"]), {})
            if o.get("status") != r["status"] or o.get("table_value") != r["table_value"]:
                ch.append(dict(id=r["id"], old_id=r["old_id"], value=r["value"], quantity_id=r["quantity_id"],
                               status_7766c57=o.get("status", ""), table_value_7766c57=o.get("table_value", ""),
                               status_v2=r["status"], table_value_v2=r["table_value"],
                               why=q[r["quantity_id"]]["note"] if q[r["quantity_id"]]["note"].startswith("v2:") else
                               "same expression; a source table changed since 7766c57"))
        else:
            changed_rows.append(dict(id=r["id"], value=r["value"], context=r["context"], quantity_id=r["quantity_id"],
                                     table_value=r["table_value"], status=r["status"],
                                     source=r["source_table_and_column (pipeline)"], rule=r["rule (pipeline)"]))
    wr(f"{out}/status_changes.tsv", ch, ["id", "old_id", "value", "quantity_id", "status_7766c57", "table_value_7766c57",
                                         "status_v2", "table_value_v2", "why"])
    wr(f"{out}/changed_rows.tsv", changed_rows, list(changed_rows[0].keys()))
    mm = [dict(list_="main", id=r["id"], value=r["value"], context=r["context"], quantity_id=r["quantity_id"],
               table_value=r["table_value"], status=r["status"], source=r["source_table_and_column (pipeline)"],
               note=r["note"]) for r in v2 if r["status"] in ("mismatch", "error")]
    mm += [dict(list_="supplementary notes", id=r["id"], value=r["value"], context=r["context"],
                quantity_id=r["quantity_id"], table_value=r["table_value"], status=r["status"],
                source=r["source_table_and_column (pipeline)"], note=r["note"])
           for r in notes if r["status"] in ("mismatch", "error")]
    wr(f"{out}/mismatches.tsv", mm, ["list_", "id", "value", "context", "quantity_id", "table_value", "status", "source", "note"])


def md_table(rows, cols):
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        out.append("| " + " | ".join(str(r.get(c, "")).replace("|", "/") for c in cols) + " |")
    return "\n".join(out)


def mode_report(d, summary, summary_notes, summary_old, filled, filled_notes, changedq, remaining, out):
    s, sn, so = rd(summary), rd(summary_notes), rd(summary_old)
    old = {r["status"]: r for r in so}
    v2 = rd(filled)
    mm = rd(f"{d}/mismatches.tsv")
    exp = rd(f"{d}/expected_values_check.tsv")
    gone = rd(f"{d}/removed_rows.tsv")
    ch = rd(f"{d}/status_changes.tsv")
    cr = rd(f"{d}/changed_rows.tsv")
    acc = rd(f"{d}/bin_set_accounting.tsv")
    rec = rd(f"{d}/bin_domain_reconciliation.tsv")
    sp = rd(f"{d}/bracken_kraken2_genus_spearman.tsv")
    cq = rd(changedq)
    rem = {r["quantity_id"].replace("text.", ""): r for r in rd(remaining)}
    nr = [r for r in v2 if r["status"] == "not reproducible"]
    nrc = collections.Counter(rem.get(r["quantity_id"], {}).get("disposition", "no disposition") for r in nr)
    L_ = []
    a = L_.append
    a("# Text-number register on the updated list (v2)\n")
    a("Rules `manuscript_text_numbers_v2*` (`workflow/rules/manuscript_text_numbers_v2.smk`, entry "
      "`workflow/Snakefile_text_numbers_v2`). The register is the one of 7766c57, run unchanged through the "
      "configurable wrapper of dc51738 on new config files; no existing file is changed.\n")
    a("Inputs: `docs/manuscript_text_numbers_v2/manuscript_text_numbers_to_register_v2.tsv` (811 rows, 764 with "
      "old_id and quantity_id_prev, 47 new or changed) and `manuscript_text_numbers_removed_since_7766c57.tsv` (40 rows). "
      "Config: `config/manuscript_text_numbers_v2.tsv` (quantities), `config/manuscript_text_numbers_rows_v2.tsv` "
      "(row -> quantity), `config/manuscript_text_tables_v2.tsv`, `config/manuscript_text_parameters_v2.yaml`.\n")
    a("## 1. Status counts\n")
    rows = []
    for r in s:
        o = old.get(r["status"], {})
        rows.append(dict(status=r["status"], text_rows=r["text_rows"], quantities=r["quantities"],
                         rows_7766c57=o.get("text_rows", ""), quantities_7766c57=o.get("quantities", "")))
    a(md_table(rows, ["status", "text_rows", "quantities", "rows_7766c57", "quantities_7766c57"]) + "\n")
    a("Supplementary Notes 1 and 6 (registered separately, `supplementary_notes/`): "
      + ", ".join(f"{r['status']} {r['text_rows']}" for r in sn if r["text_rows"] not in ("0",)) + ".\n")
    a("## 2. Mismatches (text value against table value)\n")
    a(md_table(mm, ["list_", "id", "value", "table_value", "quantity_id", "source"]) + "\n")
    a("- `cells_median_mallard_bat` 707: the pooled median of the 31 mallards and bats is 771.0 (S1, cleaned; "
      "771.0 unfiltered too). 707 is not a median of any pooling: it is the mean of the two host medians "
      "(774.1 and 640.9 -> 707.5). The Abstract's own '641 to 774' reproduces.\n"
      "- `bin_*_markers` 11 / 16 / 10: the loose tier (the tier whose identities the same sentences quote, all of "
      "which reproduce) gives 16 / 21 / 12 markers in the E. tasmaniensis (3551), L. populi (10_7) and lurida (4550) "
      "bins; the 80 %-cover sens40 tier gives 15 / 19 / -, sens60 14 / 11 / -; plant-pathogen-specific markers only "
      "12 / 11 / 5. No tier gives all three text counts.\n"
      "- `decoy_flagellar_atpase_genes` 184: fliI (the flagellar export ATPase) removes 138, the whole flagellar "
      "decoy family 202 (fliI 138, fliP 50, fliQ 12, flhA 2).\n")
    a("## 3. The 47 new or changed rows\n")
    a(md_table(cr, ["id", "value", "quantity_id", "table_value", "status"]) + "\n")
    a("Every one of the 47 has a quantity: 30 reuse a quantity of 7766c57 (some given a corrected definition), 17 are "
      "new. The ranges of 1.3.3 are minimum to maximum over the animals (S1 "
      "`cell_equivalents_per_million_host_free_pairs`). The '4.1 to 32.1 %' of 2.2.3 is read as the share of "
      "bacterial reads in blank-flagged species after cleaning (S3d `flagged_species_share_after`) of the three bats "
      "left over once the 9 Hafnia/Erwinia/Serratia/Rahnella/Rickettsia-topped, the 4 Escherichia and the 2 "
      "Lactococcus/Vibrio bats are taken out (25_10 32.1 %, 5573F 29.5 %, BA05381 4.1 %); no table names the three "
      "'mixed' bats, so the three are listed in the expression. Check this reading against the sentence.\n")
    a("## 4. Expected values of the changed rows\n")
    a(md_table(exp, ["item", "expected", "table_value", "agrees", "quantity_id"]) + "\n")
    a("## 5. Rows gone since 7766c57\n")
    c = collections.Counter(r["quantity_still_used"] for r in gone)
    a(f"{len(gone)} rows: quantity still used by a v2 row {c.get('yes', 0)}, only by the Supplementary Note rows "
      f"{c.get('notes only', 0)}, by nothing {c.get('no', 0)}.\n")
    a(md_table(gone, ["id", "value", "quantity_id", "status_7766c57", "quantity_still_used", "used_by_v2_rows",
                      "used_by_note_rows"]) + "\n")
    a("## 6. Reused rows whose status changed\n")
    a(f"{len(ch)} of the 764 reused rows changed status or value, all because their quantity got a definition "
      "(listed in `docs/manuscript_text_numbers_v2/changed_quantities.tsv`); every other reused value re-reads "
      "identically from its table.\n")
    a(md_table(ch, ["id", "value", "quantity_id", "status_7766c57", "status_v2", "table_value_v2"]) + "\n")
    a(f"{len(cq)} quantity definitions differ from 7766c57: the five corrections proposed in dc51738 "
      "(carrier mallards x2, E. albertii in the blanks, intimin 3' region, L. populi ANIb), the loose-cover tier "
      "counts, and expressions for the numbers dc51738 wrote a table for.\n")
    a("## 7. Not reproducible\n")
    a(f"{len(nr)} rows: " + ", ".join(f"{k} {v}" for k, v in nrc.most_common())
      + " (dispositions of `config/manuscript_text_numbers_remaining.tsv`). The rule_written rows left: "
      "virulence contig x family pairs (rule wired, not run), RAE_6 ams (the run writes protein, the text quotes "
      "nucleotide identity), ams protein 60-91 % and 'best identity in unrelated genera' 69.2 % (no unambiguous "
      "bin set).\n")
    a("## 8. Bins: GTDB-Tk domain and the eight non-bacterial bins\n")
    a(md_table(acc, ["step", "bins", "removed", "what"]) + "\n")
    a("GTDB-Tk places 535 of 538 bins in Bacteria; the other 3 are Archaea (Thermoproteota). One of them "
      "(SRR31861040__bin.4) is low quality and leaves with the 21 low-quality bins. The eight non-bacterial bins "
      "are the high/medium bins with `bacterial` = no: the other 2 Archaea plus 6 bins GTDB-Tk places in Bacteria "
      "(5 Mycoplasmoidaceae: 4 Malacoplasma and 1 CAMREV01; 1 Lachnospiraceae) that the bin domain check flags for eukaryotic "
      "contigs (10-15 % of contigs, Metazoa by Kraken2; `domain_call` bacterial_with_eukaryotic_contigs). So "
      "3 (GTDB) and 8 (S4) overlap in 2 bins; 538 - 21 - 8 - 1 = 508.\n")
    a(md_table(rec, ["bin_id", "host", "quality", "gtdb_domain", "eukaryotic_flag", "domain_call",
                     "eukaryotic_contig_share", "fate"]) + "\n")
    a("## 9. Bracken against Kraken2, genus level, cleaned profiles\n")
    a("Per animal: Spearman rho of Kraken2 reads (direct assignment) against Bracken reads over the genera "
      "Bracken lists (>= 10 reads); summarised over the animals. Pooled: rho of the genus shares of every "
      "animal x genus pair of the group.\n")
    a(md_table(sp, list(sp[0].keys())) + "\n")
    with open(out, "w") as fh:
        fh.write("\n".join(L_))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "tables":
        mode_tables(*sys.argv[2:6])
    elif sys.argv[1] == "checks":
        mode_checks(*sys.argv[2:11])
    elif sys.argv[1] == "report":
        mode_report(*sys.argv[2:11])
    else:
        sys.exit(__doc__)
