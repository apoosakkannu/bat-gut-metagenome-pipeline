"""MEGARes curation of a CSC set: the first manuscript's rules on the set's own hits, plus Anbu's review of what is new.

The first manuscript built config/megares_curation.tsv in two steps: megares_curation_draft.py (one row per MEGARes
group hit, with data-derived flags and a proposed category) and megares_curation_apply.py (the review decisions of
2026-11-20..22, coded per group and accession). On a CSC set both run unchanged on the set's hits
(scripts/csc/post/firstms.py), which gives `applied.tsv`. This script then:

  compare <applied.tsv> <config/megares_curation.tsv> <out dir>
    new_groups_for_review.tsv   MEGARes groups hit in the set that have no row in the first manuscript's curation: the
                                draft's proposal under the first manuscript's rules, with the evidence columns the first
                                review used. These need a review row before the curation is used (`apply` stops).
    changed_groups.tsv          groups of both whose category or headline flag differs between the set and the first
                                manuscript (the data-derived flags, e.g. single database, or a draft proposal, follow
                                the set's hits). Not a stop; listed for review.
    first_ms_rows_added.tsv     first-manuscript rows of groups the set did not hit at all; they are kept in the set's
                                curation so that a ResFinder or CARD name keeps its reviewed category (and the
                                card_aliases.tsv check finds its group).
    review_template.tsv         the new groups in the review file's columns, prefilled with the draft's proposal.
  apply <applied.tsv> <config/megares_curation.tsv> <out dir> <review tsv | none> <out curation>
    the set's curation = applied.tsv + first_ms_rows_added + the review rows (config/csc/post/megares_curation_review.tsv:
    megares_group, megares_accession, category, headline, decision, category_reason [, native_on_mobile_element,
    gene_key, other_database_name]); every row of new_groups_for_review.tsv needs a review row with the same group,
    otherwise nothing is written and the missing groups are printed.
Standard library only.
"""
import csv
import os
import sys

csv.field_size_limit(10**9)
CATS = {"acquired", "intrinsic", "species_intrinsic", "not_resistance", "biocide_metal", "requires_mutation"}
EVIDENCE = ["megares_type", "megares_class", "megares_mechanism", "flag_mobile_element", "flag_regulator",
            "flag_requires_snp", "flag_biocide_metal_only", "flag_single_database", "supporting_databases_strict",
            "supporting_databases_any", "hits_any", "samples_any", "megares_origin", "megares_gene_role",
            "ncbi_top_genera", "ncbi_plasmid_chromosome", "contig_top_genera", "contig_plasmid_virus_chromosome",
            "in_resfinder_db", "confidence", "reason", "source"]
REVIEW = ["megares_group", "megares_accession", "category", "headline", "decision", "category_reason",
          "native_on_mobile_element", "gene_key", "other_database_name"]


def rd(path):
    with open(path, newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return list(r.fieldnames), list(r)


def write(path, cols, rows):
    with open(path + ".part", "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def key(r):
    return r["megares_group"], r["megares_accession"]


def compare(applied, first, out):
    acols, arows = rd(applied)
    _, frows = rd(first)
    fgroups = {r["megares_group"] for r in frows}
    fby = {key(r): r for r in frows}
    agroups = {r["megares_group"] for r in arows}
    new = [r for r in arows if r["megares_group"] not in fgroups]
    changed = []
    for r in arows:
        f = fby.get(key(r))
        if f and (f["category"], f["headline"]) != (r["category"], str(r["headline"])):
            changed.append({"megares_group": r["megares_group"], "megares_accession": r["megares_accession"],
                            "first_ms_category": f["category"], "first_ms_headline": f["headline"],
                            "first_ms_decision": f["decision"], "set_category": r["category"],
                            "set_headline": r["headline"], "set_decision": r["decision"],
                            "set_flag_single_database": r.get("flag_single_database", ""),
                            "first_ms_flag_single_database": f.get("flag_single_database", ""),
                            "set_hits_any": r.get("hits_any", ""), "set_samples_any": r.get("samples_any", "")})
    added = [dict(r, decision=f"{r['decision']} [first manuscript row; group not hit in this set]")
             for r in frows if r["megares_group"] not in agroups]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/new_groups_for_review.tsv", ["megares_group", "megares_accession", "category", "headline", "decision",
                                               "category_reason", "gene_key"] + EVIDENCE, new)
    write(f"{out}/changed_groups.tsv", list(changed[0]) if changed else ["megares_group"], changed)
    write(f"{out}/first_ms_rows_added.tsv", acols, added)
    write(f"{out}/review_template.tsv", REVIEW, [{**{c: r.get(c, "") for c in REVIEW},
                                                  "decision": "review: " + r["decision"]} for r in new])
    print(f"{len(arows)} curation rows from the set's hits; {len(new)} new MEGARes groups/rows for review, "
          f"{len(changed)} rows whose category or headline differs from the first manuscript, "
          f"{len(added)} first-manuscript rows of groups the set did not hit kept")


def apply(applied, first, out, review, out_cur):
    acols, arows = rd(applied)
    _, new = rd(f"{out}/new_groups_for_review.tsv")
    _, added = rd(f"{out}/first_ms_rows_added.tsv")
    rows = {key(r): r for r in arows}
    for r in added:
        rows.setdefault(key(r), r)
    revs = rd(review)[1] if review != "none" and os.path.exists(review) else []
    need = sorted({r["megares_group"] for r in new} - {r["megares_group"] for r in revs})
    if need:
        sys.exit(f"{len(need)} MEGARes group(s) new in this set have no review row in "
                 f"{review if review != 'none' else 'config/csc/post/megares_curation_review.tsv'}: {', '.join(need)}\n"
                 f"Copy the rows you accept from {out}/review_template.tsv (prefilled with the draft's proposal under the "
                 f"first manuscript's rules) into that file, change what the review decides, and run again.")
    for v in revs:
        if v["category"] not in CATS:
            sys.exit(f"review row {key(v)}: category {v['category']!r} is not one of {sorted(CATS)}")
        k = key(v)
        base = rows.get(k) or rows.get((v["megares_group"], ""))
        if base is None:
            print(f"review row {k}: group not hit in this set and not in the first manuscript's curation; skipped",
                  file=sys.stderr)
            continue
        r = dict(base)
        r.update({c: v[c] for c in REVIEW if c in v and v[c] != ""})
        r["headline"] = v.get("headline") or str(int(v["category"] == "acquired" and r.get("flag_single_database") != "1"))
        r["decision"] = f"CSC review: {v['decision']}"
        rows[k] = r
    out_rows = sorted(rows.values(), key=lambda r: (r["category"], r["megares_group"], r["megares_accession"]))
    write(out_cur, acols, out_rows)
    print(f"{len(out_rows)} curation rows ({len(revs)} review rows applied, {len(added)} first-manuscript rows kept) "
          f"-> {out_cur}")


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "compare":
        compare(*sys.argv[2:])
    elif len(sys.argv) == 7 and sys.argv[1] == "apply":
        apply(*sys.argv[2:])
    else:
        sys.exit(__doc__)
