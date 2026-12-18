"""Patch 34 (17 December): what changed in S12aw when patch 29 moved from S12at to S12bf and S12bh.

usage: python3 -I names_changes_34.py BEFORE AFTER OUT_TSV

BEFORE is taxon_names.tsv as patch 29 wrote it before patch 34 (copy it aside before the run:
names_29/taxon_names_before_p34.tsv), AFTER the one patch 34 writes. A row is keyed by rank and NCBI taxon number,
or rank and name where there is no number. One output row per S12aw row that is new, gone, or whose `sources`
changed, with both `sources` values and the S12at / S12bf / S12bh flags; rows whose only change is the S12at tag
becoming S12bf or S12bh are marked so, the rest stand out. The column change itself (in_S12at out, in_S12bf and
in_S12bh in) is written as the first row. Standard library only.
"""
import csv
import sys

csv.field_size_limit(10 ** 9)


def read(path):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def key(r):
    return (r["rank"], r["ncbi_taxid"]) if r.get("ncbi_taxid") else (r["rank"], "name:" + (r["ncbi_name"] or r["gtdb_tk_name"]))


def kind(b, a):
    if b is None:
        return "new row"
    if a is None:
        return "row gone (named only by S12at)" if b.get("sources") == "S12at" else "row gone"
    rest_b = [s for s in b["sources"].split(";") if s and s != "S12at"]
    rest_a = [s for s in a["sources"].split(";") if s and s not in ("S12bf", "S12bh")]
    if rest_b == rest_a:
        return "S12at tag replaced" if "S12at" in b["sources"] else "S12bf or S12bh tag added"
    return "other sources changed"


def main(before, after, out):
    b_rows, a_rows = read(before), read(after)
    b, a = {key(r): r for r in b_rows}, {key(r): r for r in a_rows}
    b_cols, a_cols = list(b_rows[0]) if b_rows else [], list(a_rows[0]) if a_rows else []
    cols = ["change", "rank", "ncbi_name", "ncbi_taxid", "gtdb_tk_name", "sources_before", "sources_after",
            "in_S12at_before", "in_S12bf_after", "in_S12bh_after"]
    rows = [{"change": "columns", "ncbi_name": "removed: " + ",".join(c for c in b_cols if c not in a_cols)
             + "; added: " + ",".join(c for c in a_cols if c not in b_cols)}]
    for k in sorted(set(b) | set(a)):
        rb, ra = b.get(k), a.get(k)
        if rb and ra and rb.get("sources") == ra.get("sources"):
            continue
        r = ra or rb
        rows.append({"change": kind(rb, ra), "rank": r["rank"], "ncbi_name": r["ncbi_name"],
                     "ncbi_taxid": r["ncbi_taxid"], "gtdb_tk_name": r["gtdb_tk_name"],
                     "sources_before": (rb or {}).get("sources", ""), "sources_after": (ra or {}).get("sources", ""),
                     "in_S12at_before": (rb or {}).get("in_S12at", ""), "in_S12bf_after": (ra or {}).get("in_S12bf", ""),
                     "in_S12bh_after": (ra or {}).get("in_S12bh", "")})
    with open(out, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    n = {}
    for r in rows[1:]:
        n[r["change"]] = n.get(r["change"], 0) + 1
    print(f"S12aw rows before {len(b_rows)}, after {len(a_rows)}; {rows[0]['ncbi_name']}")
    for c, v in sorted(n.items()):
        print(f"  {c}: {v}")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
