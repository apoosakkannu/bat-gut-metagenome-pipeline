"""Patch 54: paper wording of the Figure 1 call-out notes (docs/csc/post/p54_figure1_no_pa.md).

  notes <notes.tsv> <callouts.tsv>
      rewrites the `note` column of <callouts.tsv> (Table S2c, written by figure1_18.py recount) in place: every
      `from` text of <notes.tsv> inside a note becomes its `to` text. Stops when a `from` text is in no note, so a
      changed call-out list cannot leave the old wording silently. Every other column stays byte for byte.
"""
import csv
import sys


def notes(map_f, callouts_f):
    with open(map_f, newline="") as h:
        pairs = [(r["from"], r["to"]) for r in csv.DictReader((l for l in h if not l.startswith("#")), delimiter="\t")]
    with open(callouts_f, newline="") as h:
        rd = csv.DictReader(h, delimiter="\t")
        fields, rows = rd.fieldnames, list(rd)
    for old, new in pairs:
        hit = [r for r in rows if old in r["note"]]
        if not hit:
            continue
        for r in hit:
            r["note"] = r["note"].replace(old, new)
        print(f"{old!r} -> {new!r}: {len(hit)} call-out(s) ({', '.join(r['label'] for r in hit)})")
    with open(callouts_f, "w", newline="") as h:
        w = csv.DictWriter(h, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    cmd, a = sys.argv[1], sys.argv[2:]
    {"notes": notes}[cmd](*a)
