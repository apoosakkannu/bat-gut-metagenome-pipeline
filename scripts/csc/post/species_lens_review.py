"""Species-to-lens table of a CSC set: the first manuscript's config/virulence_species_lens.tsv plus Anbu's review of
the source species the set's hits add.

virulence_lens.py labels every VFDB / Victors / E. coli set contig hit by the lens of its reference's source species
and stops on a species the table does not list (the first manuscript's table has the 18 species of its own hits).
The CSC set's hits will name more species, so, as for the MEGARes curation, the step is split in two:

  draft <stage3f dir> <runs file> <species lens tsv> <out dir>
      species_for_review.tsv  every (database, source species) of the set that the table does not list, with hits
                              and samples, counted exactly as virulence_lens.py meets them (blastn identity >= 90 %,
                              alignment >= 80 % of the reference, one hit per contig and reference, every contig), and
                              the CGE VirulenceFinder species groups of the set (passes_identity90_coverage80 = 1),
                              named as their database's config names them (S. aureus -> Staphylococcus aureus; a
                              genus-only group such as Listeria needs a row whose species cell is the genus);
      review_template.tsv     those species in the table's columns (genus, species, databases, proposed_lens,
                              reasoning, source_status, citations), proposed_lens empty.
  apply <species lens tsv> <out dir> <review tsv | none> <out table>
      the first manuscript's rows + the review rows; stops, listing them, while a species of species_for_review.tsv
      is not covered. Lens values: virulence_lens_common.DB_LABEL_VALUES.
Standard library + the first manuscript's virulence_source_species.py / virulence_lens_common.py.
"""
import csv
import gzip
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "workflow", "scripts"))
from virulence_lens_common import DB_LABEL_VALUES, species_lens  # noqa: E402
from virulence_source_species import source  # noqa: E402

csv.field_size_limit(10**9)
DBS = ("vfdb", "victors", "ecoli_vf")
COLS = ["genus", "species", "databases", "proposed_lens", "reasoning", "source_status", "citations"]


def vf_species(group):
    """Species names of one VirulenceFinder species group (its database config `name`)."""
    out = []
    for part in group.split(" & "):
        part = part.strip()
        if part.startswith("S. "):
            part = "Staphylococcus " + part[3:]
        out.append(part)
    return out


def write(path, cols, rows):
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)


def draft(s3f, runs_file, table, out):
    lens = species_lens(table)
    runs = [line.strip() for line in open(runs_file) if line.strip()]
    hits, samples = defaultdict(int), defaultdict(set)
    for run in runs:
        for db in DBS:
            path = f"{s3f}/runs/{run}/blastn_{db}/hits.tsv.gz"
            if not os.path.exists(path):
                continue
            seen = set()
            with gzip.open(path, "rt") as h:
                for line in h:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 12:
                        continue
                    length, slen = int(f[3]), int(f[5])
                    if not (float(f[2]) >= 90 and slen and length / slen >= 0.80):
                        continue
                    ref = f[1].split()[0]
                    if (f[0], ref) in seen:
                        continue
                    seen.add((f[0], ref))
                    _g, species, _b = source(db, f[12] if len(f) > 12 else f[1])
                    if species.lower() not in lens:
                        hits[(db, species or f[1])] += 1
                        samples[(db, species or f[1])].add(run)
        vf = f"{s3f}/runs/{run}/virulencefinder/hits.tsv"
        if os.path.exists(vf):
            for r in csv.DictReader(open(vf, newline=""), delimiter="\t"):
                if r["passes_identity90_coverage80"] != "1":
                    continue
                for sp in vf_species(r["species_group"]):
                    if sp.lower() not in lens:
                        hits[("virulencefinder", sp)] += 1
                        samples[("virulencefinder", sp)].add(run)
    rows = [{"database": db, "species": sp, "genus": sp.split()[0] if sp else "", "hits": n,
             "samples": len(samples[(db, sp)])} for (db, sp), n in sorted(hits.items(), key=lambda kv: -kv[1])]
    os.makedirs(out, exist_ok=True)
    write(f"{out}/species_for_review.tsv", ["database", "species", "genus", "hits", "samples"], rows)
    by_sp = defaultdict(set)
    for r in rows:
        by_sp[(r["genus"], r["species"])].add(r["database"])
    write(f"{out}/review_template.tsv", COLS, [{"genus": g, "species": s, "databases": ";".join(sorted(d)),
                                               "proposed_lens": "", "source_status": "CSC review"}
                                              for (g, s), d in sorted(by_sp.items())])
    print(f"{len(by_sp)} source species of the set are not in {table} ({sum(hits.values())} hits)")


def apply(table, out, review, out_table):
    with open(table, newline="") as h:
        rows = list(csv.DictReader(h, delimiter="\t"))
    revs = []
    if review != "none" and os.path.exists(review):
        with open(review, newline="") as h:
            revs = [r for r in csv.DictReader(h, delimiter="\t") if r.get("species")]
    for r in revs:
        if r["proposed_lens"].strip() not in DB_LABEL_VALUES:
            sys.exit(f"review row {r['species']!r}: lens {r['proposed_lens']!r} is not one of {sorted(DB_LABEL_VALUES)}")
    write(out_table + ".part", COLS, rows + revs)
    lens = species_lens(out_table + ".part")
    with open(f"{out}/species_for_review.tsv", newline="") as h:
        need = sorted({r["species"] for r in csv.DictReader(h, delimiter="\t") if r["species"].lower() not in lens})
    if need:
        os.remove(out_table + ".part")
        sys.exit(f"{len(need)} source species of this set have no lens in {table} nor in "
                 f"{review if review != 'none' else 'config/csc/post/virulence_species_lens_review.tsv'}: "
                 f"{', '.join(need)}\nCopy the rows from {out}/review_template.tsv into that file, fill proposed_lens "
                 f"(one of {sorted(DB_LABEL_VALUES)}), reasoning and citations, and run again.")
    os.replace(out_table + ".part", out_table)
    print(f"{len(rows)} first-manuscript rows + {len(revs)} review rows -> {out_table}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["draft"] and len(sys.argv) == 6:
        draft(*sys.argv[2:])
    elif sys.argv[1:2] == ["apply"] and len(sys.argv) == 6:
        apply(*sys.argv[2:])
    else:
        sys.exit(__doc__)
