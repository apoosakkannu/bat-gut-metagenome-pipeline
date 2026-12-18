"""Every numbered table of the numbering files in the manuscript folder, with a caption (patch 45).

The numbered tables are the rows of config/csc/post/paper_numbering*.tsv (kind `table`: Table N in main_tables/;
kind `additional`: Additional file N, Table SNx in supplementary_tables/Additional_file_N/), less the tables a later
table replaces (config/csc/post/replaced_tables_*.tsv). make_manuscript_folder.sh uses this script three times:

  numbered             the file names of every numbered table, one per line (.tsv, and .tsv.gz where the
                       numbering's source is gzip): a table in a patch folder whose captions.tsv does not list it
                       (S17k, which patch 37 copies from a target of its own) is still copied when it is numbered
  captions <folder>    a captions table (file, label, title, source, version) for the numbered tables in the folder
                       that no captions_*.tsv of the folder lists, with the numbering file's title
  check <folder>       one row per numbered table: number, file, numbered_in, in_folder, caption; exits 1 when a
                       table is missing from the folder or has no caption there

Standard library only.
"""
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# NUMBERING_CONF: another folder of numbering and replaced-table files (the tests use a small one)
CONF = os.environ.get("NUMBERING_CONF") or os.path.join(HERE, "..", "..", "..", "config", "csc", "post")


def rows(path):
    with open(path, encoding="utf-8", newline="") as h:
        return list(csv.DictReader((l for l in h if not l.startswith("#") and l.strip()), delimiter="\t"))


def replaced(conf=CONF):
    out = set()
    for path in sorted(glob.glob(os.path.join(conf, "replaced_tables_*.tsv"))):
        for r in rows(path):
            out.add((r["additional_file"], r["number"]))
    return out


def numbered(conf=CONF):
    """[{number, file, folder, label, title, numbered_in}] in numbering-file order, replaced tables left out."""
    gone, out, seen = replaced(conf), [], {}
    for path in sorted(glob.glob(os.path.join(conf, "paper_numbering*.tsv"))):
        for r in rows(path):
            ext = ".tsv.gz" if (r.get("source") or "").endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, folder, label = f"Table_{r['number']}{ext}", "main_tables", f"Table {r['number']}"
            elif r["kind"] == "additional":
                if (r["additional_file"], r["number"]) in gone:
                    continue
                af = r["additional_file"]
                name = f"Additional_file_{af}_Table_{r['number']}{ext}"
                folder = f"supplementary_tables/Additional_file_{af}"
                label = f"Additional file {af}: Table {r['number']}"
            else:
                sys.exit(f"{path}: kind {r['kind']!r} of {r['number']} is not table or additional")
            if name in seen:
                sys.exit(f"{name} is numbered twice: {seen[name]} and {os.path.basename(path)}")
            seen[name] = os.path.basename(path)
            out.append({"number": r["number"], "file": name, "folder": folder, "label": label,
                        "title": r.get("title") or "", "numbered_in": os.path.basename(path)})
    return out


def captioned(folder):
    """The file names the folder's caption tables list."""
    out = set()
    for path in sorted(glob.glob(os.path.join(folder, "captions", "captions_*.tsv"))):
        for r in rows(path):
            if r.get("file"):
                out.add(r["file"])
    return out


def main(argv):
    if argv == ["numbered"]:
        for t in numbered():
            print(t["file"])
        return
    if len(argv) == 2 and argv[0] == "captions":
        have = captioned(argv[1])
        w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "label", "title", "source", "version"])
        for t in numbered():
            if t["file"] not in have and os.path.exists(os.path.join(argv[1], t["folder"], t["file"])):
                w.writerow([t["file"], t["label"], t["title"], t["numbered_in"], "caption from the numbering file"])
        return
    if len(argv) == 2 and argv[0] == "check":
        have, bad = captioned(argv[1]), 0
        w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        w.writerow(["number", "file", "numbered_in", "in_folder", "caption"])
        for t in numbered():
            there = os.path.exists(os.path.join(argv[1], t["folder"], t["file"]))
            cap = t["file"] in have
            bad += not (there and cap)
            w.writerow([t["number"], f"{t['folder']}/{t['file']}", t["numbered_in"],
                        "yes" if there else "MISSING", "yes" if cap else "MISSING"])
        print(f"numbering check: {bad} numbered table(s) missing or without a caption", file=sys.stderr)
        sys.exit(1 if bad else 0)
    sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
