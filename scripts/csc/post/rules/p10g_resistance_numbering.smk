"""Patch 10g: Additional file 15, the tables of the second paper's resistance section as patch 10e builds them from
contigs and bins alone, copied to a numbered folder with captions.

  post_contigs_only_paper_10g   config/csc/post/paper_numbering_patch10g.tsv: each row's table (patch 10e's level
                                comparison with contig and bin columns, the curated resistome hits and single-database
                                hits on patch 10e's read-free view, the acquired v3 / v5 by-animal tables, the
                                selected calls and Table 4 v2) copied to excluded_bins/contigs_only/paper_10g/, with
                                captions.tsv in the numbering file's order

Same contract as patches 7 to 10f: new files only; nothing is rebuilt and no existing output is rewritten. This file
sorts after p10e_contigs_only.smk, so it reads patch 10e's XB / XEO / XEOUT and rules directly.

Target: post_contigs_only_paper_10g (needs post_contigs_only_10e's tables; builds them if they are missing).
"""
XG = f"{XEOUT}/paper_10g"
NUMBERING_P10G = "config/csc/post/paper_numbering_patch10g.tsv"


def xg_rows(path=NUMBERING_P10G):
    with open(path, newline="") as h:
        return list(csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t"))


def xg_numbered_10g():
    """(numbering row, source path under excluded_bins/) of paper_numbering_patch10g.tsv."""
    return [(r, f"{XB}/{r['source']}") for r in xg_rows()]


localrules: post_contigs_only_paper_10g


rule post_contigs_only_paper_10g:
    """Additional file 15: patch 10e's resistance tables, numbered and captioned, in the numbering file's order."""
    input:
        tables=rules.post_contigs_only_10e.output,
        curated=[rules.post_xe_resistome_curated.output.hits_tsv,
                 rules.post_xe_resistome_curated.output.single_database_tsv],
        numbering=NUMBERING_P10G,
        sources=lambda wc: [src for _, src in xg_numbered_10g()],
    output:
        captions=f"{XG}/captions.tsv",
    run:
        import glob as _glob
        import shutil
        rows = xg_numbered_10g()
        mine = {(r["additional_file"], r["number"]) for r, _ in rows}
        for other in sorted(_glob.glob("config/csc/post/paper_numbering*.tsv")):
            if os.path.basename(other) == os.path.basename(NUMBERING_P10G):
                continue
            taken = {(r["additional_file"], r["number"]) for r in xg_rows(other) if r.get("additional_file")}
            if mine & taken:
                raise ValueError(f"table {sorted(mine & taken)} is also numbered in {other}")
        os.makedirs(XG, exist_ok=True)
        seen = set()
        caps = []
        for r, src in rows:
            ext = ".tsv.gz" if src.endswith(".tsv.gz") else ".tsv"
            if r["kind"] == "table":
                name, label = f"Table_{r['number']}{ext}", f"Table {r['number']}"
            else:
                name = f"Additional_file_{r['additional_file']}_Table_{r['number']}{ext}"
                label = f"Additional file {r['additional_file']}: Table {r['number']}"
            if name in seen:
                raise ValueError(f"two numbered tables are written as {name}: change a number in {NUMBERING_P10G}")
            seen.add(name)
            if "\n" in r["title"] or "\t" in r["title"]:
                raise ValueError(f"caption of {r['number']} is not one line")
            shutil.copyfile(src, f"{XG}/{name}")
            caps.append({"file": name, "label": label, "title": r["title"], "source": src,
                         "version": "patch 10e (contigs and bins only)"})
        with open(output.captions, "w", newline="") as h:
            w = csv.DictWriter(h, ["file", "label", "title", "source", "version"], delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(caps)
