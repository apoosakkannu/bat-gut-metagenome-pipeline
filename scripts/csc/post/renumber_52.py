"""Patch 52: the manuscript folder renumbered for the journal limit of six figures and tables (Anbu, 2026-12-18).

make_manuscript_folder.sh is NOT run: the folder holds hand edits it would undo. This script only moves, renames and
copies files of the folder and edits the figure and table numbers in its text files. No table value changes.

  plan  <manuscript> <figure2_52 dir> <out dir>   dry run: writes nothing in the folder; <out dir>/renumber_52_plan.tsv
                                                  (every file operation), renumber_52_xrefs.tsv (every figure/table
                                                  number in the folder's text and what it becomes), the new captions
                                                  (Figure_2_legend.txt, captions_renumber_52.tsv) and the S1b column
                                                  file as they would be written; exits 1 when the folder is not as
                                                  expected (a source missing, a target already there)
  apply <manuscript> <figure2_52 dir>             the same operations; every file it moves, replaces or edits is first
                                                  copied to <manuscript>/_old_copies/renumber_52/ (same relative path),
                                                  INDEX.tsv too, and the log goes to <manuscript>/_build/; stops
                                                  without a change when that backup folder already exists

The operations:
 1. main_tables/Table_1.tsv (the by-diet summary) -> supplementary_tables/Additional_file_1/Additional_file_1_Table_S1b.tsv,
    byte for byte, with a column file Additional_file_1_Table_S1b.columns.tsv (column, description, source; written
    from the table's header unless the folder has a Table_1.columns.tsv, which is moved); captions/Table_1_caption.txt
    becomes the S1b row of captions/captions_renumber_52.tsv, "Table 1." taken off, "Source: Supplementary Tables S1
    and S4." at its end; a Table_1.tsv row of another captions_*.tsv (the replaced first-pipeline Table 1) is dropped.
 2. main_tables/Table_2.* -> Table_1.*, Table_3.* -> Table_2.*; their rows in captions/captions_*.tsv (file and
    label) and captions/Table_<n>_caption.txt files likewise. A Table_4 or higher is reported and left alone.
 3. figures/Figure_2.* and Figure_3.* are retired (to _old_copies/renumber_52/), the three-panel figure of rule
    post_figure2_52 becomes Figure_2.png/.pdf; Figure_4.* -> Figure_3.*, Figure_5.* -> Figure_4.*, with their legend
    files. captions/Figure_2_legend.txt = "Figure 2. Pathogens and plant-pathogen markers." and the panel texts
    (A) = the old Figure 2 legend after "Figure 2. ", (B) and (C) = the (A) and (B) texts of the old Figure 3 legend.
 4. Numbers in the text (captions, column files, table cells; .tsv/.txt, not .gz): Table 1 -> Table S1b, Table 2 ->
    Table 1, Table 3 -> Table 2; Figure 2 -> Figure 2A; Figure 3 -> Figure 2B-C, Figure 3A -> 2B, 3B -> 2C;
    Figure 4 -> 3, Figure 5 -> 4 (panel letters kept). One pass, so 4 -> 3 is never read again as 3. "Tables 2 and 3",
    "Figures 4 and 5", an old Figure 2B (the panel patch 43 dropped) and a Figure 6 or higher are listed as `by hand`
    and not changed. Supplementary numbers (Table S1, Figure S1) are never touched.
 5. INDEX.tsv: renamed files take their new path (copied_from kept), retired files leave, new files are added.
After apply: wording_44.py check and numbering_45.py check of the folder -> _build/wording_check_52.tsv and
_build/numbering_check_52.tsv, reported, never stopping (the numbering files still number the first pipeline's
Tables 1-5). Standard library only.
"""
import csv
import datetime
import glob
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TITLE2 = "Figure 2. Pathogens and plant-pathogen markers."
S1B = "Additional_file_1_Table_S1b"
S1B_DIR = "supplementary_tables/Additional_file_1"
S1B_SOURCE = "Source: Supplementary Tables S1 and S4."
TABLE_MAP = {"1": "S1b", "2": "1", "3": "2"}
FIG_MAP = {"2": "2", "3": "2", "4": "3", "5": "4"}
TEXT_DIRS = ["main_tables", "supplementary_tables", "captions"]
CAPTION_COLS = ["file", "label", "title", "source", "version"]


def die(msg):
    sys.exit(f"renumber_52: {msg}")


# ---- step 4: the numbers in the text --------------------------------------------------------------------------------
XREF = re.compile(r"(?<![\w])(?P<word>Tables?|Figures?|Figs?\.)\s(?P<num>\d+)(?P<pan>[A-Z](?:(?:-|–|, | and )[A-Z])*)?"
                  r"(?![\w])(?P<more>(?:,\s|\s(?:and|to|-|–)\s)\d)?")


def shift_letters(pan):
    return re.sub(r"[A-Z]", lambda m: chr(ord(m.group(0)) + 1), pan)


def xref_one(m):
    """(new text or None, note) for one number in the text."""
    word, num, pan, more = m.group("word"), m.group("num"), m.group("pan") or "", m.group("more")
    if word.startswith("Table"):
        if num not in TABLE_MAP:
            return None, ""
        if word == "Tables" or more:
            return None, "by hand: several tables"
        return f"Table {TABLE_MAP[num]}{pan}", ""
    if num == "1":
        return None, ""
    if num not in FIG_MAP:
        return None, f"by hand: Figure {num} is not a figure of the new numbering"
    if word in ("Figures", "Figs.") or more:
        return None, "by hand: several figures"
    w = "Fig." if word.startswith("Fig.") else "Figure"
    if num == "2":
        if pan and pan != "A":
            return None, "by hand: a panel of the old Figure 2 other than A (patch 43 dropped panel B)"
        return f"{w} 2A", ""
    if num == "3":
        return (f"{w} 2{shift_letters(pan)}" if pan else f"{w} 2B-C"), ""
    return f"{w} {FIG_MAP[num]}{pan}", ""


def xref_text(text):
    """The text with its numbers changed, and [(old, new or '', note)] for every number of steps 2-4 it holds."""
    hits = []

    def sub(m):
        new, note = xref_one(m)
        more = m.group("more") or ""
        old = m.group(0)[:len(m.group(0)) - len(more)]
        if new == old:
            return m.group(0)
        if new is None:
            if note:
                hits.append((m.group(0), "", note))
            return m.group(0)
        hits.append((old, new, ""))
        return new + more
    return XREF.sub(sub, text), hits


def text_files(m):
    out = []
    for d in TEXT_DIRS:
        for p in sorted(glob.glob(os.path.join(m, d, "**", "*"), recursive=True)):
            if os.path.isfile(p) and p.endswith((".tsv", ".txt", ".csv")):
                out.append(os.path.relpath(p, m))
    return out


# ---- the plan -------------------------------------------------------------------------------------------------------
def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        return list(r.fieldnames or []), list(r)


def write_tsv(path, cols, rows):
    with open(path + ".part", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)


def stems(m, folder, stem):
    """Files folder/<stem>.<ext> and folder/<stem>_<suffix> (Figure_4.png, Table_2.columns.tsv, Figure_4_legend.txt)."""
    return sorted(os.path.relpath(p, m) for p in glob.glob(os.path.join(m, folder, stem + "*"))
                  if re.fullmatch(re.escape(stem) + r"([._].*)?", os.path.basename(p)))


def s1b_columns(m, table):
    _cols, _rows = read_tsv(os.path.join(m, table))
    if not _cols:
        die(f"{table} has no header")
    src = "Supplementary Table S1; the bacterial bin rows also Supplementary Table S4"
    out = [{"column": _cols[0], "description": "Row: the quantity counted, over the animals of each column (a count, "
            "n (%), or median (range), as the row says). The Supplementary Table S1 column each row is counted from "
            "is named in the description of that column in Table S1.", "source": src}]
    for c in _cols[1:]:
        what = ("all animals of the study, every diet group together" if c.strip().lower() == "all animals"
                else f"the animals of the diet group {c}")
        out.append({"column": c, "description": f"The row's value for {what}; the number of animals is the Animals "
                    "row.", "source": src})
    return out


def s1b_caption(text):
    t = text.strip()
    t2 = re.sub(r"^Table 1\.\s*", "", t)
    if t2 == t:
        die("captions/Table_1_caption.txt does not start with 'Table 1.'")
    t2 = re.sub(r"\s+", " ", t2)
    if re.search(r"Source:[^.]*\.", t2):
        t2 = re.sub(r"Source:[^.]*\.", S1B_SOURCE, t2, count=1)
    else:
        t2 = t2.rstrip(".") + ". " + S1B_SOURCE
    return t2


def figure2_caption(m):
    p2, p3 = os.path.join(m, "captions/Figure_2_legend.txt"), os.path.join(m, "captions/Figure_3_legend.txt")
    for p in (p2, p3):
        if not os.path.exists(p):
            die(f"{os.path.relpath(p, m)} is missing: the panel texts come from it")
    t2 = open(p2, encoding="utf-8").read().strip()
    t3 = open(p3, encoding="utf-8").read().strip()
    if not t2.startswith("Figure 2. "):
        die("captions/Figure_2_legend.txt does not start with 'Figure 2. '")
    a = t2[len("Figure 2. "):].strip()
    mm = re.search(r"(?:^|\n)\(A\)\s*(?P<a>.*?)\n\(B\)\s*(?P<b>.*)\Z", t3, re.S)
    if not t3.startswith("Figure 3.") or not mm:
        die("captions/Figure_3_legend.txt is not 'Figure 3. <title>' with an (A) line and a (B) line")
    b, c = mm.group("a").strip(), mm.group("b").strip()
    return f"{TITLE2}\n(A) {a}\n(B) {b}\n(C) {c}\n"


def build(m, fig2):
    """[(op, src, dst, note)] and the new files {relpath: text}; problems [text]."""
    ops, new, problems, notes = [], {}, [], []
    have = lambda r: os.path.exists(os.path.join(m, r))
    # 1. Table 1 -> S1b
    t1 = stems(m, "main_tables", "Table_1")
    if "main_tables/Table_1.tsv" not in t1:
        problems.append("main_tables/Table_1.tsv is missing")
    for r in t1:
        dst = f"{S1B_DIR}/{S1B}{os.path.basename(r)[len('Table_1'):]}"
        ops.append(("move", r, dst, "step 1: Table 1 becomes Supplementary Table S1b, unchanged"))
    if "main_tables/Table_1.tsv" in t1 and "main_tables/Table_1.columns.tsv" not in t1:
        cols = s1b_columns(m, "main_tables/Table_1.tsv")
        new[f"{S1B_DIR}/{S1B}.columns.tsv"] = ("tsv", ["column", "description", "source"], cols)
        ops.append(("write", "", f"{S1B_DIR}/{S1B}.columns.tsv", f"step 1: S1b column file, {len(cols)} columns"))
    if have("captions/Table_1_caption.txt"):
        cap = s1b_caption(open(os.path.join(m, "captions/Table_1_caption.txt"), encoding="utf-8").read())
        new["captions/captions_renumber_52.tsv"] = ("tsv", CAPTION_COLS, [
            {"file": f"{S1B}.tsv", "label": "Additional file 1: Table S1b", "title": cap,
             "source": "captions/Table_1_caption.txt", "version": "patch 52: Table 1 renumbered as Table S1b"}])
        ops.append(("retire", "captions/Table_1_caption.txt", "", "step 1: now the S1b row of captions_renumber_52.tsv"))
        ops.append(("write", "", "captions/captions_renumber_52.tsv", "step 1: the caption of Table S1b"))
    else:
        problems.append("captions/Table_1_caption.txt is missing")
    # 2. Table 2 -> 1, Table 3 -> 2
    for old, nw in (("2", "1"), ("3", "2")):
        rs = stems(m, "main_tables", f"Table_{old}")
        if f"main_tables/Table_{old}.tsv" not in rs:
            problems.append(f"main_tables/Table_{old}.tsv is missing")
        for r in rs + stems(m, "captions", f"Table_{old}"):
            ops.append(("move", r, r.replace(f"Table_{old}", f"Table_{nw}", 1), f"step 2: Table {old} becomes Table {nw}"))
    for r in sorted(glob.glob(os.path.join(m, "main_tables", "Table_*"))):
        n = re.match(r"Table_(\d+)", os.path.basename(r))
        if n and int(n.group(1)) >= 4:
            notes.append(f"left as is (not in the request): {os.path.relpath(r, m)}")
    for p in sorted(glob.glob(os.path.join(m, "captions", "captions_*.tsv"))):
        _c, rows = read_tsv(p)
        hit = [r["file"] for r in rows if r.get("file") in ("Table_1.tsv", "Table_2.tsv", "Table_3.tsv")]
        if hit:
            ops.append(("captions", os.path.relpath(p, m), "", "step 2: rows " + ", ".join(hit) + " -> "
                        + ", ".join({"Table_1.tsv": "dropped (now S1b)", "Table_2.tsv": "Table_1.tsv",
                                     "Table_3.tsv": "Table_2.tsv"}[h] for h in hit)))
    # 3. figures
    for n in ("2", "3"):
        rs = stems(m, "figures", f"Figure_{n}")
        if f"figures/Figure_{n}.png" not in rs:
            problems.append(f"figures/Figure_{n}.png is missing")
        for r in rs + stems(m, "captions", f"Figure_{n}"):
            ops.append(("retire", r, "", f"step 3: old Figure {n}, now panel{' A' if n == '2' else 's B and C'} of Figure 2"))
    for e in ("png", "pdf"):
        src = os.path.join(fig2, f"figure_2.{e}")
        if not os.path.exists(src):
            problems.append(f"{src} is not drawn yet (rule post_figure2_52)")
        ops.append(("copy", src, f"figures/Figure_2.{e}", "step 3: the three-panel Figure 2"))
    try:
        new["captions/Figure_2_legend.txt"] = ("txt", figure2_caption(m))
        ops.append(("write", "", "captions/Figure_2_legend.txt", "step 3: caption from the old Figure 2 and 3 legends"))
    except SystemExit as e:
        problems.append(str(e))
    for old, nw in (("4", "3"), ("5", "4")):
        rs = stems(m, "figures", f"Figure_{old}") + stems(m, "captions", f"Figure_{old}")
        if f"figures/Figure_{old}.png" not in rs:
            problems.append(f"figures/Figure_{old}.png is missing")
        for r in rs:
            ops.append(("move", r, r.replace(f"Figure_{old}", f"Figure_{nw}", 1), f"step 3: Figure {old} becomes Figure {nw}"))
    for r in sorted(glob.glob(os.path.join(m, "figures", "Figure_*"))):
        n = re.match(r"Figure_(\d+)", os.path.basename(r))
        if n and int(n.group(1)) >= 6:
            notes.append(f"left as is (not in the request): {os.path.relpath(r, m)}")
    # targets: free, or freed by an operation that runs before
    leaving = {s for op, s, _d, _n in ops if op in ("move", "retire")}
    for op, s, d, _n in ops:
        if op in ("move", "copy", "write") and d and have(d) and d not in leaving:
            problems.append(f"{d} is already in the folder ({op} {s or 'new'})")
    if os.path.exists(os.path.join(m, "_old_copies", "renumber_52")):
        problems.append("_old_copies/renumber_52/ exists: patch 52 was applied to this folder already")
    return ops, new, problems, notes


def xref_plan(m, ops, new):
    """Every number in the folder's text (as it will be after the file operations) and what it becomes."""
    rename = {s: d for op, s, d, _n in ops if op == "move"}
    gone = {s for op, s, _d, _n in ops if op == "retire"}
    rows = []
    for r in text_files(m):
        if r in gone or r == "captions/Figure_2_legend.txt":
            continue
        _new, hits = xref_text(open(os.path.join(m, r), encoding="utf-8", errors="replace").read())
        rows += [{"file": rename.get(r, r), "old": o, "new": nw, "note": note or "changed"} for o, nw, note in hits]
    for r, spec in new.items():
        if spec[0] == "tsv":
            text = "\n".join("\t".join(str(x.get(c, "")) for c in spec[1]) for x in spec[2])
            if r == "captions/captions_renumber_52.tsv":
                continue  # the S1b caption is written as it is to be
        else:
            continue  # the new Figure 2 caption: its panel texts stay as in the old captions
        _new, hits = xref_text(text)
        rows += [{"file": r, "old": o, "new": nw, "note": note or "changed"} for o, nw, note in hits]
    return rows


# ---- writing --------------------------------------------------------------------------------------------------------
def write_new(path, spec):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if spec[0] == "tsv":
        write_tsv(path, spec[1], spec[2])
    else:
        with open(path, "w", encoding="utf-8") as h:
            h.write(spec[1])


def apply(m, fig2):
    ops, new, problems, notes = build(m, fig2)
    if problems:
        die("nothing changed:\n  " + "\n  ".join(problems))
    bk = os.path.join(m, "_old_copies", "renumber_52")
    os.makedirs(os.path.join(m, "_build"), exist_ok=True)
    log = []

    def backup(r):
        if os.path.exists(os.path.join(m, r)) and not os.path.exists(os.path.join(bk, r)):
            os.makedirs(os.path.dirname(os.path.join(bk, r)), exist_ok=True)
            shutil.copy2(os.path.join(m, r), os.path.join(bk, r))

    # everything this run will touch is copied first, INDEX.tsv and every text file whose numbers change too
    edits, gone = {}, {s for op, s, _d, _n in ops if op == "retire"}
    for r in text_files(m):
        if r in gone:
            continue
        new_text, hits = xref_text(open(os.path.join(m, r), encoding="utf-8").read())
        if any(nw for _o, nw, _n in hits):
            edits[r] = new_text
    for r in ["INDEX.tsv"] + [s for op, s, _d, _n in ops if op in ("move", "retire", "captions")] + list(edits):
        backup(r)
    index_cols, index = read_tsv(os.path.join(m, "INDEX.tsv"))
    by_file = {r["file"]: r for r in index}
    # retire, then move in plan order (Table_2 -> 1 runs before 3 -> 2), then copy and write
    for op, s, d, note in ops:
        if op == "retire":
            os.remove(os.path.join(m, s))
            by_file.pop(s, None)
            log.append((op, s, d, note))
    for op, s, d, note in ops:
        if op == "move":
            os.makedirs(os.path.dirname(os.path.join(m, d)), exist_ok=True)
            os.replace(os.path.join(m, s), os.path.join(m, d))
            if s in edits:
                edits[d] = edits.pop(s)
            row = by_file.pop(s, {"copied_from": f"{s} (not in INDEX.tsv)", "source_modified": ""})
            by_file[d] = {**row, "file": d}
            log.append((op, s, d, note))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    for op, s, d, note in ops:
        if op == "copy":
            subprocess.run([sys.executable, "-I", os.path.join(HERE, "wording_44.py"), "copy", s, os.path.join(m, d)],
                           check=True)
            by_file[d] = {"file": d, "copied_from": s,
                          "source_modified": datetime.datetime.fromtimestamp(os.path.getmtime(s)).strftime("%Y-%m-%d %H:%M")}
            log.append((op, s, d, note))
    # the numbers in the text (after the moves, so a moved file is edited under its new name)
    for r, text in edits.items():
        with open(os.path.join(m, r) + ".part", "w", encoding="utf-8") as h:
            h.write(text)
        os.replace(os.path.join(m, r) + ".part", os.path.join(m, r))
        log.append(("numbers", r, "", "step 4"))
    # caption tables: Table_1.tsv rows dropped, Table_2/3 renamed (the labels were changed by step 4)
    for op, s, d, note in ops:
        if op == "captions":
            cols, rows = read_tsv(os.path.join(m, s))
            out = []
            for r in rows:
                if r.get("file") == "Table_1.tsv":
                    continue
                if r.get("file") in ("Table_2.tsv", "Table_3.tsv"):
                    r["file"] = {"Table_2.tsv": "Table_1.tsv", "Table_3.tsv": "Table_2.tsv"}[r["file"]]
                out.append(r)
            write_tsv(os.path.join(m, s), cols, out)
            log.append((op, s, d, note))
    for op, s, d, note in ops:
        if op == "write":
            tmp = os.path.join(m, "_build", "renumber_52_" + os.path.basename(d))
            spec = new[d]
            if spec[0] == "tsv" and d != "captions/captions_renumber_52.tsv":
                spec = ("tsv", spec[1], [{k: xref_text(str(v))[0] for k, v in x.items()} for x in spec[2]])
            write_new(tmp, spec)
            subprocess.run([sys.executable, "-I", os.path.join(HERE, "wording_44.py"), "copy", tmp, os.path.join(m, d)],
                           check=True)
            by_file[d] = {"file": d, "copied_from": f"renumber_52.py ({note})", "source_modified": now}
            log.append((op, s, d, note))
    write_tsv(os.path.join(m, "INDEX.tsv"), index_cols, sorted(by_file.values(), key=lambda r: r["file"]))
    write_tsv(os.path.join(m, "_build", "renumber_52_log.tsv"), ["op", "src", "dst", "note"],
              [dict(zip(["op", "src", "dst", "note"], x)) for x in log])
    rc_w = subprocess.run([sys.executable, "-I", os.path.join(HERE, "wording_44.py"), "check"]
                          + [os.path.join(m, d) for d in TEXT_DIRS],
                          stdout=open(os.path.join(m, "_build", "wording_check_52.tsv"), "w")).returncode
    rc_n = subprocess.run([sys.executable, "-I", os.path.join(HERE, "numbering_45.py"), "check", m],
                          stdout=open(os.path.join(m, "_build", "numbering_check_52.tsv"), "w")).returncode
    print(f"patch 52 applied: {len(log)} operations ({len(edits)} text files with changed numbers); backup in "
          f"{bk}; log {m}/_build/renumber_52_log.tsv")
    print(f"wording check: {'clean' if rc_w == 0 else 'hits in _build/wording_check_52.tsv'}; numbering check: "
          f"{'clean' if rc_n == 0 else 'MISSING rows in _build/numbering_check_52.tsv (expected for Tables 3-5)'}")
    for n in notes:
        print(n)


def plan(m, fig2, out):
    ops, new, problems, notes = build(m, fig2)
    os.makedirs(out, exist_ok=True)
    write_tsv(f"{out}/renumber_52_plan.tsv", ["op", "src", "dst", "note"],
              [dict(zip(["op", "src", "dst", "note"], x)) for x in ops])
    xr = xref_plan(m, ops, new)
    write_tsv(f"{out}/renumber_52_xrefs.tsv", ["file", "old", "new", "note"], xr)
    for r, spec in new.items():
        write_new(os.path.join(out, "new", r), spec)
    counts = {}
    for op, *_ in ops:
        counts[op] = counts.get(op, 0) + 1
    print("plan: " + ", ".join(f"{v} {k}" for k, v in counts.items()) + f" -> {out}/renumber_52_plan.tsv")
    changed = [x for x in xr if x["note"] == "changed"]
    print(f"numbers in the text: {len(changed)} changed in {len({x['file'] for x in changed})} files, "
          f"{len(xr) - len(changed)} by hand -> {out}/renumber_52_xrefs.tsv")
    print(f"new captions and column file as they would be written: {out}/new/")
    for n in notes:
        print(n)
    for p in problems:
        print("PROBLEM: " + p)
    sys.exit(1 if problems else 0)


def main(argv):
    if len(argv) == 4 and argv[0] == "plan":
        plan(*argv[1:])
    elif len(argv) == 3 and argv[0] == "apply":
        apply(*argv[1:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
