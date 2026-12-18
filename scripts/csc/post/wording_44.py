"""Wording of the numbered tables, column descriptions and captions of the manuscript folder (patch 44).

The numbered supplementary tables must not name another manuscript or paper, pipeline patches or stages, internal
folder paths or (patch 46e) a person or assistant by name (Anbu, pipeline, Claude), or (patch 48) say set_b or
animal-pathogen, or (patch 50) name a column animal_pathogen_call. Most of that wording comes from inputs this patch
leaves alone: the base pipeline's curation and function-catalogue sources (config/megares_curation.tsv,
workflow/scripts/megares_curation_draft.py and megares_curation_apply.py, config/config.yaml
supplement_s5.catalogue_sources), this set's review files and caption
files (config/csc/post/megares_curation_review.tsv, config/csc/post/paper_numbering*.tsv) and the column dictionaries
of the scripts. Changing those would rerun every step downstream of them for no change in any number, and the first
manuscript's files are not this paper's to change. The rewording is therefore applied where the manuscript folder is
built, by make_manuscript_folder.sh, every time it runs, so it cannot come back after a rerun, and `check` stops the
build when a word is left.

  copy  <src> <dst>        copy one file into the manuscript folder with the rules of config/csc/post/wording_44.tsv;
                           a .png/.pdf (or any other non-text file) is copied byte for byte, and a text file no rule
                           changes is too
  check <dir> [<dir> ...]  every numbered table, column-description file and caption file under the folders; prints
                           file, line, column, word and context for each hit and exits 1 when there is one
  rules                    print the rules as read (a quick syntax check of the rules file)

Rules file (tab-separated, `#` lines are comments): scope, column, kind, old, new, note.
  scope   fnmatch pattern on the file name (not the folder), e.g. `*_Table_S15p.tsv`, `captions_*.tsv` or `*`
  column  `*` every cell including the header line; `@header` the header line only; a column name its body cells; for
          a .txt file only `*` rules apply, to the whole text
  kind    text (old is a literal substring), regex (Python re.sub; new may use \\1), allow (old is a regex whose
          matches the check does not report: literature `papers` in PubMed columns, for example; new is empty) or keep
          (patch 46: the body cells of the named column are neither reworded nor checked, for literature titles
          that must stay as published; old is `.*`, new is empty)
Web addresses (http://, https://, www. or a host name followed by a path, as in Slack-style <url|label> citations) are
never reported: `resources/` inside cfsph.iastate.edu/Products/resources/WallChart.pdf is part of the address.
Rules apply in file order, each to the result of the one before. Nothing is ever recomputed: a cell is changed only
by a rule, so a number or a category label changes only where a rule says so.
Standard library only.
"""
import fnmatch
import gzip
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RULES = os.path.join(HERE, "..", "..", "..", "config", "csc", "post", "wording_44.tsv")

# The words of the request (manuscript, paper, patch, Stage, set B, birds-bat, results/) plus the folder names that
# can only be internal paths. Patch 48: `analysis_set_b` of S13d is reworded too (bin_b_in_analysis_set), so every
# `set_b` is reported, and so is `animal-pathogen` (the paper's word is veterinary).
FORBIDDEN = re.compile(
    r"(?<![a-z])(?:manuscripts?|papers?|patch(?:es)?|stages?|first[_ ]?ms)(?![a-z])"
    r"|(?<![a-z])set[ _]b(?![a-z0-9])"
    r"|birds[-_ ]?bat"
    r"|(?<![a-z])(?:results|config|scripts|workflow|docs|resources|tables|post)/"
    r"|/home/|/scratch/|/projappl/|\.resi/|<set>|<sample>"
    # Patch 46e: no person's or assistant's name (Anbu, pipeline, Claude) in a numbered table, caption or column
    # description; a web address and a kept literature title are skipped as for every other word.
    r"|(?<![a-z])(?:anbu|resi|claude)(?![a-z])"
    r"|(?<![a-z])animal-pathogens?(?![a-z])"
    # Patch 50: a pathogen-call column says veterinary too (S14ag/S14ah animal_pathogen_call_S12bh)
    r"|(?<![a-z])animal_pathogen_call",
    re.I)
TEXT_EXT = (".tsv", ".tsv.gz", ".txt", ".csv")
# Patch 45: the host groups of this study are diet groups; a column description of host_group (or host) that still
# names the first study's bird and bat host species is reported too, in a column-description file only.
BIRD_HOSTS = re.compile(r"mallard|blackbird|black bird|wood[_ ]pigeon|nathusius", re.I)
HOST_COLUMNS = ("host_group",)


def read_rules(path=RULES):
    rules = []
    with open(path, encoding="utf-8") as h:
        for n, line in enumerate(h, 1):
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "scope":
                continue
            if len(f) < 5:
                sys.exit(f"{path}:{n}: needs scope, column, kind, old, new (got {len(f)} fields)")
            scope, column, kind, old, new = f[:5]
            if kind not in ("text", "regex", "allow", "keep"):
                sys.exit(f"{path}:{n}: kind {kind!r} is not text, regex, allow or keep")
            if kind == "keep" and column in ("*", "@header"):
                sys.exit(f"{path}:{n}: a keep rule names one column, not {column!r}")
            if not old:
                sys.exit(f"{path}:{n}: empty old")
            new = new.replace("\\t", " ")
            rx = re.compile(old) if kind in ("regex", "allow", "keep") else None
            rules.append({"line": n, "scope": scope, "column": column, "kind": kind, "old": old, "new": new, "rx": rx})
    return rules


def for_file(rules, name):
    return [r for r in rules if fnmatch.fnmatchcase(name, r["scope"])]


def kept(rules, column, header):
    """Is this a body cell of a column a keep rule leaves as it is (a published title, for example)?"""
    return column is not None and not header and any(
        r["kind"] == "keep" and r["column"] == column for r in rules)


def apply(rules, value, column, header):
    """`column` is the column name of a body cell, or None for a header cell / whole text."""
    if kept(rules, column, header):
        return value
    for r in rules:
        if r["kind"] in ("allow", "keep"):
            continue
        c = r["column"]
        if c == "*" or (c == "@header" and header) or (column is not None and not header and c == column):
            value = value.replace(r["old"], r["new"]) if r["kind"] == "text" else r["rx"].sub(r["new"], value)
    return value


def is_text(name):
    return name.endswith(TEXT_EXT)


def open_text(path, mode):
    if path.endswith(".gz"):
        return gzip.open(path, mode + "t", encoding="utf-8", newline="")
    return open(path, mode, encoding="utf-8", newline="")


def reword_lines(rules, lines, name):
    """The lines of one file with the rules applied; a line no rule changes comes back as it was."""
    if name.endswith(".txt"):
        text = "".join(lines)
        return [apply(rules, text, None, True)]
    out, cols = [], None
    for i, line in enumerate(lines):
        body, nl = (line[:-1], "\n") if line.endswith("\n") else (line, "")
        if body.endswith("\r"):
            body, nl = body[:-1], "\r" + nl
        cells = body.split("\t")
        if cols is None:
            cols = cells
            new = [apply(rules, c, None, True) for c in cells]
        else:
            new = [apply(rules, c, cols[j] if j < len(cols) else None, False) for j, c in enumerate(cells)]
        out.append(line if new == cells else "\t".join(new) + nl)
    return out


def copy(src, dst, rules=None):
    rules = read_rules() if rules is None else rules
    name = os.path.basename(dst)
    mine = [r for r in for_file(rules, name) if r["kind"] != "allow"]
    if not is_text(name) or not any(r["kind"] != "keep" for r in mine):
        shutil.copyfile(src, dst)
        shutil.copystat(src, dst)
        return 0
    with open_text(src, "r") as h:
        lines = h.readlines()
    new = reword_lines(mine, lines, name)
    if new == lines:
        shutil.copyfile(src, dst)
        shutil.copystat(src, dst)
        return 0
    tmp = dst + ".part"
    if dst.endswith(".gz"):
        # mtime=0 and no file name, as the pipeline writes its gzip tables, so a rerun gives the same bytes
        with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as gz:
            gz.write("".join(new).encode("utf-8"))
    else:
        with open(tmp, "w", encoding="utf-8", newline="") as h:
            h.writelines(new)
    shutil.copystat(src, tmp)
    os.replace(tmp, dst)
    return sum(1 for a, b in zip(lines, new) if a != b)


# ---- check -------------------------------------------------------------------------------------------------------------
CAPTION_TABLE = re.compile(r"^captions.*\.tsv$")
CAPTION_COLUMNS = ("label", "title")  # captions.tsv also has `source` and `version`: the build's own provenance


def checked(name):
    """Is this file one the check reads: a numbered table, a column-description file or a caption file?"""
    if name == "INDEX.tsv" or not is_text(name):
        return False
    return bool(re.match(r"^(Table_\d|Additional_file_\d|captions)", name) or name.endswith(("_legend.txt", "_caption.txt"))
                or "columns" in name)


def allowed_spans(rules, value, column, header):
    spans = []
    for r in rules:
        if r["kind"] != "allow":
            continue
        c = r["column"]
        if c == "*" or (c == "@header" and header) or (column is not None and not header and c == column):
            spans += [m.span() for m in r["rx"].finditer(value)]
    return spans


# A web address: a scheme or www. up to white space, `|`, `>` or a quote, or a bare host name (a dotted name ending
# in letters) followed by a path, as in the label half of <http://host/path|host/path>.
URL = re.compile(r"(?:https?|ftp)://[^\s|<>\"']+|(?<![\w./-])(?:www\.)?[a-z0-9-]+(?:\.[a-z0-9-]+)*\.[a-z]{2,}/[^\s|<>\"']*",
                 re.I)


def hits_in(rules, value, column, header):
    if kept(rules, column, header):
        return
    spans = allowed_spans(rules, value, column, header) + [m.span() for m in URL.finditer(value)]
    for m in FORBIDDEN.finditer(value):
        if any(a <= m.start() and m.end() <= b for a, b in spans):
            continue
        yield m


def check_file(path, rules):
    name = os.path.basename(path)
    mine = for_file(rules, name)
    out = []
    with open_text(path, "r") as h:
        if name.endswith(".txt"):
            text = h.read()
            for m in hits_in(mine, text, None, True):
                line = text.count("\n", 0, m.start()) + 1
                out.append((line, "", m.group(0), text[max(0, m.start() - 60):m.end() + 60]))
            return out
        cols = None
        for i, line in enumerate(h, 1):
            cells = line.rstrip("\r\n").split("\t")
            if cols is None:
                cols = cells
                for c in cells:
                    for m in hits_in(mine, c, None, True):
                        out.append((i, "(header)", m.group(0), c))
                continue
            for j, c in enumerate(cells):
                col = cols[j] if j < len(cols) else f"#{j + 1}"
                if CAPTION_TABLE.match(name) and col not in CAPTION_COLUMNS:
                    continue
                for m in hits_in(mine, c, col, False):
                    out.append((i, col, m.group(0), c[max(0, m.start() - 60):m.end() + 60]))
            if "columns" in name and "column" in cols and "description" in cols:
                row = dict(zip(cols, cells))
                if row.get("column") in HOST_COLUMNS:
                    for m in BIRD_HOSTS.finditer(row.get("description", "")):
                        d = row["description"]
                        out.append((i, "description", m.group(0), d[max(0, m.start() - 60):m.end() + 60]))
    return out


def check(dirs, rules=None, stream=sys.stdout):
    rules = read_rules() if rules is None else rules
    files, total = 0, 0
    for d in dirs:
        paths = [d] if os.path.isfile(d) else sorted(
            os.path.join(root, f) for root, dn, fs in os.walk(d) for f in fs if "_old_copies" not in root)
        for p in paths:
            if not checked(os.path.basename(p)):
                continue
            files += 1
            for line, col, word, ctx in check_file(p, rules):
                total += 1
                print(f"{p}\t{line}\t{col}\t{word}\t{ctx}", file=stream)
    print(f"wording check: {total} hit(s) in {files} file(s)", file=sys.stderr)
    return total


def main(argv):
    if len(argv) >= 2 and argv[0] == "check":
        sys.exit(1 if check(argv[1:]) else 0)
    if len(argv) == 3 and argv[0] == "copy":
        copy(argv[1], argv[2])
        return
    if argv == ["rules"]:
        for r in read_rules():
            print(r["line"], r["scope"], r["column"], r["kind"], r["old"], "->", r["new"], sep="\t")
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
