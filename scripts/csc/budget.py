"""Remaining CPU billing units (BU) of a CSC project, read from `csc-projects` output, for the budget guard of the
submit scripts (scripts/csc/common.sh budget_guard). Fails closed: if no remaining CPU BU can be read, it prints the
raw output and exits 3, and the caller submits nothing.

usage: budget.py remaining --project project_XXXXXXX [--command csc-projects] [--text-file <saved output>]
Layout of `csc-projects` on Roihu (Anbu, 2026-12-04): one block per project, starting with "Project: <name>", then a
table "Billing units  Budget  Used  Remain" with the rows "CPU BU:", "GPU BU:", "Storage BU:". Other lines (e.g.
"Project pepr_<user> is not accessible") are outside the block and ignored. The remaining CPU BU = the "Remain" cell
of the "CPU BU:" row of the block of --project. Also read, for other layouts: a line with "CPU" and
"remaining"/"remain"/"left"/"available" followed by a number. The parsed row is printed to stderr; stdout = the number.
Standard library only; runs on Python 3.9. Test: budget.py remaining --project project_XXXXXXX --text-file <file>.
"""
import argparse, re, subprocess, sys

NUM = r"(-?[0-9][0-9 ,]*(?:\.[0-9]+)?)"


def number(text):
    return float(text.replace(",", "").replace(" ", ""))


REMAIN = r"(?:remaining|remain|left|available)"


def block(lines, project):
    """The lines of the block of `project`: from its "Project: <project>" line to the next line starting with Project."""
    start = next((i for i, l in enumerate(lines)
                  if re.match(r"\s*Project\b", l) and re.search(rf"(?<![\w-]){re.escape(project)}(?![\w-])", l)), None)
    if start is None:
        return None
    end = next((i for i in range(start + 1, len(lines)) if re.match(r"\s*Project\b", lines[i])), len(lines))
    return lines[start:end]


def parse(text, project, report=None):
    lines = block(text.splitlines(), project)
    if lines is None:
        return None
    for i, l in enumerate(lines):  # table: header with Remain, then the CPU row
        heads = [h.strip() for h in re.split(r"\s{2,}|\t|\|", l.strip()) if h.strip()]
        col = [j for j, h in enumerate(heads) if re.fullmatch(rf"(?i){REMAIN}\b.*", h)]
        if not col:
            continue
        for row in lines[i + 1:]:
            if not re.match(r"(?i)\s*cpu\b", row):
                continue
            cells = [c.strip() for c in re.split(r"\s{2,}|\t|\|", row.strip()) if c.strip()]
            if len(cells) == len(heads):
                try:
                    value = number(cells[col[0]])
                except ValueError:
                    continue
                if report is not None:
                    report.append(f"{project}: " + ", ".join(f"{h} {c}" for h, c in zip(heads, cells)))
                return value
    for l in lines:  # one line: "CPU ... remaining 5879.5"
        if re.search(r"(?i)\bcpu\b", l):
            m = re.search(rf"(?i){REMAIN}\D{{0,12}}?" + NUM, l)
            if m:
                if report is not None:
                    report.append(f"{project}: {l.strip()}")
                return number(m.group(1))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["remaining"])
    ap.add_argument("--project", required=True)
    ap.add_argument("--command", default="csc-projects")
    ap.add_argument("--text-file", help="parse a saved csc-projects output instead of running the command (tests)")
    a = ap.parse_args()
    if a.text_file:
        text = open(a.text_file).read()
    else:
        text = ""
        for cmd in ([a.command, "-p", a.project], [a.command]):
            try:
                text = subprocess.run(cmd, capture_output=True, text=True, timeout=120).stdout
            except (OSError, subprocess.SubprocessError) as e:
                text = f"<{' '.join(cmd)} failed: {e}>"
            if parse(text, a.project) is not None:
                break
    rows = []
    value = parse(text, a.project, rows)
    if value is None:
        sys.stderr.write(f"budget.py: no remaining CPU BU found for {a.project}. Output was:\n{text}\n"
                         "Paste this output to pipeline so the parser can be fixed; nothing is submitted until then.\n")
        sys.exit(3)
    sys.stderr.write(f"budget.py: {rows[0]}\n")
    print(f"{value:.1f}")


if __name__ == "__main__":
    main()
