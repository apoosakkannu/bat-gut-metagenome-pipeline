"""Inventory of every manuscript deliverable: docs/pipeline_coverage/inventory.tsv.

Loads workflow/Snakefile_manuscript through the Snakemake API (no job is run) and, for every file of every
deliverable in config/manuscript.yaml (cleaned and unfiltered), finds the rule that writes it, the rule's file,
scripts and direct inputs, and walks the inputs upstream through every rule whose inputs are concrete paths. A file
is:

  fully rule-built  a rule writes it and every upstream input is written by a rule, or is raw data, a pinned
                    database, a version-controlled curated input (config/, resources/) or a heavy-step output that a
                    rule writes (assembly, binning, Kraken2)
  partly manual     a rule writes it, but somewhere upstream an input is written by no rule (a file brought in by
                    hand or by an earlier ad hoc run), lives in a working folder outside the repository (the Stage 3c
                    assembly folder included), or a script on the way carries hard-coded numbers. Pinned databases
                    stored outside the repository are listed in `databases_outside_repo` but do not count as manual
  manual            no rule writes it
  missing           the file does not exist and no rule writes it

`status_before` is the state at the parent commit (the manuscript_* rules ignored), `status_now` with them. The
`manual_step_*` columns name the exact step: the path brought in by hand, the outside folder, the script run by
hand, or the constants typed into the script. Hard-coded constants are module-level UPPER_CASE names bound to a
number or a list of numbers in the producing script.

usage: python workflow/scripts/manuscript_inventory.py <repo> <out.tsv>   (Snakemake driver python; run from <repo>)
"""
import ast
import csv
import glob
import hashlib
import os
import re
import sys
from pathlib import Path

import yaml
from snakemake.api import SnakemakeApi
from snakemake.settings.types import OutputSettings, ResourceSettings

SOURCE_PREFIXES = ("config/", "resources/", "data/", "metadata/", "envs/", "workflow/")
SOURCE_SUFFIXES = (".md", ".py", ".R", ".sh")  # code and hand-written READMEs are version-controlled sources
ASSEMBLY_NOTE = ("Stage 3c outputs read from the outside folder of config `assembly_dir` keys; the assembly rules "
                 "write results/stage3c_assembly/runs, so no rule connects the two")
STEP_KNOWN = {
    # Files whose producer is none, with the exact step that made them (from the commits and READMEs that added them).
    "_508": "508-bin overlay rebuild by hand: workflow/scripts/bin_set_508_overlay.py removes 9 bins from the inputs "
            "in a private export, 15 script patches (docs/bin_set_508/rebuild/patches/*.diff) are applied, and the "
            "table rules are force-run by docs/bin_set_508/rebuild/run_guarded.sh (commits 4d7e936..cb40b64)",
    "bin_phylogeny_circular_508b": "Figure 3 call-out fix made by hand on the 508 figure (commit 37104fe); no rule",
    "bin_phylogeny_callouts_508b": "Figure 3 call-out fix made by hand on the 508 figure (commit 37104fe); no rule",
    "S13_": "rule supplement_s13 exists, but the file name carries the commit hash of the rule code (0c79984), so "
            "the committed name cannot be requested as a target; the release copies it to a stable name",
    "S14_pathogen_species_bins_draft": "draft table, no rule (hand-built)",
    "level_comparison_contig_rules": "workflow/scripts/resistome_contig_rules.py run by hand (contig rules v1/v2 "
                                     "rebuild, docs/resistome_contig_rules/README.md); no rule",
    "plant_marker_gene_trees/marker_summary": "docs/plant_marker_gene_trees/scripts/collect.py and trees.py "
                                              "(DIAMOND, MAFFT, IQ-TREE) run by hand from a settings json written "
                                              "by make_settings.py in .resi/work/plantmarkertrees-1125; no rule",
    "S9_phylogeny/permanova_508": "508-bin overlay rebuild by hand (see `_508`)",
    "S9_phylogeny/host_signal_508": "508-bin overlay rebuild by hand (see `_508`)",
    "clusters_508": "508-bin overlay rebuild by hand (see `_508`)",
    "S6f_database_comparison": "copy of docs/database_comparison.tsv, which no script builds (commit 2f75c09)",
}


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(path, repo):
    p = str(path)
    p = p.replace(repo + "/workflow/../", "").replace(repo + "/", "")
    return p


def hardcoded(script):
    """Module-level UPPER_CASE constants bound to a number (or list/tuple of numbers) in a Python script."""
    try:
        tree = ast.parse(open(script).read())
    except (OSError, SyntaxError, UnicodeDecodeError):
        return []
    found = []
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1 or not isinstance(node.targets[0], ast.Name):
            continue
        name = node.targets[0].id
        if not name.isupper():
            continue
        v = node.value
        nums = []
        if isinstance(v, ast.Constant) and isinstance(v.value, (int, float)) and not isinstance(v.value, bool):
            nums = [v.value]
        elif isinstance(v, (ast.List, ast.Tuple)) and v.elts and all(
                isinstance(e, ast.Constant) and isinstance(e.value, (int, float)) for e in v.elts):
            nums = [e.value for e in v.elts]
        if nums:
            found.append(f"{name}={nums[0] if len(nums) == 1 else nums}")
    return found


def scripts_of(rule, repo):
    out = set()
    texts = [str(f) for f in rule.input] + [rule.shellcmd or "", str(getattr(rule, "script", "") or "")]
    for t in texts:
        for m in re.findall(r"[\w./-]*?(?:workflow/scripts|docs)/[\w./-]+\.(?:py|R|sh)", t):
            out.add(rel(os.path.normpath(m) if not m.startswith(repo) else m, repo))
    return sorted(out)


def main():
    repo, out_path = os.path.abspath(sys.argv[1]), sys.argv[2]
    ms = yaml.safe_load(open(f"{repo}/config/manuscript.yaml"))
    numbering_file = f"{repo}/config/table_numbers.yaml"
    numbering = "final" if os.path.exists(numbering_file) else "provisional"
    labels = (yaml.safe_load(open(numbering_file if numbering == "final"
                                  else f"{repo}/config/table_numbers.template.yaml")) or {}).get("labels", {})
    steps = ms["steps"]
    step_of_output = {o: n for n, s in steps.items() for o in s["outputs"]}

    with SnakemakeApi(OutputSettings(quiet=True)) as api:
        wf = api.workflow(snakefile=Path("workflow/Snakefile_manuscript"),
                          resource_settings=ResourceSettings(cores=1), workdir=Path(repo))._workflow
        rules = list(wf.rules)

        def target(p):
            if p.startswith(("supplement/", "docs/", "config/", "resources/", "workflow/")):
                return f"{repo}/workflow/../{p}"
            return p

        def producers(p, new):
            t = target(p)
            return [r for r in rules if (new or not r.name.startswith("manuscript_")) and r.is_producer(t)]

        def concrete_inputs(rule):
            files = []
            for f in rule.input:
                s = str(f)
                if callable(f) or "{" in s:
                    return None
                files.append(rel(s, repo))
            return files

        def walk(p, new, seen, depth=0):
            """Problems upstream of p: (kind, detail) for inputs no rule writes / outside folders / constants."""
            if p in seen or depth > 25:
                return []
            seen.add(p)
            problems = []
            prods = producers(p, new)
            if not prods:
                if p.startswith("/"):
                    if p.startswith(repo):
                        pass
                    elif "/db/" in p or "/databases/" in p:
                        problems.append(("database", re.sub(r"(/db/[^/]+).*", r"\1", p)))
                    elif "birds-bat-s3c-1117/out" in p:
                        problems.append(("assembly", "/".join(p.split("/")[:8])))
                    else:
                        problems.append(("external", p))
                elif not p.startswith(SOURCE_PREFIXES) and not p.endswith(SOURCE_SUFFIXES):
                    problems.append(("no_rule", p))
                return problems
            r = prods[0]
            for s in scripts_of(r, repo):
                consts = hardcoded(os.path.join(repo, s))
                if consts:
                    problems.append(("hardcoded", f"{s}: {', '.join(consts[:8])}{' ...' if len(consts) > 8 else ''}"))
            ins = concrete_inputs(r)
            if ins is None:
                return problems  # per-run rules with wildcards: heavy steps, written by rules by construction
            if r.name.startswith("manuscript_step_"):
                st = steps[r.name[len("manuscript_step_"):]]
                for e in st.get("external", []):
                    e = e.replace("{assembly_dir}", ms["paths"]["assembly_dir"])
                    problems.append(("assembly" if "birds-bat-s3c-1117/out" in e else "external", e))
                if st.get("settings_file"):
                    problems.append(("external", st["settings_file"]))
            for i in ins:
                problems += walk(i, new, seen, depth + 1)
            return problems

        rows = []
        for d in ms["deliverables"]:
            files = d["files"] or [{"cleaned": "", "unfiltered": None}]
            for f in files:
                for state in ("cleaned", "unfiltered"):
                    p = f.get(state)
                    if state == "unfiltered" and not p:
                        continue
                    row = {"id": d["id"], "kind": d["kind"], "label": labels.get(d["id"]) or "",
                           "numbering": numbering, "part": f.get("part", ""), "state": state, "output_path": p or ""}
                    exists = bool(p) and os.path.exists(os.path.join(repo, p))
                    row["exists"] = "yes" if exists else "no"
                    for era, new in (("before", False), ("now", True)):
                        prods = producers(p, new) if p else []
                        if not prods:
                            status = "missing" if not exists else "manual"
                            step = next((v for k, v in STEP_KNOWN.items() if k in p), "") if p else \
                                "no file in the repository"
                            if not step and exists:
                                step = "no rule writes this file and no commit records the command"
                            row[f"producing_rule_{era}"] = ""
                            row[f"status_{era}"] = status
                            row[f"manual_step_{era}"] = step
                            continue
                        r = prods[0]
                        probs = walk(p, new, set())
                        manual_kinds = {"no_rule", "external", "assembly", "hardcoded"}
                        status = "partly manual" if any(k in manual_kinds for k, _ in probs) else "fully rule-built"
                        detail = []
                        for k, label in (("no_rule", "input written by no rule"),
                                         ("assembly", ASSEMBLY_NOTE),
                                         ("external", "input in a working folder outside the repository"),
                                         ("hardcoded", "number typed in the script")):
                            items = sorted({v for kk, v in probs if kk == k})
                            if items:
                                detail.append(f"{label}: " + "; ".join(items[:6]) + (f"; +{len(items) - 6} more"
                                                                                     if len(items) > 6 else ""))
                        dbs = sorted({v for kk, v in probs if kk == "database"})
                        if era == "now":
                            row["databases_outside_repo"] = "; ".join(dbs)
                        row[f"producing_rule_{era}"] = ",".join(x.name for x in prods)
                        row[f"status_{era}"] = status
                        row[f"manual_step_{era}"] = " | ".join(detail)
                        if era == "now":
                            row["rule_file"] = rel(r.snakefile, repo)
                            row["script"] = ";".join(scripts_of(r, repo))
                            ins = concrete_inputs(r)
                            row["inputs"] = ";".join(i for i in (ins or []) if not i.endswith((".py", ".R")))[:2000] \
                                if ins is not None else "(input function or wildcards)"
                    row["new_rule"] = "yes" if row.get("producing_rule_now", "").startswith("manuscript_") else ""
                    rows.append(row)

    cols = ["id", "kind", "label", "numbering", "part", "state", "output_path", "exists", "producing_rule_now",
            "rule_file", "script", "inputs", "status_now", "manual_step_now", "producing_rule_before",
            "status_before", "manual_step_before", "new_rule", "databases_outside_repo"]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print("before:", dict(Counter(r["status_before"] for r in rows)))
    print("now:   ", dict(Counter(r["status_now"] for r in rows)))


if __name__ == "__main__":
    main()
