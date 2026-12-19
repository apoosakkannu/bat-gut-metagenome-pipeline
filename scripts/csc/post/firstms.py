"""Run one of the first manuscript's scripts (workflow/scripts/) unchanged in method on a CSC set.

The first manuscript's set-level scripts name its four host sets and its fixed counts (60 animals, 509 bacterial
bins) as module constants. This runner reads the script, replaces ONLY those constant lines with the CSC set's values,
and runs it with its own __file__, sys.argv and import folder, so its helpers (resistome_curation_common.py, ...) are
the first manuscript's files. Nothing in workflow/scripts/ is changed on disk.

The replacements are listed in config/csc/post/substitutions*.tsv (columns script, old, new, count, note): `old` must
occur exactly `count` times in the script, otherwise the run stops (a changed script is never run half-adapted).
`new` may hold \n (a line break) and may use these fields of the set's context file (scripts/csc/post/view.py context):
  {sets_pairs}     [("insect", "_insect"), ...]        host group and its table-folder suffix
  {sets_suffixes}  ["_insect", ...]
  {hosts}          ["insect", ..., "blank"]            (first manuscript: the four host groups + blank)
  {hosts_tuple}    ("insect", ...)                     without blank
  {host_labels}    [("insect", "Insect"), ...]
  {host_order}     {"insect": 0, ...}
  {n_bins}         bacterial analysis bins of the set (bin_function_table.tsv rows with gtdb_domain Bacteria)
  {n_animals}      non-blank runs of level_comparison/genes.tsv
The two counts are read from the same tables the scripts read, so the scripts' count checks (which guarded the first
manuscript's fixed 509 and 60) still check that their own inputs agree, not a number fixed in advance.

usage: python -I firstms.py <context.json> <workflow/scripts/X.py> [script arguments...]
"""
import csv
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def lazy_counts(ctx, needed):
    out = {}
    if "n_bins" in needed:
        path = ctx["bin_function_table"]
        with open(path, newline="") as h:
            out["n_bins"] = sum(1 for r in csv.DictReader(h, delimiter="\t") if r["gtdb_domain"] == "Bacteria")
    if "n_animals" in needed:
        path = ctx["level_comparison_genes"]
        with open(path, newline="") as h:
            out["n_animals"] = len({r["run_accession"] for r in csv.DictReader(h, delimiter="\t")
                                    if r["host_group"] != "blank"})
    return out


def substitutions(name):
    rows = []
    for path in sorted(glob.glob(os.path.join(TOP, "config", "csc", "post", "substitutions*.tsv"))):
        with open(path, newline="") as h:
            for r in csv.DictReader((line for line in h if not line.startswith("#")), delimiter="\t",
                                     quoting=csv.QUOTE_NONE):
                if r["script"] == name:
                    rows.append((path, r))
    return rows


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    ctx = json.load(open(sys.argv[1]))
    script = os.path.abspath(sys.argv[2])
    name = os.path.basename(script)
    src = open(script).read()
    subs = substitutions(name)
    needed = {k for _, r in subs for k in ("n_bins", "n_animals") if "{" + k + "}" in r["new"]}
    fields = {
        "sets_pairs": repr([(g, f"_{g}") for g in ctx["groups"]]),
        "sets_suffixes": repr([f"_{g}" for g in ctx["groups"]]),
        "hosts": repr(ctx["groups"] + ["blank"]),
        "hosts_tuple": repr(tuple(ctx["groups"])),
        "host_labels": repr([(g, ctx["labels"][g]) for g in ctx["groups"]]),
        "host_order": repr({g: i for i, g in enumerate(ctx["groups"])}),
        **{k: str(v) for k, v in lazy_counts(ctx, needed).items()},
    }
    for path, r in subs:
        old = r["old"]
        new = r["new"].replace("\\n", "\n").format(**fields)
        n = src.count(old)
        want = int(r.get("count") or 1)
        if n != want:
            sys.exit(f"firstms.py: {name}: '{old}' found {n} times, expected {want} ({os.path.basename(path)}); "
                     "the first-manuscript script changed: check the substitution before running")
        src = src.replace(old, new)
        print(f"firstms.py: {name}: {r['note'] or old} -> {new}", file=sys.stderr)
    if not subs:
        print(f"firstms.py: {name}: run unchanged (no substitution listed)", file=sys.stderr)
    sys.argv = [script] + sys.argv[3:]
    sys.path.insert(0, os.path.dirname(script))
    glb = {"__name__": "__main__", "__file__": script, "__builtins__": __builtins__}
    exec(compile(src, script, "exec"), glb)


if __name__ == "__main__":
    main()
