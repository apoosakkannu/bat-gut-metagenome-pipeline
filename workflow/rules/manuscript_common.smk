"""Settings of the manuscript workflow (config/manuscript.yaml) and the table/figure numbering.

config/manuscript.yaml is loaded here into `MS`, not merged into `config`, so the analysis configuration and its
schema stay exactly as they are. The numbering comes from config/table_numbers.yaml, supplied by the author; until it
exists the template config/table_numbers.template.yaml is used and every output says `numbering: provisional`.
"""

import yaml

MS_CONFIG = f"{workflow.basedir}/../config/manuscript.yaml"
with open(MS_CONFIG) as _fh:
    MS = yaml.safe_load(_fh)

MS_REPO = os.path.abspath(f"{workflow.basedir}/..")
MS_RELEASE = MS["paths"]["release_dir"].rstrip("/")
MS_WORK = MS["paths"]["work_dir"].rstrip("/")
MS_ASSEMBLY = MS["paths"]["assembly_dir"].rstrip("/")
MS_LOGS = f"{LOGS}/manuscript_pipeline"

_numbers = f"{MS_REPO}/{MS['paths']['table_numbers']}"
MS_NUMBERING_FILE = _numbers if os.path.exists(_numbers) else f"{MS_REPO}/{MS['paths']['table_numbers_template']}"
MS_NUMBERING_STATE = "final" if os.path.exists(_numbers) else "provisional"
with open(MS_NUMBERING_FILE) as _fh:
    MS_LABELS = (yaml.safe_load(_fh) or {}).get("labels", {})

MS_DELIVERABLES = MS["deliverables"]
MS_KINDS = ["main_table", "main_figure", "supplementary_table", "supplementary_note_table", "numbers"]
for _d in MS_DELIVERABLES:
    if _d["kind"] not in MS_KINDS:
        raise WorkflowError(f"config/manuscript.yaml: deliverable {_d['id']} has unknown kind {_d['kind']}")


def ms_fill(value):
    """Fill `{assembly_dir}` in a config string."""
    return value.replace("{assembly_dir}", MS_ASSEMBLY) if isinstance(value, str) else value


def ms_files(kinds, states=("cleaned", "unfiltered")):
    """Every existing-or-buildable file of the deliverables of `kinds`, cleaned and/or unfiltered."""
    out = []
    for d in MS_DELIVERABLES:
        if d["kind"] not in kinds:
            continue
        for f in d["files"]:
            for s in states:
                if f.get(s):
                    out.append(f[s])
    return sorted(set(out))


MS_TRACKED_DIRS = ("supplement/", "docs/", "config/", "resources/", "workflow/")


def ms_target(path):
    """A repository path in the form the analysis rules use: tracked folders as `<workflow>/../<path>` (that is how
    every rule names supplement/ and docs/ outputs, and Snakemake matches outputs by that string), results/ relative."""
    path = ms_fill(path)
    if path.startswith(MS_TRACKED_DIRS):
        return f"{workflow.basedir}/../{path}"
    return path


MS_STEPS = MS["steps"]
MS_HEAVY_STEPS = sorted(n for n, s in MS_STEPS.items() if s.get("heavy"))
MS_LIGHT_STEPS = sorted(n for n, s in MS_STEPS.items() if not s.get("heavy"))


def _ms_step_inputs(name):
    step = MS_STEPS[name]
    out = {"script": ms_target(step["script"]), "runner": f"{workflow.basedir}/scripts/manuscript_step.py"}
    paths = []
    for p in step.get("inputs", []):
        if p == "{sample_path_runs}":
            # Stage 2b runs one batch at a time (config sample_path.batch), so only the selected batch can be requested.
            paths += expand(f"{SPRUN}/done.tsv", run=SP_RUNS)
        else:
            paths.append(ms_target(p))
    out["tables"] = paths
    return out


def ms_producer(path):
    """Name of the rule that writes `path` in this workflow, or `none`."""
    target = ms_target(path)
    names = [r.name for r in workflow.rules if r.is_producer(target)]
    return ",".join(sorted(names)) if names else "none"


def ms_all_paths():
    paths = set()
    for d in MS_DELIVERABLES:
        for f in d["files"]:
            for s in ("cleaned", "unfiltered"):
                if f.get(s):
                    paths.add(f[s])
    for n in MS["numbers"]:
        paths.add(n["file"])
    return sorted(paths)


def ms_spec():
    """Everything the numbers, release and checksum scripts need, as one dict (written by rule manuscript_spec).
    Called while rules/manuscript_numbers.smk is parsed, after every rule that writes a deliverable is defined."""
    paths = {p: ms_target(p) for p in ms_all_paths()}
    return {
        "repo": MS_REPO,
        "numbering": MS_NUMBERING_STATE,
        "numbering_file": os.path.relpath(MS_NUMBERING_FILE, MS_REPO),
        "labels": MS_LABELS,
        "paths": paths,
        # The numbers file is written by a rule defined after this lookup runs.
        "rules": {p: ("manuscript_numbers" if p == "results/manuscript/manuscript_numbers.tsv" else ms_producer(p))
                  for p in paths},
        "deliverables": MS_DELIVERABLES,
        "main_tables": [d for d in MS_DELIVERABLES if d["kind"] == "main_table"],
        "numbers": MS["numbers"],
        "heavy": [dict(h, glob=ms_fill(h["glob"])) for h in MS["heavy"]],
        "envs_dir": f"{MS_REPO}/envs",
    }
