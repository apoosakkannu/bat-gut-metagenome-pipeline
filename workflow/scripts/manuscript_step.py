"""Run one of the final-rule scripts that used to be run by hand, as a rule (rules/manuscript_steps.smk).

The step's settings come from config/manuscript.yaml `steps.<name>`: the `contig_rules` block of config/config.yaml
(repository paths made absolute) plus the step's own keys, where a string `@name` is replaced by
`params.<name>` and `{assembly_dir}` by `paths.assembly_dir`. Before the script runs, the contig-rule values it will
apply are checked against config/manuscript.yaml `params` (primary floor, short tier, blank-density threshold,
dropped bins), so a change in one place without the other stops the run. After it ran, every declared output must
exist and be non-empty.

Two modes, so the run itself needs nothing beyond the standard library (the step runs in the script's own conda
environment, which has no PyYAML):

usage: manuscript_step.py settings <step> <manuscript.yaml> <config.yaml> <settings json out> <spec json out>
       (the repository is the folder above config/manuscript.yaml)
       manuscript_step.py run <spec json> <done out>
"""
import json
import os
import subprocess
import sys

REPO_DIRS = ("results/", "docs/", "supplement/", "config/", "resources/", "workflow/")


def absolutise(value, repo):
    if isinstance(value, dict):
        return {k: absolutise(v, repo) for k, v in value.items()}
    if isinstance(value, list):
        return [absolutise(v, repo) for v in value]
    if isinstance(value, str) and (value.startswith(REPO_DIRS) or value in ("results", "supplement", "docs")):
        return os.path.join(repo, value)
    return value


def fill(value, ms):
    """Replace `@name` by params.<name> and `{assembly_dir}` by the assembly folder, recursively."""
    params = ms["params"]
    if isinstance(value, dict):
        return {k: fill(v, ms) for k, v in value.items()}
    if isinstance(value, list):
        return [fill(v, ms) for v in value]
    if isinstance(value, str):
        if value.startswith("@") and not value.startswith("@{"):
            name = value[1:]
            if name not in params:
                sys.exit(f"config/manuscript.yaml: unknown parameter {value}")
            return params[name]
        return value.replace("{assembly_dir}", ms["paths"]["assembly_dir"].rstrip("/"))
    return value


def check_contig_rules(cr, params):
    """The values the scripts read from the contig_rules block must equal config/manuscript.yaml params."""
    problems = []
    tiers = cr.get("length_tiers", {})
    if tiers.get("primary", {}).get("min_bp") != params["primary_min_bp"]:
        problems.append(f"contig_rules.length_tiers.primary.min_bp {tiers.get('primary', {}).get('min_bp')} "
                        f"!= params.primary_min_bp {params['primary_min_bp']}")
    if tiers.get("short", {}).get("min_bp") != params["short_tier_min_bp"]:
        problems.append(f"contig_rules.length_tiers.short.min_bp {tiers.get('short', {}).get('min_bp')} "
                        f"!= params.short_tier_min_bp {params['short_tier_min_bp']}")
    if cr.get("contig_set", {}).get("id") != params["contig_set"]:
        problems.append(f"contig_rules.contig_set.id {cr.get('contig_set', {}).get('id')} != params.contig_set")
    grade = cr.get("blank_similar", {}).get("density_grade", {})
    threshold = grade.get("min_blank_reads_per_kb")
    if threshold is not None and float(threshold) != float(params["blank_density_min_reads_per_kb"]):
        problems.append(f"contig_rules.blank_similar.density_grade threshold {threshold} "
                        f"!= params.blank_density_min_reads_per_kb {params['blank_density_min_reads_per_kb']}")
    drop = cr.get("bins", {}).get("drop_rule", {})
    if drop and drop.get("min_blank_reads_per_mb") != params["bin_drop_min_blank_reads_per_mb"]:
        problems.append(f"contig_rules.bins.drop_rule.min_blank_reads_per_mb {drop.get('min_blank_reads_per_mb')} "
                        f"!= params.bin_drop_min_blank_reads_per_mb {params['bin_drop_min_blank_reads_per_mb']}")
    if drop and float(drop.get("min_flagged_bp_share", -1)) != float(params["bin_drop_min_flagged_bp_share"]):
        problems.append(f"contig_rules.bins.drop_rule.min_flagged_bp_share {drop.get('min_flagged_bp_share')} "
                        f"!= params.bin_drop_min_flagged_bp_share {params['bin_drop_min_flagged_bp_share']}")
    return problems


def write_settings(name, ms_path, cfg_path, settings_out, spec_out):
    import yaml

    repo = os.path.dirname(os.path.dirname(os.path.abspath(ms_path)))
    ms = yaml.safe_load(open(ms_path))
    cfg = yaml.safe_load(open(cfg_path))
    step = ms["steps"][name]

    problems = check_contig_rules(cfg["contig_rules"], ms["params"])
    if problems:
        sys.exit("contig rules and config/manuscript.yaml params disagree:\n  " + "\n  ".join(problems))

    settings = None
    if step.get("settings_mode") == "block":
        settings = absolutise(cfg["contig_rules"], repo)
    elif step.get("settings") is not None:
        settings = {"contig_rules": absolutise(cfg["contig_rules"], repo)}
        settings.update(absolutise(fill(step["settings"], ms), repo))
    os.makedirs(os.path.dirname(os.path.abspath(settings_out)), exist_ok=True)
    with open(settings_out, "w") as fh:
        json.dump(settings, fh, indent=1)
        fh.write("\n")

    tokens = {
        "{settings}": os.path.abspath(settings_out),
        "{repo}": repo,
        "{assembly_dir}": ms["paths"]["assembly_dir"].rstrip("/"),
        "{settings_file}": step.get("settings_file", ""),
        "{out:dir}": step.get("out_dir", ""),
        "{out:png}": step.get("out_png", ""),
        "{taxon_work}": step.get("taxon_work", ""),
    }
    argv = []
    for a in fill(step["args"], ms):
        a = str(a)
        for k, v in tokens.items():
            a = a.replace(k, str(v))
        argv.append(a)
    spec = {"step": name, "repo": repo, "script": step["script"], "argv": argv, "outputs": step["outputs"],
            "make_dirs": [d for d in (step.get("out_dir"), os.path.dirname(step.get("out_png", "") or "")) if d]}
    with open(spec_out, "w") as fh:
        json.dump(spec, fh, indent=1)
        fh.write("\n")


def run(spec_path, done_out):
    spec = json.load(open(spec_path))
    repo = spec["repo"]
    for d in spec["make_dirs"]:
        os.makedirs(os.path.join(repo, d), exist_ok=True)
    cmd = [sys.executable, "-I", os.path.join(repo, spec["script"])] + spec["argv"]
    print("running:", " ".join(cmd), flush=True)
    rc = subprocess.run(cmd, cwd=repo).returncode
    if rc != 0:
        sys.exit(f"{spec['script']} exited with {rc}")
    missing = [p for p in spec["outputs"] if not os.path.exists(os.path.join(repo, p))
               or os.path.getsize(os.path.join(repo, p)) == 0]
    if missing:
        sys.exit("declared outputs missing or empty: " + ", ".join(missing))
    with open(done_out, "w") as fh:
        fh.write("step\tscript\toutputs\tpython\n")
        fh.write(f"{spec['step']}\t{spec['script']}\t{len(spec['outputs'])}\t{sys.version.split()[0]}\n")


def main():
    if len(sys.argv) == 7 and sys.argv[1] == "settings":
        write_settings(*sys.argv[2:])
    elif len(sys.argv) == 4 and sys.argv[1] == "run":
        run(*sys.argv[2:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
