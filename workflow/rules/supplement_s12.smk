"""Supplementary Table S12, tools and databases, target `supplement_s12`.

Tool rows come from the workflow as parsed: the conda env of every rule (a rule without one runs in the driver env),
each env file's declared packages and the exact package its lock installs. Database rows are the entries of
`supplement_s12.databases`: the files each database is read from (md5 computed here, checked against published md5
where one exists) and the rules that read it, versions and sources from config/databases.yaml. Nothing is rerun.
Column dictionary beside the table. Settings `supplement_s12:` in config/config.yaml.
"""

import glob
import json

SUP12 = config["supplement_s12"]
SUP12W = f"{workflow.basedir}/../supplement"


def s12_rules(wc):
    """Every rule of the parsed workflow: conda env, whether it runs anything, and its plain-string inputs (the
    script attributes `conda_envs/<env>.path` inputs to that env). Evaluated at DAG time, when all rules exist."""
    out = []
    for r in sorted(workflow.rules, key=lambda r: r.name):
        env = r.conda_env if isinstance(r.conda_env, str) else None
        inputs = [str(f) for f in r.input if isinstance(f, str)]
        out.append({"rule": r.name, "conda_env": env, "norun": bool(r.norun), "inputs": inputs})
    return json.dumps(out, separators=(",", ":"))


rule supplement_s12:
    """S12_tools_databases.tsv and its column dictionary (supplement_s12.py)."""
    input:
        databases=SUP12["databases_file"],
        envs=sorted(glob.glob(f"{workflow.basedir}/../envs/*.yaml")),
        locks=sorted(glob.glob(f"{workflow.basedir}/../envs/*.linux-64.pin.txt")),
        script=f"{workflow.basedir}/scripts/supplement_s12.py",
    output:
        s12=f"{SUP12W}/S12_tools_databases.tsv",
        s12_columns=f"{SUP12W}/S12_tools_databases.columns.tsv",
    params:
        # Through files, never the shell: the rule list is long and the settings carry apostrophes.
        rules=s12_rules,
        # A function: the database paths hold `{db}`, which is not a wildcard.
        settings=lambda wc: json.dumps(SUP12, separators=(",", ":")),
        rules_json=f"{RESULTS}/supplement/s12_rules.json",
        settings_json=f"{RESULTS}/supplement/s12_settings.json",
        envs_dir=f"{workflow.basedir}/../envs",
    threads: SUP12["md5_threads"]
    log:
        f"{LOGS}/supplement/s12.log",
    benchmark:
        f"{BENCH}/supplement/s12.tsv"
    run:
        os.makedirs(os.path.dirname(params.rules_json), exist_ok=True)
        with open(params.rules_json, "w") as fh:
            fh.write(params.rules)
        with open(params.settings_json, "w") as fh:
            fh.write(params.settings)
        shell(
            "python -I {input.script} {params.settings_json} {params.rules_json} {params.envs_dir} {threads} "
            "{output.s12} {output.s12_columns} > {log} 2>&1"
        )
