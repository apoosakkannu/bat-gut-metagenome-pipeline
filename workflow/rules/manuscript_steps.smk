"""The final-rule scripts that were run by hand, one rule each (`manuscript_step_<name>`).

Every step is declared in config/manuscript.yaml `steps:` (script, arguments, settings, inputs, every output). The
rule writes the step's settings json from that config (results/manuscript_pipeline/settings/<name>.json) and runs the
committed script unchanged through workflow/scripts/manuscript_step.py. Steps marked `heavy: true` rebuild from raw
read outputs; they are part of the DAG (dry run) but are not run by `manuscript_light`.
"""

for _name in MS_STEPS:

    rule:
        name:
            f"manuscript_settings_{_name}"
        input:
            ms_config=MS_CONFIG,
            config_yaml=f"{workflow.basedir}/../config/config.yaml",
            runner=f"{workflow.basedir}/scripts/manuscript_step.py",
        output:
            settings=f"{MS_WORK}/settings/{_name}.json",
            spec=f"{MS_WORK}/settings/{_name}.spec.json",
        params:
            name=_name,
        log:
            f"{MS_LOGS}/settings/{_name}.log",
        conda:
            "../../envs/refpy.yaml"
        shell:
            "python -I {input.runner} settings {params.name} {input.ms_config} {input.config_yaml} "
            "{output.settings} {output.spec} > {log} 2>&1"

    rule:
        name:
            f"manuscript_step_{_name}"
        input:
            **_ms_step_inputs(_name),
            spec=f"{MS_WORK}/settings/{_name}.spec.json",
        output:
            outputs=[ms_target(p) for p in MS_STEPS[_name]["outputs"]],
            done=f"{MS_WORK}/steps/{_name}.done.tsv",
        log:
            f"{MS_LOGS}/steps/{_name}.log",
        benchmark:
            f"{MS_LOGS}/steps/{_name}.benchmark.tsv"
        threads: 1
        conda:
            f"../../envs/{MS_STEPS[_name]['env']}.yaml"
        shell:
            "python -I {input.runner} run {input.spec} {output.done} > {log} 2>&1"


rule manuscript_steps:
    """Every final-rule step that is not heavy."""
    input:
        [f"{MS_WORK}/steps/{n}.done.tsv" for n in MS_LIGHT_STEPS],
