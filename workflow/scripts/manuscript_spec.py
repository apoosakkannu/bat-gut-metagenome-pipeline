"""Write the manuscript spec json (rule manuscript_spec): the dict built by `ms_spec()` in
rules/manuscript_common.smk, passed in as params.spec."""
import json
import sys

with open(snakemake.log[0], "w") as log:  # noqa: F821 (Snakemake script object)
    spec = snakemake.params.spec  # noqa: F821
    with open(snakemake.output[0], "w") as fh:  # noqa: F821
        json.dump(spec, fh, indent=1)
        fh.write("\n")
    print(f"{len(spec['paths'])} paths, {sum(1 for v in spec['rules'].values() if v == 'none')} without a rule, "
          f"numbering {spec['numbering']}", file=log)
sys.exit(0)
