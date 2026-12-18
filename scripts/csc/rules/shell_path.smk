# Rule shells of the CSC route find scripts/csc/bin first. Test job 3712347 (Anbu, 2026-12-04): row python_genes ran
# assembly_call_genes.py with a `python` that has no pyrodigal. Inside the Snakemake container, the Tykky wrapper of
# Snakemake puts its own environment's bin/ in front of PATH, so a rule's `python` was the container's Python and
# scripts/csc/bin/python (which sends assembly_call_genes.py to csc_envs/pyrodigal/bin/python through hostexec) was
# never reached. Included by scripts/csc/Snakefile and scripts/csc/tests/nested_tools/Snakefile. Snakemake's default
# prefix (set -euo pipefail) is kept. CSC_BIN is exported by scripts/csc/bin/snakemake; all run scripts start in TOP.
import os

from snakemake.exceptions import WorkflowError

CSC_BIN = os.environ.get("CSC_BIN") or os.path.abspath("scripts/csc/bin")
if not os.path.isfile(os.path.join(CSC_BIN, "python")):
    raise WorkflowError(f"shell_path.smk: no {CSC_BIN}/python (start Snakemake in the repository top folder)")
shell.prefix(f"set -euo pipefail; export PATH='{CSC_BIN}':\"$PATH\"; ")
