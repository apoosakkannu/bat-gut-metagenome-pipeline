"""Run the text-number register over a text-number file given by config, instead of the committed one.

`manuscript_text_numbers.py` reads its five inputs from module constants. This wrapper imports it, points
those constants at the paths it is given, and calls the same two commands. The register itself is not
changed and not copied: there is one implementation, and this only chooses its inputs.

The point is a one-command rerun. When an updated list of quoted numbers arrives, put it anywhere, set
`manuscript_text_numbers.text` in config (or pass `--config manuscript_text_numbers_text=<path>`) and run
`snakemake manuscript_text_numbers_from_config`; nothing else moves.

usage: manuscript_text_numbers_configurable.py <command> <quant> <rows> <tables> <params> <text> <prefix> <args ...>
       command is `derived` or `register`, as in manuscript_text_numbers.py
"""
import importlib.util
import os
import sys


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def main(argv):
    command, quant, rows, tables, params, text, prefix = argv[:7]
    rest = argv[7:]
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, here)
    mtn = load("manuscript_text_numbers", os.path.join(here, "manuscript_text_numbers.py"))
    for path, name in [(quant, "QUANT"), (rows, "ROWS"), (tables, "TABLES"), (params, "PARAMS"),
                       (text, "TEXT")]:
        if not os.path.exists(path):
            sys.exit(f"manuscript_text_numbers_configurable: missing {name.lower()} file {path}")
        setattr(mtn, name, path)
    # DERIVED_PREFIX is NOT changed. It is where the derived tables the aliases name live, which is the
    # committed `results/manuscript_text_numbers/`; it decides whether a quantity counts as read from an
    # existing table or computed by the new rules, and pointing it at this run's output directory would
    # silently move nine quantities from `new rule` to `reproduced`.
    del prefix
    if command == "derived":
        mtn.mode_derived(*rest)
    elif command == "register":
        mtn.mode_register(*rest)
    else:
        sys.exit(f"unknown command: {command}")


if __name__ == "__main__":
    if len(sys.argv) < 8:
        sys.exit(__doc__)
    main(sys.argv[1:])
