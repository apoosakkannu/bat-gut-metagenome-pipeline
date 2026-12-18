"""Patch 37, item 4: the extension panel's screens compared between the five diets, as Tables S16a and S16b are.

usage: python3 -I plant_ext_diet_37.py MARKERS_BY_SAMPLE SAMPLES POST_SAMPLES OUT_DIR MIN_SET_B_MB STUDY [STUDY ...]

The arguments and the outputs (by_animal.tsv, by_diet.tsv, tests.tsv) are patch 10h's, because the work is patch
10h's: this file imports scripts/csc/post/plant_diet_10h.py and runs its main() on the extension panel's combined
markers_by_sample.tsv. Nothing of patch 10h is changed, and the old tables are not touched; only which panel and
marker set are read is different, and that is two module constants plant_diet_10h.main() reads when it runs:

  PANELS        ["plant_pathogen_ext"]  the extension panel's id (scripts/csc/post/plant_ext_screen_37.py)
  MARKER_SETS   ["all"]                 the extension has no hrpR, hrpS or ams marker, so there is no second set

The three tiers, the five diets, the three animal sets, the Kruskal-Wallis test corrected for ties and the
Benjamini-Hochberg q are patch 10h's, unchanged. The q family is therefore the 2 tests (one panel x one marker set
x markers and genes per Mb) of each tier and animal set, where S16b's is 8; bh_tests says so in the table.
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PANEL_ID = "plant_pathogen_ext"
MARKER_SET = "all"


def load():
    spec = importlib.util.spec_from_file_location("plant_diet_10h", f"{HERE}/plant_diet_10h.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


if __name__ == "__main__":
    if len(sys.argv) < 7:
        sys.exit(__doc__)
    m = load()
    m.PANELS = [PANEL_ID]
    m.MARKER_SETS = [MARKER_SET]
    m.main(*sys.argv[1:6], sys.argv[6:])
