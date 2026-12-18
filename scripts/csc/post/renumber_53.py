"""Patch 53: renumber_52.py with the Figure 2 legend that figure2_53.py writes (Anbu, 2026-12-18).

renumber_52.py composed captions/Figure_2_legend.txt from the folder's old Figure 2 and Figure 3 legends, which carried
the dropped panels (the per-animal box plots inside (A), the grey bin bars in (B)) and internal column and setting
names. This script runs renumber_52.py unchanged but for that one file: the caption is <figure dir>/figure_2_legend.txt
of rule post_figure2_53, written from the drawn figure's own inputs. Everything else (the operations, the backup
folder _old_copies/renumber_52/ and its applied-already guard, the checks after apply) is renumber_52.py's.

  plan  <manuscript> <figure2_53 dir> <out dir>
  apply <manuscript> <figure2_53 dir>

Use it instead of renumber_52.py; never both on one folder (the second stops on the backup folder). Standard library.
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("renumber_52", os.path.join(HERE, "renumber_52.py"))
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)


def caption_from(fig2):
    def figure2_caption(m):
        p = os.path.join(fig2, "figure_2_legend.txt")
        if not os.path.exists(p):
            R.die(f"{p} is not written yet (rule post_figure2_53)")
        text = open(p, encoding="utf-8").read().strip()
        if not text.startswith(R.TITLE2.split(".")[0] + ". "):
            R.die(f"{p} does not start with 'Figure 2. '")
        return text + "\n"
    return figure2_caption


def main(argv):
    if len(argv) in (3, 4) and argv[0] in ("plan", "apply"):
        R.figure2_caption = caption_from(argv[2])
    R.main(argv)


if __name__ == "__main__":
    main(sys.argv[1:])
