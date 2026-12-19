"""Patch 55a: figures_21.py draws in Liberation Sans (Arial's shapes and widths) and writes panel letters in lower case.

usage: python3 patch_fonts_55.py FIGURES_21_PY            (dry run: shows what would change)
       python3 patch_fonts_55.py FIGURES_21_PY --apply     (copies the file to FIGURES_21_PY.before_fonts_55, then changes it)

Three edits, each must match exactly once or nothing is changed:
  1. plt_setup(): loads the four Liberation Sans files from the repo's fonts/ folder (or the folder in the
     environment variable FIGURE_FONT_DIR), stops with a message when one is missing, and sets font.family and the
     math-text fonts (the italic species names) to it;
  2. letter(): panel letters in lower case (a, b, c).
Nothing else is touched.
"""
import shutil
import sys

OLD_SETUP = '''    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7,'''
NEW_SETUP = '''    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    fdir = os.environ.get("FIGURE_FONT_DIR") or os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "fonts")
    for f in ("Regular", "Bold", "Italic", "BoldItalic"):
        p = os.path.join(fdir, f"LiberationSans-{f}.ttf")
        if not os.path.exists(p):
            sys.exit(f"figures_21: font file {p} is missing (put the four LiberationSans-*.ttf files in {fdir})")
        font_manager.fontManager.addfont(p)
    plt.rcParams.update({
        "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold", "mathtext.cal": "Liberation Sans", "mathtext.sf": "Liberation Sans",
        "mathtext.tt": "Liberation Sans",
        "font.family": "Liberation Sans", "font.size": 7,'''
OLD_LETTER = 'ax.text(x, 1.04, s, transform=ax.transAxes, fontsize=8, fontweight="bold"'
NEW_LETTER = 'ax.text(x, 1.04, s.lower(), transform=ax.transAxes, fontsize=8, fontweight="bold"'


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    path, apply = sys.argv[1], "--apply" in sys.argv[2:]
    text = open(path).read()
    for name, old in (("plt_setup font", OLD_SETUP), ("letter", OLD_LETTER)):
        n = text.count(old)
        print(f"{name}: {n} match(es)")
        if n != 1:
            sys.exit(f"patch_fonts_55: {name} text found {n} times, not once; nothing changed")
    if "import os" not in text or "import sys" not in text:
        sys.exit("patch_fonts_55: figures_21.py does not import os and sys at the top; nothing changed")
    new = text.replace(OLD_SETUP, NEW_SETUP).replace(OLD_LETTER, NEW_LETTER)
    if not apply:
        print("dry run: nothing written (add --apply)")
        return
    shutil.copy2(path, path + ".before_fonts_55")
    open(path, "w").write(new)
    print(f"changed {path}; the old file is {path}.before_fonts_55")


if __name__ == "__main__":
    main()
