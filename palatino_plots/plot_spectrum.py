#!/usr/bin/env python3
"""
Spectrum plot in the "Palatino / teal-rust" style.

Reproduces the pgfplots figure: Palatino text and maths, thin grey axis box,
ticks inside on all four sides, faint dotted grid, unframed legend top-left.

Everything you are expected to edit is inside the blocks marked
    # >>> CHANGE ... <<< CHANGE
Nothing below the "Style" section should need touching.

Usage:  python3 plot_spectrum.py
Output: <OUTPUT_NAME>.pdf and <OUTPUT_NAME>.png (transparent background,
        300 dpi, no flood-fill step needed)
"""

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import rc, font_manager

# -----------------------------------------------------------------------------
# >>> CHANGE 0 -- font
# -----------------------------------------------------------------------------
rc('font', family='serif', serif=['Palatino', 'TeX Gyre Pagella'])

# Palatino is not installed on your machine, so the script uses TeX Gyre
# Pagella (the Palatino clone mathpazo prints) from the "fonts" folder that
# sits NEXT TO THIS SCRIPT -- keep that folder with the script.  If you ever
# install real Palatino it is picked up first automatically.
# FONT_DIR: "auto" = fonts/ folder next to the script, then kpsewhich, then
#           common TeX Live / MiKTeX locations;  or give a folder path yourself.
FONT_DIR = "auto"
# <<< CHANGE 0
from matplotlib.ticker import MultipleLocator, FuncFormatter

# =============================================================================
# >>> CHANGE 1 -- data files
# Each entry: (path, label shown in legend, colour)
# Files are whitespace- or comma-separated text with two columns: x then y.
# Set HEADER_ROWS to the number of header lines to skip (0 if none).
# =============================================================================
SERIES = [
    ("source.dat", "source", "#1B6F78"),   # dark teal
    ("fiber.dat",  "fibre",  "#B5451B"),   # rust
]
HEADER_ROWS = 1
DELIMITER = None          # None = any whitespace;  use "," for CSV, ";" etc.
X_COLUMN, Y_COLUMN = 0, 1 # zero-based column indices in the file
# <<< CHANGE 1

# =============================================================================
# >>> CHANGE 2 -- axes
# Labels accept LaTeX maths in $...$.
# =============================================================================
X_LABEL = r"Wavelength $\lambda$ (nm)"
Y_LABEL = r"Optical power $P$ (dBm)"
X_LIM = (1300, 1710)
Y_LIM = (-80, -10)
X_TICK_STEP = 50
Y_TICK_STEP = 10
DECIMAL_COMMA = False     # True -> tick labels use "0,82" style (Slovenian thesis)
# <<< CHANGE 2

# =============================================================================
# >>> CHANGE 3 -- output and size
# =============================================================================
OUTPUT_NAME = "meritev1_palatino"   # writes OUTPUT_NAME.pdf and .png
WIDTH_CM, HEIGHT_CM = 11.0, 7.5   # plotting area grows with this      # same as the pgfplots width/height
LEGEND_LOC = "upper left"           # "upper right", "lower left", ... or None
SHOW_GRID = True
USE_TEX = False   # True  = real Palatino via LaTeX (needs latex + dvipng/gs);
                  #         the guaranteed route if you have TeX Live installed
                  # False = the font named in CHANGE 0
# <<< CHANGE 3


# =============================================================================
# Style -- no changes needed below this line
# =============================================================================
def _candidate_font_files():
    import glob, os, shutil, subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    # 1. fonts/ folder shipped next to the script
    local = glob.glob(os.path.join(here, "fonts", "texgyrepagella-*.otf"))
    if local:
        return local, "fonts/ next to script"
    # 2. explicit folder
    if FONT_DIR and FONT_DIR != "auto":
        files = glob.glob(os.path.join(FONT_DIR, "*.[ot]tf")) + \
                glob.glob(os.path.join(FONT_DIR, "*.ttc"))
        return files, FONT_DIR
    # 3. kpsewhich (TeX Live / MiKTeX)
    if shutil.which("kpsewhich"):
        files = []
        for v in ("regular", "italic", "bold", "bolditalic"):
            r = subprocess.run(["kpsewhich", f"texgyrepagella-{v}.otf"],
                               capture_output=True, text=True)
            if r.returncode == 0 and r.stdout.strip():
                files.append(r.stdout.strip())
        if files:
            return files, "kpsewhich"
    # 4. common TeX trees
    roots = ["/usr/share/texmf", "/usr/share/texlive", "/usr/local/texlive",
             "/Library/TeX", os.path.expanduser("~/texmf"), "C:/texlive",
             "C:/Program Files/MiKTeX", "C:/Program Files (x86)/MiKTeX",
             os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs", "MiKTeX"),
             os.path.join(os.environ.get("APPDATA", ""), "MiKTeX")]
    for root in roots:
        if os.path.isdir(root):
            files = glob.glob(os.path.join(root, "**", "texgyrepagella-*.otf"), recursive=True)
            if files:
                return files, root
    return [], None


def register_fonts():
    """Register Pagella font files and pick the first family that is visible."""
    import logging
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    files, source = _candidate_font_files()
    for f in files:
        try:
            font_manager.fontManager.addfont(f)
        except Exception as e:
            print(f"could not register {f}: {e}")
    installed = {f.name for f in font_manager.fontManager.ttflist}
    for wanted in mpl.rcParams["font.serif"]:
        if wanted in installed:
            if source:
                print(f"font: {wanted} ({source})")
            return wanted
    print("WARNING: none of", mpl.rcParams["font.serif"], "is visible to matplotlib; "
          "falling back to DejaVu Serif. Is the fonts/ folder next to this script? "
          f"(looked in: {source or 'nothing found'})")
    return "DejaVu Serif"


def apply_style():
    if USE_TEX:
        mpl.rcParams.update({
            "text.usetex": True,
            "text.latex.preamble": r"\usepackage[T1]{fontenc}\usepackage[sc]{mathpazo}",
            "font.family": "serif",
        })
    else:
        font = register_fonts()          # family from the rc() line in CHANGE 0
        mpl.rcParams.update({
            "text.usetex": False,
            "mathtext.fontset": "custom",
            "mathtext.rm": font,
            "mathtext.it": f"{font}:italic",
            "mathtext.bf": f"{font}:bold",
            "mathtext.cal": f"{font}:italic",
            "mathtext.sf": font,
            "mathtext.tt": "DejaVu Sans Mono",
        })
    mpl.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 10,
        "legend.fontsize": 8,
        "legend.labelspacing": 0.3,
        "legend.borderaxespad": 0.5,
        "legend.handletextpad": 0.6,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        # thin grey box, matching pgfplots  axis line style={very thin, gray!80!black}
        "axes.linewidth": 0.4,
        "axes.edgecolor": "#666666",
        # ticks inside on all four sides
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.4, "ytick.major.width": 0.4,
        "xtick.color": "#666666", "ytick.color": "#666666",
        "xtick.labelcolor": "black", "ytick.labelcolor": "black",
        # faint dotted grid, matching  grid style={dotted, gray!35}
        "grid.linestyle": ":",
        "grid.color": "#D2D2D2",
        "grid.linewidth": 0.5,
        # unframed legend
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        # curves
        "lines.linewidth": 0.9,
        # transparent background for both PDF and PNG
        "savefig.transparent": True,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
    })


def load_xy(path):
    data = np.loadtxt(path, delimiter=DELIMITER, skiprows=HEADER_ROWS)
    return data[:, X_COLUMN], data[:, Y_COLUMN]


def decimal_comma(value, _pos):
    txt = f"{value:g}"
    return txt.replace(".", "{,}") if mpl.rcParams["text.usetex"] else txt.replace(".", ",")


def main():
    apply_style()
    fig, ax = plt.subplots(figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54))

    for path, label, colour in SERIES:
        x, y = load_xy(path)
        ax.plot(x, y, color=colour, label=label, solid_joinstyle="round")

    ax.set_xlim(*X_LIM)
    ax.set_ylim(*Y_LIM)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(Y_LABEL)
    ax.xaxis.set_major_locator(MultipleLocator(X_TICK_STEP))
    ax.yaxis.set_major_locator(MultipleLocator(Y_TICK_STEP))
    if DECIMAL_COMMA:
        ax.xaxis.set_major_formatter(FuncFormatter(decimal_comma))
        ax.yaxis.set_major_formatter(FuncFormatter(decimal_comma))
    ax.grid(SHOW_GRID)
    ax.set_axisbelow(True)
    if LEGEND_LOC:
        ax.legend(loc=LEGEND_LOC)

    fig.tight_layout(pad=0.2)
    fig.savefig(f"{OUTPUT_NAME}.pdf")
    fig.savefig(f"{OUTPUT_NAME}.png")
    print(f"wrote {OUTPUT_NAME}.pdf and {OUTPUT_NAME}.png")


if __name__ == "__main__":
    main()
