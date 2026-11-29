#!/usr/bin/env python3
"""
Cross-band prediction figure: measured O-band DGD, measured extended-L-band
DGD, and the L-band DGD predicted from the O-band PCD slope, with the
prediction error (predicted vs measured, in %) written next to each
predicted point.  Same "Palatino / teal-rust" style as the other scripts.

Everything you are expected to edit is inside the blocks marked
    # >>> CHANGE ... <<< CHANGE
Nothing below the "Style" section should need touching.

Usage:  python3 plot_crossband_prediction.py
Output: <OUTPUT_NAME>.pdf and <OUTPUT_NAME>.png (transparent, 300 dpi)
"""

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
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator

# =============================================================================
# >>> CHANGE 1 -- data
# Three series sharing the same X.  yerr is the half-height of the error bar
# (e.g. one standard deviation); use yerr=None for no error bars.
# The numbers below were recovered from your fig_crossband_prediction.pdf --
# replace with the values from the prediction script output.
# =============================================================================
X = [10, 20, 30]                                   # fibre lengths (m)

MEASURED_O = {                                     # measured, O-band
    "label": "O-band (1240--1400 nm), measured",
    "y":     [0.175, 0.297, 0.541],
    "yerr":  [0.024, 0.041, 0.016],
    "color": "#1B6F78", "marker": "o", "ls": "-", "filled": True,
}
PREDICTED_L = {                                    # predicted from O-band PCD slope
    "label": "Ext. L-band, predicted via Eq. (5)",
    "y":     [0.277, 0.498, 0.780],
    "yerr":  [0.035, 0.171, 0.192],
    "color": "#C28A1E", "marker": "^", "ls": "--", "filled": False,
}
MEASURED_L = {                                     # measured, extended L-band
    "label": "Ext. L-band (1570--1715 nm), measured",
    "y":     [0.264, 0.481, 0.820],
    "yerr":  [0.030, 0.068, 0.045],
    "color": "#B5451B", "marker": "s", "ls": "-", "filled": True,
}
# plotting order = legend order
SERIES = [MEASURED_O, PREDICTED_L, MEASURED_L]

# Deviation labels next to the predicted points.
# None  -> computed as (predicted - measured) / measured, rounded to whole %
# or give them yourself, e.g. ["+1\\,%", "-15\\,%", "-3\\,%"]  (one per point)
DEVIATION_LABELS = None
LABEL_OFFSET_PT = (9, -8)       # label position relative to the point (x, y) in points
LABEL_COLOR = "#7A7A7A"
# <<< CHANGE 1

# =============================================================================
# >>> CHANGE 2 -- axes
# Labels accept LaTeX maths in $...$.  "--" in plain text becomes an en-dash.
# =============================================================================
X_LABEL = r"Fibre length $L$ (m)"
Y_LABEL = r"DGD $\Delta\tau_{\mathrm{PMD}}$ (ps)"
X_LIM = (5, 35)
Y_LIM = (0.0, 1.0)
X_TICKS = [10, 20, 30]    # explicit tick positions (None -> automatic)
Y_TICK_STEP = 0.2
DECIMAL_COMMA = False     # True -> "0,82" style tick labels (Slovenian thesis)
# <<< CHANGE 2

# =============================================================================
# >>> CHANGE 3 -- output and size
# =============================================================================
OUTPUT_NAME = "fig_crossband_prediction"
WIDTH_CM, HEIGHT_CM = 11.0, 7.5   # plotting area grows with this
LEGEND_LOC = "upper left"   # "upper right", "lower right", ... or None
SHOW_GRID = True
MARKER_SIZE = 5             # points
CAP_SIZE = 2.5              # error-bar cap half-width, points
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
        "axes.linewidth": 0.4,
        "axes.edgecolor": "#666666",
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.4, "ytick.major.width": 0.4,
        "xtick.color": "#666666", "ytick.color": "#666666",
        "xtick.labelcolor": "black", "ytick.labelcolor": "black",
        "grid.linestyle": ":",
        "grid.color": "#D2D2D2",
        "grid.linewidth": 0.5,
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "lines.linewidth": 0.9,
        "savefig.transparent": True,
        "savefig.dpi": 300,
        "pdf.fonttype": 42,
    })


def decimal_comma(value, _pos):
    txt = f"{value:g}"
    return txt.replace(".", "{,}") if mpl.rcParams["text.usetex"] else txt.replace(".", ",")


def endash(text):
    """Turn '--' into a real en-dash when not going through LaTeX."""
    return text if mpl.rcParams["text.usetex"] else text.replace("--", "\u2013")


def main():
    apply_style()
    fig, ax = plt.subplots(figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54))

    for s in SERIES:
        ax.errorbar(
            X, s["y"], yerr=s.get("yerr"),
            color=s["color"], linestyle=s["ls"],
            marker=s["marker"], markersize=MARKER_SIZE,
            markerfacecolor=s["color"] if s.get("filled", True) else "white",
            markeredgecolor=s["color"], markeredgewidth=0.9,
            capsize=CAP_SIZE, capthick=0.9, elinewidth=0.9,
            label=endash(s["label"]),
        )

    # deviation labels
    labels = DEVIATION_LABELS
    if labels is None:
        labels = []
        for yp, ym in zip(PREDICTED_L["y"], MEASURED_L["y"]):
            d = round(100 * (yp - ym) / ym)
            labels.append(f"{'+' if d >= 0 else '\u2212'}{abs(d)}\u2009%")
    for x, yp, txt in zip(X, PREDICTED_L["y"], labels):
        ax.annotate(
            txt, xy=(x, yp), xytext=LABEL_OFFSET_PT, textcoords="offset points",
            ha="left", va="center", fontsize=8, color=LABEL_COLOR,
            arrowprops=dict(arrowstyle="-", color=LABEL_COLOR, lw=0.5,
                            shrinkA=4, shrinkB=0),
        )

    ax.set_xlim(*X_LIM)
    ax.set_ylim(*Y_LIM)
    ax.set_xlabel(X_LABEL)
    ax.set_ylabel(Y_LABEL)
    if X_TICKS is not None:
        ax.xaxis.set_major_locator(FixedLocator(X_TICKS))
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