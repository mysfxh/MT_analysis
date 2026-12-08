"""Shared figure style for the v5 figures, following Nature's artwork guidelines:
widths of 89 mm (single column), 120 mm or 183 mm (double column); sans-serif type (Arial/Helvetica, here
Liberation Sans, which has the same metrics, when Arial is not installed) at 5-7 pt; bold lower-case panel
letters at 8 pt; lines of at least 0.25 pt; colour-blind-safe colours (Okabe & Ito); no titles inside figures;
vector PDF with embedded TrueType fonts plus a 600-dpi PNG for the Word files.

Data locations can be overridden with environment variables:
  FIG_DIR   output folder for PNG/PDF                                default: figures/output
  DATA_DIR  folder with the analysis tables                          default: results
  BEAST_LOG / BEAST_TREES   BEAST 2 chain.log / chain.trees          (only Fig. S3 needs the log)
"""
import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path(__file__).resolve().parents[1]
MT_NEW = ROOT                      # kept for compatibility with the original scripts
V5 = ROOT
FIG = Path(os.environ.get("FIG_DIR", ROOT / "figures" / "output"))
DATA = Path(os.environ.get("DATA_DIR", ROOT / "results"))
FIG.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
SINGLE, MID, DOUBLE = 89 * MM, 120 * MM, 183 * MM
MAXH = 240 * MM

# Okabe & Ito (2008) colour-blind-safe palette
BLACK, ORANGE, SKY, GREEN, YELLOW, BLUE, VERMIL, PURPLE = (
    "#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
GREY, LIGHT, INK, MUTED = "#8C8C8C", "#E6E6E6", "#1A1A1A", "#5A5A5A"
FOCAL = "#D62828"          # the sample of this study, always red; no star (author's rule, 2026-11-09)
STAR = "\u2605"            # plain text (the font fallback supplies the glyph)
MSTAR = r"$\bigstar$"      # inside labels that also use mathtext italics

# gene classes, used in Figs 1 and 4
C_PCG, C_RRNA, C_TRNA, C_CR = BLUE, ORANGE, GREEN, PURPLE

_avail = {f.name for f in font_manager.fontManager.ttflist}
SANS = next(f for f in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if f in _avail)
MONO = next(f for f in ("Courier New", "Liberation Mono", "DejaVu Sans Mono") if f in _avail)

plt.rcParams.update({
    "font.family": [SANS, "DejaVu Sans"], "font.sans-serif": [SANS, "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": SANS, "mathtext.it": SANS + ":italic",
    "mathtext.bf": SANS + ":bold", "mathtext.default": "regular", "mathtext.fallback": "stixsans",
    "font.size": 6, "axes.titlesize": 6.5, "axes.labelsize": 6.5,
    "xtick.labelsize": 6, "ytick.labelsize": 6, "legend.fontsize": 6,
    "axes.linewidth": 0.5, "lines.linewidth": 0.75, "patch.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.labelpad": 2.5,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "legend.frameon": False, "legend.handlelength": 1.2, "legend.handleheight": 0.8, "legend.borderaxespad": 0.2,
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    "savefig.dpi": 600, "figure.dpi": 150,
})


def it(s):
    """Italic text in mathtext, keeping spaces (for species names inside mixed labels)."""
    return r"$\it{" + s.replace(" ", r"\ ") + "}$"


def panel(fig_or_ax, x, y, letter, **kw):
    """Bold lower-case panel letter, 8 pt, placed in figure coordinates."""
    target = fig_or_ax if hasattr(fig_or_ax, "text") else fig_or_ax
    target.text(x, y, letter, fontsize=8, fontweight="bold", va="top", ha="left", **kw)


def save(fig, name, pad=0.02):
    """Write <name>.pdf (vector) and <name>.png (600 dpi) to the figures folder."""
    for ext in ("pdf", "png"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=600, bbox_inches="tight", pad_inches=pad,
                    facecolor="white", metadata={"Creator": "v5 figure scripts"} if ext == "pdf" else None)
    plt.close(fig)
    return FIG / f"{name}.png"
