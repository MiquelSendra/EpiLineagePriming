"""Shared matplotlib style for the figures of Sendra et al.

Small helpers used by the plotting scripts: a common rcParams set
(Arial, editable text in PDF/SVG), panel letters and a light axis frame.
"""
import matplotlib as mpl

META_GREY = "#7F7F7F"
CM_COLOR = "#F4876B"   # cardiomyocyte-fated
ET_COLOR = "#1BA6A6"   # endothelial-fated
SIG_COLOR = "#C2185B"  # significant / highlighted


def apply_figure_style(sizes=(8, 7, 6), font="Arial"):
    """sizes = (titles/labels, ticks, legend) in pt."""
    big, mid, small = sizes
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [font, "Helvetica", "DejaVu Sans"],
        "font.size": mid,
        "axes.titlesize": big, "axes.labelsize": big,
        "xtick.labelsize": mid, "ytick.labelsize": mid,
        "legend.fontsize": small,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42, "ps.fonttype": 42,   # keep text editable in Illustrator
        "svg.fonttype": "none",
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "savefig.dpi": 300,
    })


def set_frame(ax):
    """Left/bottom spines only."""
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def panel_letter(ax, letter, case="upper", x=-0.12, y=1.06, size=10):
    txt = letter.upper() if case == "upper" else letter.lower()
    ax.text(x, y, txt, transform=ax.transAxes, fontsize=size,
            fontweight="bold", va="bottom", ha="right")
