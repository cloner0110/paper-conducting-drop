"""Shared style of the manuscript figures.

Figures are included at close to the full text width (15 cm) from matplotlib figures about
10 to 11.5 in wide, so 20 pt here is about 10 to 11 pt on the page. Legends go above the
panels or into empty corners, never over data.
"""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import AutoMinorLocator  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OUT = os.path.join(ROOT, "manuscript", "figures")

BLUE, RED, MAGENTA, BLACK, GRAY = "#1F4FA8", "#E41A1C", "#D63A8A", "#000000", "0.55"
DASH_LONG, DASH_DOT, DASH_DOTTED = (6, 3), (6, 2.5, 1.5, 2.5), (1.5, 2.0)

plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm",
                     "axes.labelsize": 20, "xtick.labelsize": 17, "ytick.labelsize": 17,
                     "legend.fontsize": 17, "axes.titlesize": 19, "font.size": 17,
                     "xtick.major.pad": 7})


def style(ax, minor_x=True, minor_y=True, grid=True):
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.tick_params(which="major", length=4)
    ax.tick_params(which="minor", length=2)
    if minor_x:
        ax.xaxis.set_minor_locator(AutoMinorLocator())
    if minor_y:
        ax.yaxis.set_minor_locator(AutoMinorLocator())
    if grid:
        ax.grid(True, which="major", ls=":", lw=0.5, color="0.82", zorder=0)


def panel_label(ax, text, x=0.03, y=0.95, ha="left", **kw):
    """Panel letter in the upper left corner (or the right one with x=0.97, ha="right")."""
    ax.text(x, y, text, transform=ax.transAxes, va="top", ha=ha, fontsize=18, **kw)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), bbox_inches="tight", dpi=300,
                metadata={"CreationDate": None})          # no date, so an unchanged figure gives the same file
    plt.close(fig)
    print("written", name)
