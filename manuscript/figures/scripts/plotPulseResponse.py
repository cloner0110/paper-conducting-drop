#!/usr/bin/env python3
"""Figure of the response to one pulse: deformation against time and rendered views of the drop.

Usage (from the repository root):
  .venv/bin/python manuscript/figures/scripts/plotPulseResponse.py

Writes manuscript/figures/pulseResponse.pdf from the runs pulseA and pulseB of
studies/05-forcedChecks:
  (a), (b)  deformation against time (D.csv), with the time the field is on shaded and a circle
            at the time of each view
  (c), (d)  views of the drop at six times, rendered with ParaView on smartsimet by
            studies/tools/renderDrop.py and stored in manuscript/figures/snapshots. The surface
            is coloured by the free charge density at the interface. All views have the same
            scale. The views taken while the field is on have the same grey background as the
            shaded interval of (a) and (b).
Both runs: Ca_E = 0.4, lambda = 0.1, 40 cells per radius. The field points to the right.
"""
import csv
import os

import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from figstyle import BLACK, BLUE, OUT, RED, ROOT, plt, save, style

RUNS = os.path.join(ROOT, "studies", "05-forcedChecks", "runs")
SNAP = os.path.join(OUT, "snapshots")
TIC = 0.0316227766016838
GREY = "0.90"
# run, pulse length, title of the curve, title of the views, times of the views (t_ic)
CASES = (("pulseA", 1.25, r"(a)  $\mathit{Oh} = 0.1$,  $t_p = 1.25\,t_{ic}$", r"(c)  $\mathit{Oh} = 0.1$",
          (0.05, 0.60, 1.25, 1.80, 2.50, 3.20)),
         ("pulseB", 3.0, r"(b)  $\mathit{Oh} = 1$,  $t_p = 3\,t_{ic}$", r"(d)  $\mathit{Oh} = 1$",
          (0.05, 1.00, 2.00, 3.00, 4.25, 5.50)))
VIEW = (2.25, 1.35)          # half-width and half-height of a rendered view, in radii
SHOWN = (1.95, 1.10)         # part of the view that is shown


def load(run):
    rows = list(csv.DictReader(open(os.path.join(RUNS, run, "D.csv"))))
    return (np.array([float(r["t"]) for r in rows]) / TIC,
            np.array([float(r["D"]) for r in rows]))


def main():
    fig = plt.figure(figsize=(11.5, 9.5))
    outer = fig.add_gridspec(3, 1, height_ratios=[1.0, 0.30, 0.30], hspace=0.64)
    top = outer[0].subgridspec(1, 2, wspace=0.26)
    for j, (run, tp, title, title_views, times) in enumerate(CASES):
        ax = fig.add_subplot(top[0, j])
        t, D = load(run)
        ax.axvspan(0.0, tp, color=GREY, lw=0, zorder=0)
        ax.plot(t, D, color=BLUE, lw=2.2)
        ax.plot(times, np.interp(times, t, D), ls="none", marker="o", ms=7, mfc="white",
                mec=BLACK, mew=1.4, zorder=3)
        ax.set_xlim(0, t[-1])
        ax.set_ylim(0, 0.5)
        ax.set_xlabel(r"Time $t/t_{ic}$")
        ax.set_ylabel(r"Deformation $D$")
        ax.set_title(title, loc="left", pad=8)
        ax.text(0.5 * tp, 0.455, "field on", ha="center", va="center", fontsize=16)
        style(ax, grid=False)

        strip = outer[1 + j].subgridspec(1, len(times), wspace=0.04)
        for k, tk in enumerate(times):
            ax = fig.add_subplot(strip[0, k])
            ax.set_facecolor(GREY if tk <= tp else "white")
            ax.imshow(plt.imread(os.path.join(SNAP, "%s_%.2f.png" % (run, tk))),
                      extent=(-VIEW[0], VIEW[0], -VIEW[1], VIEW[1]), interpolation="lanczos")
            ax.set_xlim(-SHOWN[0], SHOWN[0])
            ax.set_ylim(-SHOWN[1], SHOWN[1])
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.set_xlabel(r"$%g\,t_{ic}$" % tk, fontsize=16, labelpad=5)
            if k == 0:
                ax.set_title(title_views + r",   field $E \longrightarrow$", loc="left", pad=8)

    # key of the surface colour
    key = fig.add_axes([0.37, 0.022, 0.26, 0.016])
    cmap = LinearSegmentedColormap.from_list("charge", [BLUE, "#DBDBDB", RED])
    key.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap, extent=(0, 1, 0, 1))
    key.set_xticks([])
    key.set_yticks([])
    fig.text(0.36, 0.030, "negative charge", ha="right", va="center", fontsize=16)
    fig.text(0.64, 0.030, "positive charge", ha="left", va="center", fontsize=16)
    save(fig, "pulseResponse.pdf")
    return fig


if __name__ == "__main__":
    main()
